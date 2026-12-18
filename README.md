# pipelines

Nextflow pipelines for shotgun metagenomics, set up to run on SLURM with conda.

Four analysis pipelines over one shared preprocessing step. **Each has its own README** with its environment,
database and run instructions; this page covers what they have in common.

| Pipeline | What it does |
|---|---|
| `preprocess/preprocess.nf` | fastp → filtered reads + a manifest describing how they were made |
| `kraken/kraken.nf` | Kraken2 → Bracken → merged abundance tables → MultiQC |
| `gene_quant/gene_quant.nf` | MEGAHIT → ORFs → clustering → mapping/counting → eggNOG annotation |
| `cayman/cayman.nf` | Cayman CAZyme profiling against the GMGC10 human-gut catalogue |
| `metaphlan/metaphlan.nf` | MetaPhlAn 4 taxonomic profiling |

`kraken.nf` and `gene_quant.nf` were one pipeline (`metagenomics/slurm/main.nf` in
[Gibbons-Lab/pipelines](https://github.com/Gibbons-Lab/pipelines)); see NOTICE. They were split because
they are independent analyses that share only preprocessing, they have very different resource profiles
(Kraken2 memory-maps a ~95 GB index and is I/O-bound; MEGAHIT and the eggNOG annotation are long and
memory-hungry), and you usually want to re-run one without the other.

## Setting up

### 1. Environments

One conda environment per pipeline, created from the exports in `environments/`:

    conda env create -n metagenomics -f environments/metagenomics.yml
    conda activate metagenomics

One environment for all five pipelines, Nextflow included, so this is the only thing you need: nothing to
module load and nothing else to install. It carries fastp 1.4.0 for every pipeline — the metabat2 conflict
that made that look impossible does not apply here, because no pipeline in this repository uses metabat2.
See `environments/README.md` for what is pinned and why.

Pass one to a pipeline with `--conda_env`, or with `-e` if you use the SLURM launcher:

    --conda_env=$(conda info --base)/envs/metagenomics

`nextflow.config` applies it to every process in the run. `preprocess.nf` needs only fastp, so any of the
three will run it — but use the *same* one every time, because the environments carry different fastp
versions and the manifest records which one made the reads. See `environments/README.md` for why that
matters and what aligning the versions would cost.

### 2. Databases

Nothing here downloads a database for you except Cayman's, so fetch these once and point the pipelines at
them. Sizes are what they occupy on the cluster these pipelines came from:

| Pipeline | Database | Size | Parameter |
|---|---|---|---|
| `kraken.nf` | Kraken2 index **with Bracken files** | ~95 GB | `--kraken2_db` |
| `gene_quant.nf` | eggNOG v5 | ~48 GB | `--eggnog_refs` |
| `metaphlan.nf` | MetaPhlAn 4 bowtie2 index | ~24 GB | `--mpa_db`, `--mpa_index` |
| `cayman.nf` | GMGC10 human-gut catalogue + CAZy annotation | downloaded by the pipeline | `--db_record` |

**Kraken2 + Bracken.** Build one with `kraken2-build`, or take a prebuilt index from the
[Kraken2 index collection](https://benlangmead.github.io/aws-indexes/k2) — PlusPF is what these defaults
assume. Whichever route, the directory must contain **both** the Kraken2 hash (`hash.k2d`, `opts.k2d`,
`taxo.k2d`) **and** the Bracken distribution files, named by read length:

    database150mers.kmer_distrib      # needed when --read_length is 150
    hash.k2d  opts.k2d  taxo.k2d

`count_taxa` calls `bracken -r ${read_length}`, so the file matching your `--read_length` has to be there.
A Kraken2 database built without `bracken-build` will classify fine and then fail at the Bracken step.
Note that `kraken.nf` passes `--memory-mapping`, so the index is read from disk rather than loaded into
RAM: put it on fast storage, not a slow network mount.

**eggNOG.** The downloader ships with eggnog-mapper, so run it inside the `metagenomics` environment:

    conda activate metagenomics
    download_eggnog_data.py --data_dir /path/to/eggnog

That gives `eggnog.db`, `eggnog_proteins.dmnd` and the taxonomy files. `eggnog.db` alone is ~39 GB, and
`gene_quant.nf` defaults to `--eggnog_extra="--dbmem"`, which loads all of it into RAM — so the annotation
step needs that much memory on top of its own. Pass `--eggnog_extra=""` to read from disk instead: slower,
but it fits on a smaller node.

**MetaPhlAn.** Let MetaPhlAn fetch and index its own database:

    conda activate metaphlan
    metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/mpa_db

Then pass both `--mpa_db` (the directory) and `--mpa_index` (the index name). They must agree: a profile
built against one index must never be merged with profiles built against another.

**Cayman.** `cayman.nf` downloads the GMGC10 human-gut gene catalogue and its CAZy annotation from
[Zenodo record 10473258](https://zenodo.org/records/10473258) on first run and verifies their checksums,
so there is nothing to fetch by hand. It then builds a BWA index, which is the slow part — roughly 18 GB
and several hours, done once and reused. The compute nodes need outbound network access for that first
step; if they do not have it, run `CAYMAN_FETCH_DB` somewhere that does and point `--db_record` at a local
copy.

Per-substrate units additionally need a CAZy-family-to-substrate map, which is not published as a file:
build it from the Cayman paper's Supplementary Table 1 with `cayman/scripts/build_cayman_substrate_map.py`
and pass it as `--substrate_map`. Leave it out and the RPKM tables are still produced; only the last step
is skipped.

## Examples

Reads live in `<data_dir>/<raw_data>`, default `<data_dir>/fastq`, named `*_R{1,2}.fastq.gz`,
`*_{1,2}.fastq.gz` or `*_R{1,2}_001.fastq.gz`. Everything is written under `<data_dir>`.

**Taxonomic profiling, on raw reads.** Preprocesses first, because nothing has yet:

    ENV=$(conda info --base)/envs/metagenomics
    nextflow run kraken/kraken.nf \
        --data_dir=/path/to/study --kraken2_db=/path/to/kraken2_pluspf --conda_env=$ENV

**Then gene quantification, reusing those reads.** No extra flags: it finds
`/path/to/study/preprocessed`, checks the manifest, and skips straight to assembly:

    nextflow run gene_quant/gene_quant.nf \
        --data_dir=/path/to/study --eggnog_refs=/path/to/eggnog --conda_env=$ENV

**Preprocess once up front, then run everything.** Equivalent, but the trimming happens in one place and
one environment, which is what you want when more than one pipeline will run:

    nextflow run preprocess/preprocess.nf  --data_dir=/path/to/study --conda_env=$ENV
    nextflow run kraken/kraken.nf          --data_dir=/path/to/study --kraken2_db=/path/to/k2 --conda_env=$ENV
    nextflow run gene_quant/gene_quant.nf  --data_dir=/path/to/study --eggnog_refs=/path/to/eg --conda_env=$ENV
    nextflow run cayman/cayman.nf          --data_dir=/path/to/study --conda_env=$ENV

**On SLURM**, launch the Nextflow head job itself as a job, so it is not killed with your login session.
`-s` is the pipeline, `-e` the environment, `-q` the queue; everything after `--` goes to the pipeline:

    sbatch -p <queue> run_nextflow_slurm.sh -s kraken/kraken.nf -e $ENV -q <queue> \
           -- --data_dir=/path/to/study --kraken2_db=/path/to/kraken2_pluspf --max_jobs=4

Cayman is the memory-hungry one — about 26.5 GB per library — so give it a smaller `--max_jobs`:

    sbatch -p <queue> run_nextflow_slurm.sh -s cayman/cayman.nf -e $ENV -q <queue> \
           -- --data_dir=/path/to/study --max_jobs=6

**Single-end reads**, and a machine that cannot hold the eggNOG database in RAM:

    nextflow run gene_quant/gene_quant.nf --data_dir=/path/to/study --single_end=true \
        --eggnog_refs=/path/to/eggnog --eggnog_extra="" --conda_env=$ENV

**Reproducing an earlier upstream analysis**, with the original read-1-only trimming (see the recipe note
above). Pass the same two flags to every pipeline in that analysis:

    nextflow run kraken/kraken.nf --data_dir=/path/to/study --kraken2_db=/path/to/k2 \
        --trim_front2=0 --detect_adapter_for_pe=false --conda_env=$ENV

**Re-running one step after a failure.** Nextflow resumes from its cache, so add `-resume`; preprocessed
reads are found as before and are not redone:

    nextflow run gene_quant/gene_quant.nf --data_dir=/path/to/study --eggnog_refs=/path/to/eggnog \
        --conda_env=$ENV -resume

## Testing a change

    bash tests/stub_test.sh            # all pipelines, a few seconds each
    bash tests/stub_test.sh kraken     # one of them

Every process has a `stub:` block, so `-stub-run` builds the whole DAG, binds every channel and checks
that each process produces the files it declares -- without a single real tool, database or conda
environment. The script also runs `preprocess.nf` and then `metaphlan.nf` over the same directory, which
is the only check that the reuse path actually works end to end, and resolves each pipeline under
`-profile slurm` to catch config errors that the local stub runs cannot see.

This is worth more than it sounds. `nextflow inspect` never enters the workflow block, and `-preview`
resolves the DAG without binding process inputs -- so neither can see an input declared as a four-element
tuple being handed a two-element one. Both `kraken.nf` and `gene_quant.nf` shipped with exactly that bug
and would have failed on the first real run; the stub test found it immediately.

Run it before pushing a change to any `.nf` file.

## Preprocessing once, and reusing it

Preprocessing the same FASTQs once per pipeline is wasteful, so each pipeline **looks for already
preprocessed reads and only makes them if they are missing**:

1. It looks in `<data_dir>/preprocessed` (or `--preprocessed_dir`) for `preprocess_manifest.json`.
2. If found, it checks that record against the preprocessing *this* pipeline would have done. If they
   match, it reuses the reads. If they do not, **the run stops and says which parameter differs.**
3. If not found, it preprocesses the raw reads itself and writes the manifest, so the next pipeline can
   reuse its output.

So running `preprocess.nf` first is optional: it just does the trimming once, in one environment, with one
fastp version, instead of three times.

```
nextflow run preprocess/preprocess.nf --data_dir=/path/to/data --conda_env=/path/to/env
nextflow run kraken/kraken.nf         --data_dir=/path/to/data --conda_env=/path/to/env   # reuses it
nextflow run gene_quant/gene_quant.nf --data_dir=/path/to/data --conda_env=/path/to/env   # reuses it
```

### Why there is a manifest at all

"Already preprocessed" is not a state; it is a tool, a version and a set of parameters. Two things make
that concrete here:

- **The environments have carried three different fastp versions** — 0.24.1 (`metagenomics`), 1.4.0
  (`cayman`), 0.24.0 (`metaphlan`). fastp 1.0 was a major release, so reads trimmed in one env are not
  identical to reads trimmed in another.
- **A recipe is easy to change in one place and not another.** The pipelines now share one set of
  parameters (below), but nothing stops a run from overriding one of them on the command line.

Without a record, reusing reads across pipelines silently changes a pipeline's input. With one, the
mismatch is reported before anything runs. The rule lives in exactly one place,
`bin/check_preprocessing.py`, so the pipelines cannot drift apart in what they consider compatible.

### One recipe, shared by all four

All four pipelines use the same preprocessing parameters, so reads made by any one of them are reused by
the others with no flags. The recipe is the one the Cayman pipeline used:

| Parameter | Value | Note |
|---|---|---|
| `trim_front` / `trim_front2` | 5 / 5 | 5' trimming on **both** reads |
| `detect_adapter_for_pe` | true | adapter auto-detection for paired-end data |
| `min_length` | 50 | |
| `quality_threshold` | 20 | `--cut_tail --cut_right --cut_mean_quality` |
| `read_length` | 150 | reads truncated to this length |

**Two of these differ from the upstream shotgun pipelines**, which trimmed read 1 only and left adapter
detection at the single-end default. Both changes are deliberate:

- Asymmetric 5' trimming had no stated rationale upstream, and the lab's own metatranscriptomics
  pipelines already trim both reads.
- `--detect_adapter_for_pe` is what the lab shotgun SOP asks for, and no upstream pipeline enabled it. It
  costs some runtime and recovers a few more adapters.

**This means results are not comparable with earlier runs of the upstream pipeline.** Reads produced here
are genuinely different reads. If you need to reproduce an earlier analysis, run it with
`--trim_front2=0 --detect_adapter_for_pe=false`, which restores the upstream recipe.

If you change any of these values, change them everywhere, or the pipelines will refuse to reuse each
other's reads and tell you which parameter differs. `--allow_preprocessing_mismatch` reuses them anyway;
the mismatch is written to `used_preprocessing.json` in the pipeline's output folder, so it stays in the
run's record. `--force_preprocess` ignores preprocessed reads entirely and trims again.

### What preprocessing does not do

Neither host depletion nor deduplication. The manifest records that, and a pipeline that needs either
can refuse to reuse the reads with `--requires_performed=host_depletion`.

## Layout

```
bin/check_preprocessing.py     the reuse rule, in one place
modules/preprocess.nf          fastp + the manifest, shared by every pipeline
modules/reads.nf               reuse-or-preprocess, shared by every pipeline
<pipeline>/<pipeline>.nf       one pipeline each, resources declared per process
<pipeline>/README.md           that pipeline's environment, database and examples
environments/metagenomics.yml  one conda environment for all of them, Nextflow included
run_nextflow_slurm.sh          launches the Nextflow head job on SLURM
nextflow.config                generic SLURM + conda settings
```
