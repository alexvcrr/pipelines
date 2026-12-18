# pipelines

Nextflow pipelines for shotgun metagenomics, set up to run on SLURM with conda.

Four analysis pipelines over one shared preprocessing step. Each has its own README with database details
and examples; this page covers what they have in common.

| Pipeline | What it does |
|---|---|
| `preprocess/preprocess.nf` | fastp → filtered reads + a manifest describing how they were made |
| `kraken/kraken.nf` | Kraken2 → Bracken → merged abundance tables → MultiQC |
| `gene_quant/gene_quant.nf` | MEGAHIT → ORFs → clustering → mapping/counting → eggNOG annotation |
| `cayman/cayman.nf` | Cayman CAZyme profiling against the GMGC10 human-gut catalogue |
| `metaphlan/metaphlan.nf` | MetaPhlAn 4 taxonomic profiling |

## Setting up

### Environment

One environment serves every pipeline and includes Nextflow:

    conda env create -n metagenomics -f environments/metagenomics.yml
    conda activate metagenomics

Pass it with `--conda_env` (or `-e` to the SLURM launcher); `nextflow.config` applies it to every process:

    --conda_env=$(conda info --base)/envs/metagenomics

See `environments/README.md` for the pinned packages.

### Databases

Each must be fetched once before the first real run. Sizes are approximate.

| Pipeline | Database | Size | Parameter |
|---|---|---|---|
| `kraken.nf` | UHGG v2.0.1 Kraken2 index **with Bracken files** | ~29 GB | `--kraken2_db` |
| `gene_quant.nf` | eggNOG v5 | ~48 GB | `--eggnog_refs` |
| `metaphlan.nf` | MetaPhlAn 4 bowtie2 index | ~24 GB | `--mpa_db`, `--mpa_index` |
| `cayman.nf` | GMGC10 catalogue + CAZy annotation, indexed | ~21 GB | `--db_dir`, or `--db_record` to fetch |

**Kraken2 + Bracken.** The default is the UHGG v2.0.1 human-gut catalogue, which MGnify publishes as a
ready-built Kraken2 database with the Bracken files already in it:

    wget -r -np -nH --cut-dirs=6 -R "index.html*" \
      https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.1/kraken2_db_uhgg_v2.0.1/

UHGG is built from metagenome-assembled genomes as well as isolates, so it covers gut species that have no
isolate genome in RefSeq. On human faecal data that is the difference between classifying a minority of
reads and most of them: against a RefSeq complete-genome database, a UHGG-based database classified 44.6%
more reads across 1,022 faecal samples ([Kim et al. 2021, *Genome Medicine*
13](https://pmc.ncbi.nlm.nih.gov/articles/PMC8394144/), PMC8394144). The general-purpose indexes
([the index collection](https://benlangmead.github.io/aws-indexes/k2), e.g. PlusPF) are the alternative when
the samples are not gut; set one with `--kraken2_db`.

Two consequences of UHGG worth knowing. **Its taxonomy is GTDB, not NCBI**: names follow GTDB
(`Methanobacteriota`, not `Euryarchaeota`) and the taxon IDs are catalogue-specific, so they must not be
joined to NCBI taxids or merged with profiles from an NCBI-based database. In particular, override
`--kraken2_db` with an NCBI-taxonomy database when the profile feeds AGORA2 / MICOM, which matches on
NCBI-style names (see [kraken/README.md](kraken/README.md#database)). And it ships abundance-estimation
files for 50/100/150/200/250-mers only, so `--read_length` has to be one of those (the default, 150, is).

Whatever database you use, the directory needs the Kraken2 hash (`hash.k2d`, `opts.k2d`, `taxo.k2d`) **and**
the matching `database<read_length>mers.kmer_distrib`: one built without the abundance-estimation step
classifies fine and then fails at `count_taxa`. `kraken.nf` passes `--memory-mapping`, so the index is read
from disk — put it on fast storage rather than a slow network mount.

**eggNOG.** Fetch with `download_eggnog_data.py --data_dir /path/to/eggnog`. `eggnog.db` alone is ~39 GB,
and `gene_quant.nf` defaults to `--eggnog_extra="--dbmem"`, which loads all of it into RAM on top of the
annotation step's own memory. `--eggnog_extra=""` reads from disk instead: slower, but it fits on a
smaller node.

**MetaPhlAn.** Fetch with
`metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/mpa_db`. Pass both
`--mpa_db` and `--mpa_index`, and keep them consistent — profiles built against different indexes must
never be merged.

**Cayman.** Two ways to get it. If an indexed copy already exists, point `--db_dir` at it with an
`--index_prefix` matching its index files, and the pipeline uses it as-is:

    --db_dir=/path/to/cayman/db --index_prefix=GMGC10_human_gut_0.5pct

Otherwise the pipeline fetches the catalogue and CAZy annotation from
[Zenodo record 10473258](https://zenodo.org/records/10473258), verifies their checksums, and builds the
index itself. That path needs outbound network access on the compute nodes and takes several hours, nearly
all of it in the index build. Either way the finished database is ~21 GB: ~18 GB of index
(`.amb`, `.ann`, `.bwt`, `.pac`, `.sa`), the 2.8 GB catalogue and a 0.1 GB annotation CSV — so it is worth
building once and reusing with `--db_dir` from then on.
Per-substrate units also need a CAZy-family-to-substrate map, which is not published as a file: build it
with `cayman/scripts/build_cayman_substrate_map.py` and pass `--substrate_map`. Without it the RPKM tables
are still produced and only the last step is skipped.

## Running

Reads live in `<data_dir>/<raw_data>`, default `<data_dir>/fastq`, named `*_R{1,2}.fastq.gz`,
`*_{1,2}.fastq.gz` or `*_R{1,2}_001.fastq.gz`. Everything is written under `<data_dir>`.

    ENV=$(conda info --base)/envs/metagenomics

A pipeline run on raw reads preprocesses them first; the next one reuses that output with no extra flags:

    nextflow run kraken/kraken.nf \
        --data_dir=/path/to/study --kraken2_db=/path/to/k2 --conda_env=$ENV
    nextflow run gene_quant/gene_quant.nf \
        --data_dir=/path/to/study --eggnog_refs=/path/to/eggnog --conda_env=$ENV

Running `preprocess.nf` up front is equivalent, and tidier when several pipelines will run:

    nextflow run preprocess/preprocess.nf --data_dir=/path/to/study --conda_env=$ENV
    nextflow run cayman/cayman.nf         --data_dir=/path/to/study --conda_env=$ENV

**On SLURM**, launch the head job as a job so it outlives your login session. `-s` is the pipeline, `-e`
the environment, `-q` the queue; everything after `--` goes to the pipeline. Cayman needs about 26.5 GB
per library, so give it a smaller `--max_jobs`:

    sbatch -p <queue> run_nextflow_slurm.sh -s kraken/kraken.nf -e $ENV -q <queue> \
           -- --data_dir=/path/to/study --kraken2_db=/path/to/k2 --max_jobs=4
    sbatch -p <queue> run_nextflow_slurm.sh -s cayman/cayman.nf -e $ENV -q <queue> \
           -- --data_dir=/path/to/study --max_jobs=6

Single-end reads, a node too small to hold the eggNOG database in RAM, and resuming after a failure:

    nextflow run gene_quant/gene_quant.nf --data_dir=/path/to/study --single_end=true \
        --eggnog_refs=/path/to/eggnog --eggnog_extra="" --conda_env=$ENV
    nextflow run gene_quant/gene_quant.nf --data_dir=/path/to/study \
        --eggnog_refs=/path/to/eggnog --conda_env=$ENV -resume

Per-pipeline options:

    nextflow run <pipeline>/<pipeline>.nf --help

## Preprocessing once, and reusing it

Each pipeline looks for already preprocessed reads and only makes them if they are missing:

1. Looks in `<data_dir>/preprocessed` (or `--preprocessed_dir`) for `preprocess_manifest.json`.
2. If found, compares that record with the preprocessing *this* pipeline would do. Match: the reads are
   reused. Mismatch: **the run stops and names the parameter that differs.**
3. If not found, preprocesses the raw reads and writes the manifest for the next pipeline.

The manifest exists because "already preprocessed" is not a state but a tool, a version and a set of
parameters, any of which a run can override on the command line. Without it, reusing reads would silently
change a pipeline's input. The compatibility rule lives in one place, `bin/check_preprocessing.py`, so the
pipelines cannot disagree about what counts as compatible.

`--allow_preprocessing_mismatch` reuses the reads anyway and records the mismatch in
`used_preprocessing.json`. `--force_preprocess` ignores existing reads and trims again.
`--requires_performed=host_depletion` refuses reads that were not host-depleted.

### The shared recipe

Every pipeline uses these values, which is what lets them share one set of reads:

| Parameter | Value | Note |
|---|---|---|
| `trim_front` / `trim_front2` | 5 / 5 | 5' trimming on both reads |
| `detect_adapter_for_pe` | true | adapter auto-detection for paired-end data |
| `min_length` | 50 | |
| `quality_threshold` | 20 | `--cut_tail --cut_right --cut_mean_quality` |
| `read_length` | 150 | reads truncated to this length |

Change any of them and the others will refuse to reuse the reads, so change them everywhere or not at all.

Preprocessing does **not** do host depletion or deduplication. The manifest records that.

## Testing a change

Run before pushing a change to any `.nf` file:

    bash tests/stub_test.sh            # all pipelines, seconds each
    bash tests/stub_test.sh kraken     # one of them
    bash tests/test_manifest.sh        # the manifest writer on its own
    python3 tests/test_params.py       # every params.* is declared

Every process has a `stub:` block, so `-stub-run` builds the whole DAG, binds every channel and checks the
declared outputs appear, using no real tool, database or network. The script also exercises the reuse path
end to end, resolves each pipeline under `-profile slurm` to catch config errors the local runs cannot
see, and checks that the helper scripts resolve.

`test_params.py` is worth running too: an undeclared `params.*` is not an error in Nextflow — it renders
as the string `null` and reaches whatever command uses it, so the failure appears inside a tool, possibly
at the last step of a long run.

## Layout

```
bin/check_preprocessing.py          the reuse rule, in one place
bin/write_preprocess_manifest.sh    writes the manifest
modules/preprocess.nf               fastp + the manifest, shared by every pipeline
modules/reads.nf                    reuse-or-preprocess, shared by every pipeline
<pipeline>/<pipeline>.nf            one pipeline each, resources declared per process
<pipeline>/README.md                that pipeline's database details and examples
<pipeline>/nextflow.config          includes the root config, so any launch directory works
environments/metagenomics.yml       the conda environment, Nextflow included
tests/                              stub and manifest tests
run_nextflow_slurm.sh               launches the Nextflow head job on SLURM
nextflow.config                     SLURM and conda settings
```

Derived from [Gibbons-Lab/pipelines](https://github.com/Gibbons-Lab/pipelines); see NOTICE.
