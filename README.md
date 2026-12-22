# pipelines

Nextflow pipelines for shotgun metagenomics, set up to run on SLURM with conda.

Six analysis pipelines over one shared preprocessing step. Each has its own README with database details
and examples; this page covers what they have in common.

| Pipeline | What it does |
|---|---|
| `preprocess/preprocess.nf` | fastp → host separation → microbial reads, host reads and counts, and a manifest describing how they were made |
| `kraken/kraken.nf` | Kraken2 → Bracken → merged abundance tables → MultiQC |
| `gene_quant/gene_quant.nf` | MEGAHIT → ORFs → clustering → mapping/counting → eggNOG annotation |
| `cayman/cayman.nf` | Cayman CAZyme profiling against the GMGC10 human-gut catalogue |
| `metaphlan/metaphlan.nf` | MetaPhlAn 4 taxonomic profiling |
| `humann/humann.nf` | HUMAnN 3.9 functional profiling (gene families, pathways, KO/EC), on its own MetaPhlAn profiles or on `metaphlan.nf`'s |
| `meteor/meteor.nf` | Meteor2 profiling against a gene catalogue: species (MSPs, GTDB taxonomy), KEGG KO and modules, CAZymes, antibiotic-resistance genes, optionally strains |

## Setting up

### Environment

One environment serves every pipeline and includes Nextflow:

    conda env create -n metagenomics -f environments/metagenomics.yml
    conda activate metagenomics

Pass it with `--conda_env` (or `-e` to the SLURM launcher); `nextflow.config` applies it to every process:

    --conda_env=$(conda info --base)/envs/metagenomics

See `environments/README.md` for the pinned packages.

`humann.nf` can also run its HUMAnN steps in a separate env with `--humann_env`; see `humann/README.md`.
`meteor.nf` runs its Meteor2 steps in their own env, `environments/meteor.yml`, given with `--meteor_env`;
see `meteor/README.md`.

### Databases

Each pipeline needs its database fetched once before the first real run. Download and set-up commands, and
what to know when choosing one, are in each pipeline's README. Sizes are approximate.

| Pipeline | Database | Size | Parameter |
|---|---|---|---|
| [`preprocess.nf`](preprocess/README.md#databases) | bowtie2 index of the host genome (every pipeline) | ~4 GB (human) | `--host_index` |
| [`kraken.nf`](kraken/README.md#database) | UHGG v2.0.1 Kraken2 index **with Bracken files** | ~29 GB | `--kraken2_db` |
| [`gene_quant.nf`](gene_quant/README.md#database) | eggNOG v5 | ~48 GB | `--eggnog_refs` |
| [`metaphlan.nf`](metaphlan/README.md#database) | MetaPhlAn 4 bowtie2 index | ~24 GB | `--mpa_db`, `--mpa_index` |
| [`cayman.nf`](cayman/README.md#database) | GMGC10 catalogue + CAZy annotation, indexed | ~21 GB | `--db_dir`, or `--db_record` to fetch |
| [`humann.nf`](humann/README.md#databases) | MetaPhlAn 4 vJun23 index, ChocoPhlAn v201901_v31, UniRef90 201901b, utility mapping | ~24 + ~20 + ~36 GB | `--mpa_db`, `--mpa_index`, `--humann_nuc_db`, `--humann_prot_db`, `--humann_utility_db` |
| [`meteor.nf`](meteor/README.md#catalogue) | A Meteor2 gene catalogue (e.g. `hs_10_4_gut`) | 19 GB for `hs_10_4_gut` (12.7 GB download) | `--meteor_ref` |

## Running

Reads live in `<data_dir>/<raw_data>`, default `<data_dir>/fastq`, named `*_R{1,2}.fastq.gz`,
`*_{1,2}.fastq.gz` or `*_R{1,2}_001.fastq.gz`. Everything is written under `<data_dir>`.

    ENV=$(conda info --base)/envs/metagenomics
    HOST=/path/to/host_bowtie2_index    # or "none"; see "Host reads"

A pipeline run on raw reads preprocesses them first; the next one reuses that output with no extra flags.
Each pipeline adds its own database parameter(s), listed under [Databases](#databases):

    nextflow run <pipeline>/<pipeline>.nf \
        --data_dir=/path/to/study --host_index=$HOST --conda_env=$ENV <database options>

Running `preprocess.nf` up front is equivalent, and tidier when several pipelines will run:

    nextflow run preprocess/preprocess.nf --data_dir=/path/to/study --host_index=$HOST --conda_env=$ENV

**On SLURM**, launch the head job as a job so it outlives your login session. `-s` is the pipeline, `-e`
the environment, `-q` the queue; everything after `--` goes to the pipeline. `--max_jobs` caps how many
tasks are queued at once; each pipeline's README gives its memory needs.

    sbatch -p <queue> run_nextflow_slurm.sh -s <pipeline>/<pipeline>.nf -e $ENV -q <queue> \
           -- --data_dir=/path/to/study --host_index=$HOST <database options> --max_jobs=4

Add `-resume` to continue after a failure. Single-end reads: `--single_end=true`.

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

Preprocessing does **not** deduplicate. The manifest records that.

## Host reads

After fastp, read pairs are split against a host genome with bowtie2. The microbial reads go to every
pipeline; the host reads and per-sample host counts are kept too, because the amount of host DNA is itself
a measurement. `--host_index` is required by every pipeline and has no default: a bowtie2 index prefix, or
`none` to keep host reads in. The rule, the outputs, the QC flags and how to build a host index are in
[preprocess/README.md](preprocess/README.md#host-reads).

## Testing a change

Run before pushing a change to any `.nf` file:

    bash tests/stub_test.sh            # all pipelines, seconds each
    bash tests/stub_test.sh kraken     # one of them
    bash tests/test_manifest.sh        # the manifest writer on its own
    bash tests/test_humann_scripts.sh  # humann.nf's profile check and QC table, on synthetic files
    bash tests/test_meteor_scripts.sh  # meteor.nf's QC table, on synthetic files
    python3 tests/test_params.py       # every params.* is declared, every reuse key is compared
    bash tests/test_host_separation.sh # host separation for real, on synthetic reads (about a minute)

`test_host_separation.sh` runs fastp, bowtie2 and samtools on a few hundred synthetic pairs whose origin is
known, and checks every count the host step reports in both layouts, plus the reuse rule against the
manifest it wrote. The stub test cannot: a stub replaces exactly the logic that decides host vs microbial.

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
bin/host_summary.py                 merges the per-sample host counts into host_summary.tsv
modules/preprocess.nf               fastp, host separation and the manifest, shared by every pipeline
modules/reads.nf                    reuse-or-preprocess, shared by every pipeline
modules/metaphlan.nf                MetaPhlAn profiling, shared by metaphlan.nf and humann.nf
<pipeline>/<pipeline>.nf            one pipeline each, resources declared per process
<pipeline>/README.md                that pipeline's database details and examples
<pipeline>/nextflow.config          includes the root config, so any launch directory works
environments/metagenomics.yml       the conda environment, Nextflow included
environments/meteor.yml             Meteor2's own environment, for meteor.nf's Meteor steps
tests/                              stub and manifest tests
run_nextflow_slurm.sh               launches the Nextflow head job on SLURM
nextflow.config                     SLURM and conda settings
```

Derived from [Gibbons-Lab/pipelines](https://github.com/Gibbons-Lab/pipelines); see NOTICE.
