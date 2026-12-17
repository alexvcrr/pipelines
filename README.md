# pipelines

Nextflow pipelines for shotgun metagenomics, set up to run on SLURM with conda.

Four pipelines that share one preprocessing step:

| Pipeline | What it does | Env |
|---|---|---|
| `preprocess/preprocess.nf` | fastp → filtered reads + a manifest describing how they were made | any with fastp |
| `kraken/kraken.nf` | Kraken2 → Bracken → merged abundance tables → MultiQC | `metagenomics` |
| `gene_quant/gene_quant.nf` | MEGAHIT → ORFs → clustering → mapping/counting → eggNOG annotation | `metagenomics` |
| `cayman/cayman.nf` | Cayman CAZyme profiling against the GMGC10 human-gut catalogue | `cayman` |
| `metaphlan/metaphlan.nf` | MetaPhlAn taxonomic profiling | `metaphlan` |

`kraken.nf` and `gene_quant.nf` were one pipeline (`metagenomics/slurm/main.nf` in
[Gibbons-Lab/pipelines](https://github.com/Gibbons-Lab/pipelines)); see NOTICE. They were split because
they are independent analyses that share only preprocessing, they have very different resource profiles
(Kraken2 holds its whole database in RAM; MEGAHIT is long and disk-bound), and you usually want to re-run
one without the other.

## Running one

```
nextflow run kraken/kraken.nf --data_dir=/path/to/data --conda_env=/path/to/env
```

On SLURM, launch Nextflow itself as a job:

```
sbatch -p <queue> run_nextflow_slurm.sh -s kraken/kraken.nf -e /path/to/env -q <queue> \
       -- --data_dir=/path/to/data --max_jobs=4
```

Every pipeline takes `--help`. `--data_dir` must contain a folder of raw FASTQs (`--raw_data`, default
`fastq`).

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
- **The recipes differ.** `cayman.nf` trims the 5' end of *both* reads and enables PE adapter detection;
  the metagenomics recipe trims read 1 only. Same tool, different reads.

Without a record, reusing reads across pipelines silently changes a pipeline's input. With one, the
mismatch is reported before anything runs. The rule lives in exactly one place,
`bin/check_preprocessing.py`, so the pipelines cannot drift apart in what they consider compatible.

### Sharing reads across all four pipelines

Because of the recipe difference above, the defaults will make `cayman.nf` refuse reads made by
`kraken.nf` or `gene_quant.nf`, and vice versa. That refusal is correct, not a bug. To share one set of
reads, **choose one recipe and give every pipeline the same values.** For example, to standardise on the
cayman recipe (which follows the lab shotgun SOP in enabling PE adapter detection):

```
nextflow run preprocess/preprocess.nf --data_dir=... --trim_front2=5 --detect_adapter_for_pe=true
nextflow run kraken/kraken.nf         --data_dir=... --trim_front2=5 --detect_adapter_for_pe=true
```

Note that this changes what `kraken.nf` and `gene_quant.nf` do relative to the original lab pipeline, so
it is a deliberate analysis decision, not a default. The alternative is to let each pipeline preprocess
for itself, which is what happens if you simply do not run `preprocess.nf`.

`--allow_preprocessing_mismatch` reuses the reads anyway. The mismatch is then written to
`used_preprocessing.json` in the pipeline's output folder, so it stays visible in the run's record.
`--force_preprocess` ignores preprocessed reads entirely and trims again.

### What preprocessing does not do

Neither host depletion nor deduplication. The manifest records that, and a pipeline that needs either
can refuse to reuse the reads with `--requires_performed=host_depletion`.

## Environments

`environments/` holds a conda export per pipeline; see `environments/README.md`. Pass one with
`--conda_env`; `nextflow.config` then applies it to every process.

## Layout

```
bin/check_preprocessing.py     the reuse rule, in one place
modules/preprocess.nf          fastp + the manifest, shared by every pipeline
modules/reads.nf               reuse-or-preprocess, shared by every pipeline
<pipeline>/<pipeline>.nf       one pipeline each, resources declared per process
environments/*.yml             conda exports
run_nextflow_slurm.sh          launches the Nextflow head job on SLURM
nextflow.config                generic SLURM + conda settings
```
