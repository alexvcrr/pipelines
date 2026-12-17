# kraken

Taxonomic profiling: preprocessing, Kraken2 classification, Bracken abundance re-estimation, merged
tables per taxonomic level, and a MultiQC summary.

1. fastp trimming (or reused reads — see below)
2. Kraken2 classification against a prebuilt index
3. Bracken re-estimation at each level in `--ranks`
4. Merged abundance tables, and MultiQC over the fastp and Kraken2 reports

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics_env.yml

Pass it with `--conda_env=$(conda info --base)/envs/metagenomics`.

## Database

A Kraken2 index **that also carries Bracken files** (~95 GB for PlusPF). Build one with `kraken2-build`
plus `bracken-build`, or download a prebuilt index from the
[Kraken2 index collection](https://benlangmead.github.io/aws-indexes/k2).

The directory must contain both:

    hash.k2d  opts.k2d  taxo.k2d        # Kraken2
    database150mers.kmer_distrib        # Bracken, for --read_length 150

`count_taxa` runs `bracken -r ${read_length}`, so the file matching your `--read_length` has to exist. An
index built without `bracken-build` classifies fine and then fails at the Bracken step.

This pipeline passes `--memory-mapping`, so the index is read from disk rather than loaded into RAM. Put
it on fast local or parallel storage; on a slow network mount this step dominates the runtime.

## Run

    nextflow run kraken/kraken.nf \\
        --data_dir=/path/to/study \\
        --kraken2_db=/path/to/kraken2_pluspf \\
        --conda_env=$(conda info --base)/envs/metagenomics

On SLURM:

    sbatch -p <queue> run_nextflow_slurm.sh -s kraken/kraken.nf -e $ENV -q <queue> \\
           -- --data_dir=/path/to/study --kraken2_db=/path/to/kraken2_pluspf --max_jobs=4

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

All four pipelines in this repository share one recipe, so this normally just works. See the repository
README for the recipe and for how it differs from the upstream shotgun pipelines.

## Options

    nextflow run kraken/kraken.nf --help
