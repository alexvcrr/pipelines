# preprocess

Adapter and quality trimming with fastp, plus a manifest recording exactly how it was done.

1. fastp trimming; per-sample HTML and JSON reports
2. `preprocess_manifest.json`: tool, version and parameters

Running this is optional — every other pipeline will preprocess for itself if it has not been run. The
reason to run it is to do the trimming **once**, in one environment, with one fastp version, instead of
once per pipeline.

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics_env.yml
    conda activate metagenomics

Any environment with fastp will run it, but use the **same one every time**: the environments in this
repository carry different fastp versions (0.24.1, 1.4.0, 0.24.0), and the manifest records which one made
the reads.

## Databases

None.

## Run

    nextflow run preprocess/preprocess.nf \\
        --data_dir=/path/to/study --conda_env=$(conda info --base)/envs/metagenomics

Writes to `<data_dir>/preprocessed`: `<id>_filtered_R{1,2}.fastq.gz`, the fastp reports, and the manifest.

What it does **not** do: host depletion or deduplication. The manifest says so, and a pipeline needing
either can refuse to reuse these reads with `--requires_performed=host_depletion`.

## Options

    nextflow run preprocess/preprocess.nf --help
