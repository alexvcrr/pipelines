# preprocess

Adapter and quality trimming with fastp, host separation, and a manifest recording exactly how it was done.

1. fastp trimming; per-sample HTML and JSON reports
2. host separation with bowtie2: microbial reads for the other pipelines, host reads and host counts kept
   alongside ([Host reads](../README.md#host-reads))
3. `preprocess_manifest.json`: tool, version, parameters and host index

Running this is optional — every other pipeline will preprocess for itself if it has not been run. The
reason to run it is to do the trimming **once**, in one environment, with one fastp version, instead of
once per pipeline.

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

One environment serves every pipeline here; pass it with
`--conda_env=$(conda info --base)/envs/metagenomics`.

## Databases

A bowtie2 index of the host genome, unless `--host_index=none`. Human GRCh38.p14:
`/proj/gibbons/refs/human_genome_ref/grch38/bt2_index/human_ref`.

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](../README.md#host-reads).

    nextflow run preprocess/preprocess.nf \\
        --data_dir=/path/to/study --host_index=$HOST --conda_env=$(conda info --base)/envs/metagenomics

Writes to `<data_dir>/preprocessed`: `<id>_filtered_R{1,2}.fastq.gz` (microbial reads), the fastp
reports, `host/` (host reads and per-sample host counts), `host_summary.tsv` and the manifest.

What it does **not** do: deduplication. The manifest says so. With `--host_index=none` it also records
that host reads were kept, and a pipeline can refuse such reads with `--requires_performed=host_depletion`.

## Options

    nextflow run preprocess/preprocess.nf --help
