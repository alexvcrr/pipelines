# metaphlan

Taxonomic profiling with MetaPhlAn 4: marker-gene based relative abundances.

1. fastp trimming
2. MetaPhlAn 4 profiling
3. Merged and reformatted abundance tables, and a MultiQC summary

`--fastq_dir` is an alias for `--raw_data` here; an absolute path is used as given.

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

One environment serves every pipeline here; pass it with
`--conda_env=$(conda info --base)/envs/metagenomics`.

## Database

MetaPhlAn fetches and indexes its own (~24 GB):

    conda activate metagenomics
    metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/mpa_db

Pass both `--mpa_db` (the directory) and `--mpa_index` (the index name). **They must agree**, and profiles
built against different indexes must never be merged — the marker sets differ, so the abundances are not
comparable.

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](../preprocess/README.md#host-reads).

    nextflow run metaphlan/metaphlan.nf \\
        --data_dir=/path/to/study --host_index=$HOST \\
        --mpa_db=/path/to/mpa_db --mpa_index=mpa_vJun23_CHOCOPhlAnSGB_202403 \\
        --conda_env=$(conda info --base)/envs/metagenomics

## Options

    nextflow run metaphlan/metaphlan.nf --help

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

Every pipeline uses the same preprocessing parameters, so this normally just works. The repository
README lists them.
