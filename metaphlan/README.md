# metaphlan

Taxonomic profiling with MetaPhlAn 4: marker-gene based relative abundances.

1. fastp trimming
2. MetaPhlAn 4 profiling
3. Merged and reformatted abundance tables, and a MultiQC summary

Carried over unchanged from `metagenomics/slurm/metaphlan.nf` in
[Gibbons-Lab/pipelines](https://github.com/Gibbons-Lab/pipelines) (see NOTICE). That repository also has a
non-SLURM variant at `metagenomics/metaphlan/` with the same five processes; this is the one with per-process
resource declarations, which is what this repository is set up for.

It uses the shared preprocessing module like the other pipelines, so it reuses preprocessed reads when
they are there and records a manifest when it makes them. `--fastq_dir`, this pipeline's own spelling of
where the raw reads live, still works: it is passed through as the module's `raw_data`, and an absolute
path is used as given.

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

Pass it with `--conda_env=$(conda info --base)/envs/metagenomics`.

## Database

MetaPhlAn fetches and indexes its own (~24 GB):

    conda activate metagenomics
    metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/mpa_db

Pass both `--mpa_db` (the directory) and `--mpa_index` (the index name). **They must agree**, and profiles
built against different indexes must never be merged — the marker sets differ, so the abundances are not
comparable.

## Run

    nextflow run metaphlan/metaphlan.nf \\
        --data_dir=/path/to/study \\
        --mpa_db=/path/to/mpa_db --mpa_index=mpa_vJun23_CHOCOPhlAnSGB_202403 \\
        --conda_env=$(conda info --base)/envs/metagenomics

## Options

    nextflow run metaphlan/metaphlan.nf --help

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

All pipelines in this repository share one recipe, so this normally just works. See the repository README
for the recipe and how it differs from upstream.
