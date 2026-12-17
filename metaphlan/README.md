# metaphlan

Taxonomic profiling with MetaPhlAn 4: marker-gene based relative abundances.

1. fastp trimming
2. MetaPhlAn 4 profiling
3. Merged and reformatted abundance tables, and a MultiQC summary

Carried over unchanged from `metagenomics/slurm/metaphlan.nf` in
[Gibbons-Lab/pipelines](https://github.com/Gibbons-Lab/pipelines) (see NOTICE). That repository also has a
non-SLURM variant at `metagenomics/metaphlan/` with the same five processes; this is the one with per-process
resource declarations, which is what this repository is set up for.

Unlike the other pipelines here it has **not** been converted to the shared preprocessing module, so it
still trims its own reads and does not read or write the manifest. Converting it is straightforward and
has not been done.

## Environment

    conda env create -n metaphlan -f ../environments/metaphlan_env.yml

Pass it with `--conda_env=$(conda info --base)/envs/metaphlan`.

## Database

MetaPhlAn fetches and indexes its own (~24 GB):

    conda activate metaphlan
    metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/mpa_db

Pass both `--mpa_db` (the directory) and `--mpa_index` (the index name). **They must agree**, and profiles
built against different indexes must never be merged — the marker sets differ, so the abundances are not
comparable.

## Run

    nextflow run metaphlan/metaphlan.nf \\
        --data_dir=/path/to/study \\
        --mpa_db=/path/to/mpa_db --mpa_index=mpa_vJun23_CHOCOPhlAnSGB_202403 \\
        --conda_env=$(conda info --base)/envs/metaphlan

## Options

    nextflow run metaphlan/metaphlan.nf --help
