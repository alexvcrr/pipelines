# kraken

Taxonomic profiling: preprocessing, Kraken2 classification, Bracken abundance re-estimation, merged
tables per taxonomic level, and a MultiQC summary.

1. fastp trimming (or reused reads — see below)
2. Kraken2 classification against a prebuilt index
3. Bracken re-estimation at each level in `--ranks`
4. Merged abundance tables, and MultiQC over the fastp and Kraken2 reports

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

One environment serves every pipeline here; pass it with
`--conda_env=$(conda info --base)/envs/metagenomics`.

## Database

The default is the **UHGG v2.0.1 human-gut catalogue** (~29 GB), which MGnify publishes ready-built with its
abundance-estimation (Bracken) files included:

    wget -r -np -nH --cut-dirs=6 -R "index.html*" \
      https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.1/kraken2_db_uhgg_v2.0.1/

Point `--kraken2_db` at the downloaded directory.

UHGG is built from metagenome-assembled genomes as well as isolates, so it covers gut species that have no
isolate genome in RefSeq. On human faecal data that is the difference between classifying a minority of
reads and most of them: against a RefSeq complete-genome database, a UHGG-based database's classification rate was
44.6% higher on average across 1,022 faecal samples ([Kim et al. 2021, *Genome Medicine*
13](https://pmc.ncbi.nlm.nih.gov/articles/PMC8394144/), PMC8394144). The general-purpose indexes
([the index collection](https://benlangmead.github.io/aws-indexes/k2), e.g. PlusPF) are the alternative when
the samples are not gut; set one with `--kraken2_db`.

**Its taxonomy is GTDB, not NCBI.** Names follow GTDB (`Methanobacteriota`, not `Euryarchaeota`) and the
taxon IDs are catalogue-specific. Do not join them to NCBI taxids, and do not merge these profiles with ones
built against an NCBI-based database.

**If the profile will feed AGORA2 / MICOM metabolic models, override this default.** AGORA2 is keyed on
NCBI-style organism names, and GTDB renames much of what it matches on -- `Bacteroides` split into
`Phocaeicola`, `Firmicutes` to `Bacillota`, `Clostridium` broken up -- so a GTDB-named profile matches far
fewer models, quietly. For that use an NCBI-taxonomy database:

    --kraken2_db=/path/to/k2_standard_or_pluspf

For samples that are not human gut, likewise use a general-purpose index
([the index collection](https://benlangmead.github.io/aws-indexes/k2)) via `--kraken2_db`.

The directory must contain both:

    hash.k2d  opts.k2d  taxo.k2d        # Kraken2
    database150mers.kmer_distrib        # abundance estimation, for --read_length 150

`count_taxa` estimates abundances at `--read_length`, so the matching file has to exist. An index built
without that step classifies fine and then fails at `count_taxa`. UHGG ships 50/100/150/200/250-mers, so
`--read_length` must be one of those; the default is 150.

This pipeline passes `--memory-mapping`, so the index is read from disk rather than loaded into RAM. Put
it on fast local or parallel storage; on a slow network mount this step dominates the runtime.

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](../preprocess/README.md#host-reads).

    nextflow run kraken/kraken.nf \\
        --data_dir=/path/to/study --host_index=$HOST \\
        --kraken2_db=/path/to/kraken2_db_uhgg_v2.0.1 \\
        --conda_env=$(conda info --base)/envs/metagenomics

On SLURM:

    sbatch -p <queue> run_nextflow_slurm.sh -s kraken/kraken.nf -e $ENV -q <queue> \\
           -- --data_dir=/path/to/study --host_index=$HOST --kraken2_db=/path/to/kraken2_db_uhgg_v2.0.1 --max_jobs=4

## Reusing preprocessed reads

This pipeline looks for `<data_dir>/preprocessed/preprocess_manifest.json`. If it is there and records the
same preprocessing this pipeline would do, the reads are reused; if it records something different, the
run stops and names the parameter that differs. If it is not there, the pipeline preprocesses the raw
reads itself and writes the manifest for the next pipeline.

Every pipeline uses the same preprocessing parameters, so this normally just works. The repository
README lists them.

## Options

    nextflow run kraken/kraken.nf --help
