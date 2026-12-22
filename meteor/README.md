# meteor

Taxonomic and functional profiling with [Meteor2](https://github.com/metagenopolis/meteor) (Meteor2 paper:
*Microbiome* 2025, DOI [10.1186/s40168-025-02249-1](https://doi.org/10.1186/s40168-025-02249-1),
PMID 41199348). Reads are mapped to an environment-specific gene catalogue, and from one mapping it gives:

- species abundances, as metagenomic species pangenomes (MSPs) with GTDB taxonomy, plus a MetaPhlAn-style
  table from kingdom to MSP;
- KEGG orthologs and modules (GMM, GBM, KEGG and MetaCyc modules, with completeness per species);
- CAZymes (dbCAN) and antibiotic-resistance genes (ResFinder, ResFinderFG, MUSTARD);
- optionally, strains: a consensus of each species' marker genes per sample, then a tree per species
  across samples.

Functional, CAZyme and resistance tables need a **complete** catalogue, not the taxonomy-only `--fast`
version. The pipeline reads the catalogue type at launch and warns if it is not complete.

## Steps

1. Reads from the shared preprocessing: fastp, then host separation. `<data_dir>/preprocessed` is reused
   when it matches, exactly as for the other pipelines.
2. `length_filter`: pairs with a read shorter than `--meteor_min_length` (default 60 nt) are dropped. The
   Meteor2 README asks for reads of at least 60 nt ("Remove the low quality reads, the reads shorter than
   60 nt and the host reads before."), while the shared preprocessing keeps reads down to `--min_length`
   (50). Changing the shared recipe would stop every other pipeline from reusing the same reads, so the
   extra filter is done here, and only the length rule is applied: adapter, quality and poly-G trimming
   are switched off, so reads that pass are unchanged. `--meteor_min_length=0` turns the step off.
3. `meteor_map`: `meteor fastq`, then `meteor mapping` (bowtie2 against the catalogue, raw gene counts).
4. `meteor_profile`: `meteor profile`, normalised abundances per sample.
5. `meteor_merge`: `meteor merge` across samples, plus `meteor_run_info.tsv` (versions, catalogue,
   parameters).
6. `meteor_qc`: `meteor_sample_qc.tsv`, read retention through every step next to Meteor2's own QC.
7. With `--meteor_strain`: `meteor strain` per sample, then `meteor tree` across samples.
8. MultiQC: the fastp reports, plus Meteor2's own MultiQC sections (mapped reads, richness, phyla).

## Environment

Meteor2 ships with its own Python (3.13) and pandas (3.x), so it has its own env,
`environments/meteor.yml`. Pass both envs: the metagenomics env runs preprocessing, the length filter
and MultiQC, and the meteor env runs the Meteor steps.

    conda env create -p /path/to/envs/meteor -f environments/meteor.yml

    sbatch -p <queue> run_nextflow_slurm.sh -s meteor/meteor.nf -e $ENV -q <queue> -- \
        --data_dir=/path/to/study --host_index=$HOST \
        --meteor_env=/path/to/envs/meteor --meteor_ref=/path/to/catalogues/hs_10_4_gut

On this cluster the meteor env is `/proj/gibbons/envs/meteor`. If `--meteor_env` is given as a path, the
pipeline checks at launch that it contains `bin/meteor`.

## Catalogue

Download once, with the md5 check:

    meteor download -i hs_10_4_gut -c -o /path/to/catalogues

Catalogues for other hosts and sites are listed by `meteor download --help`: human gut (`hs_10_4_gut`),
oral (`hs_8_4_oral`) and skin (`hs_2_9_skin`), mouse gut (`mm_5_0_gut`), rat, pig, dog, cat, chicken and
others. Pick the catalogue for the host and body site of the samples. Profiles made against different
catalogues are not comparable, so one run uses one.

`--meteor_ref` is required and has no default. It must be the catalogue folder itself: the one holding
`<catalogue>_reference.json`. Pointing it one level too high is refused at launch.

A downloaded catalogue unpacks to `<catalogue>/<catalogue>_reference.json`, `database/` (annotation
`.feather` files and the species tree) and `fasta/` (the gene FASTA and a prebuilt bowtie2 index, so
nothing is built at run time). `meteor download -c` checks the archive's md5 and then deletes it. Unpacked
sizes (2026-12): `hs_10_4_gut` 19 GB (12.7 GB download; 1,990 MSPs, GTDB r232, KEGG 120), `mm_5_0_gut`
13 GB (1,252 MSPs). Record a checksum list once unpacked, e.g.
`find hs_10_4_gut -type f | sort | xargs sha256sum > hs_10_4_gut.sha256`.

Resources seen for one sample (775k read pairs) against `hs_10_4_gut`: `meteor_map` 22 GB peak memory
(the index; it grows little with depth), 4 min on 12 cpus; `meteor_profile` 4.6 GB, 11 min on one core.

## Parameters

Every Meteor2 setting is exposed, with Meteor2's own default unless noted:

| Parameter | Default | Meteor2 option |
|---|---|---|
| `--meteor_min_length` | 60 | (this pipeline, from the Meteor2 README) |
| `--meteor_trim` | 80 | `mapping --trim`: reads longer than this are cut before mapping |
| `--meteor_mapping_mode` | end-to-end | `mapping -p` |
| `--meteor_counting` | smart_shared | `mapping -c` |
| `--meteor_identity` | auto | `mapping --id` |
| `--meteor_core_size` | 100 | `--core_size`, used consistently by mapping, profile and strain |
| `--meteor_normalization` | coverage | `profile -n` |
| `--meteor_coverage_factor` | 100 | `profile -c` |
| `--meteor_rarefaction` | 0 (none) | `profile -l` |
| `--meteor_seed` | 1234 | `profile --seed` (used only when rarefying) |
| `--meteor_msp_filter` | auto | `profile --msp_filter` |
| `--meteor_completeness` | 0.9 | `profile --completeness` |
| `--meteor_merge_genes` | false | `merge -g` (one row per catalogue gene: large) |
| `--meteor_strain` | false | `mapping --kf`, then `strain` and `tree` |
| `--meteor_strain_opts`, `--meteor_tree_opts` | | passed as-is, e.g. `--ind individuals.tsv` for `tree` |

## Outputs

Under `<data_dir>/meteor/`:

| Path | What |
|---|---|
| `merged/` | `meteor merge` output: species (MSP) abundances and taxonomy, the MetaPhlAn-style table, functional and module tables, Meteor2's per-sample QC (`meteor_qc.tsv`) and MultiQC sections |
| `meteor_sample_qc.tsv` | per sample: reads before/after fastp, host reads removed, reads removed by the length filter, reads into Meteor2, then Meteor2's QC columns (mapped reads, mapping rate, MSP richness...) |
| `meteor_run_info.tsv` | Meteor2 and bowtie2 versions, the catalogue (name, date, type), and every parameter above |
| `mapping/<sample>/` | raw gene counts per sample; with `--meteor_strain`, the marker-gene alignments too |
| `profiles/<sample>/` | per-sample abundance tables, the input to `merge` |
| `strain/`, `tree/` | with `--meteor_strain` |
| `multiqc_report.html` | |
| `used_preprocessing.json` | which preprocessed reads were reused, and the check that they match |

Nothing is dropped by the QC table. It reports, so samples with few reads into Meteor2 or a low mapping
rate can be judged before analysis.

## Tests

    bash tests/stub_test.sh meteor        # wiring, including --meteor_strain and --meteor_min_length=0
    bash tests/test_meteor_scripts.sh     # meteor_qc.py on synthetic files
