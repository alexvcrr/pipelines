# humann

Functional profiling with HUMAnN 3.9: UniRef90 gene families, MetaCyc pathways, and gene families
regrouped to KEGG orthologs and EC numbers.

1. Reads from the shared preprocessing: fastp, then host separation. `<data_dir>/preprocessed` is reused
   when it matches.
2. MetaPhlAn 4 profiles, either made here or taken from `metaphlan.nf` (see below).
3. A check of every profile, before HUMAnN starts.
4. HUMAnN per sample, with R1 and R2 concatenated because HUMAnN is not pair-aware.
5. Joined tables, normalised (CPM by default), regrouped, and split into stratified and unstratified
   tables. A per-sample QC table and a record of versions and databases come with them.

It has the same structure as `metaphlan/metaphlan.nf`. The MetaPhlAn step is the same process: both
pipelines include `modules/metaphlan.nf`.

## MetaPhlAn profiles: made here, or reused

| | What happens |
|---|---|
| no `--metaphlan_profiles` | Every sample is profiled with MetaPhlAn here. Profiles are published to `humann/metaphlan/`, so the pipeline stands on its own. |
| `--metaphlan_profiles=<dir>` | `<sample>_metaphlan.txt` is taken from `<dir>`, normally `<data_dir>/metaphlan` from `metaphlan.nf`, and MetaPhlAn does not run. |

In both cases `check_profiles` runs first and stops the run, listing every problem, if any of these hold:
- A sample has reads but no profile.
- A profile was made with an index other than `--mpa_index`. Profiles from different indexes are not
  comparable, so one run never mixes them.
- A profile is not a plain `-t rel_ab` table. HUMAnN takes the abundance from the last numeric column, so
  a `rel_ab_w_read_stats` profile would hand it read counts as percentages, without an error.

Profiles with no reads in the run are listed as a warning and are not used. `profile_check.tsv` records
the source, index, reads processed and unclassified percentage of each profile used.

## Which HUMAnN goes with which MetaPhlAn database

HUMAnN accepts a MetaPhlAn 4 profile only if it was made with a database family it knows. In HUMAnN 3.9
that is `vJun23` (`metaphlan_v4_db_version` in `humann/config.py`); it rejects any other profile, but only
once its own task is running. This pipeline therefore checks the family at launch (`--humann_mpa_family`,
default `vJun23`) and again for each profile.

- `mpa_vJun23_CHOCOPhlAnSGB_202403`, the lab's MetaPhlAn database and the default for both pipelines, is a
  vJun23 build. The MetaPhlAn 4.1.1 release notes describe it as having the same SGBs as `_202307`, with
  the NCBI taxonomy fixed so higher-level abundances are consistent.
- MetaPhlAn 4.2's `vJan25` and 4.3's `vJan26` databases are not accepted by HUMAnN 3.9. Profiles made
  with them cannot be used here.
- HUMAnN 3.9 also needs ChocoPhlAn `v201901_v31` and UniRef `201901b`, and checks both itself from the
  file names.

HUMAnN 3.9 can only use its pangenome (nucleotide) search for species it has a ChocoPhlAn pangenome for.
Its SGB map covers 12,020 SGBs, fewer than the vJun23 marker database. SGBs outside the map are not
selected in the prescreen, so their reads reach HUMAnN only through the translated (DIAMOND) search: slower,
and not attributed to a species in the stratified tables. In 40 lab profiles made with the 202403 index,
about 20% of the summed abundance was in SGBs outside the map. Most of it was in named species, not only
unnamed ones. `humann_qc.tsv` reports, per sample, the abundance HUMAnN could search by pangenome
(`pangenome_abundance_pct`) next to the abundance its prescreen found (`prescreen_taxa_abundance_pct`).
In the test sample these were 83.98% and 99.99%: 46 of 62 taxa had a pangenome.

## Environment

`environments/metagenomics.yml` includes HUMAnN 3.9, so an environment built from it runs the whole
pipeline with `--conda_env` alone. `--humann_env` (default: `--conda_env`) points the HUMAnN steps
(`humann`, `humann_merge`) at a different environment, which needs HUMAnN 3.9, bowtie2 and DIAMOND.
Preprocessing and MetaPhlAn always use `--conda_env`, the same environment `metaphlan.nf` uses, so profiles
made here and there come from the same MetaPhlAn.

## Databases

| Parameter | What | Default |
|---|---|---|
| `--mpa_db`, `--mpa_index` | MetaPhlAn 4 bowtie2 index (vJun23) | as `metaphlan.nf` |
| `--humann_nuc_db` | ChocoPhlAn `v201901_v31` folder | `/proj/gibbons/refs/humann_chocophlan/chocophlan` |
| `--humann_prot_db` | UniRef90 `201901b` DIAMOND folder (~36 GB) | `/proj/gibbons/refs/humann_chocophlan/uniref` |
| `--humann_utility_db` | `utility_mapping` folder, for regrouping | `/proj/gibbons/refs/humann_chocophlan/utility_mapping` |

Elsewhere, fetch them once (in the `metagenomics` env):

    metaphlan --install --index mpa_vJun23_CHOCOPhlAnSGB_202403 --bowtie2db /path/to/mpa_db   # ~24 GB
    humann_databases --download chocophlan full /path/to/humann_db                         # ~20 GB
    humann_databases --download uniref uniref90_diamond /path/to/humann_db                 # ~36 GB
    humann_databases --download utility_mapping full /path/to/humann_db

Each command makes its own subfolder; pass those as `--humann_nuc_db`, `--humann_prot_db` and
`--humann_utility_db`. The MetaPhlAn index has to be the one this HUMAnN release expects: see
[Which HUMAnN goes with which MetaPhlAn database](#which-humann-goes-with-which-metaphlan-database).

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](../preprocess/README.md#host-reads).

    sbatch run_nextflow_slurm.sh -s humann/humann.nf -e $ENV -q <queue> -- \
        --data_dir=/path/to/study --host_index=$HOST

Reusing the profiles `metaphlan.nf` already made for the same study:

    ... --metaphlan_profiles=/path/to/study/metaphlan

With an environment built from the repository's yml, leave out `--humann_env`. On this cluster that is the
`metagenomics` env (HUMAnN 3.9 from the biobakery channel, MetaPhlAn 4.1.1, DIAMOND 2.2.8, bowtie2 2.5.5); use
`--humann_env` only to run HUMAnN from a different env.

## Options

    nextflow run humann/humann.nf --help

| Option | Default | |
|---|---|---|
| `--humann_units` | `cpm` | or `relab`; the lab SOP uses CPM |
| `--humann_regroup` | `ko,level4ec` | any of `ko`, `level4ec`, `eggnog`, `go`, `pfam`, `rxn` (MetaCyc reactions) |
| `--humann_opts` | | extra arguments passed to `humann` as-is |
| `--threads` | 12 | CPUs for each MetaPhlAn and HUMAnN task |

## Outputs (`<data_dir>/humann/`)

| File | |
|---|---|
| `humann_genefamilies_rpk.tsv`, `humann_pathabundance.tsv`, `humann_pathcoverage.tsv` | joined HUMAnN tables, unnormalised |
| `humann_genefamilies_<units>.tsv`, `humann_pathabundance_<units>.tsv` | normalised |
| `humann_<group>_rpk.tsv`, `humann_<group>_<units>.tsv` | gene families regrouped, e.g. `ko`, `level4ec` |
| `split/*_unstratified.tsv`, `split/*_stratified.tsv` | for each normalised table: unstratified for testing, stratified for which species contribute |
| `humann_qc.tsv` | per sample: reads before/after fastp, host reads removed, reads into HUMAnN, profile source and index, MetaPhlAn unclassified %, taxa found by the prescreen and how much of their abundance had a pangenome, species with nucleotide hits, % unaligned after each search tier, **% UNMAPPED** and **% UNINTEGRATED**, gene families and pathways detected |
| `humann_run_info.tsv` | HUMAnN, bowtie2 and DIAMOND versions, MetaPhlAn index, profile source, database paths and versions, units, regroups |
| `profile_check.tsv` | the profile check above |
| `per_sample/`, `logs/` | each sample's HUMAnN tables and log |
| `metaphlan/` | the profiles, when made here |

Column names are the bare sample IDs, and the unit is in the file name. Pathway and gene-family abundances
describe functional potential (DNA), not activity.

## Resources

Each HUMAnN task asks for `--threads` CPUs, 30 GB and 24 h, doubling on retry after an out-of-memory or
time-limit kill. DIAMOND against the full UniRef90 is the long step. Check `nf_reports/trace.txt` after the
first real run and tune.

## Reusing preprocessed reads

As for every pipeline here: `<data_dir>/preprocessed/preprocess_manifest.json` is used if it records the
same preprocessing, and the run stops if it records something different. See the repository README.
