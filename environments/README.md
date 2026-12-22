# Environments

`metagenomics.yml` is the environment for every pipeline here. It includes Nextflow, so it is the only
thing you need to create, except for `meteor.nf` (see [meteor.yml](#meteoryml) below):

    conda env create -n metagenomics -f environments/metagenomics.yml
    conda activate metagenomics

Pass it to a pipeline, and `nextflow.config` applies it to every process:

    --conda_env=$(conda info --base)/envs/metagenomics

## Contents

fastp for preprocessing; kraken2, bracken and krakentools for `kraken.nf`; megahit, prodigal, mmseqs2,
salmon, diamond and eggnog-mapper for `gene_quant.nf`; cayman, bwa and samtools for `cayman.nf`; metaphlan
and bowtie2 for `metaphlan.nf`; humann for `humann.nf`, which also uses metaphlan, bowtie2 and diamond;
multiqc and pandas for reporting and the helper scripts; and numpy, scipy, statsmodels, scikit-learn,
scikit-bio, matplotlib-base, seaborn, pyyaml, nbconvert and ipykernel for analysis scripts and notebooks
run downstream of the pipelines, so a project can use this one env throughout. `matplotlib-base` is used
rather than `matplotlib`, which pulls in a Qt GUI stack. Adding these changed no other resolved version
(dry-run solve, 2026-12-20).

Two of these are easy to overlook: `gene_quant.nf` quantifies with **salmon**, and `count_taxa` calls
**`kreport2mpa.py` from krakentools**. An environment missing either will fail partway through a run
rather than at the start.

## Pinned packages

Versions are left to the solver except for these, where the newest release is not what these pipelines and
their databases expect:

| Pin | Reason |
|---|---|
| `python=3.12` | The Python this set was solved and tested on (2026-12-21). |
| `eggnog-mapper>=2.1.12,<3.0.0a0` | 2.x is what the eggNOG v5 database is built for. The `a0` matters: `<3` alone still admits the `3.0.0b6` pre-release, because conda orders a pre-release below its release. |
| `metaphlan=4.1.1` | Matches the `mpa_vJun23_CHOCOPhlAnSGB_202403` index. Profiles built against different indexes must never be merged, so changing version means re-profiling. 4.1.1 rather than 4.1.2 because bioconda's HUMAnN 3.9 recipe caps MetaPhlAn below 4.1.2. |
| `biobakery::humann=3.9=py_0` | Accepts MetaPhlAn 4 profiles only from vJun23 databases, which is what the metaphlan pin above produces, and expects ChocoPhlAn `v201901_v31` and UniRef `201901b`. Taken from the biobakery channel, not bioconda: both bioconda builds of 3.9 ship their own `bowtie2` (2.2.3) and `diamond` (2.0.15) binaries, which overwrite the real ones for every tool in the env while `conda list` still shows the current versions. The biobakery package is pure Python with the same 3.9 code and uses the env's bowtie2 and DIAMOND. |
| `pandas>=2.2,<3` | pandas 3 changes copy and string-dtype behaviour that the helper scripts were not written for. |
| `salmon>=1.10,<2.0.0a0` | 2.x changed the index format. |
| `nextflow>=24.10` | The DSL these pipelines use. The scripts and config also follow the strict syntax Nextflow 25.10+ enforces (stub suite checked on 24.10.5 and 26.10.8). |

## Reproducing a specific run

This file describes what the pipelines need, not what a particular run used. For that, read the run's own
record: Nextflow writes `nf_reports/trace.txt`, and the pipelines record tool versions in their outputs —
the preprocessing manifest, the Cayman QC table and `humann_run_info.tsv`. For a byte-exact rebuild, keep `conda list --explicit`
from the environment that produced the results alongside those results.

## meteor.yml

Meteor2 for `meteor.nf`, pinned to 2.0.23, the version the pipeline was written and tested against. It is
a separate environment because Meteor2 brings Python 3.13 and pandas 3, which `metagenomics.yml`
deliberately avoids. `meteor.nf` uses it only for the Meteor steps, given with `--meteor_env`; everything
else runs in the metagenomics env.

    conda env create -p /path/to/envs/meteor -f environments/meteor.yml
