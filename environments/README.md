# Environments

`metagenomics.yml` is the environment for the shotgun pipelines here. It includes Nextflow, so it is the
only thing you need to create, except for `meteor.nf` (see [meteor.yml](#meteoryml)) and
`amplicon_16s.nf`, which is self-contained in its own environment (see [qiime2.yml](#qiime2yml)):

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

## qiime2.yml

QIIME 2 for `amplicon_16s/amplicon_16s.nf`, release **2024.5** — the release the pipeline was written
against, and the release the classifier must also match. A separate environment because QIIME 2 pins its
own Python (3.9) and its own numpy/pandas/scikit-learn stack, which `metagenomics.yml` deliberately
avoids — the same reason `meteor.yml` is separate.

    conda env create -n qiime2 -f environments/qiime2.yml
    --conda_env=/path/to/envs/qiime2

Unlike `meteor.yml`, this one **includes Nextflow**, so it is the only environment needed to run the 16S
pipeline: the two pipeline families stay independent rather than sharing a launcher. The cost is a second
Nextflow and JDK copy on disk. That one line is the only edit to an otherwise verbatim upstream file.

### Verify it — the installer's exit code is not the check

**Run this after creating the environment, and do not trust the environment until it exits 0.** A
hand-pruned version of this file (see below) installed cleanly, reported `EXIT=0`, and was dead on
arrival. `conda` tells you it installed what it solved, not that the result can import itself.

    conda run -n qiime2 qiime info                                   || echo FAIL
    conda run -n qiime2 qiime dada2 denoise-paired --help    > /dev/null || echo FAIL
    conda run -n qiime2 qiime dada2 denoise-single --help    > /dev/null || echo FAIL
    conda run -n qiime2 qiime feature-classifier classify-sklearn --help > /dev/null || echo FAIL
    conda run -n qiime2 qiime demux summarize --help         > /dev/null || echo FAIL
    conda run -n qiime2 biom --version
    conda run -n qiime2 nextflow -version

These are exactly the actions `amplicon_16s.nf` invokes, so a green run of this is the environment
agreeing to do the pipeline's work, not merely existing. `qiime info` is the load-bearing one: it builds
the plugin manager, which is where a mis-solved dependency actually surfaces.

### Why this is upstream's file and not a short dependency list

`amplicon_16s.nf` reaches six of the 25 q2 plugins in the amplicon distribution, so the obvious file is a
short one naming those six and letting conda solve the rest. **That was built and tested on 2026-12-30,
and it does not work.** It solved to 405 packages against 719, installed, returned `EXIT=0`, and then:

    $ qiime info
    ImportError: cannot import name 'Self' from 'typing'

`flufl.lock 10.0.0` requires Python 3.11+ and is packaged `noarch: python` with a constraint loose enough
to be admitted into a 3.9 environment, so the solver legally chose it over the `8.1.0` that 2024.5 was
tested with. It was not an isolated slip: **47 shared packages had moved a major version** against a
known-good 2024.5 environment — `urllib3` 1.26 → 2.5, `paramiko` 3.4 → 4.0, `setuptools` 70 → 80 (which
removes `pkg_resources`), `patsy` 0.5 → 1.0, `psutil` 5.9 → 7.0. `flufl.lock` was just the first one
reached by an `import`.

The reason is structural, not bad luck. **QIIME 2 is released as a set**, solved and tested as a whole and
published fully pinned. Naming 12 dependencies leaves ~390 transitive ones to the solver, which picks
newest-compatible as of the day you build — here, 18 months after 2024.5 shipped. Pinning `flufl.lock`
would have been whack-a-mole against the other 46; the correct fix is upstream's own solve.

Pruning also bought very little. 405 packages against 719 sounds large, but on disk it was **4.6 G against
4.9 G — 6%** — because the bulk is `q2-dada2`'s R/Bioconductor tail (Biostrings, BiocGenerics, IRanges,
rhdf5, DelayedArray), which is load-bearing and cannot be pruned. The release-set guarantee was traded for
6% of disk.

So this file is
`https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.5-py39-linux-conda.yml`
verbatim, plus `nextflow`. All 726 dependencies are pinned exactly, `python=3.9.19` and `qiime2=2024.5.1`
included. That URL is release-specific and stable, unlike the `ubuntu-latest` path, which upstream
republishes as dependencies are rebuilt: measured 2026-12-30, an environment created from an earlier
snapshot of `ubuntu-latest` differed from the then-current file in **132 package versions**. "Install QIIME
2 2024.5" is only a reproducible instruction if you say which file.

### What comes along unused

The distribution ships 15 plugins the pipeline never calls — `q2-alignment`, `q2-composition`,
`q2-cutadapt`, `q2-deblur`, `q2-diversity`, `q2-diversity-lib`, `q2-emperor`, `q2-fragment-insertion`,
`q2-longitudinal`, `q2-mystery-stew`, `q2-phylogeny`, `q2-quality-control`, `q2-quality-filter`,
`q2-sample-classifier`, `q2-vsearch` — and with them iqtree, raxml, fasttree, mafft, vsearch, SEPP and its
JVM, the Emperor/Empress browser bundles, and the ANCOM-BC / mia / phyloseq / decontam Bioconductor stack.
They are kept deliberately. They are also most of what you would reach for when extending the pipeline
(a phylogeny for UniFrac, `q2-cutadapt` for untrimmed primers, `q2-quality-filter` before Deblur), so the
unused set is better understood as headroom than as waste.

### Moving to another QIIME 2 release

Replace this file with that release's own amplicon file from
<https://data.qiime2.org/distro/amplicon/> and re-add the `nextflow` line. Do not hand-edit versions and
do not move plugins independently: QIIME plugins are versioned as a release and mixing versions across
them is unsupported. Then re-run the smoke test above, and check that the classifier still matches the
release — a classifier pickled under a different scikit-learn may refuse to load or, worse, warn and
carry on.
