# Environments

One environment, `metagenomics.yml`, for every pipeline here. It includes **Nextflow itself**, so it is
the only thing you need:

    conda env create -n metagenomics -f environments/metagenomics.yml
    conda activate metagenomics

Then point a pipeline at it:

    --conda_env=$(conda info --base)/envs/metagenomics

`nextflow.config` applies that environment to every process in the run.

## Why one environment works

The obvious objection is fastp. The pipelines came from three separate environments carrying three
different fastp versions (0.24.1, 0.24.0 and 1.4.0), and aligning them looked blocked:

    fastp 1.4.0   requires libdeflate >=1.25,<1.26
    metabat2 2.17 requires libdeflate >=1.22,<1.23

But **no pipeline in this repository calls metabat2**. It was only ever in the way because the lab's
existing `metagenomics` environment happened to contain it, left over from binning work these pipelines
do not do. Drop it and the whole set solves with fastp 1.4.0 for everything, which is what this file does.

That removes the reason the three environments existed. The preprocessing manifest still records the fastp
version that made the reads — it costs nothing and stays correct if someone runs a pipeline from a
different environment — but with one environment there is nothing to drift.

## What is pinned, and why

Everything is left to the solver except four packages, each because the newest version is not the one
these pipelines and their databases expect:

| Pin | Reason |
|---|---|
| `eggnog-mapper>=2.1.12,<3.0.0a0` | 2.x is what the eggNOG v5 database is built for. The `a0` matters: `<3` alone still admits the `3.0.0b6` pre-release, since conda orders a pre-release below its release. |
| `metaphlan>=4.1,<4.2` | Matches the `mpa_vJun23_CHOCOPhlAnSGB_202403` index. Profiles built against different indexes must never be merged, so changing version means re-profiling everything. |
| `salmon>=1.10,<2.0.0a0` | 2.x changed the index format; 1.x is what the gene_quant recipe was built on. |
| `nextflow>=24.10` | The DSL these pipelines use. |

The package list itself comes from the commands the pipelines actually run, not from an export. Reading
the processes turned up two things a tool-name guess would miss: `gene_quant.nf` quantifies with
**salmon**, and `count_taxa` needs **`kreport2mpa.py` from krakentools**. An environment missing either
fails partway through a run rather than at the start.

## Reproducing a specific run

This file says what the pipelines need, not what a particular run used. For that, read the run's own
record: Nextflow writes `nf_reports/trace.txt`, and the pipelines record tool versions in their outputs
(the preprocessing manifest, the Cayman QC table). If you need a byte-exact rebuild, take
`conda list --explicit` from the environment that produced the results and keep it *with those results*,
rather than here, where it would drift out of date.
