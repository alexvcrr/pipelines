# Environments

Two flavours of spec per pipeline, because they answer different questions:

| | Files | Use it to |
|---|---|---|
| **Minimal** | `metagenomics_env.yml`, `cayman_env.yml`, `metaphlan_env.yml` | get started; solves on any platform, at whatever versions the channels currently offer |
| **Exact export** | `metagenomics.yml`, `cayman.yml`, `metaphlan.yml` | reproduce a specific run; every package pinned, Linux x86_64 only |

The minimal specs list only the tools the pipelines actually invoke. For `metagenomics` that is fastp,
kraken2, bracken, krakentools, megahit, prodigal, mmseqs2, salmon, diamond, eggnog-mapper and multiqc —
note that these pipelines quantify with **salmon** and never call bwa or samtools, although the exported
environment contains both.

The exports below were taken from working environments on the lab cluster (Linux x86_64):

| File | Pipeline | Key tools |
|---|---|---|
| `metagenomics.yml` | `kraken.nf`, `gene_quant.nf` | fastp 0.24.1, kraken2 2.1.2, bracken 2.6.0, megahit 1.2.9, prodigal 2.6.3, bwa 0.7.19, diamond 2.1.11, eggnog-mapper 2.1.12 (pip), multiqc 1.16 |
| `cayman.yml` | `cayman.nf` | cayman 0.13.0, fastp 1.4.0, bwa 0.7.19, samtools 1.25 |
| `metaphlan.yml` | `metaphlan.nf` | metaphlan 4.1.1, fastp 0.24.0, diamond 2.1.11, samtools 1.21 |

Create one and pass it to a pipeline with `--conda_env`:

    conda env create -n metagenomics -f environments/metagenomics_env.yml   # minimal
    conda env create -n metagenomics -f environments/metagenomics.yml       # exact
    --conda_env=$(conda info --base)/envs/metagenomics

`nextflow.config` applies that environment to every process in the pipeline.

## Two things to know about these files

**They are exports, not curated specs.** `conda env export --no-builds` records every package in the
environment at the version installed, transitive dependencies included. That makes them exact but
platform-specific: they are known to solve on Linux x86_64 and may not solve elsewhere. For a portable
spec, start from the key tools in the table above rather than from these files.

**The fastp versions differ: 0.24.1, 1.4.0 and 0.24.0.** This is why preprocessing carries a manifest (see
the repository README). fastp 1.0 was a major release, so reads trimmed in one environment are not
identical to reads trimmed in another, and the pipelines check the record before reusing each other's
output.

Aligning the versions is not free. On the cluster these came from, `fastp=1.4.0` cannot be installed into
the `metagenomics` environment without downgrading `metabat2` from 2.17 to 2.12.1:

    fastp 1.4.0   requires libdeflate >=1.25,<1.26
    metabat2 2.17 requires libdeflate >=1.22,<1.23

so the two cannot coexist, and pinning metabat2 makes the solve fail outright. Installing it into the
`metaphlan` environment does solve cleanly, with no functional package regressing, though it carries
`libstdcxx` 14.2 → 16.2 and `pysam` 0.22.1 → 0.23.0 with it.

If you want one fastp across all pipelines, the clean route is a small dedicated preprocessing environment
holding fastp alone, used for `preprocess.nf` only, leaving the analysis environments untouched. The
manifest then records one version instead of three.
