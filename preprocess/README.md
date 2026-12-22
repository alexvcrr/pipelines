# preprocess

Adapter and quality trimming with fastp, host separation, and a manifest recording exactly how it was done.

1. fastp trimming; per-sample HTML and JSON reports
2. host separation with bowtie2: microbial reads for the other pipelines, host reads and host counts kept
   alongside ([Host reads](#host-reads))
3. `preprocess_manifest.json`: tool, version, parameters and host index

Running this is optional — every other pipeline will preprocess for itself if it has not been run. The
reason to run it is to do the trimming **once**, in one environment, with one fastp version, instead of
once per pipeline.

## Environment

    conda env create -n metagenomics -f ../environments/metagenomics.yml

One environment serves every pipeline here; pass it with
`--conda_env=$(conda info --base)/envs/metagenomics`.

## Databases

A bowtie2 index of the host genome, unless `--host_index=none`. Human GRCh38.p14:
`/proj/gibbons/refs/human_genome_ref/grch38/bt2_index/human_ref`. For another host, build one from the
genome FASTA (for a mammalian genome this is a long job: run it on a compute node):

    conda activate metagenomics
    bowtie2-build --threads 8 /path/to/genome.fna /path/to/index_dir/<name>

and pass `--host_index=/path/to/index_dir/<name>`, the prefix without the `.bt2` suffixes. Optionally pin
it: `--host_index_sha256` (see below) stops the run if the index files ever change.

## Run

`--host_index` is required: `$HOST` is the host genome index prefix, or `none`. See
[Host reads](#host-reads).

    nextflow run preprocess/preprocess.nf \\
        --data_dir=/path/to/study --host_index=$HOST --conda_env=$(conda info --base)/envs/metagenomics

Writes to `<data_dir>/preprocessed`: `<id>_filtered_R{1,2}.fastq.gz` (microbial reads), the fastp
reports, `host/` (host reads and per-sample host counts), `host_summary.tsv` and the manifest.

What it does **not** do: deduplication. The manifest says so. With `--host_index=none` it also records
that host reads were kept, and a pipeline can refuse such reads with `--requires_performed=host_depletion`.

## Host reads

After fastp, reads are split against a host genome with bowtie2, and **both halves are kept**: the
microbial reads go to every downstream pipeline, and the host reads are written separately and counted,
because the amount of host DNA is itself a useful measurement (host:microbial ratios, mitochondrial vs
nuclear host DNA, and so on).

`--host_index` is required and has no default: a bowtie2 index prefix, or `none` to keep host reads in. A
default human index would silently strip the wrong genome from a mouse study; a default of "off" would
silently leave human reads in a human one. The lab's GRCh38.p14 index is
`/proj/gibbons/refs/human_genome_ref/grch38/bt2_index/human_ref`. There is no prebuilt mouse index yet:
`/proj/gibbons/refs/GCF_000001635.27_GRCm39_genomic.fna` is a FASTA and needs `bowtie2-build` first.

**The rule.** A pair is *host* if either mate aligns to the host, and *microbial* only if neither does — the
rule Hostile uses and the one benchmarked in [Forbes et al. 2025](https://doi.org/10.1101/2025.03.21.644587)
(PMID 41197619). Alignment is `--very-sensitive-local` (`--host_bowtie2_opts`), the best all-round human
read removal setting in that benchmark.

**What it writes**, under `<data_dir>/preprocessed`:

| File | Contents |
|---|---|
| `<id>_filtered_R{1,2}.fastq.gz` | microbial reads: what every pipeline uses, under the same name as before |
| `host/<id>_host_R{1,2}.fastq.gz` | host reads (`--publish_host_reads=false` to skip writing them) |
| `host/<id>_host_stats.tsv` | per sample: fragments in, host, microbial, host pairs with both mates aligned |
| `host/<id>_host_seqs.tsv` | host reads per host sequence, e.g. mitochondrial vs nuclear (sequence names are the reference's own) |
| `host_summary.tsv` | every sample: fastp counts, host fraction, host:microbial ratio and its log10, and two flags |

The flags mark, but never drop, samples with fewer than `--min_microbial_fragments` microbial pairs
(default 1,000,000) or a host fraction above `--flag_host_fraction` (default 0.9), the lab SOP thresholds.

**Reading the ratio.** These are *read* ratios: the share of sequenced DNA that came from the host, not a
ratio of cells. A human genome is about a thousand times larger than a bacterial one, so one human cell
yields far more reads than one bacterium. Compare host fractions between samples; do not convert them to
cell counts. Host reads are human genetic data: keep `host/` on approved storage only.

**Provenance and reuse.** The manifest records the index name, a sha256 over its files, the bowtie2
version and options. `--host_index_sha256` turns that digest into a pin: a different index stops the run.
`host_index` is compared on reuse like the trimming parameters, so reads cleaned against one host are
never silently reused by a run that asked for another, or for none.

## Options

    nextflow run preprocess/preprocess.nf --help
