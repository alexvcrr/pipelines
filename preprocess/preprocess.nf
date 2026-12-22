#!/usr/bin/env nextflow
/*
 * Read preprocessing, on its own: raw FASTQs -> fastp -> filtered reads + a manifest describing exactly
 * how they were made.
 *
 * Run this once per dataset. kraken.nf, gene_quant.nf and cayman.nf then find its output automatically
 * (they look in <data_dir>/preprocessed) and reuse it instead of each trimming the same reads again.
 * They check the manifest first, so reuse only happens when the recorded preprocessing matches what the
 * consuming pipeline would itself have done -- see bin/check_preprocessing.py and environments/README.md.
 *
 * Running it is optional: any pipeline will preprocess for itself if this has not been run. The reason to
 * run it separately is to do the trimming once, in one environment, with one fastp version.
 *
 *   nextflow RUNWORD preprocess.nf --data_dir=/path/to/data
 *   sbatch -p <queue> run_nextflow_slurm.sh -s preprocess/preprocess.nf -e /path/to/env -q <queue> \
 *          -- --data_dir=/path/to/data --max_jobs=8
 */
nextflow.enable.dsl = 2

params.data_dir = "."
params.raw_data = "fastq"
params.single_end = false
params.threads = 12
params.publish_mode = "copy"

// Preprocessing parameters. These are what the manifest records and what consuming pipelines compare
// against, so changing one here means the other pipelines must be given the same values (or will refuse
// to reuse these reads, which is the point).
params.trim_front = 5
params.min_length = 50
params.quality_threshold = 20
params.read_length = 150
// One recipe for every pipeline in this repo, so they can share preprocessed reads (owner's decision,
// 2026-12-17). Both are a change from the upstream shotgun pipelines, which trimmed read 1 only and left
// adapter detection at the single-end default:
//   trim_front2           5' trimming applied to read 2 as well as read 1. Asymmetric trimming had no
//                         stated rationale upstream, and the lab's metatranscriptomics pipelines already
//                         trim both reads.
//   detect_adapter_for_pe adapter auto-detection for paired-end data, which the lab shotgun SOP asks for
//                         and no upstream pipeline enabled. It costs some runtime and finds a few more
//                         adapters.
// Consequence: reads produced here are NOT the same as reads from the upstream pipeline, so results are
// not comparable with earlier runs of it. That is the point of changing it, but it is not free.
params.trim_front2 = 5
params.detect_adapter_for_pe = true
// Host removal (modules/preprocess.nf). host_index is recorded in the manifest and compared on reuse.
params.host_index = ""                 // REQUIRED: bowtie2 index prefix of the host genome, or "none"
params.host_index_sha256 = ""          // optional pin: digest of the index files, as the manifest records it
params.host_bowtie2_opts = "--very-sensitive-local"  // best all-round in Forbes et al. 2025, PMID 41197619
params.publish_host_reads = true       // keep host reads in <data_dir>/preprocessed/host
params.min_microbial_fragments = 1000000  // flag (not drop) samples with fewer microbial pairs (lab SOP)
params.flag_host_fraction = 0.9        // flag (not drop) samples above this host fraction (lab SOP)

// Present so the shared module can be included unchanged; not meaningful for this pipeline.
params.preprocessed_dir = ""
params.force_preprocess = true          // this pipeline's whole job is to preprocess
params.allow_preprocessing_mismatch = false
params.requires_performed = ""
params.pipeline_outdir = "preprocessed"

params.help = false
def helpMessage() {
    log.info """
    Read preprocessing (fastp), shared by the other pipelines in this repo

      --data_dir [str]            Main data directory. Reads are written to <data_dir>/preprocessed.
      --raw_data [str]            Folder of raw FASTQs inside --data_dir. Default "fastq".
      --single_end [bool]         Input is single-end.
      --threads [int]             Maximum threads for a single process.
      --trim_front [int]          Bases trimmed from the 5' end of each read. Default 5.
      --min_length [int]          Minimum accepted read length. Default 50.
      --quality_threshold [int]   Smallest acceptable average quality. Default 20.
      --read_length [int]         Reads are truncated to this length. Default 150.
      --host_index [str]          REQUIRED. bowtie2 index prefix of the host genome, or "none".
      --host_index_sha256 [str]   Optional pin on the index files' digest.
      --publish_host_reads [bool] Write the host reads too. Default true.

    What it writes to <data_dir>/preprocessed:
      <id>_filtered_R{1,2}.fastq.gz   the reads (host-free unless --host_index=none)
      <id>_fastp.json / .html         per-sample fastp reports
      host/<id>_host_R{1,2}.fastq.gz  the host reads, separated rather than discarded
      host/<id>_host_stats.tsv        per-sample host / microbial counts
      host/<id>_host_seqs.tsv         host reads per host sequence (e.g. mitochondrial vs nuclear)
      host_summary.tsv                host fraction and host:microbial ratio for every sample
      preprocess_manifest.json        tool, version, parameters and host index -- what makes reuse decidable

    Not done: deduplication. The manifest says so.
    """.stripIndent()
}

// The same reads-making path every other pipeline uses (force_preprocess is true here), so fastp, host
// separation and the manifest cannot differ between running this and letting a pipeline do it.
include { GET_READS } from '../modules/reads'

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    GET_READS("preprocess.nf")
}
