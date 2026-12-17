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
// The lab metagenomics recipe trims read 1 only and leaves adapter detection at the SE default.
// cayman.nf uses trim_front2=5 and detect_adapter_for_pe=true, so reads made for one will not be
// reused by the other without --allow_preprocessing_mismatch. That refusal is the feature.
params.trim_front2 = 0
params.detect_adapter_for_pe = false

// Present so the shared module can be included unchanged; not meaningful for this pipeline.
params.preprocessed_dir = ""
params.force_preprocess = true          // this pipeline's whole job is to preprocess
params.allow_preprocessing_mismatch = false
params.requires_performed = ""
params.pipeline_outdir = "preprocessed"

params.help = false
if (params.help) {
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

    What it writes to <data_dir>/preprocessed:
      <id>_filtered_R{1,2}.fastq.gz   the reads
      <id>_fastp.json / .html         per-sample fastp reports
      preprocess_manifest.json        tool, version and parameters -- what makes reuse decidable

    Note what this does NOT do: host depletion and deduplication. The manifest says so, and a pipeline
    that needs either will refuse to reuse these reads (--requires_performed).
    """.stripIndent()
    exit 0
}

include { preprocess; preprocess_manifest } from '../modules/preprocess'

workflow {
    raw = params.single_end
        ? Channel.fromPath("${params.data_dir}/${params.raw_data}/*.fastq.gz", checkIfExists: true)
              .map { f -> tuple(f.baseName.split("\\.fastq")[0], [f]) }
        : Channel.fromFilePairs([
              "${params.data_dir}/${params.raw_data}/*_R{1,2}_001.fastq.gz",
              "${params.data_dir}/${params.raw_data}/*_{1,2}.fastq.gz",
              "${params.data_dir}/${params.raw_data}/*_R{1,2}.fastq.gz"
          ]).ifEmpty { error "Cannot find any read files in ${params.data_dir}/${params.raw_data}!" }

    pp = preprocess(raw)
    fastp_json = pp.map { id, reads, json, html -> json }.collect()
    preprocess_manifest(fastp_json, "preprocess.nf")
}
