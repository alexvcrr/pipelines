// Where a pipeline's reads come from: reuse reads a previous run already preprocessed, or make them.
//
// Every pipeline in this repo includes this, so the decision is made the same way everywhere.
//
//   1. Look for <data_dir>/preprocessed/preprocess_manifest.json (or --preprocessed_dir).
//   2. Found      -> reuse those reads, but only after CHECK_PREPROCESSING confirms they were made the
//                    way THIS pipeline would have made them. A mismatch stops the run; it does not warn.
//   3. Not found  -> preprocess the raw FASTQs here, and write the manifest so the next pipeline can reuse.
//
// Reuse is never silent and never guessed. "Already preprocessed" is a tool, a version and a set of
// parameters, not a state: the environments in environments/ have carried three different fastp versions
// (0.24.0, 0.24.1, 1.4.0), and trimming parameters change what reaches a classifier or an assembler.
// The compatibility rule lives in exactly one place, bin/check_preprocessing.py, so it cannot drift.

include { preprocess; preprocess_manifest; host_index_digest; host_deplete; host_summary;
          hostIndexName; hostDepletion } from './preprocess'

workflow GET_READS {
    take:
    pipeline_name            // recorded in the manifest, so you can see which pipeline made the reads

    main:
    // Fails at launch if --host_index was not given (see modules/preprocess.nf).
    hostIndexName()

    // Default location is where preprocess.nf publishes, so the pipelines find each other's output with
    // no flags at all. --preprocessed_dir overrides it; --force_preprocess ignores whatever is there.
    def dir = params.preprocessed_dir ?: "${params.data_dir}/preprocessed"
    def manifest_path = file("${dir}/preprocess_manifest.json")
    def reuse = manifest_path.exists() && !params.force_preprocess

    if (manifest_path.exists() && params.force_preprocess) {
        log.info "GET_READS: --force_preprocess given; ignoring the preprocessed reads in ${dir}"
    }

    if (reuse) {
        log.info "GET_READS: reusing preprocessed reads from ${dir} (checking the manifest first)"

        // Gates everything downstream: if the recorded preprocessing does not match what this pipeline
        // would have done, this process fails and the run stops before any analysis starts.
        check = CHECK_PREPROCESSING(manifest_path, pipeline_name)

        reads_only = params.single_end
            ? Channel.fromPath("${dir}/*_filtered_R1.fastq.gz", checkIfExists: true)
                  .map { f -> tuple(f.name.replaceAll(/_filtered_R1\.fastq\.gz$/, ''), [f]) }
            : Channel.fromFilePairs("${dir}/*_filtered_R{1,2}.fastq.gz", checkIfExists: true)
                  .map { id, fq -> tuple(id.replaceAll(/_filtered(_R)?$/, ''), fq) }

        // combine() with the single check output makes every sample wait for the check to pass.
        out_reads = reads_only.combine(check).map { id, fq, _checked -> tuple(id, fq) }
        out_json  = Channel.fromPath("${dir}/*_fastp.json").collect().ifEmpty([])
        out_host  = Channel.fromPath("${dir}/host/*_host_stats.tsv").collect().ifEmpty([])
        out_manifest = Channel.fromPath("${dir}/preprocess_manifest.json")
    } else {
        log.info "GET_READS: no usable preprocessed reads in ${dir}; preprocessing the raw FASTQs"

        // raw_data is normally a folder name under data_dir, but an absolute path is taken as-is, so a
        // pipeline can point at reads outside data_dir (metaphlan.nf's --fastq_dir does exactly that).
        def raw_dir = params.raw_data.toString().startsWith('/')
            ? params.raw_data.toString()
            : "${params.data_dir}/${params.raw_data}"

        raw = params.single_end
            ? Channel.fromPath("${raw_dir}/*.fastq.gz", checkIfExists: true)
                  .map { f -> tuple(f.baseName.split("\\.fastq")[0], [f]) }
            : Channel.fromFilePairs([
                  "${raw_dir}/*_R{1,2}_001.fastq.gz",
                  "${raw_dir}/*_{1,2}.fastq.gz",
                  "${raw_dir}/*_R{1,2}.fastq.gz"
              ]).ifEmpty { error "Cannot find any read files in ${raw_dir}!" }

        pp = preprocess(raw)
        // A single output file arrives as a plain Path, not a list; wrap it so `reads` is always a list.
        trimmed  = pp.map { id, fq, json, html -> tuple(id, fq instanceof List ? fq : [fq]) }
        out_json = pp.map { id, fq, json, html -> json }.collect()

        if (hostDepletion()) {
            log.info "GET_READS: separating host reads with the index ${params.host_index}"
            index  = Channel.fromPath("${params.host_index}.*bt2*", checkIfExists: true).collect()
            digest = host_index_digest(index)
            hd = host_deplete(trimmed, index)
            out_reads = hd.reads.map { id, fq -> tuple(id, fq instanceof List ? fq : [fq]) }
            out_host  = hd.stats.collect()
            host_summary(out_host, out_json)
            done = out_host
        } else {
            log.info "GET_READS: --host_index=none; host reads are NOT removed"
            out_reads = trimmed
            out_host  = Channel.value([])
            digest    = Channel.value("none")
            done      = out_json
        }
        out_manifest = preprocess_manifest(out_json, done, digest, pipeline_name)
    }

    emit:
    reads = out_reads
    fastp_json = out_json
    host_stats = out_host        // per-sample <id>_host_stats.tsv; empty when host reads were kept
    manifest = out_manifest
}

// Compares the manifest with what this pipeline would have done. The rule itself is in
// bin/check_preprocessing.py, addressed through moduleDir. Nextflow only puts bin/ on PATH when it sits
// beside the MAIN script, and here the main script is <pipeline>/<pipeline>.nf while bin/ is at the repo
// root -- so calling it by name fails with exit 127. moduleDir is this file's own directory, which makes
// the path correct whichever pipeline is running and wherever it was launched from.
process CHECK_PREPROCESSING {
    cpus 1
    memory { 2.GB * task.attempt }
    time   { 15.m * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode

    input:
    path manifest
    val  pipeline_name

    output:
    path "used_preprocessing.json"

    script:
    def waive = params.allow_preprocessing_mismatch ? "--allow-mismatch" : ""
    def needs = (params.requires_performed ?: "").toString().trim()
    def require = needs ? "--require-performed ${needs.split(',').join(' ')}" : ""
    """
    ${moduleDir}/../bin/check_preprocessing.py --manifest ${manifest} ${waive} ${require} \
        --json-out used_preprocessing.json \
        --expect single_end=${params.single_end} trim_front=${params.trim_front} \
                 trim_front2=${params.trim_front2} detect_adapter_for_pe=${params.detect_adapter_for_pe} \
                 min_length=${params.min_length} quality_threshold=${params.quality_threshold} \
                 read_length=${params.read_length} host_index=${hostIndexName()}
    """

    stub:
    """
    echo '{"decision":"stub","written_by":"${pipeline_name}"}' > used_preprocessing.json
    """
}
