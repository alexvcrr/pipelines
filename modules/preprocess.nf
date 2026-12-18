// Read preprocessing (fastp), shared by every pipeline in this repo.
//
// It lives in one file rather than being copied into each pipeline so the pipelines cannot drift apart:
// two pipelines that preprocess "the same way" but from two copies of the code will eventually not.
// Each pipeline includes it:  include { preprocess; preprocess_manifest } from '../modules/preprocess'
//
// Alongside the filtered reads, PREPROCESS_MANIFEST records exactly how they were made, so another
// pipeline can decide whether it may reuse them instead of preprocessing again (see bin/check_preprocessing.py).
// This is not bookkeeping for its own sake: the three environments in environments/ carry three different
// fastp versions (metagenomics 0.24.1, cayman 1.4.0, metaphlan 0.24.0), so "already preprocessed" is not
// a single, well-defined state. The pipelines now agree on the preprocessing PARAMETERS, which is what
// makes sharing reads useful; they still do not agree on the fastp VERSION, which is what the manifest
// is for. Run preprocess.nf once, in one environment, and that question does not arise either.

process preprocess {
    tag "$id"
    cpus { Math.min(4, params.threads as int) }
    memory { 8.GB * task.attempt }
    time   { 4.h  * task.attempt }
    publishDir "${params.data_dir}/preprocessed", mode: params.publish_mode

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_filtered_R*.fastq.gz"), path("${id}_fastp.json"), path("${id}.html")

    script:
    if (params.single_end)
        """
        fastp -i ${reads[0]} -o ${id}_filtered_R1.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            --trim_front1 ${params.trim_front} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus} \
            --max_len1 ${params.read_length}
        """

    else
        """
        fastp -i ${reads[0]} -I ${reads[1]} \
            -o ${id}_filtered_R1.fastq.gz -O ${id}_filtered_R2.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            ${params.detect_adapter_for_pe ? '--detect_adapter_for_pe' : ''} \
            --trim_front1 ${params.trim_front} --trim_front2 ${params.trim_front2} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus} \
            --max_len1 ${params.read_length} --max_len2 ${params.read_length}
        """
    stub:
    def mates = params.single_end ? "1" : "1 2"
    """
    for i in ${mates}; do printf '' | gzip > ${id}_filtered_R\${i}.fastq.gz; done
    echo '{}' > ${id}_fastp.json
    touch ${id}.html
    """
}

// Write the record that makes reuse decidable. One file per preprocessing run, next to the reads.
process preprocess_manifest {
    cpus 1
    memory { 2.GB * task.attempt }
    time   { 20.m * task.attempt }
    publishDir "${params.data_dir}/preprocessed", mode: params.publish_mode

    input:
    path fastp_json          // every sample's fastp JSON, so the record covers the whole set
    val  pipeline_name

    output:
    path "preprocess_manifest.json"

    script:
    """
    ${moduleDir}/../bin/write_preprocess_manifest.sh \\
        "${pipeline_name}" "${nextflow.version}" \\
        ${params.single_end} ${params.trim_front} ${params.trim_front2} \\
        ${params.detect_adapter_for_pe} ${params.min_length} \\
        ${params.quality_threshold} ${params.read_length}
    """

    stub:
    """
    echo '{"tool":"fastp","tool_version":"stub","params":{}}' > preprocess_manifest.json
    """
}
