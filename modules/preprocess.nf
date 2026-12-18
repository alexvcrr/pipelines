// Read preprocessing, shared by every pipeline in this repo: fastp, then (optionally) host removal.
//
// It lives in one file rather than being copied into each pipeline so the pipelines cannot drift apart:
// two pipelines that preprocess "the same way" but from two copies of the code will eventually not.
// GET_READS in modules/reads.nf is what pipelines include; it calls these processes.
//
// Alongside the reads, preprocess_manifest records exactly how they were made, so another pipeline can
// decide whether it may reuse them instead of preprocessing again (see bin/check_preprocessing.py).
//
// Host removal
// ------------
// --host_index is required and must be a decision, not a default: a bowtie2 index prefix for the host
// (human, mouse, ...), or the word "none". A default human index would silently strip the wrong genome
// from a mouse study, and a default of "off" would silently leave human reads in a human one.
//
// Host reads are SEPARATED, not discarded. A pair goes to the host set if either mate aligns to the
// host, and to the microbial set only if neither does (the rule used by Hostile and by the benchmark
// cited below). Both sets are written, and the per-sample counts become host_summary.tsv, so the host
// fraction and host:microbial ratio are first-class outputs rather than a side effect of filtering.
//
// Alignment: bowtie2 --very-sensitive-local, the best all-round human read removal configuration in
// Forbes et al. 2025, "Benchmarking of human read removal strategies for viral and microbial
// metagenomics", doi:10.1101/2025.03.21.644587, PMID 41197619 (retrieved 2026-12-18).

// The host index name as recorded in the manifest and compared on reuse ("none" when not removing host
// reads). Fails the run at launch when --host_index was not given, before anything is computed.
def hostIndexName() {
    def h = (params.host_index ?: "").toString().trim()
    if (!h) {
        error "--host_index is required: a bowtie2 index prefix for the host genome " +
              "(e.g. /proj/gibbons/refs/human_genome_ref/grch38/bt2_index/human_ref), or --host_index=none " +
              "to keep host reads in. See modules/preprocess.nf."
    }
    return h == "none" ? "none" : file(h).name
}

def hostDepletion() { hostIndexName() != "none" }

process preprocess {
    tag "$id"
    cpus { Math.min(4, params.threads as int) }
    memory { 8.GB * task.attempt }
    time   { 4.h  * task.attempt }
    // With host removal on, the trimmed reads are an intermediate: the published reads are the host-free
    // ones from host_deplete. Without it, these ARE the published reads, under the usual name.
    publishDir "${params.data_dir}/preprocessed", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.fastq.gz') ? (hostDepletion() ? null : fn.replace('_trimmed_', '_filtered_')) : fn }

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_trimmed_R*.fastq.gz"), path("${id}_fastp.json"), path("${id}.html")

    script:
    if (params.single_end)
        """
        fastp -i ${reads[0]} -o ${id}_trimmed_R1.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            --trim_front1 ${params.trim_front} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus} \
            --max_len1 ${params.read_length}
        """

    else
        """
        fastp -i ${reads[0]} -I ${reads[1]} \
            -o ${id}_trimmed_R1.fastq.gz -O ${id}_trimmed_R2.fastq.gz \
            --json ${id}_fastp.json --html ${id}.html \
            ${params.detect_adapter_for_pe ? '--detect_adapter_for_pe' : ''} \
            --trim_front1 ${params.trim_front} --trim_front2 ${params.trim_front2} -l ${params.min_length} \
            -3 -M ${params.quality_threshold} -r -w ${task.cpus} \
            --max_len1 ${params.read_length} --max_len2 ${params.read_length}
        """
    stub:
    def mates = params.single_end ? "1" : "1 2"
    """
    for i in ${mates}; do printf '' | gzip > ${id}_trimmed_R\${i}.fastq.gz; done
    echo '{}' > ${id}_fastp.json
    touch ${id}.html
    """
}

// sha256 over the index files, recorded in the manifest so a run says exactly which host genome its reads
// were cleaned against. With --host_index_sha256 it is also a pin: a different index stops the run.
process host_index_digest {
    cpus 1
    memory { 2.GB * task.attempt }
    time   { 1.h  * task.attempt }

    input:
    path index_files

    output:
    stdout

    script:
    def pin = (params.host_index_sha256 ?: "").toString().trim()
    """
    digest=\$(sha256sum ${index_files} | sort -k2 | sha256sum | cut -d' ' -f1)
    if [ -n "${pin}" ] && [ "\$digest" != "${pin}" ]; then
        echo "host index digest \$digest does not match --host_index_sha256 ${pin}" >&2
        exit 1
    fi
    printf '%s' "\$digest"
    """

    stub:
    """
    printf 'stub'
    """
}

// Split trimmed reads into microbial (published as the usual <id>_filtered_R*.fastq.gz, so every
// downstream pipeline reads them unchanged) and host (<data_dir>/preprocessed/host/), and count both.
process host_deplete {
    tag "$id"
    cpus { Math.min(8, params.threads as int) }
    // bowtie2 holds the index in memory: ~3.5 GB for GRCh38, ~4 GB for T2T-CHM13.
    memory { 12.GB * task.attempt }
    time   { 8.h   * task.attempt }
    publishDir "${params.data_dir}/preprocessed", mode: params.publish_mode, pattern: "*_filtered_R*.fastq.gz"
    publishDir "${params.data_dir}/preprocessed/host", mode: params.publish_mode,
        saveAs: { fn -> fn.endsWith('.fastq.gz') ? (params.publish_host_reads ? fn : null) : fn },
        pattern: "*_host_{R1,R2,stats,seqs,bowtie2}*"

    input:
    tuple val(id), path(reads)
    path index_files

    output:
    tuple val(id), path("${id}_filtered_R*.fastq.gz"), emit: reads
    path "${id}_host_R*.fastq.gz",                     emit: host_reads
    path "${id}_host_stats.tsv",                       emit: stats
    path "${id}_host_seqs.tsv",                        emit: seqs
    path "${id}_host_bowtie2.log",                     emit: log

    script:
    def idx = hostIndexName()
    def align_in = params.single_end ? "-U ${reads[0]}" : "-1 ${reads[0]} -2 ${reads[1]}"
    // Microbial = no mate aligned to the host; host = at least one mate aligned. Secondary and
    // supplementary records are excluded (-F 2304) so every read is written exactly once.
    // samtools -G 12 drops a record only when BOTH "unmapped" and "mate unmapped" are set.
    def split = params.single_end
        ? """
        samtools fastq -f 4 -F 2304 -0 ${id}_filtered_R1.fastq.gz aln.bam
        samtools fastq -F 2308      -0 ${id}_host_R1.fastq.gz     aln.bam
        n_in=\$(samtools view -c -F 2304 aln.bam)
        n_microbial=\$(samtools view -c -f 4 -F 2304 aln.bam)
        n_both=NA
        layout=single_end
        """
        : """
        samtools fastq -f 12 -F 2304 -1 ${id}_filtered_R1.fastq.gz -2 ${id}_filtered_R2.fastq.gz \
            -0 /dev/null -s /dev/null -n aln.bam
        samtools fastq -G 12 -F 2304 -1 ${id}_host_R1.fastq.gz -2 ${id}_host_R2.fastq.gz \
            -0 /dev/null -s /dev/null -n aln.bam
        n_in=\$(samtools view -c -f 64 -F 2304 aln.bam)           # pairs, counted on the first mate
        n_microbial=\$(samtools view -c -f 76 -F 2304 aln.bam)    # first mate with both mates unmapped
        n_both=\$(samtools view -c -f 64 -F 2316 aln.bam)         # pairs with both mates on the host
        layout=paired_end
        """
    """
    set -euo pipefail
    bowtie2 -p ${task.cpus} -x ${idx} ${align_in} ${params.host_bowtie2_opts} --reorder \
        2> ${id}_host_bowtie2.log | samtools view -b -o aln.bam -
    ${split}
    n_host=\$((n_in - n_microbial))
    printf 'sample_id\\tlayout\\tfragments_in\\thost_fragments\\tmicrobial_fragments\\thost_both_mates\\n' > ${id}_host_stats.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' ${id} \$layout \$n_in \$n_host \$n_microbial \$n_both >> ${id}_host_stats.tsv

    # Primary alignments per host sequence: e.g. mitochondrial vs nuclear host DNA.
    printf 'sample_id\\tsequence\\treads\\n' > ${id}_host_seqs.tsv
    samtools view -F 2308 aln.bam | awk -v s=${id} '{c[\$3]++} END {for (k in c) print s "\\t" k "\\t" c[k]}' \
        | sort -k2,2 >> ${id}_host_seqs.tsv
    rm -f aln.bam
    """

    stub:
    def mates = params.single_end ? "1" : "1 2"
    """
    for i in ${mates}; do
        printf '' | gzip > ${id}_filtered_R\${i}.fastq.gz
        printf '' | gzip > ${id}_host_R\${i}.fastq.gz
    done
    printf 'sample_id\\tlayout\\tfragments_in\\thost_fragments\\tmicrobial_fragments\\thost_both_mates\\n${id}\\tpaired_end\\t100\\t10\\t90\\t8\\n' > ${id}_host_stats.tsv
    printf 'sample_id\\tsequence\\treads\\n' > ${id}_host_seqs.tsv
    touch ${id}_host_bowtie2.log
    """
}

// One table for the whole run: how much of each library was host, next to the fastp numbers.
process host_summary {
    cpus 1
    memory { 2.GB * task.attempt }
    time   { 20.m * task.attempt }
    publishDir "${params.data_dir}/preprocessed", mode: params.publish_mode

    input:
    path stats, stageAs: 'in/*'
    path fastp_json, stageAs: 'in/*'

    output:
    path "host_summary.tsv"

    script:
    """
    ${moduleDir}/../bin/host_summary.py --indir in --out host_summary.tsv \\
        --min-microbial ${params.min_microbial_fragments} --flag-host-fraction ${params.flag_host_fraction}
    """

    stub:
    """
    printf 'sample_id\\thost_fraction\\n' > host_summary.tsv
    """
}

// Write the record that makes reuse decidable. One file per preprocessing run, next to the reads.
// `done` is every sample's last preprocessing output, so the manifest cannot appear before the reads it
// describes are all finished.
process preprocess_manifest {
    cpus 1
    memory { 2.GB * task.attempt }
    time   { 20.m * task.attempt }
    publishDir "${params.data_dir}/preprocessed", mode: params.publish_mode

    input:
    path fastp_json          // every sample's fastp JSON, so the record covers the whole set
    path done, stageAs: 'done/*'
    val  host_digest
    val  pipeline_name

    output:
    path "preprocess_manifest.json"

    script:
    def opts = hostDepletion() ? params.host_bowtie2_opts : ""
    """
    ${moduleDir}/../bin/write_preprocess_manifest.sh \\
        "${pipeline_name}" "${nextflow.version}" \\
        ${params.single_end} ${params.trim_front} ${params.trim_front2} \\
        ${params.detect_adapter_for_pe} ${params.min_length} \\
        ${params.quality_threshold} ${params.read_length} \\
        "${hostIndexName()}" "${host_digest}" "${opts}"
    """

    stub:
    """
    echo '{"tool":"fastp","tool_version":"stub","params":{}}' > preprocess_manifest.json
    """
}
