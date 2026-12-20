// MetaPhlAn 4 profiling of one sample, shared by metaphlan/metaphlan.nf and humann/humann.nf.
//
// One process, so the two pipelines make byte-for-byte the same kind of profile: a profile humann.nf makes
// for itself is interchangeable with one metaphlan.nf made, and humann.nf --metaphlan_profiles can take
// metaphlan.nf output without a format question. Output is the default `-t rel_ab` table, which is also
// what HUMAnN's --taxonomic-profile expects (it reads the abundance from the last numeric column, so a
// rel_ab_w_read_stats table would hand it read counts as percentages).
//
// Where profiles are published is params.mpa_publish_dir, which each including pipeline declares:
// metaphlan.nf publishes into its own output folder, humann.nf into <its output folder>/metaphlan.

process metaphlan {
    tag "$id"
    cpus { params.threads as int }
    memory { 32.GB * task.attempt }   // starting guess: check trace/sacct and tune
    time   { 12.h  * task.attempt }
    publishDir "${params.data_dir}/${params.mpa_publish_dir}", mode: params.publish_mode, overwrite: true

    input:
    // 'reads' is always a list (GET_READS guarantees it); Nextflow stages the filtered reads into the
    // task directory, so this never reads from publishDir.
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_metaphlan.txt")

    script:
    // single-end: one file; paired-end: "R1,R2"
    def fq = reads.join(',')
    """
    metaphlan ${fq} \
        --input_type fastq \
        --nproc ${task.cpus} \
        --index ${params.mpa_index} \
        --bowtie2db ${params.mpa_db} \
        --bowtie2out ${id}_metagenome.bowtie2.bz2 \
        --unclassified_estimation \
        --add_viruses \
        -o ${id}_metaphlan.txt
    """
    stub:
    """
    printf '#${params.mpa_index}\\n#/stub/metaphlan --input_type fastq\\n#SampleID\\tMetaphlan_Analysis\\n#clade_name\\tNCBI_tax_id\\trelative_abundance\\tadditional_species\\n' > ${id}_metaphlan.txt
    """
}
