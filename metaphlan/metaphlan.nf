#!/usr/bin/env nextflow

nextflow.enable.dsl = 2


params.data_dir = "/proj/gibbons/data"
params.fastq_dir="${params.data_dir}/fastq"
// fastq_dir is this pipeline's older spelling of the shared module's raw_data, and still works: the
// module takes an absolute raw_data as-is, so --fastq_dir keeps behaving exactly as it did.
params.raw_data = params.fastq_dir

params.mpa_db ="/proj/gibbons/refs/metaphlan4_db_202403"
params.mpa_index="mpa_vJun23_CHOCOPhlAnSGB_202403"

params.single_end = false
params.threads = 12
params.publish_mode = "copy"
params.pipeline_outdir = "metaphlan"

// Reads come from the shared module: this pipeline reuses <data_dir>/preprocessed if it is there and
// matches, and preprocesses for itself if it is not. The recipe is the repository's shared one, which
// means trim_front2 and detect_adapter_for_pe are a change from what this pipeline did upstream.
params.preprocessed_dir = ""
params.force_preprocess = false
params.allow_preprocessing_mismatch = false
params.requires_performed = ""
params.trim_front = 5
params.trim_front2 = 5
params.detect_adapter_for_pe = true
// Host removal, part of the shared preprocessing (modules/preprocess.nf). host_index must match too.
params.host_index = ""                 // REQUIRED: bowtie2 index prefix of the host genome, or "none"
params.host_index_sha256 = ""          // optional pin: digest of the index files, as the manifest records it
params.host_bowtie2_opts = "--very-sensitive-local"  // best all-round in Forbes et al. 2025, PMID 41197619
params.publish_host_reads = true       // keep host reads in <data_dir>/preprocessed/host
params.min_microbial_fragments = 1000000  // flag (not drop) samples with fewer microbial pairs (lab SOP)
params.flag_host_fraction = 0.9        // flag (not drop) samples above this host fraction (lab SOP)
params.min_length = 50
params.quality_threshold = 20
params.read_length = 150

def helpMessage() {
    log.info"""
    ~~~ Reference Based Metagenomics Workflow with Metaphlan4 ~~~

    Usage (local):
    > nextflow run metaphlan.nf -resume

    Usage (Slurm): submit the launcher script, which starts Nextflow as a Slurm job
    and uses the 'slurm' profile defined in nextflow.config:
    > sbatch run_nextflow_slurm.sh -s metaphlan.nf -e /path/to/conda_env -- --data_dir=/proj/gibbons/data

    A run with all parameters set would look like:
    > nextflow run metaphlan.nf --data_dir=./data/analysis --fastq_dir=./data/fastq --single_end=false \\
                           --trim_front=5 --min_length=50 --quality_threshold=20 --read_length=150 --threads=12

    General options:
      --data_dir [str]              The main data directory for the analysis.
      --fastq_dir [str]             Directory containing raw data.
      --read_length [str]           The length of the reads.
      --single_end [bool]           Specifies that the input is single-end reads.
      --threads [int]               The maximum number of threads a single process can use.
                                    This is not the same as the maximum number of total threads used.
                                    MetaPhlAN uses this many CPUs; fastp uses at most 4.
    Reference DBs:
      --mpa_db [str]                Folder containing the MetaPhlAN bowtie2 database.
      --mpa_index [str]             MetaPhlAN index name.

    Host removal:
      --host_index [str]            REQUIRED. bowtie2 index prefix of the host genome, or "none".

    Quality filter:
      --trim_front [str]            How many bases to trim from the 5' end of each read.
      --min_length [str]            Minimum accepted length for a read.
      --quality_threshold [str]     Smallest acceptable average quality.

    Environments / Slurm (handled in nextflow.config, normally set by run_nextflow_slurm.sh):
      --conda_env [str]             Path to a conda env containing all tools.
      --queue [str]                 Slurm partition for pipeline tasks.
      --account [str]               Slurm account for pipeline tasks.
    """.stripIndent()
}

params.help = false
// Show help message
if (params.help) {
    helpMessage()
    exit 0
}

include { GET_READS } from '../modules/reads'

process metaphlan {
    tag "$id"
    cpus { params.threads as int }
    memory { 32.GB * task.attempt }   // starting guess: check trace/sacct and tune
    time   { 12.h  * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    // 'reads' is always a list (GET_READS guarantees it); Nextflow stages the filtered reads into the
    // task directory, so this never reads from publishDir.
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_metaphlan.txt")

    script:
    // single-end: one file; paired-end: "R1,R2" (same behaviour as before)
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
    touch ${id}_metaphlan.txt
    """
}

process merge_metaphlan {
    cpus 1
    memory { 4.GB * task.attempt }
    time 1.h
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    // the per-sample profiles are real inputs now, instead of globbing publishDir
    path(profiles)

    output:
    path("metaphlan_abundance_table.txt")

    script:
    "merge_metaphlan_tables.py ${profiles} > metaphlan_abundance_table.txt"

    stub:
    """
    touch metaphlan_abundance_table.txt
    """
}

process reformat_output {
    cpus 1
    memory { 16.GB * task.attempt }
    time 2.h
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path("metaphlan_abundance_table.txt")

    output:
    tuple path("P_counts.csv"), path("F_counts.csv"), path("G_counts.csv"), path("S_counts.csv")

    script:
    """
    #!/usr/bin/env python

    import pandas as pd
    import numpy as np
    
    def get_tax(df,level='g',taxcol='clade_name'):
        tax='kpcofgst'
        pos = tax.index(level)
        if pos < len(tax):
            df=df[(df[taxcol].str.contains('%s__'%(level)))&(~df.clade_name.str.contains('%s__'%(tax[pos+1])))]
        else:
            df=df[df[taxcol].str.contains('%s__'%(level))]
        for i in range(pos+1):
            tx=tax[i]
            df.loc[:,tx]=np.nan
        for i in df.index:
            for tx in df.loc[i,taxcol].split('|'):
                df.loc[i,tx[0]]=tx.split('__')[1]
        df=df.drop(taxcol,axis=1)
        return df

    def reformat(df):
        samples=df.columns[df.dtypes!=object]
        tax=df.columns[df.dtypes==object]
        tax_dict=df[tax].to_dict()
        df=df[samples].stack().reset_index()
        df.columns=['keys','sample','reads']
        for col in tax_dict.keys():
            d=tax_dict[col]
            df[col]=df['keys'].map(d)
        df=df.drop('keys',axis=1)
        return df.sort_values(by=['reads'],ascending=False)

    metaphlan=pd.read_csv('metaphlan_abundance_table.txt',sep='\t',skiprows=1)
    metaphlan.rename(columns={'Unnamed: 0':'clade_name'})
    metaphlan.columns = [x if 'metaphlan' not in x else x[:-10] for x in metaphlan.columns]
    for tax in 'PFGS':
        tx = tax.lower()
        df=get_tax(metaphlan,level=tx)
        df=reformat(df)
        df.to_csv('%s_counts.csv'%tax)

    """

    stub:
    """
    touch P_counts.csv F_counts.csv G_counts.csv S_counts.csv
    """
}

process multiqc {
    cpus 1
    memory { 4.GB * task.attempt }
    time 1.h
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    // fastp JSON reports are staged as inputs instead of scanning publishDir
    path(fastp_jsons)
    path(abundance_table)

    output:
    path("multiqc_report.html")

    script:
    """
    multiqc .
    """
    stub:
    """
    touch multiqc_report.html
    """
}

workflow {
    // Reuse <data_dir>/preprocessed if it is there and was made the same way, otherwise preprocess here.
    GET_READS("metaphlan.nf")

    // quantify taxa abundances
    metaphlan(GET_READS.out.reads)
    // merge results (all per-sample profiles passed in as files)
    merge_metaphlan(metaphlan.out.map { id, profile -> profile }.collect())
    // reformat and extract data for specific taxonomic levels
    reformat_output(merge_metaphlan.out)
    // generate html report from the fastp JSON files, whoever produced them
    multiqc(GET_READS.out.fastp_json, merge_metaphlan.out)
}
