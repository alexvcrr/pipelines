#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Functional profiling with HUMAnN 3.9: gene families (UniRef90), MetaCyc pathways, and gene families
// regrouped to KO / EC, all normalised and split into stratified and unstratified tables.
//
// Same shape as metaphlan/metaphlan.nf: reads come from the shared module (reusing <data_dir>/preprocessed
// when it matches), MetaPhlAn runs through the same shared process, then HUMAnN. The one choice:
//   --metaphlan_profiles not given  -> profile every sample with MetaPhlAn here (published to humann/metaphlan)
//   --metaphlan_profiles=<dir>      -> use <sample>_metaphlan.txt from that folder (normally metaphlan.nf
//                                      output), so MetaPhlAn is not run twice.
// Either way the profiles are checked together first (check_profiles): one per sample, all made with
// --mpa_index, which must be a database family this HUMAnN accepts. See humann/README.md for why.

params.data_dir = "/proj/gibbons/data"
params.fastq_dir = "${params.data_dir}/fastq"
params.raw_data = params.fastq_dir

// MetaPhlAn: the same database as metaphlan.nf, so profiles made here and there are interchangeable.
params.mpa_db = "/proj/gibbons/refs/metaphlan4_db_202403"
params.mpa_index = "mpa_vJun23_CHOCOPhlAnSGB_202403"
params.metaphlan_profiles = ""         // optional: folder of <sample>_metaphlan.txt to use instead of running MetaPhlAn

// HUMAnN 3.9. It accepts MetaPhlAn 4 profiles only from the vJun23 databases (humann/config.py:
// metaphlan_v4_db_version) and expects ChocoPhlAn v201901_v31 and UniRef 201901b; it checks the last two
// itself from the file names. humann_mpa_family is checked here, before any HUMAnN task starts.
params.humann_env = params.conda_env   // env with HUMAnN, bowtie2 and DIAMOND; defaults to --conda_env
params.humann_nuc_db = "/proj/gibbons/refs/humann_chocophlan/chocophlan"         // ChocoPhlAn v201901_v31
params.humann_prot_db = "/proj/gibbons/refs/humann_chocophlan/uniref"            // UniRef90 201901b (full)
params.humann_utility_db = "/proj/gibbons/refs/humann_chocophlan/utility_mapping"  // regroup maps
params.humann_mpa_family = "vJun23"
params.humann_units = "cpm"            // cpm or relab (lab SOP: CPM)
params.humann_regroup = "ko,level4ec"  // any of ko, level4ec, eggnog, go, pfam, rxn (MetaCyc reactions)
params.humann_opts = ""                // extra arguments passed to humann as-is

params.single_end = false
params.threads = 12
params.publish_mode = "copy"
params.pipeline_outdir = "humann"
params.mpa_publish_dir = "${params.pipeline_outdir}/metaphlan"   // where modules/metaphlan.nf publishes

// Reads come from the shared module (modules/reads.nf); these must match the other pipelines for reuse.
params.preprocessed_dir = ""
params.force_preprocess = false
params.allow_preprocessing_mismatch = false
params.requires_performed = ""
params.trim_front = 5
params.trim_front2 = 5
params.detect_adapter_for_pe = true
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
    ~~~ Functional profiling with HUMAnN 3.9 (MetaPhlAn 4, vJun23 databases) ~~~

    Usage (Slurm):
    > sbatch run_nextflow_slurm.sh -s humann/humann.nf -e /path/to/metaphlan_env -- \\
          --data_dir=/path/to/study --host_index=\$HOST --humann_env=/path/to/humann_env

    Reuse metaphlan.nf profiles instead of running MetaPhlAn again:
    > ... --metaphlan_profiles=/path/to/study/metaphlan

    General options:
      --data_dir [str]              The main data directory for the analysis.
      --fastq_dir [str]             Directory containing raw data.
      --single_end [bool]           Specifies that the input is single-end reads.
      --threads [int]               CPUs for MetaPhlAn and HUMAnN tasks (fastp uses at most 4).

    Taxonomic profiles:
      --metaphlan_profiles [str]    Folder of <sample>_metaphlan.txt (e.g. metaphlan.nf output). Every sample
                                    needs one, made with --mpa_index. Not given: MetaPhlAn runs here.
      --mpa_db [str]                Folder containing the MetaPhlAn bowtie2 database.
      --mpa_index [str]             MetaPhlAn index name (must be a vJun23 index for HUMAnN 3.9).

    HUMAnN:
      --humann_env [str]            Conda env with HUMAnN 3.9, bowtie2 and DIAMOND (default: --conda_env).
      --humann_nuc_db [str]         ChocoPhlAn folder (v201901_v31).
      --humann_prot_db [str]        UniRef folder (UniRef90 201901b).
      --humann_utility_db [str]     utility_mapping folder, for --humann_regroup.
      --humann_units [str]          cpm or relab. Default cpm.
      --humann_regroup [str]        Comma list of ko, level4ec, eggnog, go, pfam, rxn. Default ko,level4ec.
      --humann_opts [str]           Extra arguments for humann.

    Host removal:
      --host_index [str]            REQUIRED. bowtie2 index prefix of the host genome, or "none".

    Quality filter:
      --trim_front [str]            How many bases to trim from the 5' end of each read.
      --min_length [str]            Minimum accepted length for a read.
      --quality_threshold [str]     Smallest acceptable average quality.

    Environments / Slurm (handled in nextflow.config, normally set by run_nextflow_slurm.sh):
      --conda_env [str]             Conda env for preprocessing and MetaPhlAn.
      --queue [str]                 Slurm partition for pipeline tasks.
      --account [str]               Slurm account for pipeline tasks.
    """.stripIndent()
}

params.help = false

// Settings that would only fail after hours of HUMAnN are checked at launch instead.
def regroupList() {
    return params.humann_regroup.toString().tokenize(',')*.trim().findAll { it }
}

def validateParams() {
    def allowed = ['ko', 'level4ec', 'eggnog', 'go', 'pfam', 'rxn']
    def badGroups = regroupList() - allowed
    if (badGroups) {
        error "--humann_regroup: unknown ${badGroups.join(', ')}; choose from ${allowed.join(', ')}"
    }
    if (!(params.humann_units in ['cpm', 'relab'])) {
        error "--humann_units must be cpm or relab, not '${params.humann_units}'"
    }
    if (!params.mpa_index.toString().contains(params.humann_mpa_family.toString())) {
        error "--mpa_index ${params.mpa_index} is not a ${params.humann_mpa_family} index; HUMAnN 3.9 only " +
              "accepts MetaPhlAn 4 profiles from ${params.humann_mpa_family} databases (see humann/README.md)"
    }
}

include { GET_READS } from '../modules/reads'
include { metaphlan } from '../modules/metaphlan'

process check_profiles {
    cpus 1
    memory { 2.GB * task.attempt }
    time   { 15.m * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path profiles, stageAs: 'in/*'
    val  samples              // comma-separated IDs of every sample with reads
    val  source               // 'pipeline' or 'provided'
    path checker              // scripts/check_profiles.py, staged so an edit to it invalidates -resume

    output:
    path "profile_check.tsv"

    script:
    """
    python3 ${checker} --indir in --samples '${samples}' \\
        --expect-index ${params.mpa_index} --require-family ${params.humann_mpa_family} \\
        --source ${source} --out profile_check.tsv
    """

    stub:
    """
    printf 'sample_id\\tprofile_source\\tmpa_index\\n' > profile_check.tsv
    """
}

process humann {
    tag "$id"
    conda params.humann_env
    cpus { params.threads as int }
    memory { 30.GB * task.attempt }   // DIAMOND against full UniRef90; check trace/sacct and tune
    time   { 24.h  * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}/per_sample", mode: params.publish_mode,
               overwrite: true, pattern: '*.tsv'
    publishDir "${params.data_dir}/${params.pipeline_outdir}/logs", mode: params.publish_mode,
               overwrite: true, pattern: '*.log'

    input:
    tuple val(id), path(reads), path(profile)

    output:
    tuple val(id), path("${id}_genefamilies.tsv"), path("${id}_pathabundance.tsv"),
          path("${id}_pathcoverage.tsv"), path("${id}_humann.log")

    script:
    // HUMAnN is not pair-aware: both mates go in as one file (lab SOP; HUMAnN documentation). Concatenated
    // gzip files are a valid gzip file.
    """
    set -euo pipefail
    cat ${reads.join(' ')} > ${id}.fastq.gz
    humann --input ${id}.fastq.gz --output . --output-basename ${id} \\
        --taxonomic-profile ${profile} \\
        --nucleotide-database ${params.humann_nuc_db} \\
        --protein-database ${params.humann_prot_db} \\
        --threads ${task.cpus} \\
        --remove-temp-output \\
        --o-log ${id}_humann.log ${params.humann_opts}
    rm -f ${id}.fastq.gz
    """

    stub:
    """
    printf '# Gene Family\\t${id}_Abundance-RPKs\\nUNMAPPED\\t10\\nUniRef90_A\\t5\\n' > ${id}_genefamilies.tsv
    printf '# Pathway\\t${id}_Abundance\\nUNMAPPED\\t10\\nUNINTEGRATED\\t5\\nPWY-1\\t1\\n' > ${id}_pathabundance.tsv
    printf '# Pathway\\t${id}_Coverage\\nPWY-1\\t1\\n' > ${id}_pathcoverage.tsv
    printf 'Unaligned reads after nucleotide alignment: 50.0 %%\\n' > ${id}_humann.log
    """
}

process humann_merge {
    conda params.humann_env
    cpus 1
    memory { 16.GB * task.attempt }
    time   { 4.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path genefamilies, stageAs: 'gf/*'
    path pathabundance, stageAs: 'pa/*'
    path pathcoverage, stageAs: 'pc/*'
    val  profile_source

    output:
    path "humann_*.tsv", emit: tables
    path "split", emit: split
    path "humann_run_info.tsv", emit: info

    script:
    def u = params.humann_units
    def regroupCmds = regroupList().collect { g ->
        def how = g == 'rxn'
            ? "--groups uniref90_rxn"
            : "--custom ${params.humann_utility_db}/map_${g}_uniref90.txt.gz"
        """
        humann_regroup_table -i humann_genefamilies_rpk.tsv ${how} -o humann_${g}_rpk.tsv
        humann_renorm_table -i humann_${g}_rpk.tsv -o humann_${g}_${u}.tsv --units ${u}
        """.stripIndent()
    }.join('\n')
    """
    set -euo pipefail
    # Every regroup map must exist before the first table is joined.
    for g in ${regroupList().findAll { it != 'rxn' }.join(' ')}; do
        m=${params.humann_utility_db}/map_\${g}_uniref90.txt.gz
        [ -f "\$m" ] || { echo "ERROR: regroup map \$m not found (--humann_utility_db)" >&2; exit 1; }
    done

    humann_join_tables -i gf -o humann_genefamilies_rpk.tsv --file_name genefamilies
    humann_join_tables -i pa -o humann_pathabundance.tsv --file_name pathabundance
    humann_join_tables -i pc -o humann_pathcoverage.tsv --file_name pathcoverage
    humann_renorm_table -i humann_genefamilies_rpk.tsv -o humann_genefamilies_${u}.tsv --units ${u}
    humann_renorm_table -i humann_pathabundance.tsv -o humann_pathabundance_${u}.tsv --units ${u}
    ${regroupCmds}

    # Column names become the bare sample IDs; the unit is in the file name. humann_join_tables names each
    # column after its input file (<id>_genefamilies, <id>_pathabundance, <id>_pathcoverage); single-sample
    # HUMAnN headers carry _Abundance-RPKs / _Abundance / _Coverage. Only a whole column name is rewritten.
    for f in humann_*.tsv; do
        sed -E -i '1s/_(genefamilies|pathabundance|pathcoverage|Abundance(-[A-Za-z]+)?|Coverage)(\\t|\$)/\\3/g' "\$f"
    done

    # Unstratified tables for differential abundance, stratified ones for contributors (lab SOP).
    mkdir split
    for f in humann_genefamilies_${u}.tsv humann_pathabundance_${u}.tsv ${regroupList().collect { "humann_${it}_${u}.tsv" }.join(' ')}; do
        humann_split_stratified_table -i "\$f" -o split
    done

    # What this run used, for methods text and for anyone comparing runs.
    {
        printf 'key\\tvalue\\n'
        printf 'humann_version\\t%s\\n' "\$(humann --version 2>&1 | awk 'NR==1')"
        printf 'bowtie2_version\\t%s\\n' "\$(bowtie2 --version 2>&1 | awk 'NR==1')"
        printf 'diamond_version\\t%s\\n' "\$(diamond --version 2>&1 | awk 'NR==1')"
        printf 'mpa_index\\t%s\\n' "${params.mpa_index}"
        printf 'metaphlan_profiles\\t%s\\n' "${profile_source}"
        printf 'nucleotide_database\\t%s\\n' "${params.humann_nuc_db}"
        printf 'chocophlan_version\\t%s\\n' "\$(ls ${params.humann_nuc_db} | grep -oE 'v[0-9]+_v[0-9]+' | sort -u | paste -sd,)"
        printf 'protein_database\\t%s\\n' "${params.humann_prot_db}"
        printf 'protein_database_files\\t%s\\n' "\$(ls ${params.humann_prot_db} | paste -sd,)"
        printf 'utility_mapping\\t%s\\n' "${params.humann_utility_db}"
        printf 'units\\t%s\\n' "${u}"
        printf 'regroup\\t%s\\n' "${regroupList().join(',')}"
        printf 'humann_opts\\t%s\\n' "${params.humann_opts}"
    } > humann_run_info.tsv
    """

    stub:
    """
    touch humann_genefamilies_rpk.tsv humann_pathabundance.tsv humann_pathcoverage.tsv
    mkdir split; touch split/humann_genefamilies_${params.humann_units}_unstratified.tsv
    printf 'key\\tvalue\\n' > humann_run_info.tsv
    """
}

process humann_qc {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path per_sample, stageAs: 'in/*'      // HUMAnN logs and tables, fastp JSONs, host stats, profile check
    path qc_script                        // scripts/humann_qc.py, staged so an edit to it invalidates -resume

    output:
    path "humann_qc.tsv"

    script:
    """
    python3 ${qc_script} --indir in --out humann_qc.tsv
    """

    stub:
    """
    printf 'sample_id\\tunmapped_pct\\tunintegrated_pct\\n' > humann_qc.tsv
    """
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    validateParams()

    // Reuse <data_dir>/preprocessed if it is there and was made the same way, otherwise preprocess here.
    GET_READS("humann.nf")
    reads = GET_READS.out.reads

    def source = null
    def profiles = null
    if (params.metaphlan_profiles) {
        log.info "humann.nf: using MetaPhlAn profiles from ${params.metaphlan_profiles} (not running MetaPhlAn)"
        source = 'provided'
        profiles = Channel.fromPath("${params.metaphlan_profiles}/*_metaphlan.txt", checkIfExists: true)
            .map { f -> tuple(f.name.replaceAll(/_metaphlan\.txt$/, ''), f) }
    } else {
        log.info "humann.nf: profiling with MetaPhlAn (${params.mpa_index}) before HUMAnN"
        source = 'pipeline'
        profiles = metaphlan(reads)
    }

    // All profiles are checked together, against all samples, before any HUMAnN task is submitted.
    ids = reads.map { id, fq -> id }.collect().map { it.sort().join(',') }
    // The helper scripts are passed as inputs, not called by path: Nextflow's -resume hashes a task's command
    // text, so a fix to a script called by path would be skipped and the cached, stale output reused.
    checked = check_profiles(profiles.map { id, f -> f }.collect(), ids, source,
                             file("${projectDir}/scripts/check_profiles.py", checkIfExists: true))

    to_humann = reads.join(profiles)
        .combine(checked)
        .map { id, fq, prof, _check -> tuple(id, fq, prof) }
    hm = humann(to_humann)

    humann_merge(hm.map { it[1] }.collect(), hm.map { it[2] }.collect(), hm.map { it[3] }.collect(), source)

    // QC: everything per sample in one folder; host stats are absent with --host_index=none.
    qc_in = hm.map { id, gf, pa, pc, lg -> [gf, pa, lg] }.flatten()
        .mix(GET_READS.out.fastp_json.flatten(), GET_READS.out.host_stats.flatten(), checked)
        .collect()
    humann_qc(qc_in, file("${projectDir}/scripts/humann_qc.py", checkIfExists: true))
}
