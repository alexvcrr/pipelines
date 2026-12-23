#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Taxonomic and functional profiling with Meteor2 against a gene catalogue (e.g. hs_10_4_gut, mm_5_0_gut):
// species (MSP) abundances with GTDB taxonomy, KEGG KO and module abundances, CAZymes (dbCAN) and
// antibiotic-resistance genes (ResFinder, ResFinderFG, MUSTARD), and optionally strains (SNV consensus
// trees per species).
//
// Same shape as humann/humann.nf: reads come from the shared module (reusing <data_dir>/preprocessed when it
// matches), then the Meteor steps run in their own env (--meteor_env), because Meteor2 brings its own Python
// and bowtie2. Per sample:
//   length_filter   pairs with a read shorter than --meteor_min_length (60 nt, the Meteor2 README) are
//                   dropped. The shared preprocessing keeps reads down to --min_length (50), and changing that
//                   would stop the other pipelines reusing the same reads, so the extra filter lives here.
//   meteor_map      meteor fastq + meteor mapping: bowtie2 against the catalogue, raw gene counts
//   meteor_profile  meteor profile: normalised gene, species, module and annotation abundances
// then meteor merge across samples, a QC table (read retention through every step plus Meteor's own mapping
// rate and richness), and, with --meteor_strain, meteor strain per sample and meteor tree across samples.
// With --meteor_resistance, meteor resistance per sample (variant calling on antibiotic-resistance genes and
// resistance targets such as gyrA/parC) and meteor resistance_summary across samples.

params.data_dir = "/proj/gibbons/data"
params.fastq_dir = "${params.data_dir}/fastq"
params.raw_data = params.fastq_dir

// Meteor2
params.meteor_env = params.conda_env   // env with meteor (environments/meteor.yml); defaults to --conda_env
params.meteor_ref = ""                 // REQUIRED: catalogue folder, the one holding <catalogue>_reference.json
params.meteor_min_length = 60          // drop pairs with a read shorter than this (Meteor2 README); 0 = off
params.meteor_trim = 80                // meteor mapping --trim (tool default): reads cut to this before mapping
params.meteor_mapping_mode = "end-to-end"   // meteor mapping -p: end-to-end (default) or local
params.meteor_counting = "smart_shared"     // meteor mapping -c: total, smart_shared (default), strict_shared, unique
params.meteor_identity = ""            // meteor mapping --id; empty = Meteor's default (auto)
params.meteor_core_size = 100          // signature genes per MSP; used by mapping, profile and strain alike
params.meteor_normalization = "coverage"    // meteor profile -n: coverage (default), fpkm or raw
params.meteor_coverage_factor = 100    // meteor profile -c (tool default)
params.meteor_rarefaction = 0          // meteor profile -l; <= 0 = no rarefaction (tool default)
params.meteor_seed = 1234              // meteor profile --seed, used only when rarefying (tool default)
params.meteor_msp_filter = ""          // meteor profile --msp_filter; empty = Meteor's default (auto)
params.meteor_completeness = 0.9       // meteor profile --completeness (tool default)
params.meteor_merge_genes = false      // also merge the gene abundance table (large: one row per catalogue gene)
params.meteor_strain = false           // keep marker-gene alignments, then meteor strain + meteor tree
params.meteor_strain_opts = ""         // extra arguments for meteor strain, passed as-is
params.meteor_tree_opts = ""           // extra arguments for meteor tree, passed as-is (e.g. --ind file)
params.meteor_resistance = false       // keep resistance-gene alignments, then meteor resistance + resistance_summary
params.meteor_res_min_depth = 10       // meteor resistance -p: minimum read depth of a site (tool default)
params.meteor_res_min_alt = 3          // meteor resistance -a: minimum reads carrying a variant allele (tool default)
params.meteor_res_min_freq = 0.10      // meteor resistance -f: minimum minor-allele frequency (tool default)
params.meteor_res_min_gene_cov = 0.8   // meteor resistance -c: share of a gene covered at min depth (tool default)
params.meteor_res_base_quality = 20    // meteor resistance -q: minimum base quality (tool default)
params.meteor_res_trees = false        // resistance_summary --trees: one tree per resistance gene
params.meteor_res_summary_opts = ""    // extra arguments for meteor resistance_summary, passed as-is (e.g. -m 4 --gtr)

params.single_end = false
params.threads = 12
params.publish_mode = "copy"
params.pipeline_outdir = "meteor"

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
    ~~~ Taxonomic and functional profiling with Meteor2 (gene catalogues) ~~~

    Usage (Slurm):
    > sbatch run_nextflow_slurm.sh -s meteor/meteor.nf -e /path/to/metagenomics_env -- \\
          --data_dir=/path/to/study --host_index=\$HOST \\
          --meteor_env=/path/to/meteor_env --meteor_ref=/path/to/catalogues/hs_10_4_gut

    General options:
      --data_dir [str]              The main data directory for the analysis.
      --fastq_dir [str]             Directory containing raw data.
      --single_end [bool]           Specifies that the input is single-end reads.
      --threads [int]               CPUs for mapping and strain tasks (fastp uses at most 4).

    Meteor2:
      --meteor_ref [str]            REQUIRED. Catalogue folder (holds <catalogue>_reference.json), e.g. one
                                    made by `meteor download -i hs_10_4_gut -c -o <dir>`.
      --meteor_env [str]            Conda env with meteor (default: --conda_env).
      --meteor_min_length [int]     Drop pairs with a read shorter than this. Default 60; 0 turns it off.
      --meteor_trim [int]           meteor mapping --trim. Default 80.
      --meteor_mapping_mode [str]   end-to-end (default) or local.
      --meteor_counting [str]       total, smart_shared (default), strict_shared or unique.
      --meteor_identity [float]     meteor mapping --id. Default: Meteor's own (auto).
      --meteor_core_size [int]      Signature genes per species (MSP). Default 100.
      --meteor_normalization [str]  coverage (default), fpkm or raw.
      --meteor_coverage_factor [n]  Multiplier for coverage normalisation. Default 100.
      --meteor_rarefaction [int]    Rarefy to this many reads first; <= 0 = none (default).
      --meteor_seed [int]           Seed for rarefaction. Default 1234.
      --meteor_msp_filter [float]   Minimum share of core genes to call an MSP present. Default: Meteor's (auto).
      --meteor_completeness [float] Module completeness cutoff. Default 0.9.
      --meteor_merge_genes [bool]   Also merge the per-gene table (large). Default false.
      --meteor_strain [bool]        Strain profiling and per-species trees. Default false.
      --meteor_strain_opts [str]    Extra arguments for meteor strain.
      --meteor_tree_opts [str]      Extra arguments for meteor tree.
      --meteor_resistance [bool]    Variant calling on resistance genes and targets. Default false.
      --meteor_res_min_depth [int]  meteor resistance -p. Default 10.
      --meteor_res_min_alt [int]    meteor resistance -a. Default 3.
      --meteor_res_min_freq [float] meteor resistance -f. Default 0.10.
      --meteor_res_min_gene_cov [f] meteor resistance -c. Default 0.8.
      --meteor_res_base_quality [n] meteor resistance -q. Default 20.
      --meteor_res_trees [bool]     resistance_summary --trees. Default false.
      --meteor_res_summary_opts [s] Extra arguments for meteor resistance_summary.

    Host removal:
      --host_index [str]            REQUIRED. bowtie2 index prefix of the host genome, or "none".

    Quality filter:
      --trim_front [str]            How many bases to trim from the 5' end of each read.
      --min_length [str]            Minimum accepted length for a read.
      --quality_threshold [str]     Smallest acceptable average quality.

    Environments / Slurm (handled in nextflow.config, normally set by run_nextflow_slurm.sh):
      --conda_env [str]             Conda env for preprocessing, the length filter and MultiQC.
      --queue [str]                 Slurm partition for pipeline tasks.
      --account [str]               Slurm account for pipeline tasks.
    """.stripIndent()
}

params.help = false

// Settings that would only fail after hours of mapping are checked at launch instead.
def referenceJson() {
    def dir = file(params.meteor_ref.toString())
    if (!dir.isDirectory()) {
        error "--meteor_ref ${params.meteor_ref} is not a folder"
    }
    def found = dir.listFiles().findAll { f -> f.name.endsWith('_reference.json') }
    if (found.size() != 1) {
        error "--meteor_ref ${params.meteor_ref} must hold exactly one *_reference.json (found ${found.size()}); " +
              "point it at the catalogue folder itself, not the folder above it"
    }
    return found[0]
}

def validateParams() {
    if (!params.meteor_ref) {
        error "--meteor_ref is required: the Meteor2 catalogue folder (see meteor/README.md)"
    }
    def ref = new groovy.json.JsonSlurper().parse(referenceJson().toFile())
    def info = ref.reference_info ?: [:]
    log.info "meteor.nf: catalogue ${info.reference_name} (${info.reference_date}), type ${info.database_type}"
    if (info.database_type != 'complete') {
        log.warn "meteor.nf: ${params.meteor_ref} is not a complete catalogue (${info.database_type}): " +
                 "species tables only; no KEGG, module, CAZyme or resistance tables"
    }
    if (!(params.meteor_normalization in ['coverage', 'fpkm', 'raw'])) {
        error "--meteor_normalization must be coverage, fpkm or raw, not '${params.meteor_normalization}'"
    }
    if (!(params.meteor_counting in ['total', 'smart_shared', 'strict_shared', 'unique'])) {
        error "--meteor_counting must be total, smart_shared, strict_shared or unique, not '${params.meteor_counting}'"
    }
    if (!(params.meteor_mapping_mode in ['end-to-end', 'local'])) {
        error "--meteor_mapping_mode must be end-to-end or local, not '${params.meteor_mapping_mode}'"
    }
    if (!(params.meteor_min_length.toString().isInteger()) || (params.meteor_min_length as int) < 0) {
        error "--meteor_min_length must be a whole number >= 0, not '${params.meteor_min_length}'"
    }
    // An env given as a path can be checked now; an env given by name is left to conda.
    def env = params.meteor_env ? params.meteor_env.toString() : ''
    if (env.startsWith('/') && file(env).isDirectory() && !file("${env}/bin/meteor").exists()) {
        error "--meteor_env ${env} has no bin/meteor: pass the env built from environments/meteor.yml"
    }
}

include { GET_READS } from '../modules/reads'

process length_filter {
    tag "$id"
    cpus 4
    memory { 4.GB * task.attempt }
    time   { 4.h * task.attempt }

    input:
    tuple val(id), path(reads, stageAs: 'in/*')

    output:
    tuple val(id), path("${id}*.fastq.gz"), emit: reads
    path "${id}_meteor_lenfilter.json", emit: json

    script:
    // Only the length rule is applied: adapter trimming, quality filtering and poly-G trimming were done (or
    // deliberately not done) by the shared preprocessing and are switched off here. Pairs are kept or
    // dropped together, so R1 and R2 stay in step.
    def io = params.single_end
        ? "-i ${reads[0]} -o ${id}.fastq.gz"
        : "-i ${reads[0]} -I ${reads[1]} -o ${id}_R1.fastq.gz -O ${id}_R2.fastq.gz"
    """
    fastp ${io} \\
        --length_required ${params.meteor_min_length} \\
        --disable_adapter_trimming --disable_quality_filtering --disable_trim_poly_g \\
        --thread ${task.cpus} \\
        --json ${id}_meteor_lenfilter.json --html /dev/null
    """

    stub:
    def outs = params.single_end ? "${id}.fastq.gz" : "${id}_R1.fastq.gz ${id}_R2.fastq.gz"
    """
    for f in ${outs}; do printf '' | gzip > \$f; done
    echo '{"summary":{"before_filtering":{"total_reads":4},"after_filtering":{"total_reads":2}}}' > ${id}_meteor_lenfilter.json
    """
}

process meteor_map {
    tag "$id"
    conda params.meteor_env
    cpus { params.threads as int }
    memory { 32.GB * task.attempt }   // bowtie2 index of the catalogue; check trace/sacct and tune
    time   { 12.h  * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    tuple val(id), path(reads, stageAs: 'in/*')

    output:
    tuple val(id), path("mapping/${id}")

    script:
    // meteor fastq names each sample from its files (<sample>_R1 / <sample>_R2), so the reads are linked
    // under exactly those names: the Meteor sample name is then the pipeline's sample ID.
    def links = params.single_end
        ? "ln -s \"\$(readlink -f ${reads[0]})\" fq_in/${id}.fastq.gz"
        : "ln -s \"\$(readlink -f ${reads[0]})\" fq_in/${id}_R1.fastq.gz\n    " +
          "ln -s \"\$(readlink -f ${reads[1]})\" fq_in/${id}_R2.fastq.gz"
    def paired = params.single_end ? "" : "-p"
    def identity = params.meteor_identity != "" ? "--id ${params.meteor_identity}" : ""
    // --kr keeps the resistance-gene alignments and implies --kf (marker genes, for strain)
    def keep = params.meteor_resistance ? "--kr" : (params.meteor_strain ? "--kf" : "")
    """
    set -euo pipefail
    mkdir fq_in
    ${links}
    meteor fastq -i fq_in ${paired} -o fq
    [ -d fq/${id} ] || { echo "ERROR: meteor fastq did not name the sample ${id}; it made: \$(ls fq)" >&2; exit 1; }
    meteor mapping -i fq/${id} -r ${params.meteor_ref} -o mapping \\
        -t ${task.cpus} --trim ${params.meteor_trim} -p ${params.meteor_mapping_mode} \\
        -c ${params.meteor_counting} --core_size ${params.meteor_core_size} ${identity} ${keep} \\
        --tmp tmp
    rm -rf tmp fq fq_in
    """

    stub:
    """
    mkdir -p mapping/${id}
    echo '{}' > mapping/${id}/${id}_census_stage_1.json
    """
}

process meteor_profile {
    tag "$id"
    conda params.meteor_env
    cpus 1
    memory { 16.GB * task.attempt }
    time   { 4.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    tuple val(id), path(mapped)          // the folder mapping/<id> from meteor_map

    output:
    tuple val(id), path("profiles/${id}")

    script:
    def msp = params.meteor_msp_filter != "" ? "--msp_filter ${params.meteor_msp_filter}" : ""
    """
    meteor profile -i ${mapped} -r ${params.meteor_ref} -o profiles \\
        -n ${params.meteor_normalization} -c ${params.meteor_coverage_factor} \\
        -l ${params.meteor_rarefaction} --seed ${params.meteor_seed} \\
        --core_size ${params.meteor_core_size} ${msp} --completeness ${params.meteor_completeness}
    """

    stub:
    """
    mkdir -p profiles/${id}
    echo '{}' > profiles/${id}/${id}_census_stage_2.json
    """
}

process meteor_merge {
    conda params.meteor_env
    cpus 1
    memory { 32.GB * task.attempt }
    time   { 4.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path profiles, stageAs: 'profiles/*'

    output:
    path "merged/*", emit: tables
    path "meteor_run_info.tsv", emit: info

    script:
    def genes = params.meteor_merge_genes ? "-g" : ""
    """
    set -euo pipefail
    # -m adds the MetaPhlAn-style table (relative abundance per clade, k__ to t__).
    meteor merge -i profiles -r ${params.meteor_ref} -o merged -p meteor -m ${genes}

    # What this run used, for methods text and for anyone comparing runs.
    ref_json=\$(ls ${params.meteor_ref}/*_reference.json)
    {
        printf 'key\\tvalue\\n'
        printf 'meteor_version\\t%s\\n' "\$(meteor --version 2>&1 | awk 'NR==1')"
        printf 'bowtie2_version\\t%s\\n' "\$(bowtie2 --version 2>&1 | awk 'NR==1')"
        printf 'catalogue_dir\\t%s\\n' "${params.meteor_ref}"
        python3 -c 'import json, sys; i = json.load(open(sys.argv[1]))["reference_info"]; [print("catalogue_" + k + "\\t" + str(i.get(k, ""))) for k in ("reference_name", "reference_date", "database_type")]' "\$ref_json"
        printf 'min_length\\t%s\\n' "${params.meteor_min_length}"
        printf 'trim\\t%s\\n' "${params.meteor_trim}"
        printf 'mapping_mode\\t%s\\n' "${params.meteor_mapping_mode}"
        printf 'counting\\t%s\\n' "${params.meteor_counting}"
        printf 'identity\\t%s\\n' "${params.meteor_identity ?: 'auto'}"
        printf 'core_size\\t%s\\n' "${params.meteor_core_size}"
        printf 'normalization\\t%s\\n' "${params.meteor_normalization}"
        printf 'coverage_factor\\t%s\\n' "${params.meteor_coverage_factor}"
        printf 'rarefaction\\t%s\\n' "${params.meteor_rarefaction}"
        printf 'seed\\t%s\\n' "${params.meteor_seed}"
        printf 'msp_filter\\t%s\\n' "${params.meteor_msp_filter ?: 'auto'}"
        printf 'completeness\\t%s\\n' "${params.meteor_completeness}"
        printf 'strain\\t%s\\n' "${params.meteor_strain}"
        printf 'resistance\\t%s\\n' "${params.meteor_resistance}"
        if [ "${params.meteor_resistance}" = "true" ]; then
            printf 'res_min_depth\\t%s\\n' "${params.meteor_res_min_depth}"
            printf 'res_min_alt\\t%s\\n' "${params.meteor_res_min_alt}"
            printf 'res_min_freq\\t%s\\n' "${params.meteor_res_min_freq}"
            printf 'res_min_gene_cov\\t%s\\n' "${params.meteor_res_min_gene_cov}"
            printf 'res_base_quality\\t%s\\n' "${params.meteor_res_base_quality}"
            printf 'res_trees\\t%s\\n' "${params.meteor_res_trees}"
            printf 'res_summary_opts\\t%s\\n' "${params.meteor_res_summary_opts}"
        fi
    } > meteor_run_info.tsv
    """

    stub:
    """
    mkdir merged
    touch merged/meteor_msp.tsv merged/meteor_mpa.tsv
    printf 'sample\\ttotal_read_count\\tmapped_reads\\n' > merged/meteor_qc.tsv
    printf 'key\\tvalue\\n' > meteor_run_info.tsv
    """
}

process meteor_strain {
    tag "$id"
    conda params.meteor_env
    cpus { params.threads as int }
    memory { 16.GB * task.attempt }
    time   { 8.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    tuple val(id), path(mapped)          // mapped with --kf (meteor_map does this when --meteor_strain is set)

    output:
    path "strain/${id}"

    script:
    """
    set -euo pipefail
    mkdir -p tmp    # meteor strain makes its temporary folder inside --tmp, which must already exist
    meteor strain -i ${mapped} -r ${params.meteor_ref} -o strain -t ${task.cpus} \\
        --core_size ${params.meteor_core_size} --tmp tmp ${params.meteor_strain_opts}
    rm -rf tmp
    """

    stub:
    """
    mkdir -p strain/${id}
    """
}

process meteor_tree {
    conda params.meteor_env
    cpus { params.threads as int }
    memory { 16.GB * task.attempt }
    time   { 12.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path strains, stageAs: 'strain/*'

    output:
    path "tree"

    script:
    """
    set -euo pipefail
    mkdir -p tmp
    meteor tree -i strain -r ${params.meteor_ref} -o tree -t ${task.cpus} --tmp tmp ${params.meteor_tree_opts}
    rm -rf tmp
    """

    stub:
    """
    mkdir tree
    """
}

process meteor_resistance {
    tag "$id"
    conda params.meteor_env
    cpus { params.threads as int }
    memory { 16.GB * task.attempt }
    time   { 8.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    tuple val(id), path(mapped)          // mapped with --kr (meteor_map does this when --meteor_resistance is set)

    output:
    path "resistance/${id}"

    script:
    """
    set -euo pipefail
    mkdir -p tmp
    meteor resistance -i ${mapped} -r ${params.meteor_ref} -o resistance -t ${task.cpus} \\
        -p ${params.meteor_res_min_depth} -a ${params.meteor_res_min_alt} -f ${params.meteor_res_min_freq} \\
        -c ${params.meteor_res_min_gene_cov} -q ${params.meteor_res_base_quality} \\
        --core_size ${params.meteor_core_size} --tmp tmp
    [ -d resistance/${id} ] || { echo "ERROR: meteor resistance did not write resistance/${id}; it made: \$(ls resistance)" >&2; exit 1; }
    rm -rf tmp
    """

    stub:
    """
    mkdir -p resistance/${id}
    """
}

process meteor_resistance_summary {
    conda params.meteor_env
    cpus { params.threads as int }
    memory { 16.GB * task.attempt }
    time   { 8.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path samples, stageAs: 'resistance/*'

    output:
    path "resistance_summary"

    script:
    def trees = params.meteor_res_trees ? "--trees" : ""
    """
    set -euo pipefail
    mkdir -p tmp
    meteor resistance_summary -i resistance -o resistance_summary -p meteor -t ${task.cpus} --tmp tmp \\
        ${trees} ${params.meteor_res_summary_opts}
    rm -rf tmp
    """

    stub:
    """
    mkdir resistance_summary
    touch resistance_summary/meteor_stub.tsv
    """
}

process meteor_qc {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h * task.attempt }
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    path per_sample, stageAs: 'in/*'      // fastp JSONs, host stats, length-filter JSONs, Meteor's own QC table
    path qc_script                        // scripts/meteor_qc.py, staged so an edit to it invalidates -resume

    output:
    path "meteor_sample_qc.tsv"

    script:
    """
    python3 ${qc_script} --indir in --out meteor_sample_qc.tsv
    """

    stub:
    """
    printf 'sample_id\\treads_into_meteor\\tmapped_read_rate\\n' > meteor_sample_qc.tsv
    """
}

process multiqc {
    cpus 1
    memory { 4.GB * task.attempt }
    time 1.h
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, overwrite: true

    input:
    // fastp reports plus Meteor's MultiQC custom-content files (*_mqc.json, written by meteor merge)
    path reports, stageAs: 'in/*'

    output:
    path "multiqc_report.html"

    script:
    """
    multiqc in
    """
    stub:
    """
    touch multiqc_report.html
    """
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    validateParams()

    // Reuse <data_dir>/preprocessed if it is there and was made the same way, otherwise preprocess here.
    GET_READS("meteor.nf")

    def reads = null
    def lenjson = null
    if ((params.meteor_min_length as int) > 0) {
        lf = length_filter(GET_READS.out.reads)
        reads = lf.reads.map { id, fq -> tuple(id, fq instanceof List ? fq : [fq]) }
        lenjson = lf.json
    } else {
        log.info "meteor.nf: --meteor_min_length=0; no read-length filter before Meteor"
        reads = GET_READS.out.reads
        lenjson = channel.empty()
    }

    mapped = meteor_map(reads)
    profiled = meteor_profile(mapped)
    merged = meteor_merge(profiled.map { _id, dir -> dir }.collect())

    if (params.meteor_strain) {
        strains = meteor_strain(mapped)
        meteor_tree(strains.collect())
    }

    if (params.meteor_resistance) {
        res = meteor_resistance(mapped)
        meteor_resistance_summary(res.collect())
    }

    // QC: everything per sample in one folder; host stats are absent with --host_index=none.
    // The helper script is passed as an input, not called by path, so an edit to it invalidates -resume.
    meteor_qc_table = merged.tables.flatten().filter { f -> f.name.endsWith('_qc.tsv') }
    qc_in = GET_READS.out.fastp_json.flatten()
        .mix(GET_READS.out.host_stats.flatten(), lenjson, meteor_qc_table)
        .collect()
    meteor_qc(qc_in, file("${projectDir}/scripts/meteor_qc.py", checkIfExists: true))

    mqc_in = GET_READS.out.fastp_json.flatten()
        .mix(merged.tables.flatten().filter { f -> f.name.endsWith('_mqc.json') })
        .collect()
    multiqc(mqc_in)
}
