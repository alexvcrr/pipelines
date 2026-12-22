#!/usr/bin/env nextflow
/*
 * CAZyme profiling with Cayman: filtered reads -> BWA-MEM against the GMGC10 human-gut gene catalogue
 * -> CAZy-domain read counts and RPKM -> merged tables and per-substrate units.
 *
 * Developed for the 2023 ex vivo gut study and adapted here to run standalone, in the style of the lab's
 * metagenomics pipelines: resources declared per process, parameters in this file, one conda env supplied
 * with --conda_env (environments/cayman.yml).
 *
 * Reads: it uses the shared preprocessing like every pipeline here -- it looks for
 * <data_dir>/preprocessed and preprocesses only if that is missing. See the note on recipes below.
 *
 * What this cost in practice, on 40 ex vivo libraries: the BWA index is ~18 GB and a library peaks around
 * 26.5 GB, 3.5-8 h on 12 cpus. On a 500 GB node only about six libraries fit at once, so a full re-run of
 * ~100 libraries takes roughly a day. Plan the queue accordingly rather than discovering it.
 *
 *   nextflow run cayman.nf --data_dir=/path/to/data
 *   sbatch -p <queue> run_nextflow_slurm.sh -s cayman/cayman.nf -e /path/to/cayman_env -q <queue> \
 *          -- --data_dir=/path/to/data --max_jobs=6
 */
nextflow.enable.dsl = 2

params.data_dir = "."
params.raw_data = "fastq"
params.single_end = false
params.threads = 12
params.publish_mode = "copy"
params.pipeline_outdir = "cayman"

// ---- shared preprocessing -----------------------------------------------------------------------
// This pipeline's recipe -- 5' trimming on both reads, PE adapter detection -- is now the recipe for
// every pipeline in this repo, so all four share one set of preprocessed reads (owner's decision,
// 2026-12-17). If you change any of these values here, change them in the other pipelines too, or
// those pipelines will refuse to reuse reads made by this one, and say which parameter differs.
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
params.preprocessed_dir = ""
params.force_preprocess = false
params.allow_preprocessing_mismatch = false
params.requires_performed = ""

// ---- Cayman and its database --------------------------------------------------------------------
// Pinned in the source study's config/databases.yaml; checksums are verified by CAYMAN_FETCH_DB.
// The catalogue and its CAZy annotation are fetched from Zenodo and checked against these digests. The
// member paths are positions inside the published zips; the sha256s are of the extracted files.
// Point --db_dir at a directory that already holds the BWA index and the CAZy annotation to skip both
// the download and the index build. It must contain <index_prefix>.{amb,ann,bwt,pac,sa} and
// <annotation_file>. Without it the database is fetched and indexed, which takes several hours.
params.db_dir = ""
params.db_record = "https://zenodo.org/records/10473258/files"
params.db_catalogue_zip = "gene_catalogues.zip"
params.db_catalogue_member = "gene_catalogues/GMGC10.human-gut.95nr.0.5.percent.prevalence.fna.gz"
params.db_catalogue_sha256 = "052257674ebe0f06123d494a8e3ac2f4bdd36cc9b137d95bab6ae81fea3810a8"
params.db_annotation_zip = "gene_catalogue_annotations.zip"
params.db_annotation_member = "annots/GMGC10.human-gut.95nr.no-rare.0.5.percent.prevalence_all_v3_FINAL.csv"
params.db_annotation_sha256 = "8a564362cf92511ddb2d5c12c3e9a990b72db3ecca8351630cf5568c797a0bfe"
params.index_prefix = "gmgc10_human_gut"
params.annotation_file = "GMGC10.human-gut.95nr.no-rare.0.5.percent.prevalence_all_v3_FINAL.csv"
params.min_identity = 0.97
params.min_seqlen = 45
// CAZy-family -> substrate map, built from the Cayman paper's Supplementary Table 1 by
// scripts/build_cayman_substrate_map.py. Per-substrate units are skipped when this is empty.
params.substrate_map = ""
params.richness_rpkm = 1      // RPKM at or above which a family counts as present, for richness
params.pcoa_axes = 10         // PCoA axes written out by the per-substrate units step

params.help = false
def helpMessage() {
    log.info """
    CAZyme profiling (Cayman, GMGC10 human-gut catalogue)

      --data_dir [str]            Main data directory.
      --preprocessed_dir [str]    Reuse reads from here. Defaults to <data_dir>/preprocessed if present.
      --force_preprocess [bool]   Ignore any preprocessed reads and trim again.
      --allow_preprocessing_mismatch
                                  Reuse reads whose recorded preprocessing differs from this pipeline's.
      --threads [int]             Maximum threads for a single process.
      --db_dir [str]              Directory holding a prebuilt BWA index and the CAZy annotation.
                                  Given, the download and the index build are both skipped; set
                                  --index_prefix to match the index files in it.
      --index_prefix [str]        BWA index prefix. Default "gmgc10_human_gut".
      --min_identity [double]     Cayman minimum alignment identity. Default 0.97.
      --min_seqlen [int]          Cayman minimum aligned length. Default 45.
      --substrate_map [str]       CAZy-family to substrate map (TSV). Omit to skip units.
      --richness_rpkm [num]       RPKM at or above which a family counts as present. Default 1.
      --pcoa_axes [int]           Number of PCoA axes to write. Default 10.
    Preprocessing (fastp, then host removal), compared against the manifest when reusing reads:
      --host_index [str]          REQUIRED. bowtie2 index prefix of the host genome, or "none".
      --trim_front, --trim_front2, --detect_adapter_for_pe, --min_length,
      --quality_threshold, --read_length
    """.stripIndent()
}

include { GET_READS } from '../modules/reads'

process CAYMAN_FETCH_DB {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 2.h * task.attempt }
    // Optional (cayman.build_db): extract one member of the Zenodo zip archives and check its sha256.
    tag "${member}"
    publishDir "${params.data_dir}/${params.pipeline_outdir}/db", mode: params.publish_mode, pattern: '*.{fna.gz,csv}'
    publishDir "${params.data_dir}/${params.pipeline_outdir}/logs", mode: params.publish_mode, pattern: '*.log'

    input:
    tuple val(zip), val(member), val(sha256)

    output:
    path "${file(member).name}", emit: file
    path "fetch_${file(member).name}.log", emit: log

    script:
    def name = file(member).name
    """
    set -o pipefail
    python ${projectDir}/scripts/fetch_zip_member.py ${params.db_record}/${zip} ${member} ${name} ${sha256} \\
        2>&1 | tee fetch_${name}.log
    """

    stub:
    def name = file(member).name
    """
    touch ${name} fetch_${name}.log
    """
}

process CAYMAN_INDEX {
    cpus 1
    memory { 64.GB * task.attempt }
    time   { 12.h * task.attempt }
    // Optional (cayman.build_db). Observed: 15.3 GB peak, 4.9 h for the 13.8 M-gene catalogue.
    tag "${catalogue.simpleName}"
    publishDir "${params.data_dir}/${params.pipeline_outdir}/db", mode: params.publish_mode, pattern: "${params.index_prefix}.*"
    publishDir "${params.data_dir}/${params.pipeline_outdir}/logs", mode: params.publish_mode, pattern: '*.log'

    input:
    path catalogue

    output:
    path "${params.index_prefix}.*", emit: index
    path 'bwa_index.log',                   emit: log

    script:
    """
    set -o pipefail
    bwa index -b 100000000 -p ${params.index_prefix} ${catalogue} 2>&1 | tee bwa_index.log
    """

    stub:
    """
    for e in amb ann bwt pac sa; do touch ${params.index_prefix}.\$e; done
    touch bwa_index.log
    """
}

process CAYMAN_PROFILE {
    cpus { Math.min(12, params.threads as int) }
    memory { 48.GB * task.attempt }
    time   { 12.h * task.attempt }
    // Observed on the 40 ex vivo donors: ~26.5 GB peak (index ~18 GB + counting), 3.5-8 h per library on 12 cpus.
    tag "${sample_id}"
    publishDir "${params.data_dir}/${params.pipeline_outdir}/profiles", mode: params.publish_mode, pattern: '*.{cazy.txt.gz,aln_stats.txt.gz,gene_counts.txt.gz}'
    publishDir "${params.data_dir}/${params.pipeline_outdir}/logs", mode: params.publish_mode, pattern: '*.log'

    input:
    tuple val(sample_id), path(reads)      // filtered reads from GET_READS
    path db_files

    output:
    tuple val(sample_id), path("${sample_id}.cazy.txt.gz"), emit: profile
    path "${sample_id}.{aln_stats,gene_counts}.txt.gz", optional: true,                       emit: extra
    path "${sample_id}.cayman.log",                                                            emit: log

    script:
    """
    set -euo pipefail
    {
    cayman profile ${params.annotation_file} ${params.index_prefix} \
        -1 ${reads[0]} -2 ${reads[1]} --out_prefix ${sample_id} \
        --min_identity ${params.min_identity} --min_seqlen ${params.min_seqlen} \
        --cpus_for_alignment ${task.cpus}
    for f in ${sample_id}.cazy.txt ${sample_id}.aln_stats.txt ${sample_id}.gene_counts.txt; do
        [ -f "\$f" ] && gzip -n "\$f" || true     # -n: no timestamp, so outputs are byte-reproducible
    done
    } 2>&1 | tee ${sample_id}.cayman.log
    """

    stub:
    """
    printf '\\tcombined_raw\\tcombined_rpkm\\ntotal_reads\\t100\\t0\\nfiltered_reads\\t80\\t0\\nGH13\\t10\\t5.0\\n' | gzip -n > ${sample_id}.cazy.txt.gz
    touch ${sample_id}.cayman.log
    """
}

process CAYMAN_MERGE {
    cpus 1
    memory { 8.GB * task.attempt }
    time   { 2.h * task.attempt }
    tag "merge"
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, pattern: '*.tsv'
    publishDir "${params.data_dir}/${params.pipeline_outdir}/logs", mode: params.publish_mode, pattern: '*.log'

    input:
    path profiles, stageAs: 'in/*'
    path fastp_jsons, stageAs: 'in/*'
    path host_stats, stageAs: 'in/*'      // empty when host reads were kept (--host_index=none)

    output:
    path 'cayman_rpkm.tsv', emit: rpkm
    path 'cayman_raw.tsv',  emit: raw
    path 'cayman_qc.tsv',   emit: qc       // per-sample metrics table for QC_GATES
    path 'cayman_merge.log', emit: log

    script:
    """
    set -o pipefail
    python ${projectDir}/scripts/cayman_merge.py --indir in --outdir . 2>&1 | tee cayman_merge.log
    """

    stub:
    """
    printf 'sample_id\\tGH13\\n' > cayman_rpkm.tsv; cp cayman_rpkm.tsv cayman_raw.tsv
    printf 'sample_id\\treads_after_fastp\\treads_passing_filters\\n' > cayman_qc.tsv
    touch cayman_merge.log
    """
}

process CAYMAN_UNITS {
    cpus 1
    memory { 8.GB * task.attempt }
    time   { 2.h * task.attempt }
    tag "units"
    publishDir "${params.data_dir}/${params.pipeline_outdir}", mode: params.publish_mode, pattern: '*.tsv'
    publishDir "${params.data_dir}/${params.pipeline_outdir}/logs", mode: params.publish_mode, pattern: '*.log'

    input:
    path rpkm
    path substrate_map

    output:
    path 'cayman_units.tsv',          emit: units
    path 'cayman_substrate_rpkm.tsv', emit: substrate
    path 'cayman_pcoa*.tsv',          emit: pcoa
    path 'cayman_canberra.tsv',       emit: canberra
    path 'cayman_units.log',          emit: log

    script:
    """
    set -o pipefail
    python ${projectDir}/scripts/cayman_units.py --rpkm ${rpkm} --substrate-map ${substrate_map} \\
        --richness-rpkm ${params.richness_rpkm} --pcoa-axes ${params.pcoa_axes} --outdir . \\
        2>&1 | tee cayman_units.log
    """

    stub:
    """
    touch cayman_units.tsv cayman_substrate_rpkm.tsv cayman_pcoa.tsv cayman_pcoa_variance.tsv cayman_canberra.tsv cayman_units.log
    """
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    GET_READS("cayman.nf")

    if (params.db_dir) {
        // An index that already exists: stage it as-is, no download and no index build.
        log.info "cayman.nf: using the prebuilt database in ${params.db_dir}"
        db = Channel.fromPath("${params.db_dir}/${params.index_prefix}.*", checkIfExists: true)
            .mix(Channel.fromPath("${params.db_dir}/${params.annotation_file}", checkIfExists: true))
            .collect()
    } else {
        // One task per database file. The process emits them on a single channel, so they are told apart
        // by extension: the catalogue is the .fna.gz, the CAZy annotation the .csv.
        CAYMAN_FETCH_DB(Channel.of(
            tuple(params.db_catalogue_zip,  params.db_catalogue_member,  params.db_catalogue_sha256),
            tuple(params.db_annotation_zip, params.db_annotation_member, params.db_annotation_sha256)))
        catalogue  = CAYMAN_FETCH_DB.out.file.filter { it.name.endsWith('.fna.gz') }
        annotation = CAYMAN_FETCH_DB.out.file.filter { it.name.endsWith('.csv') }

        CAYMAN_INDEX(catalogue)
        // mix, not combine: the index files and the annotation are gathered into one staging list, not
        // paired up with each other.
        db = CAYMAN_INDEX.out.index.mix(annotation).collect()
    }
    CAYMAN_PROFILE(GET_READS.out.reads, db)

    // CAYMAN_MERGE also builds the per-sample QC table (reads after filtering), which it reads from the
    // fastp JSONs. Those now come from the preprocessing step rather than from CAYMAN_PROFILE.
    CAYMAN_MERGE(CAYMAN_PROFILE.out.profile.map { id, cazy -> cazy }.collect(),
                 GET_READS.out.fastp_json,
                 GET_READS.out.host_stats)
    // Per-substrate units need the CAZy-family -> substrate map; without it the RPKM tables are still
    // produced and only this last step is skipped, rather than the run failing at the end.
    if (params.substrate_map) {
        CAYMAN_UNITS(CAYMAN_MERGE.out.rpkm, file(params.substrate_map, checkIfExists: true))
    } else {
        log.info "cayman.nf: --substrate_map not given; skipping per-substrate units " +
                 "(build one with scripts/build_cayman_substrate_map.py)"
    }
}
