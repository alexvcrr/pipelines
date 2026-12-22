#!/usr/bin/env nextflow
/*
 * Taxonomic profiling: preprocessing -> Kraken2 -> Bracken -> merged abundance tables -> MultiQC.
 *
 * One half of the Gibbons Lab metagenomics workflow (see NOTICE). It was split from that single main.nf
 * because taxonomic profiling and assembly-based gene quantification are separate analyses that happen to
 * share preprocessing: they have very different resource profiles (this pipeline memory-maps a ~95 GB
 * Kraken2 index and is I/O-bound; the assembly and annotation steps are long and memory-hungry), and you
 * usually want to re-run one without the other.
 *
 * Reads can be reused across pipelines -- see --preprocessed_dir and environments/README.md.
 *
 *   nextflow run kraken.nf --data_dir=/path/to/data --kraken2_db=/path/to/db
 *   nextflow run kraken.nf --data_dir=/path/to/data --preprocessed_dir=/path/to/data/preprocessed
 *   sbatch -p <queue> run_nextflow_slurm.sh -s kraken/kraken.nf -e /path/to/metagenomics_env -q <queue> \
 *          -- --data_dir=/path/to/data --max_jobs=4
 */
nextflow.enable.dsl = 2

// ---- inputs -------------------------------------------------------------------------------------
params.data_dir = "."
params.raw_data = "fastq"
params.single_end = false
params.threads = 12
params.publish_mode = "copy"

// Reuse reads another run already preprocessed, instead of preprocessing again. The directory must hold
// preprocess_manifest.json, written by modules/preprocess.nf; the run stops if the recorded preprocessing
// does not match the parameters below (bin/check_preprocessing.py).
params.preprocessed_dir = ""
params.allow_preprocessing_mismatch = false
params.requires_performed = ""        // comma-separated steps this pipeline needs, e.g. "host_depletion"

// ---- preprocessing (must match, or be waived, when reusing reads) -------------------------------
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
// Host removal, part of the shared preprocessing (modules/preprocess.nf). host_index must match too.
params.host_index = ""                 // REQUIRED: bowtie2 index prefix of the host genome, or "none"
params.host_index_sha256 = ""          // optional pin: digest of the index files, as the manifest records it
params.host_bowtie2_opts = "--very-sensitive-local"  // best all-round in Forbes et al. 2025, PMID 41197619
params.publish_host_reads = true       // keep host reads in <data_dir>/preprocessed/host
params.min_microbial_fragments = 1000000  // flag (not drop) samples with fewer microbial pairs (lab SOP)
params.flag_host_fraction = 0.9        // flag (not drop) samples above this host fraction (lab SOP)
params.force_preprocess = false

// ---- Kraken2 / Bracken --------------------------------------------------------------------------
// UHGG v2.0.1: a human-gut genome catalogue including MAGs, so it covers gut species that have no
// isolate genome in RefSeq. Names and taxids follow GTDB, NOT NCBI -- see kraken/README.md.
params.kraken2_db = "/proj/gibbons/refs/kraken2_db_uhgg_v2.0.1"
params.confidence = 0.3        // Kraken2 confidence threshold
params.threshold = 10          // smallest abundance threshold used by Bracken
params.ranks = "D,P,G,S"       // taxonomic levels to produce tables for
params.pipeline_outdir = "taxonomy"

params.help = false
def helpMessage() {
    log.info """
    Taxonomic profiling (Kraken2 + Bracken)

      --data_dir [str]            Main data directory (must contain the raw read folder).
      --raw_data [str]            Folder of raw FASTQs inside --data_dir. Default "fastq".
      --preprocessed_dir [str]    Reuse reads from here instead of preprocessing again. Must contain
                                  preprocess_manifest.json; checked against the preprocessing params.
      --allow_preprocessing_mismatch
                                  Reuse reads even if that record does not match. The mismatch is
                                  reported and written to used_preprocessing.json.
      --single_end [bool]         Input is single-end.
      --threads [int]             Maximum threads for a single process.
      --kraken2_db [str]          Kraken2 database directory.
      --confidence [double]       Kraken2 confidence threshold. Default 0.3.
      --threshold [int]           Bracken read threshold. Default 10.
      --ranks [str]               Levels to summarise. Default "D,P,G,S".
    Preprocessing (fastp, then host removal):
      --host_index [str]          REQUIRED. bowtie2 index prefix of the host genome, or "none".
      --trim_front, --min_length, --quality_threshold, --read_length
    """.stripIndent()
}

include { GET_READS } from '../modules/reads'

process kraken {
    tag "$id"
    cpus { Math.min(8, params.threads as int) }
    // Starting guess: should be a bit above the size of the Kraken2 database (hash.k2d).
    // Check with: du -sh <kraken2_db>/hash.k2d
    memory { 100.GB * task.attempt }
    time   { 6.h    * task.attempt }
    // mode is explicit: Nextflow's default is a symlink into work/, which cleaning work/ would break
    publishDir "${params.data_dir}/kraken2", mode: params.publish_mode

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}.k2"), path("${id}.tsv")

    script:
    if (params.single_end)
        """
        kraken2 --db ${params.kraken2_db} \
            --confidence ${params.confidence} \
            --threads ${task.cpus} --gzip-compressed --output ${id}.k2 \
            --memory-mapping --report ${id}.tsv ${reads}
        """

    else
        """
        kraken2 --db ${params.kraken2_db} --paired \
            --confidence ${params.confidence} \
            --threads ${task.cpus} --gzip-compressed --output ${id}.k2 \
            --memory-mapping --report ${id}.tsv  ${reads[0]} ${reads[1]}
        """
    stub:
    """
    touch ${id}.k2 ${id}.tsv
    """
}

process count_taxa {
    tag "${id}_${lev}"
    // Bracken and kreport2mpa.py are single-threaded, so only 1 cpu is requested
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h  * task.attempt }

    input:
    tuple val(id), path(kraken), path(report), val(lev)

    output:
    tuple val(id), val(lev), path("${lev}/${id}.b2"), path("${lev}/${id}_bracken_mpa.tsv")

    script:
    """
    mkdir -p ${lev} && \
        sed 's/\\tR1\\t/\\tD\\t/g' ${report} > ${lev}/${report} && \
        bracken -d ${params.kraken2_db} -i ${lev}/${report} \
        -l ${lev} -o ${lev}/${id}.b2 -r ${params.read_length} \
        -t ${params.threshold} -w ${lev}/${id}_bracken.tsv && \
        kreport2mpa.py -r ${lev}/${id}_bracken.tsv -o ${lev}/${id}_bracken_mpa.tsv \
        --no-intermediate-ranks
    """
    stub:
    """
    mkdir -p ${lev}
    touch ${lev}/${id}.b2 ${lev}/${id}_bracken_mpa.tsv
    """
}

process merge_taxonomy {
    tag "$lev"
    cpus 1
    memory { 8.GB * task.attempt }
    time   { 1.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    tuple val(lev), path(reports)

    output:
    path("${lev}_counts.csv")

    script:
    """
    #!/usr/bin/env python

    from sys import stdin
    from os import path
    import pandas as pd
    import re

    ranks = pd.Series({
        "d": "domain",
        "k": "kingdom",
        "p": "phylum",
        "c": "class",
        "o": "order",
        "f": "family",
        "g": "genus",
        "s": "species"
    })

    def str_to_taxa(taxon):
        # Labels are "<rank letter>__<name>", e.g. g__Bacteroides. Partition on the double underscore:
        # splitting on a single one leaves the name as "_Bacteroides".
        taxa = {}
        for t in taxon.split("|"):
            rank, _, name = t.partition("__")
            taxa[ranks[rank]] = name
        return pd.Series(taxa)

    read = []
    lev = "${lev}"
    input = "${reports.join(",")}"
    paths = input.split(",")

    for p in paths:
        print(f"processing {p}...")
        id = re.findall("(.+)_bracken_mpa.tsv", p)[0]
        try:
            counts = pd.read_csv(p, sep="\t", header=None)
        except pd.errors.EmptyDataError:
            continue
        counts = counts[counts.iloc[:, 0].str.contains(
            str("d" if lev == "D" else lev).lower() + "_")]
        taxa = counts.iloc[:, 0].apply(str_to_taxa)
        taxa["reads"] = counts.iloc[:, 1]
        taxa["sample"] = id
        read.append(taxa.dropna())
    pd.concat(read, sort=False).to_csv("%s_counts.csv" % lev, index=False)
    """
    stub:
    """
    touch ${lev}_counts.csv
    """
}

process multiqc {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    // the fastp JSON files and Kraken2 reports are passed in as real inputs instead of
    // scanning the publish directories, so MultiQC only sees files from this run
    path(fastp_jsons)
    path(kraken_reports)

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
    if (params.help) {
        helpMessage()
        exit 0
    }

    levels = Channel.of(params.ranks.split(","))
    GET_READS("kraken.nf")

    kraken(GET_READS.out.reads)
    count_taxa(kraken.out.combine(levels))
    count_taxa.out.map{ s -> tuple(s[1], s[3]) }
        .groupTuple()
        .set{ merge_groups }
    merge_taxonomy(merge_groups)

    multiqc(
        GET_READS.out.fastp_json,
        kraken.out.map { id, k2, report -> report }.collect()
    )
}
