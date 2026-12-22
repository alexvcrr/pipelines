#!/usr/bin/env nextflow
/*
 * Assembly and gene quantification: preprocessing -> MEGAHIT -> ORFs -> clustering -> mapping/counting
 * -> eggNOG annotation.
 *
 * The other half of the Gibbons Lab metagenomics workflow (see NOTICE), split from its main.nf for the
 * reasons given in kraken/kraken.nf. Nothing here depends on the taxonomic profiling, so the two run
 * independently -- and share preprocessed reads rather than each making their own.
 *
 *   nextflow run gene_quant.nf --data_dir=/path/to/data --eggnog_refs=/path/to/eggnog
 *   nextflow run gene_quant.nf --data_dir=/path/to/data --preprocessed_dir=/path/to/data/preprocessed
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

// ---- assembly, clustering, annotation ------------------------------------------------------------
params.refs = "/proj/gibbons/refs"
params.eggnog_refs = "/proj/gibbons/refs/eggnog"
params.contig_length = 500     // minimum contig length
params.identity = 0.99         // minimum average nucleotide identity for clustering
params.overlap = 0.8           // minimum required overlap between contigs
params.eggnog_extra = "--dbmem"   // loads the eggNOG DB into RAM: faster, needs the memory
params.annotate_chunk = 0      // >0: annotate proteins in parallel chunks of this many sequences
params.megahit_scratch = false // run MEGAHIT on node-local disk instead of the shared filesystem
params.megahit_extra = ""      // extra MEGAHIT arguments; anything here can change the assembly
params.pipeline_outdir = "genes"

params.help = false
def helpMessage() {
    log.info """
    Assembly and gene quantification

      --data_dir [str]            Main data directory (must contain the raw read folder).
      --preprocessed_dir [str]    Reuse reads from here instead of preprocessing again. Must contain
                                  preprocess_manifest.json; checked against the preprocessing params.
      --allow_preprocessing_mismatch
                                  Reuse reads even if that record does not match.
      --single_end [bool]         Input is single-end.
      --threads [int]             Maximum threads for a single process.
      --refs [str]                Folder holding reference databases.
      --eggnog_refs [str]         eggNOG reference directory.
      --contig_length [int]       Minimum contig length. Default 500.
      --identity [double]         Minimum ANI for clustering. Default 0.99.
      --overlap [double]          Minimum overlap for clustering. Default 0.8.
      --annotate_chunk [int]      Annotate proteins in parallel chunks of this size. 0 = one job.
      --megahit_scratch [bool]    Assemble on node-local disk. Needs free space in the node TMPDIR.
      --megahit_extra [str]       Extra MEGAHIT arguments. Can change the assembly.
      --eggnog_extra [str]        Extra emapper.py arguments. Default "--dbmem".
    Preprocessing (fastp, then host removal):
      --host_index [str]          REQUIRED. bowtie2 index prefix of the host genome, or "none".
      --trim_front, --min_length, --quality_threshold, --read_length
    """.stripIndent()
}

include { GET_READS } from '../modules/reads'

process megahit {
    tag "$id"
    // MEGAHIT scales reasonably well with threads, so it gets more than the others
    cpus { Math.min(12, params.threads as int) }
    memory { 64.GB * task.attempt }
    time   { 24.h  * task.attempt }
    // optional: run on node-local disk (MEGAHIT writes a lot of temporary files)
    scratch params.megahit_scratch
    // mode is explicit: Nextflow's default is a symlink into work/, which cleaning work/ would break
    publishDir "${params.data_dir}/assembled", mode: params.publish_mode

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("contigs/${id}.contigs.fa")

    script:
    // MEGAHIT's -m takes bytes when > 1. A fraction (like the old 0.4) is relative to the
    // total RAM of the *node*, not the memory Slurm gave this job, so use 80% of the
    // allocation instead. It grows automatically when a retry asks for more memory.
    def mem = (task.memory.toBytes() * 0.8) as long
    if (params.single_end)
        """
        rm -rf contigs
        megahit -r ${reads} -o contigs -t ${task.cpus} -m ${mem} \
                --min-contig-len ${params.contig_length} --out-prefix ${id} ${params.megahit_extra}
        sed -i -e "s/^>/>${id}_/" contigs/${id}.contigs.fa
        """
    else
        """
        rm -rf contigs
        megahit -1 ${reads[0]} -2 ${reads[1]} -o contigs -t ${task.cpus} -m ${mem} \
                --min-contig-len ${params.contig_length} --out-prefix ${id} ${params.megahit_extra}
        sed -i -e "s/^>/>${id}_/" contigs/${id}.contigs.fa
        """
    stub:
    """
    mkdir -p contigs
    touch contigs/${id}.contigs.fa
    """
}

process find_genes {
    tag "$id"
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 4.h  * task.attempt }
    publishDir "${params.data_dir}/genes", mode: params.publish_mode

    input:
    tuple val(id), path(assembly)

    output:
    tuple val(id), path("${id}.ffn"), path("${id}.faa")

    script:
    """
    if grep -q ">" ${assembly}; then
        prodigal -p meta -i ${assembly} -o ${id}.gff -d ${id}.ffn -a ${id}.faa
    else
        touch ${id}.faa
        touch ${id}.ffn
    fi
    """
    stub:
    """
    touch ${id}.ffn ${id}.faa
    """
}

process cluster_proteins {
    cpus { Math.max(1, (params.threads as int).intdiv(2)) }
    memory { 64.GB * task.attempt }
    time   { 12.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(proteins)

    output:
    tuple path("proteins.faa"), path("proteins_cluster.tsv")

    script:
    // keep MMseqs2 within the memory Slurm gave this job (80% of the request, in GB)
    def mem_gb = Math.max(1, (task.memory.toGiga() * 0.8) as int)
    """
    mmseqs easy-linclust ${proteins} proteins tmp \
        --cov-mode 0 -c ${params.overlap} \
        --min-seq-id ${params.identity} \
        --split-memory-limit ${mem_gb}G --threads ${task.cpus}
    rm -rf proteins_all_seqs.fna tmp
    mv proteins_rep_seq.fasta proteins.faa
    """
    stub:
    """
    touch proteins.faa proteins_cluster.tsv
    """
}

process filter_transcripts {
    cpus 1
    memory { 16.GB * task.attempt }
    time   { 4.h   * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(transcripts)
    path(proteins)

    output:
    path("transcripts.fna.gz")

    script:
    """
    #!/usr/bin/env python

    from Bio import SeqIO
    import os
    import gzip

    os.system("cat ${transcripts} > merged.fna")
    print("Reading transcript indices...")
    transcripts = SeqIO.index("merged.fna", "fasta")
    print("Reading protein indices...")
    proteins_idx = set(SeqIO.index("${proteins}", "fasta"))
    print("Writing filtered transcripts...")

    with gzip.open("transcripts.fna.gz", "wb") as out:
        for i, id in enumerate(proteins_idx, start=1):
            out.write(transcripts.get_raw(id))
            if (i % 100000) == 0:
                print(f"Processed {i} proteins.")
    os.system("rm merged.fna")
    """
    stub:
    """
    touch transcripts.fna.gz
    """
}

process map_and_count {
    tag "$id"
    cpus 2
    memory { 8.GB * task.attempt }
    time   { 4.h  * task.attempt }

    input:
    tuple val(id), path(reads), path(genes), path(proteins)

    output:
    path("${id}.sf")

    script:
    // A salmon failure fails the task. It used to be masked with `|| touch`, which turned any error into
    // an empty quantification that merge_counts then skipped: the sample vanished from gene_counts with
    // the run reporting success. The one legitimate empty case -- an assembly with no predicted genes --
    // is handled explicitly, with a warning and a header-only table.
    def reads_in = params.single_end ? "-r ${reads}" : "-1 ${reads[0]} -2 ${reads[1]}"
    """
    set -euo pipefail
    if [ -s ${genes} ]; then
        salmon index -p ${task.cpus} -t ${genes} -i ${id}_index
        salmon quant --meta -p ${task.cpus} -l A -i ${id}_index ${reads_in} -o ${id}
        mv ${id}/quant.sf ${id}.sf
        rm -rf ${id}_index
    else
        echo "WARNING: ${id} has no predicted genes (empty assembly); writing an empty quantification" >&2
        printf 'Name\\tLength\\tEffectiveLength\\tTPM\\tNumReads\\n' > ${id}.sf
    fi
    """
    stub:
    """
    touch ${id}.sf
    """
}

process merge_counts {
    cpus 1
    memory { 8.GB * task.attempt }
    time   { 2.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(salmon_quants)

    output:
    path("gene_counts.csv.gz")

    script:
    """
    #!/usr/bin/env python

    from sys import stdin
    from os import path
    import pandas as pd
    import gzip

    paths = "${salmon_quants}"
    paths = paths.split(" ")
    nread = 0
    with gzip.open("gene_counts.csv.gz", "ab") as gzf:
        for p in paths:
            sample = path.splitext(path.basename(p))[0]
            print(f"Processing sample {sample}...")
            # No try/except: an unreadable quantification is an error, not a sample to skip silently.
            # A sample with no genes arrives as a header-only table and contributes no rows.
            counts = pd.read_csv(p, sep="\t").query("NumReads > 0.1")
            if counts.empty:
                print(f"WARNING: sample {sample} has no quantified genes")
            nread += 1

            counts.columns = [
                "locus_tag", "length", "effective_length", "tpm", "reads"]
            counts["sample_id"] = sample
            print(f"writing compressed output for sample {sample}...")
            counts.to_csv(gzf, header=(nread==1),
                          index=False)
    """
    stub:
    """
    touch gene_counts.csv.gz
    """
}

process cluster_counts {
    cpus 1
    memory { 16.GB * task.attempt }
    time   { 2.h   * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(gene_counts)
    tuple path(proteins), path(clusters)

    output:
    path("cluster_counts.csv.gz")

    script:
    """
    #!/usr/bin/env python

    import pandas as pd

    counts = pd.read_csv("${gene_counts}")
    clusters = pd.read_csv("${clusters}", sep="\t")
    clusters.columns = ["representative", "contig"]
    clusters.set_index("contig", inplace=True)
    found = counts.locus_tag.isin(clusters.index)
    if (~found).any():
        not_clustered = counts.locus_tag[~found].unique()
        print(
            f"The following {len(not_clustered)} genes were omitted"
            f" because they were only observed once: {', '.join(not_clustered)}"
        )
        counts = counts[found]
    counts["cluster"] = clusters.representative[counts.locus_tag].values
    collapsed = counts.groupby(["sample_id", "cluster"]).agg({"tpm": "sum", "reads": "sum"}).reset_index()
    collapsed.to_csv("cluster_counts.csv.gz", index=False)
    """
    stub:
    """
    touch cluster_counts.csv.gz
    """
}

process annotate {
    tag "${proteins.name}"
    cpus { params.threads as int }
    // --dbmem (the default) loads eggnog.db into RAM: check its size with
    // `ls -lh <eggnog_refs>/eggnog.db` and keep this request comfortably above it.
    // If you run with --eggnog_extra="" you can lower this to ~48 GB.
    memory { 100.GB * task.attempt }
    time   { 48.h  * task.attempt }
    // with --annotate_chunk the merged table is published by merge_annotations instead
    publishDir "${params.data_dir}", mode: "copy", overwrite: true, enabled: ((params.annotate_chunk as int) == 0)

    input:
    path(proteins)

    output:
    path("${proteins.baseName}.emapper.annotations")

    script:
    """
    TMP=\$(mktemp -d -t eggnog_results_XXXXXXXXXX)
    emapper.py -i ${proteins} --output ${proteins.baseName} -m diamond \
        --data_dir ${params.eggnog_refs} --scratch_dir \$TMP --temp_dir /tmp \
        --cpu ${task.cpus} ${params.eggnog_extra}
    rm -rf \$TMP
    """
    stub:
    """
    touch ${proteins.baseName}.emapper.annotations
    """
}

process merge_annotations {
    cpus 1
    memory { 4.GB * task.attempt }
    time   { 1.h  * task.attempt }
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path(annotation_chunks)

    output:
    path("proteins.emapper.annotations")

    // Keep the leading comment block and the #query column header from the first chunk,
    // then append only the data rows from every chunk (dropping the per-chunk ## footers).
    script:
    """
    files=(\$(ls -1 *.emapper.annotations | sort -V))
    awk '/^#query/ {print; exit} {print}' "\${files[0]}" > merged.tmp
    for f in "\${files[@]}"; do
        grep -v '^#' "\$f" >> merged.tmp || true
    done
    mv merged.tmp proteins.emapper.annotations
    """
    stub:
    """
    touch proteins.emapper.annotations
    """
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    GET_READS("gene_quant.nf")
    filtered = GET_READS.out.reads

    megahit(filtered)
    find_genes(megahit.out)

    filtered.combine(find_genes.out, by: 0) | map_and_count
    merge_counts(map_and_count.out.collect())

    find_genes.out.map{ sample -> sample[2] }.collect() | cluster_proteins
    filter_transcripts(
        find_genes.out.map{ sample -> sample[1] }.collect(),
        cluster_proteins.out.map{ sample -> sample[0] })
    cluster_counts(merge_counts.out, cluster_proteins.out)

    proteins_faa = cluster_proteins.out.map{ faa, clusters -> faa }
    if ((params.annotate_chunk as int) > 0) {
        annotate(proteins_faa.splitFasta(by: (params.annotate_chunk as int), file: true))
        merge_annotations(annotate.out.collect())
    } else {
        annotate(proteins_faa)
    }
}
