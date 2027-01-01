#!/usr/bin/env nextflow
/*
 * 16S rRNA amplicon profiling: a Nextflow wrapper around QIIME 2.
 *
 * import -> demux summarize -> DADA2 denoise -> classify-sklearn -> exported TSV tables.
 *
 * Paired-end by default; --single_end=true switches the manifest format, the import type and
 * denoise-paired to denoise-single, as in the other pipelines here.
 *
 * This is a wrapper, not a reimplementation: every step is a documented `qiime` action, so the
 * provenance recorded inside each .qza is QIIME's own and a reviewer can replay any step by hand.
 * It exists because the manual workflow is a sequence of long commands whose parameters -- the
 * truncation lengths, the classifier, whether to trim primers -- have to be chosen per dataset and
 * then recorded somewhere. Here they are params with reasons, and the run leaves a trace.
 *
 * TWO PARAMETERS DECIDE WHETHER THE RESULT MEANS ANYTHING, and neither has a safe default:
 *
 *   --classifier    must be trained on the SAME primer region as the reads. A V4 515F-806R
 *                   classifier applied to a V3-V4 library returns confident nonsense rather than an
 *                   error, so there is no default: the run stops until one is named.
 *
 *   --trunc_len_f / --trunc_len_r
 *                   DADA2 truncates every read to this length and discards anything shorter. Too
 *                   long and low-quality tails break the merge; too short and the mates no longer
 *                   overlap. Take them from the quality profiles in demux-summary.qzv, which the
 *                   summarize step publishes BEFORE denoising, and record the reason.
 *                   With --single_end=true only --trunc_len_f is used, and it is not required to
 *                   leave any overlap -- there is no mate to merge with.
 *
 * Primers: if the submitter already removed them -- common in public deposits, and worth checking
 * rather than assuming by grepping the expected primer in the reads -- leave --trim_left_f/r at 0.
 * Trimming a fixed number of bases off already-trimmed reads silently removes biological sequence,
 * and a cutadapt step with --discard-untrimmed would discard EVERY read.
 *
 * Usage (see README.md for the launcher form):
 *   -- with --data_dir, --classifier, --trunc_len_f and --trunc_len_r
 *   -- quality profiles only, to choose the truncation lengths: add --summarize_only=true
 */
nextflow.enable.dsl = 2

// ---- inputs -------------------------------------------------------------------------------------
params.data_dir = "."
params.raw_data = "fastq"                  // subdirectory of data_dir holding the FASTQ files
params.single_end = false                  // as in the other pipelines here
params.pattern = ""                        // override the layout defaults below
params.publish_mode = "copy"
// Quality profiles only, then stop -- so truncation lengths can be chosen from evidence. A PARAM and
// not a second named workflow reached with `-entry`: Nextflow's strict parser (25.10+) refuses that
// outright ("The `-entry` option is not supported with the strict parser -- use a param to run a
// named workflow from the entry workflow"), so an `-entry` workflow is dead code on 26.x.
params.summarize_only = false

// Default globs, per layout. The paired list is the same three namings modules/reads.nf accepts, so
// a directory laid out for the other pipelines works here unchanged. Selecting with a PAIRED glob
// rather than "*.fastq.gz" also means a directory holding both paired and unpaired files yields only
// the pairs, instead of failing on the strays -- which is the real shape of some deposits.
def read_patterns() {
    if (params.pattern) return [params.pattern]
    return params.single_end
        ? ["*.fastq.gz"]
        : ["*_R{1,2}_001.fastq.gz", "*_{1,2}.fastq.gz", "*_R{1,2}.fastq.gz"]
}

// ---- the two that decide whether the answer means anything ----------------------------------------
params.classifier = ""                     // no default: region mismatch fails silently, not loudly
params.trunc_len_f = -1                    // no default: read it off demux-summary.qzv, per dataset
params.trunc_len_r = -1

// ---- primer handling ------------------------------------------------------------------------------
// 0 means the reads arrive with primers already removed. Verify before trusting it.
params.trim_left_f = 0
params.trim_left_r = 0

// ---- DADA2 quality filtering ------------------------------------------------------------------------
params.max_ee_f = 2.0                      // DADA2 default; raising it admits worse reads
params.max_ee_r = 2.0
params.trunc_q = 2                         // truncate at the first base with quality <= this
params.chimera_method = "consensus"        // DADA2 default
params.min_fold_parent_over_abundance = 1.0

// ---- classification -------------------------------------------------------------------------------
params.confidence = 0.7                    // classify-sklearn default; below it the label stays higher-rank
params.read_orientation = "auto"

def required(name, value, why) {
    // null counts. params.conda_env defaults to null in the repo-root nextflow.config, not to "", so a
    // check written only against ""/-1 silently passed for it -- an assertion that could not fail.
    if (value == null || value == "" || value == -1) {
        error "--${name} is required and has no default. ${why}"
    }
}

process manifest {
    tag "manifest"
    label 'process_single'
    publishDir "${params.data_dir}/qiime", mode: params.publish_mode

    input:
    path reads

    output:
    path "manifest.tsv", emit: manifest

    script:
    if (params.single_end)
    """
    #!/usr/bin/env python3
    # QIIME's manifest format wants ABSOLUTE paths. Inside a Nextflow task the staged files are
    # symlinks in the work directory, so realpath is what reaches the actual FASTQ.
    import os, re, sys

    samples = {}
    for f in sorted(os.listdir(".")):
        if not re.search(r"\\.f(ast)?q(\\.gz)?\$", f):
            continue
        s = re.sub(r"\\.f(ast)?q(\\.gz)?\$", "", f)
        # A single-end run of a paired deposit would otherwise name the sample "X_1".
        s = re.sub(r"_(R)?1\$", "", s)
        if s in samples:
            raise SystemExit(
                "Two files both map to sample id '" + s + "': " + samples[s] + " and " +
                os.path.realpath(f) + ". Refusing to guess which one is meant; narrow --pattern."
            )
        samples[s] = os.path.realpath(f)

    if not samples:
        raise SystemExit("No FASTQ files matched. Check --raw_data and --pattern.")

    with open("manifest.tsv", "w") as out:
        out.write("sample-id\\tabsolute-filepath\\n")
        for s in sorted(samples):
            out.write(s + "\\t" + samples[s] + "\\n")
    print("wrote manifest for " + str(len(samples)) + " single-end samples")
    """
    else
    """
    #!/usr/bin/env python3
    # QIIME's manifest format wants ABSOLUTE paths. Inside a Nextflow task the staged files are
    # symlinks in the work directory, so realpath is what reaches the actual FASTQ.
    import os, re, collections, sys

    pairs = collections.defaultdict(dict)
    for f in sorted(os.listdir(".")):
        if not re.search(r"\\.f(ast)?q(\\.gz)?\$", f):
            continue
        m = re.match(r"(.+?)_(?:R)?([12])[_.]", f)
        if not m:
            print("WARNING: cannot parse mate from " + f + "; skipped", file=sys.stderr)
            continue
        pairs[m.group(1)][m.group(2)] = os.path.realpath(f)

    incomplete = [s for s, v in pairs.items() if set(v) != {"1", "2"}]
    if incomplete:
        raise SystemExit(
            "These samples do not have both mates: " + str(incomplete) + ". QIIME's import would "
            "drop a half-paired sample silently, so the run stops here instead. Pass "
            "--single_end=true to treat these as single-end reads deliberately."
        )
    if not pairs:
        raise SystemExit("No FASTQ files matched. Check --raw_data and --pattern.")

    with open("manifest.tsv", "w") as out:
        out.write("sample-id\\tforward-absolute-filepath\\treverse-absolute-filepath\\n")
        for s in sorted(pairs):
            out.write(s + "\\t" + pairs[s]["1"] + "\\t" + pairs[s]["2"] + "\\n")
    print("wrote manifest for " + str(len(pairs)) + " paired samples")
    """

    stub:
    if (params.single_end)
    """
    printf 'sample-id\\tabsolute-filepath\\n' > manifest.tsv
    printf 'STUB1\\t/tmp/STUB1.fastq.gz\\n' >> manifest.tsv
    """
    else
    """
    printf 'sample-id\\tforward-absolute-filepath\\treverse-absolute-filepath\\n' > manifest.tsv
    printf 'STUB1\\t/tmp/STUB1_R1.fastq.gz\\t/tmp/STUB1_R2.fastq.gz\\n' >> manifest.tsv
    """
}

process import_reads {
    tag "import"
    label 'process_low'
    publishDir "${params.data_dir}/qiime", mode: params.publish_mode

    input:
    path manifest

    output:
    path "demux.qza", emit: demux

    script:
    def seq_type = params.single_end ? 'SampleData[SequencesWithQuality]'
                                     : 'SampleData[PairedEndSequencesWithQuality]'
    def seq_fmt  = params.single_end ? 'SingleEndFastqManifestPhred33V2'
                                     : 'PairedEndFastqManifestPhred33V2'
    """
    qiime tools import \\
        --type '${seq_type}' \\
        --input-path ${manifest} \\
        --input-format ${seq_fmt} \\
        --output-path demux.qza
    """

    stub:
    """
    touch demux.qza
    """
}

process summarize {
    tag "summarize"
    label 'process_low'
    publishDir "${params.data_dir}/qiime", mode: "copy", overwrite: true

    input:
    path demux

    output:
    path "demux-summary.qzv", emit: summary

    script:
    """
    # Published BEFORE denoising on purpose: its per-base quality plots are where the
    # --trunc_len_f/r values come from.
    qiime demux summarize --i-data ${demux} --o-visualization demux-summary.qzv
    """

    stub:
    """
    touch demux-summary.qzv
    """
}

process denoise {
    tag "dada2"
    label 'process_high'
    publishDir "${params.data_dir}/qiime", mode: params.publish_mode

    input:
    path demux

    output:
    path "table.qza", emit: table
    path "rep-seqs.qza", emit: rep_seqs
    path "denoising-stats.qza", emit: stats
    // QIIME 2 2026.1 added base-transition-stats and made it MANDATORY on both denoise-single and
    // denoise-paired: omitting it fails with "Missing option '--o-base-transition-stats'". It did
    // not exist in 2024.5. A stub run cannot catch this -- stubs touch files and never invoke qiime
    // -- so it only appeared on the first real run (job 19533, process denoise).
    path "base-transition-stats.qza", emit: base_transition_stats

    script:
    if (params.single_end)
    """
    # denoise-single, not denoise-paired: the flags are singular too (--p-trunc-len, --p-max-ee),
    # and there is no merge step, so "merged" never appears in the stats.
    qiime dada2 denoise-single \\
        --i-demultiplexed-seqs ${demux} \\
        --p-trim-left ${params.trim_left_f} \\
        --p-trunc-len ${params.trunc_len_f} \\
        --p-max-ee ${params.max_ee_f} \\
        --p-trunc-q ${params.trunc_q} \\
        --p-chimera-method ${params.chimera_method} \\
        --p-min-fold-parent-over-abundance ${params.min_fold_parent_over_abundance} \\
        --p-n-threads ${task.cpus} \\
        --o-table table.qza \\
        --o-representative-sequences rep-seqs.qza \\
        --o-denoising-stats denoising-stats.qza \\
        --o-base-transition-stats base-transition-stats.qza \\
        --verbose
    """
    else
    """
    qiime dada2 denoise-paired \\
        --i-demultiplexed-seqs ${demux} \\
        --p-trim-left-f ${params.trim_left_f} \\
        --p-trim-left-r ${params.trim_left_r} \\
        --p-trunc-len-f ${params.trunc_len_f} \\
        --p-trunc-len-r ${params.trunc_len_r} \\
        --p-max-ee-f ${params.max_ee_f} \\
        --p-max-ee-r ${params.max_ee_r} \\
        --p-trunc-q ${params.trunc_q} \\
        --p-chimera-method ${params.chimera_method} \\
        --p-min-fold-parent-over-abundance ${params.min_fold_parent_over_abundance} \\
        --p-n-threads ${task.cpus} \\
        --o-table table.qza \\
        --o-representative-sequences rep-seqs.qza \\
        --o-denoising-stats denoising-stats.qza \\
        --o-base-transition-stats base-transition-stats.qza \\
        --verbose
    """

    stub:
    """
    touch table.qza rep-seqs.qza denoising-stats.qza base-transition-stats.qza
    """
}

process classify {
    tag "classify"
    // NOT process_high: classify-sklearn holds one copy of the classifier per job, so more
    // cpus multiplies memory and buys nothing. See withLabel: process_classify for the
    // measured cpus/memory table that decided this.
    label 'process_classify'
    publishDir "${params.data_dir}/qiime", mode: params.publish_mode

    input:
    path rep_seqs
    path classifier

    output:
    path "taxonomy.qza", emit: taxonomy

    script:
    """
    qiime feature-classifier classify-sklearn \\
        --i-classifier ${classifier} \\
        --i-reads ${rep_seqs} \\
        --p-confidence ${params.confidence} \\
        --p-read-orientation ${params.read_orientation} \\
        --p-n-jobs ${task.cpus} \\
        --o-classification taxonomy.qza
    """

    stub:
    """
    touch taxonomy.qza
    """
}

process export_tables {
    tag "export"
    label 'process_low'
    publishDir "${params.data_dir}", mode: "copy", overwrite: true

    input:
    path table
    path taxonomy
    path stats

    output:
    path "16S/feature_table.tsv", emit: feature_table
    path "16S/taxonomy.tsv", emit: taxonomy_tsv
    path "16S/denoising_stats.tsv", emit: stats_tsv

    script:
    """
    mkdir -p 16S exp_table exp_tax exp_stats
    qiime tools export --input-path ${table}    --output-path exp_table
    qiime tools export --input-path ${taxonomy} --output-path exp_tax
    qiime tools export --input-path ${stats}    --output-path exp_stats
    biom convert -i exp_table/feature-table.biom -o 16S/feature_table.tsv --to-tsv
    cp exp_tax/taxonomy.tsv exp_stats/stats.tsv 16S/ 2>/dev/null || true
    mv 16S/stats.tsv 16S/denoising_stats.tsv

    # Read retention is the number that says whether the run is usable at all, so it goes to the
    # log rather than only into a file nobody opens.
    echo "---- DADA2 read retention ----"
    head -n 3 16S/denoising_stats.tsv
    """

    stub:
    """
    mkdir -p 16S
    printf '# Constructed from biom file\\n#OTU ID\\tSTUB1\\n' > 16S/feature_table.tsv
    printf 'Feature ID\\tTaxon\\tConfidence\\n' > 16S/taxonomy.tsv
    # denoise-single produces no "merged" column, because nothing is merged.
    printf 'sample-id\\tinput\\tfiltered\\tdenoised\\t${params.single_end ? "" : "merged\\\\t"}non-chimeric\\n' > 16S/denoising_stats.tsv
    """
}

workflow {
    // The env is never implicit: a pipeline that silently falls back to whatever is on PATH produces
    // results nobody can attribute to a version. Stub runs execute no tool, so they are exempt.
    if (!workflow.stubRun) {
        required("conda_env", params.conda_env,
                 "Every run states its environment, so results can be tied to one. " +
                 "Pass --conda_env=/path/to/env, or -e to run_nextflow_slurm.sh.")

        // It must be a PATH to an existing env, not a name. Nextflow's `conda` directive treats a
        // bare name as a package SPEC and tries to BUILD an env from it, which is both wrong and
        // slow: `--conda_env qiime2` got as far as
        //     conda create --yes --quiet --prefix work/conda/env-6244994c...  -> conda: not found
        // i.e. it was about to solve a brand-new environment rather than use the tested one. The
        // name-vs-path distinction is invisible until that moment, so assert it here.
        def envPath = file(params.conda_env as String)
        if (!envPath.exists() || !envPath.isDirectory()) {
            error "--conda_env must be the PATH to an existing conda environment, not a name: " +
                  "'${params.conda_env}' is not a directory. Nextflow would treat a bare name as a " +
                  "package spec and build a new env from it. Use e.g. " +
                  "--conda_env=\$(conda info --base)/envs/qiime2 (find it with `conda env list`)."
        }
        if (!file("${envPath}/bin").exists()) {
            error "--conda_env='${params.conda_env}' is a directory but has no bin/: it does not " +
                  "look like a conda environment prefix."
        }
    }

    if (!params.summarize_only) {
        required("classifier", params.classifier,
                 "It must be trained on the same primer region as these reads, and under the same " +
                 "QIIME 2 release -- classify-sklearn hard-fails on a scikit-learn version mismatch, " +
                 "and a mismatched primer region returns confident wrong labels instead of failing.")
        required("trunc_len_f", params.trunc_len_f,
                 "Read it off demux-summary.qzv -- run with --summarize_only=true first if you do not have it.")
        if (!params.single_end) {
            required("trunc_len_r", params.trunc_len_r,
                     "Read it off demux-summary.qzv -- run with --summarize_only=true first if you do not have it.")
        }
    }

    // No checkIfExists here: with a LIST of patterns it demands that EVERY one match, so a
    // directory using just one of the three paired namings would fail. ifEmpty checks what actually
    // matters -- that something was found -- and says where it looked.
    reads = Channel.fromPath(read_patterns().collect { "${params.data_dir}/${params.raw_data}/${it}" })
                .ifEmpty { error "No FASTQ files found in ${params.data_dir}/${params.raw_data} " +
                                 "matching ${read_patterns()}. For single-end reads pass " +
                                 "--single_end=true, or set --pattern explicitly." }
                .collect()

    manifest(reads)
    import_reads(manifest.out.manifest)
    summarize(import_reads.out.demux)

    // Everything past the quality profiles. Skipped wholesale by --summarize_only, which is how the
    // truncation lengths get chosen before anything is committed to a denoising run.
    if (!params.summarize_only) {
        classifier = Channel.fromPath(params.classifier, checkIfExists: true)
        denoise(import_reads.out.demux)
        classify(denoise.out.rep_seqs, classifier)
        export_tables(denoise.out.table, classify.out.taxonomy, denoise.out.stats)
    }
}
