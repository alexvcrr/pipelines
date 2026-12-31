# 16S rRNA amplicon profiling (QIIME 2 wrapper)

A Nextflow wrapper around the standard QIIME 2 amplicon workflow, for paired-end Illumina 16S data.

**Feasible data**

- paired-end 16S amplicon reads, one pair of FASTQ files per sample
- a classifier trained on the *same primer region* as the reads
- enough depth to denoise; DADA2's retention table is published so you can check rather than assume

## Steps

1. **manifest** — pairs the FASTQ files by name and writes QIIME's absolute-path manifest. Stops if
   any sample is missing a mate, because QIIME's import drops half-paired samples silently.
2. **import** — `qiime tools import`, `PairedEndFastqManifestPhred33V2`.
3. **summarize** — `qiime demux summarize`. Published *before* denoising: its per-base quality plots
   are where the truncation lengths come from.
4. **denoise** — `qiime dada2 denoise-paired` → feature table, representative sequences, and the
   denoising stats.
5. **classify** — `qiime feature-classifier classify-sklearn`.
6. **export** — feature table, taxonomy and denoising stats as TSV, under `<data_dir>/16S/`.

Every step is a documented `qiime` action rather than a reimplementation, so the provenance inside
each `.qza` is QIIME's own and any step can be replayed by hand.

## The two parameters that decide whether the result means anything

Neither has a default. The run stops until both are given, on purpose.

**`--classifier`** must be trained on the same primer region as the reads. A V4 515F–806R classifier
applied to a V3–V4 library returns *confident wrong labels*, not an error — which is the worst
failure mode available, because nothing in the output looks wrong. Check the region before choosing.
`qiime feature-classifier extract-reads` + `fit-classifier-naive-bayes` builds a region-matched one
from any reference if no existing artifact fits.

**`--trunc_len_f` / `--trunc_len_r`** truncate every read and discard anything shorter. Too long and
low-quality tails break the merge; too short and the mates stop overlapping. Get the quality profiles
first:

```
--summarize_only=true            # import + demux summarize, nothing else
```

then read `qiime/demux-summary.qzv` and pass the values with the reason recorded.

## Getting a classifier

Classifier artifacts are **not in this repo** and should not be: they run from tens to hundreds of MB
(the one this pipeline was developed against is 26 MB compressed and 2.2 GB unpacked). Get one, or
build one.

**Pre-trained.** QIIME 2 publishes classifiers for common regions on its data-resources page:
<https://resources.qiime2.org> (linked from <https://docs.qiime2.org> → Data resources). Match the
QIIME 2 release as well as the region — a classifier pickled by a different scikit-learn than the one
doing the classifying will either refuse to load or warn and behave unpredictably.

**Build one for your region**, which is the only option if your primers are unusual:

```
qiime feature-classifier extract-reads \
    --i-sequences ref-seqs.qza --p-f-primer <FWD> --p-r-primer <REV> \
    --o-reads ref-seqs-region.qza
qiime feature-classifier fit-classifier-naive-bayes \
    --i-reference-reads ref-seqs-region.qza \
    --i-reference-taxonomy ref-tax.qza --o-classifier classifier.qza
```

RESCRIPt (<https://github.com/bokulich-lab/RESCRIPt>) fetches and curates the reference set first;
`rescript get-ncbi-data --p-query '33175[BioProject] OR 33317[BioProject]'` pulls the NCBI RefSeq
Targeted Loci 16S set, and SILVA and GTDB have their own documented routes.

**Check what you already have.** A `.qza` is a zip, and its provenance records the primers it was
built with — so the region can be read off an artifact rather than guessed from its filename, which
is worth doing before trusting either:

```
unzip -p classifier.qza '*/provenance/artifacts/*/action/action.yaml' | grep -E 'f_primer|r_primer'
```

If that prints nothing, check `*/provenance/action/action.yaml` for the top-level action and follow
its `inputs:` uuids. Filenames lie; provenance does not.

## Primers

`--trim_left_f` / `--trim_left_r` default to **0**, meaning the reads arrive with primers already
removed. Verify rather than assume — grep the expected primer in the raw reads:

```
zcat sample_R1.fastq.gz | head -4000 | awk 'NR%4==2' | grep -c 'GTG[CT]CAGC[AC]GCCGCGGTAA'
```

Public deposits are often pre-trimmed. Two traps follow from that:

- trimming a fixed number of 5′ bases off already-trimmed reads **removes biological sequence**;
- a `cutadapt` step with `--discard-untrimmed` would discard **every read**, since there is no
  primer to find. If your SOP mandates that step, it has to be skipped here deliberately, with the
  reason recorded.

## Parameters

| param | default | why |
|---|---|---|
| `--data_dir` | `.` | root for inputs and published outputs |
| `--raw_data` | `fastq` | subdirectory holding the FASTQ files |
| `--pattern` | `*_R{1,2}*.fastq.gz` | glob for read pairs |
| `--classifier` | *(none)* | region-matched classifier; required |
| `--trunc_len_f` / `--trunc_len_r` | *(none)* | from `demux-summary.qzv`; required |
| `--trim_left_f` / `--trim_left_r` | `0` | 0 = primers already removed |
| `--max_ee_f` / `--max_ee_r` | `2.0` | DADA2 default; raising it admits worse reads |
| `--trunc_q` | `2` | truncate at first base with quality ≤ this |
| `--chimera_method` | `consensus` | DADA2 default |
| `--confidence` | `0.7` | `classify-sklearn` default; below it the label stays at a higher rank |
| `--read_orientation` | `auto` | let the classifier detect orientation |
| `--publish_mode` | `copy` | as elsewhere in this repo |

## Running

Local:

```
-- amplicon_16s/amplicon_16s.nf --data_dir=/path/to/data \
     --classifier=/path/to/classifier.qza --trunc_len_f=240 --trunc_len_r=200
```

On Slurm, via the repo launcher:

```
sbatch -p <queue> run_nextflow_slurm.sh -s amplicon_16s/amplicon_16s.nf \
    -e /path/to/qiime2-amplicon -q <queue> \
    -- --data_dir=/path/to/data --classifier=/path/to/classifier.qza \
       --trunc_len_f=240 --trunc_len_r=200 --max_jobs=8
```

### Single-end reads

Paired-end is the default. `--single_end=true` switches the manifest format
(`SingleEndFastqManifestPhred33V2`), the import type (`SampleData[SequencesWithQuality]`) and
`denoise-paired` to `denoise-single` — the same flag the other pipelines in this repo use. Add
`--single_end=true --trunc_len_f=150` and drop `--trunc_len_r`.

`--trunc_len_r` is not required in that mode and is ignored: there is no mate to overlap with, so
`--trunc_len_f` can be chosen purely on read quality. The denoising stats also have no `merged`
column, because nothing is merged — worth knowing if anything downstream parses that table.

File discovery differs by layout. Paired mode looks for the three namings `modules/reads.nf` accepts
(`*_R{1,2}_001.fastq.gz`, `*_{1,2}.fastq.gz`, `*_R{1,2}.fastq.gz`), so a directory holding both
paired and unpaired files yields only the pairs. Single-end mode takes `*.fastq.gz`, which in such a
directory would pick up the mates as separate samples — set `--pattern` to narrow it. Either way, a
sample missing a mate stops a paired run rather than being dropped silently by QIIME's import.

`-e` is the conda environment holding QIIME 2; this repo supplies it to every process through
`process.conda` in the root `nextflow.config`, so no per-process `conda` directive is needed (same
as the other pipelines here).

Create it from [`environments/qiime2.yml`](../environments/qiime2.yml), which is pinned to QIIME 2
2024.5 and carries only the plugins this pipeline reaches, plus Nextflow so the environment is
self-sufficient:

```
conda env create -p /path/to/envs/qiime2 -f environments/qiime2.yml
```

See [environments/README.md](../environments/README.md#qiime2yml) for what was left out and why, and
for the official full distribution to fall back to if the subset will not solve. The commands used
are `qiime tools`, `qiime demux`, `qiime dada2`, `qiime feature-classifier` and `biom`.

## Outputs

```
<data_dir>/qiime/manifest.tsv            paths QIIME imported, for the record
<data_dir>/qiime/demux.qza               imported reads
<data_dir>/qiime/demux-summary.qzv       quality profiles -> truncation lengths
<data_dir>/qiime/table.qza               feature table
<data_dir>/qiime/rep-seqs.qza            representative sequences
<data_dir>/qiime/denoising-stats.qza     DADA2 retention
<data_dir>/qiime/taxonomy.qza            classification
<data_dir>/16S/feature_table.tsv         exported table
<data_dir>/16S/taxonomy.tsv              exported taxonomy
<data_dir>/16S/denoising_stats.tsv       exported retention -- report these numbers
```

## Reporting

Report read retention per step from `denoising_stats.tsv` alongside any result, not just the final
table: a feature table says nothing about how much of the data survived to produce it. The pipeline
also echoes the retention header into the run log for the same reason.
