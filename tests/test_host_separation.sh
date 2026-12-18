#!/usr/bin/env bash
# Known-answer test for host separation: runs preprocess.nf FOR REAL (fastp, bowtie2, samtools) on a few
# hundred synthetic read pairs whose origin is known, and checks every count it reports.
#
# The stub test cannot do this: host_deplete's stub writes made-up numbers, so the samtools flag logic
# that decides which pair is host and which is microbial is only exercised here. It covers both layouts,
# the pair rule (a pair with one host mate is host), the per-sequence table, the manifest, and the reuse
# check against that manifest.
#
#   bash tests/test_host_separation.sh      # about a minute; needs fastp, bowtie2, samtools on PATH
#
# Expected counts are derived in tests/host_test_data.py.

set -uo pipefail
cd "$(dirname "$0")/.."
REPO="$PWD"
WORK="$(mktemp -d -t host_sep_XXXXXX)"
trap 'rm -rf "$WORK"' EXIT
fail=0

check() {
    local label=$1 expected=$2 actual=$3
    if [[ "$expected" == "$actual" ]]; then
        printf '  ok    %s\n' "$label"
    else
        printf '  FAIL  %s\n        expected: %s\n        actual:   %s\n' "$label" "$expected" "$actual"
        fail=1
    fi
}
nreads() { echo $(( $(gzip -dc "$1" | wc -l) / 4 )); }
col() {  # col FILE SAMPLE COLUMN -> value from a TSV with a sample_id column
    python3 -c "import pandas as pd,sys; t=pd.read_csv(sys.argv[1],sep='\t',dtype=str).set_index('sample_id'); print(t.loc[sys.argv[2],sys.argv[3]])" "$@"
}

python3 tests/host_test_data.py "$WORK/data"
mkdir -p "$WORK/idx"
bowtie2-build -q "$WORK/data/host.fa" "$WORK/idx/host" >/dev/null

run() {  # run DATA_DIR [extra args]
    local d=$1; shift
    (cd "$d" && nextflow run "$REPO/preprocess/preprocess.nf" --data_dir="$d" --threads=2 \
        --host_index="$WORK/idx/host" --min_microbial_fragments=610 "$@" > nf.log 2>&1) \
        || { echo "  FAIL  nextflow run failed; last lines:"; tail -n 20 "$d/nf.log" | sed 's/^/        /'; return 1; }
}

echo "paired-end"
PE="$WORK/pe"; mkdir -p "$PE"; cp -r "$WORK/data/fastq" "$PE/fastq"
if run "$PE"; then
    P="$PE/preprocessed"; S="$P/host_summary.tsv"
    check "microbial R1 reads"            600 "$(nreads "$P/mix_filtered_R1.fastq.gz")"
    check "microbial R2 reads"            600 "$(nreads "$P/mix_filtered_R2.fastq.gz")"
    check "host R1 reads"                 260 "$(nreads "$P/host/mix_host_R1.fastq.gz")"
    check "only mic_ reads kept"          600 "$(gzip -dc "$P/mix_filtered_R1.fastq.gz" | awk 'NR%4==1' | grep -c '^@mic_')"
    check "no mic_ read in host set"      0   "$(gzip -dc "$P/host/mix_host_R1.fastq.gz" | awk 'NR%4==1' | grep -c '^@mic_')"
    check "mates stay paired"             "$(gzip -dc "$P/mix_filtered_R1.fastq.gz" | awk 'NR%4==1' | md5sum)" \
                                          "$(gzip -dc "$P/mix_filtered_R2.fastq.gz" | awk 'NR%4==1' | md5sum)"
    check "fragments_in"                  860 "$(col "$S" mix fragments_in)"
    check "host_fragments"                260 "$(col "$S" mix host_fragments)"
    check "microbial_fragments"           600 "$(col "$S" mix microbial_fragments)"
    check "host_both_mates"               200 "$(col "$S" mix host_both_mates)"
    check "host_fraction"                 "$(python3 -c 'print(260/860)')" "$(col "$S" mix host_fraction)"
    check "host_to_microbial"             "$(python3 -c 'print(260/600)')" "$(col "$S" mix host_to_microbial)"
    check "low_microbial flag (600<610)"  True "$(col "$S" mix low_microbial)"
    check "chrM host reads"               100 "$(awk -F'\t' '$2=="chrM"{print $3}' "$P/host/mix_host_seqs.tsv")"
    check "chrA host reads"               360 "$(awk -F'\t' '$2=="chrA"{print $3}' "$P/host/mix_host_seqs.tsv")"
    check "trimmed intermediates not published" 0 "$(ls "$P" | grep -c '_trimmed_')"
    check "manifest host block" 'host|deduplication|64' "$(python3 -c '
import json,sys; d=json.load(open(sys.argv[1])); h=d["host_depletion"]
print(h["index"], ",".join(d["not_performed"]), len(h["index_sha256"]), sep="|")' "$P/preprocess_manifest.json")"

    # The reuse rule, end to end against the manifest this run wrote.
    M="$P/preprocess_manifest.json"
    base="single_end=false trim_front=5 trim_front2=5 detect_adapter_for_pe=true min_length=50 quality_threshold=20 read_length=150"
    bin/check_preprocessing.py --manifest "$M" --expect $base host_index=host >/dev/null 2>&1
    check "reuse: matching settings accepted"     0 $?
    bin/check_preprocessing.py --manifest "$M" --expect ${base/trim_front2=5/trim_front2=0} host_index=host >/dev/null 2>&1
    check "reuse: different trim_front2 refused"  1 $?
    bin/check_preprocessing.py --manifest "$M" --expect $base host_index=none >/dev/null 2>&1
    check "reuse: host-kept consumer refused"     1 $?
    bin/check_preprocessing.py --manifest "$M" --expect $base host_index=host --require-performed host_depletion >/dev/null 2>&1
    check "reuse: host_depletion requirement met" 0 $?
else
    fail=1
fi

echo "single-end"
SE="$WORK/se"; mkdir -p "$SE"; cp -r "$WORK/data/fastq_se" "$SE/fastq"
if run "$SE" --single_end=true; then
    S="$SE/preprocessed/host_summary.tsv"
    check "microbial reads"               620 "$(nreads "$SE/preprocessed/mix_filtered_R1.fastq.gz")"
    check "host reads"                    240 "$(nreads "$SE/preprocessed/host/mix_host_R1.fastq.gz")"
    check "host_fragments"                240 "$(col "$S" mix host_fragments)"
    check "microbial_fragments"           620 "$(col "$S" mix microbial_fragments)"
else
    fail=1
fi

echo
[[ $fail -eq 0 ]] && echo "host separation test: ok" || echo "host separation test: FAILURES above"
exit $fail
