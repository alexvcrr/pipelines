#!/usr/bin/env bash
# Tests for meteor/scripts/meteor_qc.py on small synthetic files. Standard-library Python, so any
# python3 >= 3.8 runs this; no Meteor2, no catalogue.
#
#   bash tests/test_meteor_scripts.sh

set -uo pipefail
cd "$(dirname "$0")/.."
REPO="$PWD"
W="$(mktemp -d -t meteor_scripts_XXXXXX)"
trap 'rm -rf "$W"' EXIT
fail=0
ok()  { echo "ok    $1"; }
bad() { echo "FAIL  $1"; fail=1; }

fastp_json() {  # fastp_json <file> <before> <after>
    printf '{"summary":{"before_filtering":{"total_reads":%s},"after_filtering":{"total_reads":%s}}}\n' "$2" "$3" > "$1"
}
host_stats() {  # host_stats <file> <host fragments> <microbial fragments>
    printf 'sample_id\tlayout\thost_fragments\tmicrobial_fragments\nx\tpaired_end\t%s\t%s\n' "$2" "$3" > "$1"
}
qc() {  # qc <dir> -> exit status; output in $W/out.tsv
    python3 "$REPO/meteor/scripts/meteor_qc.py" --indir "$1" --out "$W/out.tsv" > "$W/log" 2>&1
}
col() {  # col <sample> <column> -> value from $W/out.tsv
    awk -F'\t' -v s="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==s{print $h[c]}' "$W/out.tsv"
}

# 1. Every step present: counts chain through fastp, host removal and the length filter; Meteor's own
#    columns are carried over unchanged.
d="$W/full"; mkdir -p "$d"
fastp_json "$d/S1_fastp.json" 1000 900
host_stats "$d/S1_host_stats.tsv" 50 400            # pairs: 100 host reads, 800 microbial reads
fastp_json "$d/S1_meteor_lenfilter.json" 800 760
printf 'sample\ttotal_read_count\tmapped_reads\tmapped_read_rate\tmsp_richness\nS1\t380\t300\t0.79\t120\n' > "$d/meteor_qc.tsv"
if qc "$d" && [[ $(col S1 host_reads_removed) == 100 && $(col S1 reads_after_host_removal) == 800 \
        && $(col S1 length_filter_removed) == 40 && $(col S1 length_filter_removed_pct) == 5.0 \
        && $(col S1 reads_into_meteor) == 760 && $(col S1 msp_richness) == 120 \
        && $(col S1 in_meteor_qc) == yes ]]; then
    ok "read counts chain through every step; Meteor columns carried over"
else bad "full chain"; cat "$W/log"; head -3 "$W/out.tsv"; fi

# 2. No host removal and no length filter: reads into Meteor are fastp's output.
d="$W/bare"; mkdir -p "$d"
fastp_json "$d/S1_fastp.json" 1000 900
printf 'sample\tmsp_richness\nS1\t10\n' > "$d/meteor_qc.tsv"
if qc "$d" && [[ $(col S1 reads_into_meteor) == 900 && -z $(col S1 host_reads_removed) \
        && -z $(col S1 length_filter_removed) ]]; then
    ok "--host_index=none and --meteor_min_length=0 handled"
else bad "bare"; cat "$W/log"; fi

# 3. A sample with reads but missing from Meteor's QC table is kept and flagged, not dropped.
d="$W/missing"; mkdir -p "$d"
for s in S1 S2; do fastp_json "$d/${s}_fastp.json" 10 10; done
printf 'sample\tmsp_richness\nS1\t10\n' > "$d/meteor_qc.tsv"
if qc "$d" && [[ $(col S2 in_meteor_qc) == no ]] && grep -q 'not in Meteor2' "$W/log" \
        && [[ $(wc -l < "$W/out.tsv") -eq 3 ]]; then
    ok "sample missing from Meteor's table kept and warned"
else bad "missing sample"; cat "$W/log"; fi

# 4. Nothing to report is an error, not an empty table.
d="$W/empty"; mkdir -p "$d"
if ! qc "$d"; then ok "empty input refused"; else bad "empty input accepted"; fi

[[ $fail -eq 0 ]] && echo "meteor scripts: all ok" || echo "meteor scripts: FAILURES above"
exit $fail
