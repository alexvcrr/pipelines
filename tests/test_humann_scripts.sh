#!/usr/bin/env bash
# Tests for humann/scripts/check_profiles.py and humann/scripts/humann_qc.py on small synthetic files.
# Both are standard-library Python, so any python3 >= 3.8 runs this; no HUMAnN, no databases.
#
#   bash tests/test_humann_scripts.sh

set -uo pipefail
cd "$(dirname "$0")/.."
REPO="$PWD"
W="$(mktemp -d -t humann_scripts_XXXXXX)"
trap 'rm -rf "$W"' EXIT
fail=0
ok()  { echo "ok    $1"; }
bad() { echo "FAIL  $1"; fail=1; }

IDX=mpa_vJun23_CHOCOPhlAnSGB_202403
profile() {  # profile <file> <index> [columns]
    local cols="${3:-clade_name	NCBI_tax_id	relative_abundance	additional_species}"
    printf '#%s\n#/env/bin/metaphlan x.fq --unclassified_estimation\n#123456 reads processed\n#SampleID\tMetaphlan_Analysis\n#%s\nUNCLASSIFIED\t-1\t11.5\t\nk__Bacteria\t2\t88.5\t\n' \
        "$2" "$cols" > "$1"
}
check() {  # check <dir> <samples> -> exit status; stderr in $W/err
    python3 "$REPO/humann/scripts/check_profiles.py" --indir "$1" --samples "$2" --expect-index "$IDX" \
        --require-family vJun23 --source provided --out "$W/pc.tsv" 2> "$W/err" > /dev/null
}

# 1. Good profiles, plus one with no reads in this run: passes, warns about the extra one.
d="$W/good"; mkdir -p "$d"
for s in S1 S2 S3; do profile "$d/${s}_metaphlan.txt" "$IDX"; done
if check "$d" S1,S2 && grep -q 'not used: S3' "$W/err" && [[ $(wc -l < "$W/pc.tsv") -eq 3 ]] \
   && awk -F'\t' 'NR==2 && $4==123456 && $5==11.5' "$W/pc.tsv" | grep -q .; then
    ok "good profiles accepted; extra profile warned; reads processed and unclassified % recorded"
else bad "good profiles"; cat "$W/err"; fi

# 2. A sample with reads but no profile.
if ! check "$d" S1,S4 && grep -q 'no <sample>_metaphlan.txt: S4' "$W/err"; then ok "missing profile refused"
else bad "missing profile"; fi

# 3. A profile from another index.
d="$W/mixed"; mkdir -p "$d"; profile "$d/S1_metaphlan.txt" "$IDX"
profile "$d/S2_metaphlan.txt" mpa_vJun23_CHOCOPhlAnSGB_202307
if ! check "$d" S1,S2 && grep -q 'S2: profile was made with mpa_vJun23_CHOCOPhlAnSGB_202307' "$W/err"; then
    ok "profile from a different index refused"
else bad "mixed index"; fi

# 4. rel_ab_w_read_stats: HUMAnN would read counts as percentages.
d="$W/stats"; mkdir -p "$d"
profile "$d/S1_metaphlan.txt" "$IDX" "clade_name	clade_taxid	relative_abundance	coverage	estimated_number_of_reads_from_the_clade"
if ! check "$d" S1 && grep -q 'not a `-t rel_ab` profile' "$W/err"; then ok "rel_ab_w_read_stats profile refused"
else bad "read-stats format"; fi

# 5. Expected index outside the family HUMAnN accepts.
d="$W/fam"; mkdir -p "$d"; profile "$d/S1_metaphlan.txt" mpa_vJan25_CHOCOPhlAnSGB_202503
if ! python3 "$REPO/humann/scripts/check_profiles.py" --indir "$d" --samples S1 \
        --expect-index mpa_vJan25_CHOCOPhlAnSGB_202503 --require-family vJun23 --source provided \
        --out "$W/pc.tsv" 2> "$W/err" > /dev/null && grep -q 'is not a vJun23 database' "$W/err"; then
    ok "non-vJun23 index refused"
else bad "index family"; fi

# 6. humann_qc.py: known numbers in, known numbers out.
d="$W/qc"; mkdir -p "$d"
cat > "$d/S1_humann.log" <<'EOF'
12/18/2026 10:00:00 AM - humann.search.prescreen - INFO: Found t__SGB1814 : 30.00% of mapped reads ( s__Bacteroides_vulgatus,g__Bacteroides.s__Bacteroides_sp_X )
12/18/2026 10:00:00 AM - humann.search.prescreen - INFO: Found t__SGB14874 : 12.50% of mapped reads (  )
12/18/2026 10:00:00 AM - humann.search.prescreen - INFO: Found g__Blautia.s__Blautia_obeum : 7.50% of mapped reads
12/18/2026 10:00:00 AM - humann.search.prescreen - INFO: Total species selected from prescreen: 4
12/18/2026 10:00:00 AM - humann.search.prescreen - DEBUG: Adding file to database: g__Bacteroides.s__Bacteroides_vulgatus.centroids.v201901_v31.ffn.gz
12/18/2026 10:00:00 AM - humann.search.prescreen - DEBUG: Adding file to database: g__Bacteroides.s__Bacteroides_sp_X.centroids.v201901_v31.ffn.gz
12/18/2026 10:00:00 AM - humann.search.prescreen - DEBUG: Adding file to database: g__Blautia.s__Blautia_obeum.centroids.v201901_v31.ffn.gz
12/18/2026 10:00:01 AM - humann.humann - INFO: Total bugs from nucleotide alignment: 2
12/18/2026 10:00:01 AM - humann.humann - INFO: Unaligned reads after nucleotide alignment: 60.0000000000 %
12/18/2026 10:00:02 AM - humann.humann - INFO: Unaligned reads after translated alignment: 40.0000000000 %
EOF
printf '# Gene Family\tS1_Abundance-RPKs\nUNMAPPED\t40\nUniRef90_A\t50\nUniRef90_A|g__X.s__Y\t50\nUniRef90_B\t10\nUniRef90_C\t0\n' > "$d/S1_genefamilies.tsv"
printf '# Pathway\tS1_Abundance\nUNMAPPED\t40\nUNINTEGRATED\t50\nUNINTEGRATED|g__X.s__Y\t50\nPWY-1\t10\n' > "$d/S1_pathabundance.tsv"
echo '{"summary":{"before_filtering":{"total_reads":1000},"after_filtering":{"total_reads":900}}}' > "$d/S1_fastp.json"
printf 'sample_id\tlayout\tfragments_in\thost_fragments\tmicrobial_fragments\thost_both_mates\nS1\tpaired_end\t450\t50\t400\t30\n' > "$d/S1_host_stats.tsv"
printf 'sample_id\tprofile_source\tmpa_index\tmetaphlan_reads_processed\tmetaphlan_unclassified_pct\tmetaphlan_command\nS1\tprovided\t%s\t800\t11.5\tx\n' "$IDX" > "$d/profile_check.tsv"
python3 "$REPO/humann/scripts/humann_qc.py" --indir "$d" --out "$W/qc.tsv" > /dev/null
got=$(python3 - "$W/qc.tsv" <<'EOF'
import csv, sys
r = next(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
keys = ["reads_after_fastp", "host_reads_removed", "reads_into_humann", "profile_source", "prescreen_taxa",
        "prescreen_taxa_abundance_pct", "prescreen_taxa_with_pangenome", "pangenome_abundance_pct",
        "pangenomes_searched", "species_with_nucleotide_hits", "unaligned_after_nucleotide_pct", "unaligned_after_translated_pct",
        "unmapped_pct", "unintegrated_pct", "gene_families_detected", "pathways_detected"]
print(" ".join(r[k] for k in keys))
EOF
)
# 3 taxa found (50%); SGB1814 and the species-level Blautia line have pangenomes (37.5%), SGB14874 has none.
want="900 100 800 provided 3 50.0 2 37.5 3 2 60.0 40.0 40.0 50.0 2 1"
if [[ "$got" == "$want" ]]; then ok "humann_qc numbers (host, prescreen vs pangenome coverage, unaligned, % unmapped, % unintegrated)"
else bad "humann_qc: got '$got', want '$want'"; fi

# 7. Without HUMAnN's DEBUG lines the pangenome columns are blank, not zero.
cp "$d/S1_humann.log" "$W/full.log"
grep -v DEBUG "$W/full.log" > "$d/S1_humann.log"
python3 "$REPO/humann/scripts/humann_qc.py" --indir "$d" --out "$W/qc.tsv" > /dev/null
if awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i} NR==2 && $c["pangenome_abundance_pct"]=="" && $c["prescreen_taxa"]==3' \
       "$W/qc.tsv" | grep -q .; then ok "no DEBUG lines: pangenome columns blank"
else bad "no DEBUG lines"; fi
cp "$W/full.log" "$d/S1_humann.log"

# 8. humann_qc.py without host stats: reads into HUMAnN fall back to fastp's output.
rm "$d/S1_host_stats.tsv"
python3 "$REPO/humann/scripts/humann_qc.py" --indir "$d" --out "$W/qc.tsv" > /dev/null
if awk -F'\t' 'NR==2 && $4=="" && $5==900' "$W/qc.tsv" | grep -q .; then ok "humann_qc without host stats"
else bad "humann_qc without host stats"; fi

exit $fail
