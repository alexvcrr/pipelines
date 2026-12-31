#!/usr/bin/env bash
# Stub-run every pipeline: builds the whole DAG, binds every channel, and checks that each process
# produces the files it declares -- without running a single real tool, database or conda environment.
#
# This is the test that catches wiring bugs. `nextflow inspect` only resolves container directives and
# never enters the workflow block; `-preview` resolves the DAG but does not bind process inputs, so it
# cannot see an input declared as a 4-tuple being handed a 2-tuple. A stub run fails on exactly that.
#
#   bash tests/stub_test.sh            # all pipelines
#   bash tests/stub_test.sh kraken     # just one
#
# Takes a few seconds per pipeline. Activate any of the environments in environments/ first -- they all
# contain Nextflow -- and nothing else is needed: a stub run touches no tool and no database.

set -uo pipefail
cd "$(dirname "$0")/.."
REPO="$PWD"
PIPELINES=("${@:-preprocess kraken gene_quant cayman metaphlan humann meteor}")
# The helpers check reads every pipeline's .nf, so it resolves script references against every pipeline
# directory -- not just the ones selected on the command line, which would report the others as missing.
ALL_PIPELINES=(preprocess kraken gene_quant cayman metaphlan humann meteor)
read -r -a PIPELINES <<< "${PIPELINES[*]}"

WORK="$(mktemp -d -t nf_stub_XXXXXX)"
trap 'rm -rf "$WORK"' EXIT

# Two fake paired-end samples. Contents are never read: -stub-run replaces every script.
mkdir -p "$WORK/fastq"
for s in A B; do for r in 1 2; do printf '' | gzip > "$WORK/fastq/sample${s}_R${r}.fastq.gz"; done; done
: > "$WORK/substrate_map.csv"
# An empty stand-in for a host index: a stub run only needs the files to exist.
mkdir -p "$WORK/hostidx"
for e in 1 2 3 4 rev.1 rev.2; do : > "$WORK/hostidx/fake.$e.bt2"; done
HOST="$WORK/hostidx/fake"
# A stand-in Meteor2 catalogue: meteor.nf reads its *_reference.json at launch.
mkdir -p "$WORK/meteor_ref"
echo '{"reference_info":{"reference_name":"stub","reference_date":"2026-01-01","database_type":"complete"}}' \
    > "$WORK/meteor_ref/stub_reference.json"

fail=0

# Helper scripts are invisible to a stub run: every process that calls one also has a stub block, so a
# script that cannot be found fails only on a real run, with exit 127, after the expensive step already
# succeeded. Check the paths resolve. (Nextflow only puts bin/ on PATH beside the MAIN script, which here
# is <pipeline>/<pipeline>.nf -- so these are addressed through moduleDir instead.)
printf '%-12s ' "helpers"
missing=""
while read -r ref; do
    # turn ${moduleDir}/../bin/foo into an actual path, given moduleDir is modules/
    f="${ref#\$\{moduleDir\}/../}"
    [[ -x "$REPO/$f" ]] || missing+=" $f"
done < <(grep -ohE '\$\{moduleDir\}/\.\./bin/[A-Za-z0-9_.-]+' modules/*.nf | sort -u)
while read -r ref; do
    f="${ref#\$\{projectDir\}/}"
    for p in "${ALL_PIPELINES[@]}"; do
        [[ -f "$REPO/$p/$f" ]] && continue 2
    done
    missing+=" $f"
done < <(grep -ohE '\$\{projectDir\}/[A-Za-z0-9_./-]+\.(py|sh)' ./*/*.nf | sort -u)
if [[ -n "$missing" ]]; then
    echo "FAIL (not found or not executable:$missing)"
    fail=1
else
    echo "ok"
fi

for p in "${PIPELINES[@]}"; do
    printf '%-12s ' "$p"
    d="$WORK/$p"
    mkdir -p "$d"
    cp -r "$WORK/fastq" "$d/fastq"

    # Database paths are placeholders: a stub never opens them.
    log=$(cd "$d" && nextflow run "$REPO/$p/$p.nf" -stub-run \
            --data_dir="$d" --host_index="$HOST" \
            --kraken2_db=/dev/null --eggnog_refs=/dev/null --mpa_db=/dev/null \
            --substrate_map="$WORK/substrate_map.csv" --meteor_ref="$WORK/meteor_ref" 2>&1)

    if grep -qE 'ERROR|Caused by' <<< "$log"; then
        echo "FAIL"
        grep -E 'ERROR ~|Caused by' -A3 <<< "$log" | sed 's/^/    /' | head -8
        fail=1
    elif ! grep -q 'host_deplete' <<< "$log"; then
        echo "FAIL (host_deplete did not run)"
        fail=1
    else
        echo "ok"
    fi
done

# Host removal switched off explicitly: no host step, and the reads still flow.
printf '%-12s ' "host=none"
d="$WORK/hostnone"; mkdir -p "$d"; cp -r "$WORK/fastq" "$d/fastq"
log=$(cd "$d" && nextflow run "$REPO/preprocess/preprocess.nf" -stub-run --data_dir="$d" --host_index=none 2>&1)
if grep -qE 'ERROR|Caused by' <<< "$log"; then
    echo "FAIL"; grep -E 'ERROR ~|Caused by' -A3 <<< "$log" | sed 's/^/    /' | head -8; fail=1
elif grep -q 'host_deplete' <<< "$log" || [[ ! -f "$d/preprocessed/sampleA_filtered_R1.fastq.gz" ]]; then
    echo "FAIL (host step ran, or the trimmed reads were not published as *_filtered_*)"; fail=1
else
    echo "ok"
fi

# Forgetting --host_index must stop the run at launch, not run without host removal.
printf '%-12s ' "no host arg"
d="$WORK/hostmissing"; mkdir -p "$d"; cp -r "$WORK/fastq" "$d/fastq"
log=$(cd "$d" && nextflow run "$REPO/kraken/kraken.nf" -stub-run --data_dir="$d" --kraken2_db=/dev/null 2>&1)
if grep -q -- '--host_index is required' <<< "$log"; then
    echo "ok (refused)"
else
    echo "FAIL (ran without --host_index)"; fail=1
fi

# The point of the shared module: a pipeline must reuse reads another one made, with no flags.
printf '%-12s ' "reuse"
d="$WORK/reuse"; mkdir -p "$d"; cp -r "$WORK/fastq" "$d/fastq"
pre=$(cd "$d" && nextflow run "$REPO/preprocess/preprocess.nf" -stub-run --data_dir="$d" --host_index="$HOST" 2>&1)
if [[ ! -f "$d/preprocessed/preprocess_manifest.json" ]]; then
    echo "FAIL (preprocess.nf wrote no manifest)"
    fail=1
else
    reuse=$(cd "$d" && nextflow run "$REPO/metaphlan/metaphlan.nf" -stub-run --data_dir="$d" \
              --host_index="$HOST" --mpa_db=/dev/null 2>&1)
    if grep -qE 'ERROR|Caused by' <<< "$reuse"; then
        echo "FAIL (reuse path)"
        grep -E 'ERROR ~|Caused by' -A3 <<< "$reuse" | sed 's/^/    /' | head -8
        fail=1
    elif grep -q 'CHECK_PREPROCESSING' <<< "$reuse"; then
        echo "ok (manifest written, then reused and checked)"
    else
        echo "FAIL (manifest present but the reuse branch was not taken)"
        fail=1
    fi
fi

# humann.nf given metaphlan.nf's profiles: MetaPhlAn must not run again, and the profiles must be checked.
printf '%-12s ' "humann+mpa"
d="$WORK/humann_mpa"; mkdir -p "$d/mpa"; cp -r "$WORK/fastq" "$d/fastq"
for s in A B; do printf '#mpa_vJun23_CHOCOPhlAnSGB_202403\n' > "$d/mpa/sample${s}_metaphlan.txt"; done
log=$(cd "$d" && nextflow run "$REPO/humann/humann.nf" -stub-run --data_dir="$d" --host_index=none \
        --metaphlan_profiles="$d/mpa" 2>&1)
if grep -qE 'ERROR|Caused by' <<< "$log"; then
    echo "FAIL"; grep -E 'ERROR ~|Caused by' -A3 <<< "$log" | sed 's/^/    /' | head -8; fail=1
elif grep -qE '\] (process > )?metaphlan' <<< "$log" || ! grep -q 'check_profiles' <<< "$log" \
        || ! grep -q 'humann_qc' <<< "$log"; then
    echo "FAIL (MetaPhlAn ran again, or the profile check / QC did not run)"; fail=1
else
    echo "ok (profiles reused and checked)"
fi

# HUMAnN 3.9 only takes vJun23 profiles: another index must be refused at launch.
printf '%-12s ' "humann idx"
log=$(cd "$d" && nextflow run "$REPO/humann/humann.nf" -stub-run --data_dir="$d" --host_index=none \
        --mpa_index=mpa_vJan25_CHOCOPhlAnSGB_202503 2>&1)
if grep -q 'is not a vJun23 index' <<< "$log"; then echo "ok (refused)"; else echo "FAIL (ran with a non-vJun23 index)"; fail=1; fi

# meteor.nf: forgetting --meteor_ref, or pointing it one folder too high, must stop the run at launch.
printf '%-12s ' "meteor ref"
d="$WORK/meteor_noref"; mkdir -p "$d"; cp -r "$WORK/fastq" "$d/fastq"
log1=$(cd "$d" && nextflow run "$REPO/meteor/meteor.nf" -stub-run --data_dir="$d" --host_index=none 2>&1)
log2=$(cd "$d" && nextflow run "$REPO/meteor/meteor.nf" -stub-run --data_dir="$d" --host_index=none \
         --meteor_ref="$WORK" 2>&1)
if grep -q -- '--meteor_ref is required' <<< "$log1" && grep -q 'must hold exactly one' <<< "$log2"; then
    echo "ok (refused)"
else
    echo "FAIL (ran without a valid --meteor_ref)"; fail=1
fi

# meteor.nf with strain and resistance on, and with the length filter off: both wirings must bind.
printf '%-12s ' "meteor opts"
d="$WORK/meteor_opts"; mkdir -p "$d"; cp -r "$WORK/fastq" "$d/fastq"
log1=$(cd "$d" && nextflow run "$REPO/meteor/meteor.nf" -stub-run --data_dir="$d" --host_index=none \
         --meteor_ref="$WORK/meteor_ref" --meteor_strain=true --meteor_resistance=true 2>&1)
log2=$(cd "$d" && nextflow run "$REPO/meteor/meteor.nf" -stub-run --data_dir="$d" --host_index=none \
         --meteor_ref="$WORK/meteor_ref" --meteor_min_length=0 2>&1)
if grep -qE 'ERROR|Caused by' <<< "$log1$log2"; then
    echo "FAIL"; grep -E 'ERROR ~|Caused by' -A3 <<< "$log1$log2" | sed 's/^/    /' | head -8; fail=1
elif ! grep -q 'meteor_tree' <<< "$log1" || ! grep -q 'meteor_resistance_summary' <<< "$log1" \
        || grep -q 'length_filter' <<< "$log2" || [[ ! -f "$d/meteor/meteor_sample_qc.tsv" ]]; then
    echo "FAIL (strain/tree or resistance did not run, the length filter ran when off, or no QC table)"; fail=1
else
    echo "ok (strain + tree, resistance; no length filter)"
fi

# The stub runs above use the local executor, so they never evaluate the slurm profile -- which is where
# undeclared params hide. Config is evaluated before the pipeline script, so a params.x that the config
# reads but nothing declares is an "Unknown config attribute" error that kills the run at launch. This
# resolves the profile without submitting anything, and is the only check that sees those.
echo
for p in "${PIPELINES[@]}"; do
    printf '%-12s ' "$p (slurm cfg)"
    d="$WORK/cfg_$p"; mkdir -p "$d/fastq"; cp "$WORK/fastq/"*.gz "$d/fastq/"
    log=$(cd "$d" && nextflow run "$REPO/$p/$p.nf" -preview -profile slurm --data_dir="$d" --host_index=none \
            --meteor_ref="$WORK/meteor_ref" 2>&1)
    if grep -qE 'Unknown config attribute|ERROR' <<< "$log"; then
        echo "FAIL"
        grep -E 'ERROR ~|Unknown config' <<< "$log" | sed 's/^/    /' | head -3
        fail=1
    else
        echo "ok"
    fi
done

# ---- amplicon_16s ---------------------------------------------------------------------------------
# Tested on its own rather than in the main loop: it has no preprocessing or host-depletion step, so
# that loop's "host_deplete did not run" assertion does not apply, and it needs a classifier and
# truncation lengths the loop's placeholder arguments do not supply.
echo
printf '%-12s ' "amplicon_16s"
d="$WORK/amplicon_16s"; mkdir -p "$d"; cp -r "$WORK/fastq" "$d/fastq"
: > "$WORK/fake_classifier.qza"
log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -stub-run --data_dir="$d" \
        --classifier="$WORK/fake_classifier.qza" --trunc_len_f=240 --trunc_len_r=200 2>&1)
if grep -qE 'ERROR|Caused by' <<< "$log"; then
    echo "FAIL"; grep -E 'ERROR ~|Caused by' -A3 <<< "$log" | sed 's/^/    /' | head -8; fail=1
elif ! grep -q 'classify' <<< "$log" || [[ ! -s "$d/16S/denoising_stats.tsv" ]]; then
    echo "FAIL (classify did not run, or the read-retention table was not published)"; fail=1
else
    echo "ok"
fi

# The three no-default parameters must STOP the run rather than be skipped: a region-mismatched
# classifier returns confident wrong labels instead of an error, so "forgot to pass one" has to be a
# hard failure. Without these checks the guards in the workflow block are never exercised at all.
for miss in classifier trunc_len_f trunc_len_r; do
    printf '%-12s ' "16S no-$miss"
    all=(--data_dir="$d" --classifier="$WORK/fake_classifier.qza" --trunc_len_f=240 --trunc_len_r=200)
    keep=()
    for a in "${all[@]}"; do [[ $a == --$miss=* ]] || keep+=("$a"); done
    log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -stub-run "${keep[@]}" 2>&1)
    if grep -q 'is required and has no default' <<< "$log"; then
        echo "ok (refused)"
    else
        echo "FAIL (ran without --$miss instead of refusing)"; fail=1
    fi
done

# Single-end mode: a different manifest format, a different import type and denoise-single instead
# of denoise-paired, so it is a genuinely separate wiring and not a flag the processes ignore. Its
# fixture holds unpaired files, because pointing --single_end at a paired directory is a different
# case from having single-end data.
printf '%-12s ' "16S single"
d="$WORK/amplicon_16s_se"; mkdir -p "$d/fastq"
for s in A B; do printf '' | gzip > "$d/fastq/sample${s}.fastq.gz"; done
log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -stub-run --data_dir="$d" \
        --single_end=true --classifier="$WORK/fake_classifier.qza" --trunc_len_f=150 2>&1)
if grep -qE 'ERROR|Caused by' <<< "$log"; then
    echo "FAIL"; grep -E 'ERROR ~|Caused by' -A3 <<< "$log" | sed 's/^/    /' | head -8; fail=1
elif ! grep -q 'classify' <<< "$log" || [[ ! -s "$d/16S/denoising_stats.tsv" ]]; then
    echo "FAIL (classify did not run, or the read-retention table was not published)"; fail=1
elif grep -q 'merged' "$d/16S/denoising_stats.tsv"; then
    echo "FAIL (single-end stats carry a 'merged' column; nothing is merged)"; fail=1
else
    echo "ok"
fi

# --trunc_len_r must NOT be required in single-end mode: there is no mate to overlap with, so
# demanding it would be a guard that blocks a legitimate run.
printf '%-12s ' "16S se no-r"
log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -stub-run --data_dir="$d" \
        --single_end=true --classifier="$WORK/fake_classifier.qza" --trunc_len_f=150 2>&1)
if grep -q 'trunc_len_r is required' <<< "$log"; then
    echo "FAIL (demanded --trunc_len_r in single-end mode)"; fail=1
else
    echo "ok (not demanded)"
fi

# Quality-profiles-only mode. This was a second named workflow reached with `-entry` until Nextflow's
# strict parser (25.10+) started refusing that option outright, which made the whole path dead code
# while this suite stayed green -- nothing here had ever exercised it. It is a param now, and the
# check is twofold: the summarize steps run, and the denoise/classify half does NOT, because the whole
# point is to stop before committing to a denoising run. No classifier and no truncation lengths are
# passed, since not needing them is the mode's reason to exist.
printf '%-12s ' "16S summarize"
d="$WORK/amplicon_16s"
log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -stub-run --data_dir="$d" \
        --summarize_only=true 2>&1)
if grep -qE 'ERROR|Caused by' <<< "$log"; then
    echo "FAIL"; grep -E 'ERROR ~|Caused by' -A3 <<< "$log" | sed 's/^/    /' | head -8; fail=1
elif ! grep -q 'summarize' <<< "$log"; then
    echo "FAIL (summarize did not run)"; fail=1
elif grep -qE 'denoise|classify' <<< "$log"; then
    echo "FAIL (ran past the quality profiles into denoise/classify)"; fail=1
else
    echo "ok (summary only)"
fi

# The environment is never implicit. A run that falls back to whatever is on PATH still runs and still
# publishes; only the provenance is gone. Checked under -preview rather than -stub-run because a stub
# run executes no tool and is deliberately exempt, so -stub-run cannot exercise this guard at all.
printf '%-12s ' "16S no-env"
log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -preview --data_dir="$d" \
        --classifier="$WORK/fake_classifier.qza" --trunc_len_f=240 --trunc_len_r=200 2>&1)
if grep -q 'conda_env is required and has no default' <<< "$log"; then
    echo "ok (refused)"
else
    echo "FAIL (ran without --conda_env instead of refusing)"; fail=1
fi

# Same slurm-profile check the loop above applies to the other pipelines: undeclared params only
# surface when the profile is resolved. Supplies --conda_env, as every real run does: -preview is not
# a stub run, so the guard above applies here too.
printf '%-12s ' "16S (slurm cfg)"
d="$WORK/amplicon_16s_se"
log=$(cd "$d" && nextflow run "$REPO/amplicon_16s/amplicon_16s.nf" -preview -profile slurm \
        --conda_env="$WORK/fake_env" \
        --data_dir="$d" --classifier="$WORK/fake_classifier.qza" --trunc_len_f=240 --trunc_len_r=200 2>&1)
if grep -qE 'Unknown config attribute|ERROR' <<< "$log"; then
    echo "FAIL"; grep -E 'ERROR ~|Unknown config' <<< "$log" | sed 's/^/    /' | head -3; fail=1
else
    echo "ok"
fi

echo
[[ $fail -eq 0 ]] && echo "stub test: all pipelines ok" || echo "stub test: FAILURES above"
exit $fail
