#!/usr/bin/env bash
# Unit test for bin/write_preprocess_manifest.sh, which records how a set of reads was preprocessed.
#
# Worth testing on its own because a stub run cannot reach it: preprocess_manifest has a stub block, so
# -stub-run never executes the real script. The bug this guards against got through exactly that gap --
# fastp succeeded, then the manifest step died on a quoting error, after the expensive part had run.
#
#   bash tests/test_manifest.sh

set -uo pipefail
SCRIPT="$(cd "$(dirname "$0")/.." && pwd)/bin/write_preprocess_manifest.sh"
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

run() {  # run in a clean dir with the given sample names
    WORK=$(mktemp -d -t manifest_XXXXXX)
    cd "$WORK"
    for s in "$@"; do : > "${s}_fastp.json"; done
    "$SCRIPT" test.nf 24.10.6 false 5 5 true 50 20 150 >/dev/null
}

# A single sample must still be a list. This is the case that was wrong: a comma-joined string
# collapses to a bare name and is indistinguishable from a scalar.
run only_one
check "one sample is a list"      '["only_one"]' \
      "$(python3 -c 'import json;print(json.dumps(json.load(open("preprocess_manifest.json"))["samples"]))')"
check "n_samples with one"        '1' \
      "$(python3 -c 'import json;print(json.load(open("preprocess_manifest.json"))["n_samples"])')"
rm -rf "$WORK"

# Several samples, sorted, each its own element.
run charlie alpha bravo
check "many samples sorted"       '["alpha", "bravo", "charlie"]' \
      "$(python3 -c 'import json;print(json.dumps(json.load(open("preprocess_manifest.json"))["samples"]))')"
check "n_samples with many"       '3' \
      "$(python3 -c 'import json;print(json.load(open("preprocess_manifest.json"))["n_samples"])')"

# The parameters are what a consuming pipeline compares against, so they must round-trip exactly.
# Python renders JSON false/true as False/True once parsed; the file itself holds lowercase JSON.
check "params round-trip"         'False|5|5|True|50|20|150' \
      "$(python3 -c '
import json; p=json.load(open("preprocess_manifest.json"))["params"]
print("|".join(str(p[k]) for k in ("single_end","trim_front","trim_front2","detect_adapter_for_pe","min_length","quality_threshold","read_length")))')"
check "records what it did not do" '["host_depletion", "deduplication"]' \
      "$(python3 -c 'import json;print(json.dumps(json.load(open("preprocess_manifest.json"))["not_performed"]))')"
rm -rf "$WORK"

# Wrong argument count must fail loudly rather than write half a manifest.
WORK=$(mktemp -d -t manifest_XXXXXX); cd "$WORK"
if "$SCRIPT" too few args >/dev/null 2>&1; then
    printf '  FAIL  bad arg count should exit non-zero\n'; fail=1
else
    printf '  ok    bad arg count refused\n'
fi
[[ -f preprocess_manifest.json ]] && { printf '  FAIL  wrote a manifest despite bad args\n'; fail=1; } \
                                  || printf '  ok    wrote nothing on bad args\n'
rm -rf "$WORK"

echo
[[ $fail -eq 0 ]] && echo "manifest test: ok" || echo "manifest test: FAILURES above"
exit $fail
