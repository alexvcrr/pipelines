#!/usr/bin/env bash
# Write preprocess_manifest.json, describing how the reads in this directory were made.
#
# This lives in bin/ rather than inside the Nextflow process on purpose. Built as a heredoc inside a
# Groovy string, the quoting has to survive Groovy, then bash, then whatever tool formats the JSON --
# which is how an awk printf format string here once turned a "%s" into a modulo and killed the run after
# fastp had already succeeded. As a plain script it is one layer of quoting, and it can be tested
# directly: see tests/test_manifest.sh.
#
# Usage: write_preprocess_manifest.sh <written_by> <nextflow_version> <single_end> <trim_front> \
#            <trim_front2> <detect_adapter_for_pe> <min_length> <quality_threshold> <read_length>
#
# Reads: *_fastp.json in the working directory (one per sample).
# Writes: preprocess_manifest.json

set -euo pipefail

if [[ $# -ne 9 ]]; then
    echo "usage: $(basename "$0") <written_by> <nextflow_version> <single_end> <trim_front> <trim_front2> <detect_adapter_for_pe> <min_length> <quality_threshold> <read_length>" >&2
    exit 2
fi

written_by=$1; nf_version=$2; single_end=$3; trim_front=$4; trim_front2=$5
detect_adapter=$6; min_length=$7; quality_threshold=$8; read_length=$9

# fastp may not be on PATH when this is tested on its own; the version is informational, and the
# consumer check compares parameters, not versions.
if command -v fastp >/dev/null 2>&1; then
    fastp_version=$(fastp --version 2>&1 | head -n 1 | tr -d '\n')
else
    fastp_version="unknown (fastp not on PATH when the manifest was written)"
fi

# A JSON array, not a comma-joined string: with a single sample the string form is indistinguishable
# from a bare name, and every consumer expects a list.
samples=$(ls -1 ./*_fastp.json 2>/dev/null | sed 's|.*/||; s/_fastp\.json$//' | sort | sed 's/^/"/; s/$/"/' | paste -sd, -)
n=$(ls -1 ./*_fastp.json 2>/dev/null | wc -l | tr -d ' ')

cat > preprocess_manifest.json <<JSON
{
  "tool": "fastp",
  "tool_version": "${fastp_version}",
  "written_by": "${written_by}",
  "written_at": "$(date -u +%Y-%m-%dT%H:%M:%SZ)",
  "nextflow_version": "${nf_version}",
  "n_samples": ${n},
  "samples": [${samples}],
  "params": {
    "single_end": ${single_end},
    "trim_front": ${trim_front},
    "trim_front2": ${trim_front2},
    "detect_adapter_for_pe": ${detect_adapter},
    "min_length": ${min_length},
    "quality_threshold": ${quality_threshold},
    "read_length": ${read_length}
  },
  "not_performed": ["host_depletion", "deduplication"]
}
JSON

# Fail here, not in whatever reads this three steps later.
python3 -c "import json; d=json.load(open('preprocess_manifest.json')); assert isinstance(d['samples'], list), 'samples must be a list'"
