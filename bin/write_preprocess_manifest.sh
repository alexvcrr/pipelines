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
#            <trim_front2> <detect_adapter_for_pe> <min_length> <quality_threshold> <read_length> \
#            <host_index> <host_index_sha256> <host_aligner_options>
#
# host_index is the index name, or "none" when host reads were kept; the other two are then ignored.
#
# Reads: *_fastp.json in the working directory (one per sample).
# Writes: preprocess_manifest.json

set -euo pipefail

usage="usage: $(basename "$0") <written_by> <nextflow_version> <single_end> <trim_front> <trim_front2> <detect_adapter_for_pe> <min_length> <quality_threshold> <read_length> <host_index> <host_index_sha256> <host_aligner_options>"
if [[ $# -ne 12 ]]; then
    echo "$usage" >&2
    exit 2
fi

written_by=$1; nf_version=$2; single_end=$3; trim_front=$4; trim_front2=$5
detect_adapter=$6; min_length=$7; quality_threshold=$8; read_length=$9
host_index=${10}; host_sha=${11}; host_opts=${12}

if [[ "$host_index" == "none" ]]; then
    not_performed='["host_depletion", "deduplication"]'
    host_block='null'
else
    not_performed='["deduplication"]'
    if command -v bowtie2 >/dev/null 2>&1; then
        # awk, not head: head exits after one line, bowtie2 then dies of SIGPIPE, and under pipefail
        # that is exit 141 -- intermittently, depending on timing. awk reads to the end.
        aligner="bowtie2 $(bowtie2 --version 2>/dev/null | awk 'NR==1 {print $NF}')"
    else
        aligner="bowtie2 (version unknown: not on PATH when the manifest was written)"
    fi
    host_block=$(cat <<HOST
{
    "index": "${host_index}",
    "index_sha256": "${host_sha}",
    "aligner": "${aligner}",
    "options": "${host_opts}",
    "rule": "a pair is host if either mate aligns; microbial only if neither does",
    "host_reads": "host/<id>_host_R{1,2}.fastq.gz",
    "summary": "host_summary.tsv"
  }
HOST
)
fi

# fastp may not be on PATH when this is tested on its own; the version is informational, and the
# consumer check compares parameters, not versions.
if command -v fastp >/dev/null 2>&1; then
    fastp_version=$(fastp --version 2>&1 | awk 'NR==1' | tr -d '\n')   # awk: see the bowtie2 note below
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
    "read_length": ${read_length},
    "host_index": "${host_index}"
  },
  "host_depletion": ${host_block},
  "not_performed": ${not_performed}
}
JSON

# Fail here, not in whatever reads this three steps later.
python3 -c "import json; d=json.load(open('preprocess_manifest.json')); assert isinstance(d['samples'], list), 'samples must be a list'"
