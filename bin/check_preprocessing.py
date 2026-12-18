#!/usr/bin/env python3
"""Decide whether already-preprocessed reads may be reused by the pipeline that is about to run.

Why this exists
---------------
Preprocessing the same FASTQs once per pipeline is wasteful, so every pipeline here takes
`--preprocessed_dir`. But "already preprocessed" is not a single state: it is a tool, a version and a
set of parameters. The three environments in this repo ship three different fastp versions
(metagenomics 0.24.1, cayman 1.4.0, metaphlan 0.24.0), and the parameters that matter -- how many bases
come off the 5' end, the minimum length, the quality threshold, whether reads were truncated to a fixed
length -- change what reaches the classifier or the assembler. Reusing reads trimmed for one pipeline in
another, without checking, silently changes that pipeline's input.

So reuse is allowed only against a manifest written by modules/preprocess.nf, and only when the recorded
preprocessing matches what the consuming pipeline would itself have done.

What it compares
----------------
Exact equality on the preprocessing parameters, not inequalities. It is tempting to allow "more
aggressive than I need" -- a longer min_length, a higher quality threshold -- but that is a judgement
about the analysis, not about the data: stricter filtering is not uniformly safer. It changes read
depth, and for assembly it can cost contiguity. If you want it anyway, say so explicitly with
--allow-mismatch; the mismatch is then printed and recorded, not hidden.

It also refuses when the manifest says a step was NOT performed that the pipeline requires -- host
depletion, for instance -- because that cannot be repaired by reusing the reads.

Usage
-----
  check_preprocessing.py --manifest <dir>/preprocess_manifest.json \
      --expect single_end=false trim_front=5 trim_front2=5 detect_adapter_for_pe=true min_length=50 \
               quality_threshold=20 read_length=150 host_index=human_ref \
      [--require-performed host_depletion] [--allow-mismatch] [--json-out used_preprocessing.json]

Exit 0: safe to reuse (or mismatches waived). Exit 1: do not reuse. Exit 2: usage/parse error.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# Parameters that change the reads themselves. Anything not in here (thread counts, output paths)
# cannot alter the result and is deliberately not compared.
MEANINGFUL = ("single_end", "trim_front", "trim_front2", "detect_adapter_for_pe",
              "min_length", "quality_threshold", "read_length", "host_index")


def norm(v: object) -> str:
    """Compare as text, but canonicalise the shapes YAML/JSON/Nextflow disagree about."""
    if isinstance(v, bool):
        return "true" if v else "false"
    s = str(v).strip().strip('"').strip("'")
    if s.lower() in {"true", "false"}:
        return s.lower()
    try:                                   # 50 and 50.0 are the same threshold
        f = float(s)
        return str(int(f)) if f.is_integer() else str(f)
    except ValueError:
        return s


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True, type=Path)
    ap.add_argument("--expect", nargs="*", default=[], metavar="KEY=VALUE",
                    help="what the consuming pipeline would have used")
    ap.add_argument("--require-performed", nargs="*", default=[], metavar="STEP",
                    help="steps the pipeline needs, e.g. host_depletion")
    ap.add_argument("--allow-mismatch", action="store_true",
                    help="reuse anyway; mismatches are reported, not hidden")
    ap.add_argument("--json-out", type=Path, help="write the decision here, for the run record")
    a = ap.parse_args()

    if not a.manifest.exists():
        print(f"ERROR no manifest at {a.manifest}.\n"
              f"      Reads preprocessed by an older run, or by hand, carry no record of how they were\n"
              f"      made, so they cannot be reused safely. Re-run preprocessing, or pass\n"
              f"      --allow-mismatch if you are certain they match.", file=sys.stderr)
        return 1
    try:
        man = json.loads(a.manifest.read_text())
    except json.JSONDecodeError as e:
        print(f"ERROR {a.manifest} is not valid JSON: {e}", file=sys.stderr)
        return 2

    got = {k: v for k, v in (man.get("params") or {}).items()}
    # Manifests written before host removal existed do not record host_index, but they do record that
    # host depletion was not performed -- which is exactly host_index=none.
    if "host_index" not in got and "host_depletion" in (man.get("not_performed") or []):
        got["host_index"] = "none"
    want: dict[str, str] = {}
    for item in a.expect:
        if "=" not in item:
            print(f"ERROR --expect takes KEY=VALUE, got {item!r}", file=sys.stderr)
            return 2
        k, v = item.split("=", 1)
        want[k.strip()] = v

    mismatches, missing = [], []
    for k in sorted(set(want) | set(got)):
        if k not in MEANINGFUL:
            continue
        if k not in want:
            continue                                  # consumer does not care about this one
        if k not in got:
            missing.append(k)
        elif norm(got[k]) != norm(want[k]):
            mismatches.append((k, norm(got[k]), norm(want[k])))

    not_performed = set(man.get("not_performed") or [])
    unmet = [s for s in a.require_performed if s in not_performed]

    tool = man.get("tool", "?")
    ver = man.get("tool_version", "?")
    print(f"preprocessed by {tool} {ver}"
          f"{' (' + str(man.get('n_samples')) + ' samples)' if man.get('n_samples') else ''},"
          f" written by {man.get('written_by', '?')}")

    ok = True
    if missing:
        print(f"  manifest does not record: {', '.join(missing)}")
        ok = False
    for k, g, w in mismatches:
        print(f"  MISMATCH {k}: reads were made with {g}, this pipeline uses {w}")
        ok = False
    for s in unmet:
        print(f"  REQUIRED STEP NOT PERFORMED: {s} -- reusing these reads cannot supply it")
        ok = False
    if ok:
        print("  matches this pipeline's preprocessing; reusing the reads")

    decision = "reuse" if ok else ("reuse_waived" if a.allow_mismatch else "rerun")
    if a.json_out:
        a.json_out.write_text(json.dumps({
            "decision": decision, "manifest": str(a.manifest), "tool": tool, "tool_version": ver,
            "recorded_params": got, "expected_params": want,
            "mismatches": [{"key": k, "recorded": g, "expected": w} for k, g, w in mismatches],
            "missing_keys": missing, "required_steps_not_performed": unmet,
        }, indent=2) + "\n")

    if ok:
        return 0
    if a.allow_mismatch:
        print("  --allow-mismatch given: reusing anyway. The mismatch above is part of this run's record.")
        return 0
    print("\nRefusing to reuse these reads. Either preprocess again (drop --preprocessed_dir), or pass\n"
          "--allow_preprocessing_mismatch if the difference genuinely does not matter for your question.",
          file=sys.stderr)
    return 1


if __name__ == "__main__":
    sys.exit(main())
