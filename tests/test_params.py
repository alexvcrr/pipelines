#!/usr/bin/env python3
"""Every params.* a pipeline interpolates must be declared somewhere it can see.

An undeclared param is not an error in Nextflow: it renders as the string "null" and is passed to
whatever command uses it. The failure therefore surfaces inside a tool, often at the last step of a long
run -- `--richness-rpkm null` reached cayman_units.py only after profiling and merging had finished.

A stub run cannot catch this, because a stub replaces the script that would have used the value.

    python3 tests/test_params.py
"""
from __future__ import annotations   # set[str] annotations on Python 3.8, which the env ships

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]


def declared_in(path: pathlib.Path) -> set[str]:
    return set(re.findall(r"^params\.(\w+)\s*=", path.read_text(), re.M))


def main() -> int:
    # Visible to every pipeline: the shared modules it includes, and the root config.
    shared: set[str] = set()
    for f in sorted((ROOT / "modules").glob("*.nf")) + [ROOT / "nextflow.config"]:
        shared |= declared_in(f)

    failures = 0
    for p in sorted(ROOT.glob("*/*.nf")):
        if p.parent.name == "modules":
            continue
        rel = p.relative_to(ROOT)
        text = p.read_text()
        declared = declared_in(p) | shared
        missing = sorted(set(re.findall(r"params\.(\w+)", text)) - declared)
        if missing:
            print(f"  FAIL  {rel}")
            for name in missing:
                print(f"            params.{name} is used but never declared")
            failures += 1
        else:
            print(f"  ok    {rel}")

    # The root config is evaluated before any pipeline script, so a params it reads must be declared
    # there: anything else is "Unknown config attribute" and the run dies at launch.
    cfg = ROOT / "nextflow.config"
    text = cfg.read_text()
    used = {m for m in re.findall(r"params\.(\w+)", text)}
    # params.x appears only in a comment showing the syntax
    used.discard("x")
    missing_cfg = sorted(used - declared_in(cfg))
    if missing_cfg:
        print("  FAIL  nextflow.config")
        for name in missing_cfg:
            print(f"            params.{name} is read but not declared in this file")
        failures += 1
    else:
        print("  ok    nextflow.config")

    # check_preprocessing.py skips any parameter the caller does not pass, so a key missing from the
    # --expect list in reads.nf is never compared: reads made differently are reused without a word.
    # That is how trim_front2 and detect_adapter_for_pe went unchecked. A stub run cannot see this (the
    # check has a stub), so compare the two lists directly.
    src = (ROOT / "bin" / "check_preprocessing.py").read_text()
    meaningful = set(re.findall(r'"(\w+)"', re.search(r"MEANINGFUL = \((.*?)\)", src, re.S).group(1)))
    reads = (ROOT / "modules" / "reads.nf").read_text()
    expect_block = re.search(r"--expect(.*?)\"\"\"", reads, re.S).group(1)
    passed = set(re.findall(r"(\w+)=\$\{", expect_block))
    unpassed = sorted(meaningful - passed)
    if unpassed:
        print("  FAIL  modules/reads.nf --expect")
        for k in unpassed:
            print(f"            {k} is compared by check_preprocessing.py but never passed to it")
        failures += 1
    else:
        print("  ok    modules/reads.nf passes every compared preprocessing parameter")

    print()
    print("params test: ok" if not failures else "params test: FAILURES above")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
