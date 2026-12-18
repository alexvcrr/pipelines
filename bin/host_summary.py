#!/usr/bin/env python3
"""Merge per-sample host-separation counts into one table: how much of each library was host DNA.

Called by host_summary (modules/preprocess.nf). Inputs in --indir: <id>_host_stats.tsv written by
host_deplete, and <id>_fastp.json.

Output (--out), one row per sample:
  sample_id, layout
  reads_before_fastp, reads_after_fastp  single reads (each mate counts once), from fastp
  fragments_in          fragments entering host separation: read pairs (paired_end) or reads (single_end)
  host_fragments        pairs with at least one mate aligned to the host
  microbial_fragments   pairs with neither mate aligned: the reads every downstream pipeline uses
  host_both_mates       host pairs with both mates aligned (paired_end only); the rest had one mate on host
  host_fraction         host_fragments / fragments_in
  host_to_microbial     host_fragments / microbial_fragments (NA when there are no microbial fragments)
  log10_host_to_microbial
  low_microbial         microbial_fragments < --min-microbial (flag only; nothing is dropped here)
  high_host             host_fraction > --flag-host-fraction (flag only)

These are READ ratios, i.e. a proxy for the share of sequenced DNA that came from the host. They are not
cell ratios: a human genome is roughly a thousand times larger than a bacterial one, so one host cell
contributes far more reads than one bacterial cell. Compare them between samples, not against cell counts.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import sys

import pandas as pd


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=".")
    ap.add_argument("--out", default="host_summary.tsv")
    ap.add_argument("--min-microbial", type=float, required=True)
    ap.add_argument("--flag-host-fraction", type=float, required=True)
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.indir, "*_host_stats.tsv")))
    if not files:
        print(f"ERROR: no *_host_stats.tsv in {a.indir}", file=sys.stderr)
        return 1
    S = pd.concat([pd.read_csv(f, sep="\t", dtype={"sample_id": str}) for f in files], ignore_index=True)
    if S.sample_id.duplicated().any():
        print(f"ERROR: duplicated sample_id: {sorted(S.sample_id[S.sample_id.duplicated()])}", file=sys.stderr)
        return 1

    fastp = {}
    for f in glob.glob(os.path.join(a.indir, "*_fastp.json")):
        sid = re.sub(r"_fastp\.json$", "", os.path.basename(f))
        with open(f) as fh:
            summ = json.load(fh).get("summary", {})
        if summ:
            fastp[sid] = (summ["before_filtering"]["total_reads"], summ["after_filtering"]["total_reads"])
    S["reads_before_fastp"] = S.sample_id.map(lambda s: fastp.get(s, (math.nan, math.nan))[0])
    S["reads_after_fastp"] = S.sample_id.map(lambda s: fastp.get(s, (math.nan, math.nan))[1])

    n_in = S.fragments_in.astype(float)
    host = S.host_fragments.astype(float)
    mic = S.microbial_fragments.astype(float)
    S["host_fraction"] = (host / n_in).where(n_in > 0)
    S["host_to_microbial"] = (host / mic).where(mic > 0)
    S["log10_host_to_microbial"] = S.host_to_microbial.where(S.host_to_microbial > 0).map(math.log10)
    S["low_microbial"] = mic < a.min_microbial
    S["high_host"] = S.host_fraction > a.flag_host_fraction

    cols = ["sample_id", "layout", "reads_before_fastp", "reads_after_fastp", "fragments_in",
            "host_fragments", "microbial_fragments", "host_both_mates", "host_fraction",
            "host_to_microbial", "log10_host_to_microbial", "low_microbial", "high_host"]
    S = S[cols].sort_values("sample_id")
    S.to_csv(a.out, sep="\t", index=False, na_rep="NA")

    print(f"{len(S)} samples; host fraction median {S.host_fraction.median():.4f} "
          f"(range {S.host_fraction.min():.4f}-{S.host_fraction.max():.4f})")
    for flag, what in [("low_microbial", f"fewer than {a.min_microbial:g} microbial fragments"),
                       ("high_host", f"host fraction above {a.flag_host_fraction:g}")]:
        hit = S.sample_id[S[flag]].tolist()
        if hit:
            print(f"FLAG {flag}: {len(hit)} sample(s) with {what}: {', '.join(hit)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
