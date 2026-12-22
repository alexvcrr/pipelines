#!/usr/bin/env python3
"""Per-sample QC table for meteor.nf: how many reads reached Meteor2, and how much of them it explained.

Called by meteor_qc (meteor/meteor.nf). Reads from --indir:
  <id>_fastp.json             shared preprocessing: reads before/after fastp
  <id>_host_stats.tsv         host separation counts; absent with --host_index=none
  <id>_meteor_lenfilter.json  meteor.nf's length filter (fastp, length rule only); absent with
                              --meteor_min_length=0
  <prefix>_qc.tsv             Meteor2's own per-sample QC, written by meteor merge (one row per sample,
                              first column "sample")

Writes --out with one row per sample: read counts through every step, then Meteor2's columns unchanged
(e.g. total_read_count, mapped_reads, mapped_read_rate, msp_richness, msp_signal_rate), as Meteor2 reports
them. Read counts from fastp count each mate once. Nothing is dropped here: this is a report, not a gate.
Standard library only, so it runs in any environment.
"""
import argparse
import csv
import glob
import json
import os

LEN_SUFFIX = "_meteor_lenfilter.json"
FASTP_SUFFIX = "_fastp.json"


def fastp_counts(path):
    with open(path) as fh:
        s = json.load(fh)["summary"]
    return s["before_filtering"]["total_reads"], s["after_filtering"]["total_reads"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=".")
    ap.add_argument("--out", default="meteor_sample_qc.tsv")
    a = ap.parse_args()

    meteor = {}
    meteor_cols = []
    for q in sorted(glob.glob(os.path.join(a.indir, "*_qc.tsv"))):
        with open(q) as fh:
            r = csv.DictReader(fh, delimiter="\t")
            first = r.fieldnames[0]
            meteor_cols += [c for c in r.fieldnames[1:] if c not in meteor_cols]
            for row in r:
                meteor[row[first]] = row

    samples = {os.path.basename(f)[:-len(LEN_SUFFIX)] for f in glob.glob(os.path.join(a.indir, "*" + LEN_SUFFIX))}
    samples |= {os.path.basename(f)[:-len(FASTP_SUFFIX)] for f in glob.glob(os.path.join(a.indir, "*" + FASTP_SUFFIX))}
    samples |= set(meteor)
    if not samples:
        raise SystemExit(f"no per-sample QC inputs in {a.indir}")

    rows = []
    for sid in sorted(samples):
        row = {"sample_id": sid}
        fj = os.path.join(a.indir, sid + FASTP_SUFFIX)
        if os.path.exists(fj):
            row["reads_before_fastp"], row["reads_after_fastp"] = fastp_counts(fj)
        hs = os.path.join(a.indir, f"{sid}_host_stats.tsv")
        if os.path.exists(hs):
            with open(hs) as fh:
                h = next(csv.DictReader(fh, delimiter="\t"))
            per = 2 if h["layout"] == "paired_end" else 1
            row["host_reads_removed"] = int(h["host_fragments"]) * per
            row["reads_after_host_removal"] = int(h["microbial_fragments"]) * per
        else:
            row["host_reads_removed"] = ""
            row["reads_after_host_removal"] = row.get("reads_after_fastp", "")
        lj = os.path.join(a.indir, sid + LEN_SUFFIX)
        if os.path.exists(lj):
            before, after = fastp_counts(lj)
            row["length_filter_removed"] = before - after
            row["length_filter_removed_pct"] = round(100 * (before - after) / before, 4) if before else ""
            row["reads_into_meteor"] = after
        else:
            row["length_filter_removed"] = row["length_filter_removed_pct"] = ""
            row["reads_into_meteor"] = row["reads_after_host_removal"]
        m = meteor.get(sid)
        row["in_meteor_qc"] = "yes" if m else "no"
        for c in meteor_cols:
            row[c] = (m or {}).get(c, "")
        rows.append(row)

    missing = [r["sample_id"] for r in rows if r["in_meteor_qc"] == "no"]
    if missing and meteor:
        print(f"WARNING: not in Meteor2's QC table: {', '.join(missing)}")

    fields = ["sample_id", "reads_before_fastp", "reads_after_fastp", "host_reads_removed",
              "reads_after_host_removal", "length_filter_removed", "length_filter_removed_pct",
              "reads_into_meteor", "in_meteor_qc"] + meteor_cols
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", restval="", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"QC for {len(rows)} sample(s) written to {a.out}")


if __name__ == "__main__":
    main()
