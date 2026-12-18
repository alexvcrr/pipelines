#!/usr/bin/env python
"""Merge per-sample Cayman profiles into sample x CAZy-label tables and a per-sample QC table.

Called by CAYMAN_MERGE (cayman/cayman.nf). Inputs in --indir: <sample_id>.cazy.txt.gz from
`cayman profile`, <sample_id>_fastp.json and, when host reads were removed, <sample_id>_host_stats.tsv.

Outputs (--outdir):
  cayman_rpkm.tsv   sample_id x CAZy label, combined_rpkm (unique + share of multi-mappers; the unit the Cayman
                    paper uses)
  cayman_raw.tsv    sample_id x CAZy label, combined_raw read counts
  cayman_qc.tsv     per sample: reads before/after fastp, fastp retention, host reads removed, reads into
                    Cayman, reads aligned, reads passing the identity/length filters (the RPKM denominator),
                    pass rate (passing / into Cayman), labels detected, total CAZyme RPKM.
                    Has a sample_id column so QC_GATES can use it.
All read counts are single reads (each mate counts once), as in fastp and Cayman.
"""
import argparse
import glob
import json
import os
import re

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=".")
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()

    rpkm, raw, qc = {}, {}, []
    files = sorted(glob.glob(os.path.join(a.indir, "*.cazy.txt.gz")) + glob.glob(os.path.join(a.indir, "*.cazy.txt")))
    for f in files:
        sid = re.sub(r"\.cazy\.txt(\.gz)?$", "", os.path.basename(f))
        t = pd.read_csv(f, sep="\t", index_col=0)
        # Cayman writes combined_* (unique + shared share of multi-mapping reads) only when some reads map to more
        # than one gene; without multi-mappers combined == uniq and only uniq_* is written (seen on the test data).
        kind = "combined" if "combined_raw" in t.columns else "uniq"
        meta = t.loc[["total_reads", "filtered_reads"], f"{kind}_raw"]
        t = t.drop(["total_reads", "filtered_reads"], errors="ignore")
        rpkm[sid], raw[sid] = t[f"{kind}_rpkm"], t[f"{kind}_raw"]
        row = {"sample_id": sid, "count_columns": kind, "reads_aligned": float(meta["total_reads"]),
               "reads_passing_filters": float(meta["filtered_reads"])}
        fj = os.path.join(a.indir, f"{sid}_fastp.json")
        if os.path.exists(fj):
            with open(fj) as fh:
                fp = json.load(fh)["summary"]
            row["reads_before_fastp"] = fp["before_filtering"]["total_reads"]
            row["reads_after_fastp"] = fp["after_filtering"]["total_reads"]
            row["fastp_retention"] = row["reads_after_fastp"] / row["reads_before_fastp"]
        # With host removal, what Cayman received is the microbial reads, not everything fastp kept, so
        # that is the pass-rate denominator. Fragments are pairs for paired-end data; reads count mates.
        hs = os.path.join(a.indir, f"{sid}_host_stats.tsv")
        if os.path.exists(hs):
            h = pd.read_csv(hs, sep="\t").iloc[0]
            per = 2 if h["layout"] == "paired_end" else 1
            row["host_reads_removed"] = float(h["host_fragments"]) * per
            row["reads_into_cayman"] = float(h["microbial_fragments"]) * per
        elif "reads_after_fastp" in row:
            row["reads_into_cayman"] = row["reads_after_fastp"]
        if "reads_into_cayman" in row:
            row["pass_rate"] = row["reads_passing_filters"] / row["reads_into_cayman"] if row["reads_into_cayman"] else 0.0
        row["labels_detected"] = int((t[f"{kind}_rpkm"] > 0).sum())
        row["labels_gt1_rpkm"] = int((t[f"{kind}_rpkm"] > 1).sum())
        row["total_cazyme_rpkm"] = float(t[f"{kind}_rpkm"].sum())
        qc.append(row)

    if not rpkm:
        raise SystemExit("ERROR: no *.cazy.txt(.gz) files found in " + a.indir)
    R = pd.DataFrame(rpkm).T.fillna(0.0).sort_index()
    C = pd.DataFrame(raw).T.fillna(0.0).reindex(R.index)
    R = R.loc[:, R.sum() > 0]
    R = R[sorted(R.columns)]
    C = C[R.columns]
    R.index.name = C.index.name = "sample_id"
    os.makedirs(a.outdir, exist_ok=True)
    R.to_csv(os.path.join(a.outdir, "cayman_rpkm.tsv"), sep="\t")
    C.to_csv(os.path.join(a.outdir, "cayman_raw.tsv"), sep="\t")
    Q = pd.DataFrame(qc).sort_values("sample_id")
    Q.to_csv(os.path.join(a.outdir, "cayman_qc.tsv"), sep="\t", index=False)
    print(f"{len(R)} samples, {R.shape[1]} CAZy labels detected")
    print(Q.set_index("sample_id").describe().T[["min", "50%", "max"]].round(3).to_string())


if __name__ == "__main__":
    main()
