#!/usr/bin/env python
"""Reduce a Cayman sample x CAZy-label RPKM table to the summary units of Ducarmon, Karcher et al. 2026 (doi:10.1038/s41564-026-02318-2)
(Nat Microbiol, Cayman paper): substrate-group sums, Mucin:DF and GAG:DF ratios, CAZyme richness and a Canberra PCoA.

Called by CAYMAN_UNITS (workflow/modules/local/cayman.nf); every value comes from config.yaml `cayman:`.

substrate map (columns label, family, level, substrate): built from the paper's Supplementary Table 1 by
scripts/build_cayman_substrate_map.py (FUNCTION_AT_DESTINATION_1/2/3 = L1/L2/L3; Unknown/Other dropped). A
polyspecific label counts towards every group it is annotated to, as in the paper.

Outputs (--outdir):
  cayman_substrate_rpkm.tsv  long: sample_id, level, substrate, rpkm, n_labels, n_labels_detected
  cayman_units.tsv           sample_id x units: log2 RPKM of the L1 groups and the main L3 groups, log2 Mucin:DF and
                             GAG:DF, CAZyme richness (labels > --richness-rpkm), CAZy PCo1-3
  cayman_pcoa.tsv            sample_id x PCo1..N (Canberra distance on RPKM; skbio.stats.ordination.pcoa)
  cayman_pcoa_variance.tsv   proportion explained per axis
  cayman_canberra.tsv        sample x sample Canberra distance matrix
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform
from skbio import DistanceMatrix
from skbio.stats.ordination import pcoa

L1_UNITS = ["DF", "Mucin", "GAG", "PG", "Glycogen"]
L3_UNITS = ["Pectin", "Hemicellulose", "Cellulose", "Gum", "Mannans_and_Heteromannans", "Amylose_and_Amylopectin",
            "Fructan", "Alpha-Galactooligosacharides", "Glycoprotein", "Chitin"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rpkm", required=True)
    ap.add_argument("--substrate-map", required=True)
    ap.add_argument("--richness-rpkm", type=float, required=True)
    ap.add_argument("--pcoa-axes", type=int, required=True)
    ap.add_argument("--outdir", default=".")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    out = lambda name: os.path.join(a.outdir, name)

    X = pd.read_csv(a.rpkm, sep="\t", index_col=0)
    smap = pd.read_csv(a.substrate_map)
    unmapped = sorted(set(X.columns) - set(smap.label))
    print(f"{X.shape[0]} samples x {X.shape[1]} labels; {len(unmapped)} labels without a substrate annotation: "
          f"{', '.join(unmapped[:20])}{' ...' if len(unmapped) > 20 else ''}")

    # --- substrate-group sums, every level
    rows = []
    for (lvl, sub), g in smap.groupby(["level", "substrate"]):
        labs = sorted(set(g.label) & set(X.columns))
        s = X[labs].sum(1) if labs else pd.Series(0.0, index=X.index)
        rows.append(pd.DataFrame({"sample_id": X.index, "level": lvl, "substrate": sub, "rpkm": s.values,
                                  "n_labels": g.label.nunique(), "n_labels_detected": len(labs)}))
    long = pd.concat(rows, ignore_index=True)
    long.to_csv(out("cayman_substrate_rpkm.tsv"), sep="\t", index=False)
    SUB = long.pivot_table(index="sample_id", columns=["level", "substrate"], values="rpkm").reindex(X.index)

    # --- summary units (paper's top-level groups and the main dietary-fibre / host-glycan subgroups)
    cols = [("L1", u) for u in L1_UNITS if ("L1", u) in SUB] + [("L3", u) for u in L3_UNITS if ("L3", u) in SUB]
    S = SUB[cols].copy()
    S.columns = [c[1] for c in cols]
    # Zero group sums are floored at the smallest positive group sum in the table before the log (declared choice;
    # affects only groups absent from a sample).
    pos = S[S > 0].min().min()
    U = np.log2(S.clip(lower=pos))
    U.columns = [f"{c} (log2 RPKM)" for c in U.columns]
    if {"Mucin", "DF"} <= set(S):
        U["Mucin:DF (log2 ratio)"] = np.log2(S.Mucin.clip(lower=pos) / S.DF.clip(lower=pos))
    if {"GAG", "DF"} <= set(S):
        U["GAG:DF (log2 ratio)"] = np.log2(S.GAG.clip(lower=pos) / S.DF.clip(lower=pos))
    U[f"CAZyme richness (> {a.richness_rpkm:g} RPKM)"] = (X > a.richness_rpkm).sum(1).astype(float)

    # --- Canberra distance (scipy: terms with 0/0 count as 0) and classical PCoA (scikit-bio)
    D = squareform(pdist(X.values.astype(float), metric="canberra"))
    dm = DistanceMatrix(D, ids=[str(i) for i in X.index])
    k = min(a.pcoa_axes, len(X) - 1)
    res = pcoa(dm, number_of_dimensions=k) if k > 0 else None
    if res is not None:
        P = res.samples.iloc[:, :k].copy()
        P.index = X.index
        P.columns = [f"PCo{i + 1}" for i in range(P.shape[1])]
        var = pd.DataFrame({"axis": P.columns, "eigenvalue": res.eigvals.values[:k],
                            "proportion_explained": res.proportion_explained.values[:k]})
        for i in range(min(3, P.shape[1])):
            U[f"CAZy PCo{i + 1}"] = P.iloc[:, i]
    else:
        P = pd.DataFrame(index=X.index)
        var = pd.DataFrame(columns=["axis", "eigenvalue", "proportion_explained"])

    U.index.name = P.index.name = "sample_id"
    U.to_csv(out("cayman_units.tsv"), sep="\t")
    P.to_csv(out("cayman_pcoa.tsv"), sep="\t")
    var.to_csv(out("cayman_pcoa_variance.tsv"), sep="\t", index=False)
    pd.DataFrame(D, index=X.index, columns=X.index).rename_axis("sample_id").to_csv(out("cayman_canberra.tsv"), sep="\t")
    print(f"{U.shape[1]} units written; PCoA proportion explained: "
          + ", ".join(f"{ax} {v:.1%}" for ax, v in zip(var.axis[:3], var.proportion_explained[:3])))


if __name__ == "__main__":
    main()
