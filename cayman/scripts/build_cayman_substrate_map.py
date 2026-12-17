#!/usr/bin/env python
"""Build the CAZy label -> substrate group map used by cayman_units.py.

Source: the Cayman paper's curated scheme (Ducarmon, Karcher et al. 2026, doi:10.1038/s41564-026-02318-2, Supplementary Table 1; cayman_paper repo
data/Glycan_Annotations/20250219_Table_S1_incl_dbCAN3_annotations.xlsx). Levels: L1 = FUNCTION_AT_DESTINATION_1
(DF, Mucin, GAG, PG, Glycogen), L2 = _2, L3 = _3. Polyspecific labels belong to several groups; Unknown/Other dropped.
The output is pinned in config/databases.yaml (cayman_substrate_map); re-run only to rebuild it.

Usage: build_cayman_substrate_map.py TABLE_S1.xlsx OUT.csv
"""
import sys

import pandas as pd


def main(src, dst):
    x = pd.read_excel(src)
    rows = []
    for _, r in x.iterrows():
        for lvl, col in [("L1", "FUNCTION_AT_DESTINATION_1"), ("L2", "FUNCTION_AT_DESTINATION_2"),
                         ("L3", "FUNCTION_AT_DESTINATION_3")]:
            if pd.isna(r[col]):
                continue
            for s in str(r[col]).split(","):
                s = s.strip()
                if s and s not in ("Unknown", "Other"):
                    rows.append({"label": str(r.Subfamily).strip(), "family": str(r.Family).strip(),
                                 "level": lvl, "substrate": s})
    m = pd.DataFrame(rows).drop_duplicates()
    m.to_csv(dst, index=False)
    print(m.groupby(["level", "substrate"]).label.nunique().to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
