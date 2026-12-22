#!/usr/bin/env python3
"""Per-sample QC table for humann.nf: what went into HUMAnN and how much of it it could explain.

Called by humann_qc (humann/humann.nf). Reads from --indir:
  <id>_humann.log           HUMAnN's log (prescreen species, unaligned % after each search tier)
  <id>_genefamilies.tsv     HUMAnN gene families, RPK (for % UNMAPPED)
  <id>_pathabundance.tsv    HUMAnN pathways (for % UNINTEGRATED)
  <id>_fastp.json           fastp report (reads before/after trimming)
  <id>_host_stats.tsv       host separation counts; absent with --host_index=none
  profile_check.tsv         from check_profiles.py (profile source, index, unclassified %)

Writes --out with one row per sample. Read counts count each mate once, like fastp. Percentages:
  prescreen_taxa(_abundance_pct)  taxa above HUMAnN's prescreen threshold, and their summed MetaPhlAn abundance
  prescreen_taxa_with_pangenome / pangenome_abundance_pct
                              of those, the ones with a ChocoPhlAn pangenome HUMAnN searched, and their summed
                              abundance. The rest of the community reaches HUMAnN only through the translated
                              (DIAMOND) search and is not attributed to a species in the stratified tables.
  pangenomes_searched         pangenome files added to the nucleotide search (one taxon can bring several)
  species_with_nucleotide_hits  species with at least one nucleotide hit
  unaligned_after_nucleotide_pct / unaligned_after_translated_pct   as HUMAnN logs them
  unmapped_pct                UNMAPPED share of the unstratified gene-family total
  unintegrated_pct            UNINTEGRATED share of the unstratified pathway total
The lab SOP asks for % unmapped and % unintegrated per sample; this reports them and drops nothing.
Standard library only, so it runs in any environment.
"""
import argparse
import csv
import glob
import json
import os
import re

LOG_SUFFIX = "_humann.log"


def unstratified_share(path, feature):
    """Share of `feature` in the unstratified total of a HUMAnN table, and the number of other features."""
    total, value, n = 0.0, 0.0, 0
    with open(path) as fh:
        next(fh, None)
        for line in fh:
            name, _, rest = line.rstrip("\n").partition("\t")
            if "|" in name or not rest:
                continue
            x = float(rest.split("\t")[0])
            total += x
            if name == feature:
                value = x
            elif name not in ("UNMAPPED", "UNINTEGRATED"):
                n += 1 if x > 0 else 0
    return (100 * value / total if total else float("nan")), n


def parse_log(path):
    """Prescreen and alignment summaries from a HUMAnN 3.9 log.

    The prescreen logs one "Found <taxon> : x% of mapped reads ( <species>,... )" line per taxon above its
    threshold -- an SGB (t__SGB...) or, when the profile has no SGB row for it, a genus.species name -- and,
    at the default DEBUG level, one "Adding file to database: <genus>.<species>.centroids..." line per
    ChocoPhlAn pangenome it then searches. A taxon counts as having a pangenome when any of its listed
    species was added. Without the DEBUG lines (--log-level above DEBUG) those columns are left blank.
    """
    found, added = [], set()
    out = {"unaligned_after_nucleotide_pct": "", "unaligned_after_translated_pct": "",
           "species_with_nucleotide_hits": ""}
    with open(path) as fh:
        for line in fh:
            if m := re.search(r"Found (\S+) : ([\d.]+)% of mapped reads(?: \((.*)\))?", line):
                names = {m.group(1).split(".")[-1]}
                names |= {s.strip().split(".")[-1] for s in (m.group(3) or "").split(",") if s.strip()}
                found.append((float(m.group(2)), names))
            elif m := re.search(r"Adding file to database: (\S+?)\.centroids", line):
                added.add(m.group(1).split(".")[-1])
            elif m := re.search(r"Total bugs from nucleotide alignment: (\d+)", line):
                out["species_with_nucleotide_hits"] = int(m.group(1))
            elif m := re.search(r"Unaligned reads after nucleotide alignment: ([\d.]+) %", line):
                out["unaligned_after_nucleotide_pct"] = float(m.group(1))
            elif m := re.search(r"Unaligned reads after translated alignment: ([\d.]+) %", line):
                out["unaligned_after_translated_pct"] = float(m.group(1))
    out["prescreen_taxa"] = len(found)
    out["prescreen_taxa_abundance_pct"] = round(sum(a for a, _ in found), 4)
    if added or not found:
        out["pangenomes_searched"] = len(added)
        out["prescreen_taxa_with_pangenome"] = sum(1 for _, n in found if n & added)
        out["pangenome_abundance_pct"] = round(sum(a for a, n in found if n & added), 4)
    else:
        out["pangenomes_searched"] = out["prescreen_taxa_with_pangenome"] = out["pangenome_abundance_pct"] = ""
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", default=".")
    ap.add_argument("--out", default="humann_qc.tsv")
    a = ap.parse_args()

    profiles = {}
    pc = os.path.join(a.indir, "profile_check.tsv")
    if os.path.exists(pc):
        with open(pc) as fh:
            profiles = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    rows = []
    for log in sorted(glob.glob(os.path.join(a.indir, "*" + LOG_SUFFIX))):
        sid = os.path.basename(log)[:-len(LOG_SUFFIX)]
        row = {"sample_id": sid}
        fj = os.path.join(a.indir, f"{sid}_fastp.json")
        if os.path.exists(fj):
            with open(fj) as fh:
                fp = json.load(fh)["summary"]
            row["reads_before_fastp"] = fp["before_filtering"]["total_reads"]
            row["reads_after_fastp"] = fp["after_filtering"]["total_reads"]
        hs = os.path.join(a.indir, f"{sid}_host_stats.tsv")
        if os.path.exists(hs):
            with open(hs) as fh:
                h = next(csv.DictReader(fh, delimiter="\t"))
            per = 2 if h["layout"] == "paired_end" else 1
            row["host_reads_removed"] = int(h["host_fragments"]) * per
            row["reads_into_humann"] = int(h["microbial_fragments"]) * per
        else:
            row["host_reads_removed"] = ""
            row["reads_into_humann"] = row.get("reads_after_fastp", "")
        p = profiles.get(sid, {})
        row["profile_source"] = p.get("profile_source", "")
        row["mpa_index"] = p.get("mpa_index", "")
        row["metaphlan_unclassified_pct"] = p.get("metaphlan_unclassified_pct", "")
        row.update(parse_log(log))
        gf = os.path.join(a.indir, f"{sid}_genefamilies.tsv")
        pa = os.path.join(a.indir, f"{sid}_pathabundance.tsv")
        row["unmapped_pct"], row["gene_families_detected"] = unstratified_share(gf, "UNMAPPED")
        row["unintegrated_pct"], row["pathways_detected"] = unstratified_share(pa, "UNINTEGRATED")
        rows.append(row)

    if not rows:
        raise SystemExit(f"no *{LOG_SUFFIX} files in {a.indir}")
    fields = ["sample_id", "reads_before_fastp", "reads_after_fastp", "host_reads_removed", "reads_into_humann",
              "profile_source", "mpa_index", "metaphlan_unclassified_pct", "prescreen_taxa",
              "prescreen_taxa_abundance_pct", "prescreen_taxa_with_pangenome", "pangenome_abundance_pct",
              "pangenomes_searched", "species_with_nucleotide_hits", "unaligned_after_nucleotide_pct", "unaligned_after_translated_pct",
              "unmapped_pct", "unintegrated_pct", "gene_families_detected", "pathways_detected"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", restval="", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    print(f"QC for {len(rows)} sample(s) written to {a.out}")


if __name__ == "__main__":
    main()
