#!/usr/bin/env python3
"""Check the MetaPhlAn profiles humann.nf is about to hand to HUMAnN, all at once, before HUMAnN starts.

Called by check_profiles (humann/humann.nf). Profiles are <sample_id>_metaphlan.txt in --indir, either made
by this run (modules/metaphlan.nf) or supplied with --metaphlan_profiles (normally metaphlan.nf output).

Fails (exit 1, every problem listed) when:
  * a sample has reads but no profile, so it would never be profiled;
  * a profile was made with a different MetaPhlAn index than --mpa_index. Profiles from different indexes
    are not comparable, so one run never mixes them, and the index is what the outputs say they used;
  * the index is not one this HUMAnN accepts (--require-family: HUMAnN 3.9 accepts the vJun23 databases
    for MetaPhlAn 4 and rejects others, e.g. MetaPhlAn 4.2's vJan25, after its own work has started);
  * a profile is not the plain `-t rel_ab` table. HUMAnN reads the abundance from the last numeric column,
    so a rel_ab_w_read_stats table would give it read counts in place of percentages without an error.
Profiles with no matching reads are listed as a warning and not used.

Writes --out: one row per sample with the index, where the profile came from, the reads MetaPhlAn
processed, the unclassified percentage and the MetaPhlAn command line recorded in the profile.
Standard library only, so it runs in any environment.
"""
import argparse
import csv
import os
import re
import sys

SUFFIX = "_metaphlan.txt"
REL_AB_COLUMNS = ["clade_name", "NCBI_tax_id", "relative_abundance", "additional_species"]


def read_header(path):
    """Return (comment lines, UNCLASSIFIED percentage or None)."""
    comments, unclassified = [], None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                comments.append(line.rstrip("\n"))
                continue
            if line.startswith("UNCLASSIFIED\t"):
                unclassified = line.rstrip("\n").split("\t")[2]
            break
    return comments, unclassified


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", required=True)
    ap.add_argument("--samples", required=True, help="comma-separated sample IDs that have reads")
    ap.add_argument("--expect-index", required=True)
    ap.add_argument("--require-family", required=True, help="database family the HUMAnN in use accepts")
    ap.add_argument("--source", required=True, choices=["pipeline", "provided"])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    errors, rows = [], []
    if a.require_family not in a.expect_index:
        errors.append(f"--mpa_index {a.expect_index} is not a {a.require_family} database, which is what "
                      f"this HUMAnN accepts for MetaPhlAn 4 profiles (see humann/README.md)")

    samples = sorted(s for s in a.samples.split(",") if s)
    profiles = {f[:-len(SUFFIX)]: os.path.join(a.indir, f)
                for f in os.listdir(a.indir) if f.endswith(SUFFIX)}

    missing = [s for s in samples if s not in profiles]
    if missing:
        errors.append(f"{len(missing)} sample(s) have reads but no <sample>{SUFFIX}: {', '.join(missing)}")
    extra = sorted(set(profiles) - set(samples))
    if extra:
        print(f"WARNING: {len(extra)} profile(s) have no reads in this run and are not used: "
              f"{', '.join(extra)}", file=sys.stderr)

    for s in samples:
        if s not in profiles:
            continue
        comments, unclassified = read_header(profiles[s])
        if not comments:
            errors.append(f"{s}: profile is empty or has no MetaPhlAn header")
            continue
        index = comments[0].lstrip("#").strip()
        if index != a.expect_index:
            errors.append(f"{s}: profile was made with {index or '(no index line)'}, not {a.expect_index}")
        columns = next((c.lstrip("#").split("\t") for c in comments if c.startswith("#clade_name")), None)
        if columns != REL_AB_COLUMNS:
            errors.append(f"{s}: not a `-t rel_ab` profile (columns: {columns}); HUMAnN would misread it")
        command = next((c.lstrip("#") for c in comments[1:2]), "")
        reads = next((m.group(1) for c in comments if (m := re.match(r"#(\d+) reads processed", c))), "")
        rows.append({"sample_id": s, "profile_source": a.source, "mpa_index": index,
                     "metaphlan_reads_processed": reads,
                     "metaphlan_unclassified_pct": unclassified if unclassified is not None else "",
                     "metaphlan_command": command})

    if not samples:
        errors.append("no sample IDs were given, so there is nothing to profile")
    if errors:
        print("MetaPhlAn profiles cannot be used for HUMAnN:", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        sys.exit(1)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} profile(s) checked: index {a.expect_index}, source {a.source}")


if __name__ == "__main__":
    main()
