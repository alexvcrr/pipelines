#!/usr/bin/env python3
"""Synthetic data with a known answer for tests/test_host_separation.sh. Standard library only.

Writes into OUTDIR:
  host.fa                  the "host": chrA (25 kb) and chrM (5 kb), random sequence
  fastq/mix_R{1,2}.fastq.gz  860 pairs, 300 bp fragments, 150 bp reads:
      hostA_*   150 pairs, both mates from chrA
      hostM_*    50 pairs, both mates from chrM
      mic_*     600 pairs, both mates from a separate random "microbe" genome
      chimHM_*   40 pairs, R1 from the host, R2 from the microbe
      chimMH_*   20 pairs, R1 from the microbe, R2 from the host
  fastq_se/mix.fastq.gz    the R1 reads alone, for the single-end path

Expected, paired-end: 860 in, 260 host (200 with both mates on the host), 600 microbial.
Expected, single-end: 860 in, 240 host (hostA + hostM + chimHM), 620 microbial (mic + chimMH).
Random sequence does not align to unrelated random sequence, so these counts are exact.

    host_test_data.py OUTDIR
"""
import gzip
import os
import random
import sys

COMP = str.maketrans("ACGT", "TGCA")


def rnd(rng, n):
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(s):
    return s.translate(COMP)[::-1]


def fragment(rng, genome, length=300):
    s = rng.randrange(0, len(genome) - length)
    return genome[s:s + length]


def main(out):
    rng = random.Random(20261218)
    chrA, chrM, microbe = rnd(rng, 25000), rnd(rng, 5000), rnd(rng, 30000)
    os.makedirs(os.path.join(out, "fastq"), exist_ok=True)
    os.makedirs(os.path.join(out, "fastq_se"), exist_ok=True)
    with open(os.path.join(out, "host.fa"), "w") as fh:
        for name, seq in (("chrA", chrA), ("chrM", chrM)):
            fh.write(f">{name}\n")
            fh.writelines(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80))

    pairs = []
    for kind, n, src1, src2 in (("hostA", 150, chrA, None), ("hostM", 50, chrM, None),
                                ("mic", 600, microbe, None), ("chimHM", 40, chrA, microbe),
                                ("chimMH", 20, microbe, chrA)):
        for i in range(n):
            f1 = fragment(rng, src1)
            f2 = fragment(rng, src2) if src2 else f1
            pairs.append((f"{kind}_{i}", f1[:150], revcomp(f2[150:])))
    rng.shuffle(pairs)

    q = "I" * 150
    with gzip.open(os.path.join(out, "fastq", "mix_R1.fastq.gz"), "wt") as r1, \
         gzip.open(os.path.join(out, "fastq", "mix_R2.fastq.gz"), "wt") as r2, \
         gzip.open(os.path.join(out, "fastq_se", "mix.fastq.gz"), "wt") as se:
        for name, s1, s2 in pairs:
            r1.write(f"@{name} 1:N:0:1\n{s1}\n+\n{q}\n")
            r2.write(f"@{name} 2:N:0:1\n{s2}\n+\n{q}\n")
            se.write(f"@{name}\n{s1}\n+\n{q}\n")


if __name__ == "__main__":
    main(sys.argv[1])
