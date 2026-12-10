"""Baselines that use no 3D structure at all.

1. MSA log-odds: how much less common the new amino acid is than the original one
   at that position, across related sequences.
2. BLOSUM62: a textbook table of how often one amino acid swaps for another in evolution.

Both are written so that a higher number means "more likely harmful".
"""
from __future__ import annotations

import csv
import math

AAS = "ACDEFGHIKLMNPQRSTVWY"


def read_msa(path: str) -> list[str]:
    """Read an MSA as .a3m or .csv (key,sequence). Lowercase insertions are dropped."""
    seqs: list[str] = []
    if path.endswith(".csv"):
        with open(path) as fh:
            for row in csv.DictReader(fh):
                seqs.append(row["sequence"])
    else:
        cur: list[str] = []
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if line.startswith(">"):
                    if cur:
                        seqs.append("".join(cur))
                    cur = []
                elif line:
                    cur.append(line)
        if cur:
            seqs.append("".join(cur))
    aligned = ["".join(c for c in s if not c.islower()) for s in seqs]
    n = len(aligned[0])
    return [s for s in aligned if len(s) == n]


def column_counts(msa: list[str]) -> list[dict[str, int]]:
    n = len(msa[0])
    cols = [dict.fromkeys(AAS, 0) for _ in range(n)]
    for s in msa:
        for i, c in enumerate(s):
            if c in cols[i]:
                cols[i][c] += 1
    return cols


def msa_logodds(cols: list[dict[str, int]], idx0: int, wt: str, mut: str, pseudo: float = 1.0) -> float:
    """log(freq(wt)) - log(freq(mut)) at 0-based column idx0. Higher = mutant is rarer."""
    c = cols[idx0]
    total = sum(c.values()) + pseudo * len(AAS)
    fw = (c[wt] + pseudo) / total
    fm = (c[mut] + pseudo) / total
    return math.log(fw) - math.log(fm)


def blosum_harm(matrix, wt: str, mut: str) -> float:
    """Negative BLOSUM62 score, so dissimilar swaps score higher."""
    return -float(matrix[wt][mut])
