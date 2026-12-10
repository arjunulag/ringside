"""Turn saturation genome editing (SGE) scores into a table of protein variants.

The SGE file only has nucleotide changes (c.123A>G), so I translate each one
with the BRCA1 coding sequence and keep the missense changes.
"""
from __future__ import annotations

import csv
import itertools
import re
from collections import defaultdict
from dataclasses import dataclass

# Findlay et al. 2018 class cut-offs on the SGE function score.
LOF_MAX = -1.328   # below this: loss of function
FUNC_MIN = -0.748  # above this: functional

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AAS[i] for i, (a, b, c) in enumerate(itertools.product(_BASES, repeat=3))}

_SNV = re.compile(r"^[A-Z_0-9.]+:c\.(\d+)([ACGT])>([ACGT])$")


def read_fasta(path: str) -> str:
    with open(path) as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">"))


def translate(cds: str) -> str:
    return "".join(CODON_TABLE[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))


def classify(score: float) -> str:
    if score < LOF_MAX:
        return "LOF"
    if score > FUNC_MIN:
        return "FUNC"
    return "INT"


def snv_effect(hgvs_nt: str, cds: str):
    """Return (position, ref_aa, alt_aa) for a coding SNV, or None if not coding.

    Positions are 1-based protein positions. Intronic and UTR changes return None.
    """
    m = _SNV.match(hgvs_nt)
    if not m:
        return None
    n, ref, alt = int(m.group(1)), m.group(2), m.group(3)
    if n < 1 or n > len(cds):
        return None
    if cds[n - 1] != ref:
        raise ValueError(f"reference mismatch at c.{n}: file says {ref}, CDS has {cds[n - 1]}")
    codon_i = (n - 1) // 3
    codon = cds[codon_i * 3: codon_i * 3 + 3]
    mutant = list(codon)
    mutant[(n - 1) % 3] = alt
    return codon_i + 1, CODON_TABLE[codon], CODON_TABLE["".join(mutant)]


@dataclass
class Variant:
    pos: int
    wt: str
    mut: str
    score: float          # mean SGE function score over the SNVs that make this change
    rna_score: float      # mean SGE RNA score (low = the mRNA itself is lost, e.g. splicing)
    n_snvs: int

    @property
    def name(self) -> str:
        return f"{self.wt}{self.pos}{self.mut}"

    @property
    def label(self) -> str:
        return classify(self.score)


def missense_variants(scores_csv: str, cds: str, start: int = 1, end: int | None = None) -> list[Variant]:
    """Collapse SNVs to unique amino-acid changes between start and end (inclusive)."""
    groups: dict[tuple, list[tuple[float, float]]] = defaultdict(list)
    with open(scores_csv) as fh:
        for row in csv.DictReader(fh):
            eff = snv_effect(row["hgvs_nt"], cds)
            if eff is None:
                continue
            pos, wt, mut = eff
            if wt == mut or mut == "*" or wt == "*":
                continue
            if pos < start or (end is not None and pos > end):
                continue
            rna = float(row["score_rna"]) if row["score_rna"] not in ("NA", "") else float("nan")
            groups[(pos, wt, mut)].append((float(row["score"]), rna))
    out = []
    for (pos, wt, mut), vals in sorted(groups.items()):
        s = sum(v[0] for v in vals) / len(vals)
        r = sum(v[1] for v in vals) / len(vals)
        out.append(Variant(pos, wt, mut, s, r, len(vals)))
    return out


def mutate(seq: str, pos: int, wt: str, mut: str, offset: int = 1) -> str:
    """Apply a 1-based substitution to seq, where seq[0] is protein position `offset`."""
    i = pos - offset
    if seq[i] != wt:
        raise ValueError(f"expected {wt} at {pos}, found {seq[i]}")
    return seq[:i] + mut + seq[i + 1:]
