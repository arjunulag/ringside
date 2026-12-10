"""Does knowing where a residue sits in the 3D structure help call BRCA1 variants?

Inputs (see scripts/fetch_data.sh): SGE scores, BRCA1 sequence, PDB 1JM7, the AlphaFold model,
and the MSA in inputs/. Writes results/variants.csv, results/positions.csv and results/summary.json.
"""
from __future__ import annotations

import csv
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from Bio.Align import substitution_matrices  # noqa: E402

from ringside.baselines import blosum_harm, column_counts, msa_logodds, read_msa  # noqa: E402
from ringside.stats import auroc, bootstrap_auroc, grouped_cv_predict  # noqa: E402
from ringside.structure import (  # noqa: E402
    ca_bfactors, ca_coords, contact_count, min_distance, read_cif_atoms, residue_atoms, zinc_ligands,
)
from ringside.variants import missense_variants, read_fasta, translate  # noqa: E402

RAW = os.path.join(ROOT, "data", "raw")
RESULTS = os.path.join(ROOT, "results")
MSA = os.path.join(ROOT, "inputs", "brca1_1-103_msa.csv")

START, END = 2, 101     # SGE covers residues 1-101 of the RING exons; Met1 (start codon) is left out
RNA_MIN = -1.0          # drop variants whose mRNA is depleted: likely a splicing effect, not the protein
N_CV_SEEDS = 20

FEATURES = {
    # name: (column, sign). sign makes "higher = more likely harmful" for every feature
    "conservation (MSA)": ("msa_logodds", 1),
    "BLOSUM62": ("blosum62", 1),
    "burial, NMR structure": ("exp_contacts", 1),
    "closeness to zinc, NMR": ("exp_zn_dist", -1),
    "closeness to BARD1, NMR": ("exp_bard1_dist", -1),
    "burial, AlphaFold": ("af_contacts", 1),
    "closeness to zinc site, AlphaFold": ("af_zn_dist", -1),
    "AlphaFold pLDDT": ("af_plddt", 1),
}

MODELS = {
    "conservation only": ["msa_logodds", "blosum62"],
    "NMR structure only": ["exp_contacts", "exp_zn_dist", "exp_bard1_dist"],
    "conservation + NMR structure": ["msa_logodds", "blosum62", "exp_contacts", "exp_zn_dist", "exp_bard1_dist"],
    "conservation + AlphaFold structure": ["msa_logodds", "blosum62", "af_contacts", "af_zn_dist", "af_plddt"],
}


def position_features(prot: str) -> tuple[dict[int, dict], dict]:
    exp = read_cif_atoms(os.path.join(RAW, "1JM7.cif"), model=1)
    af_all = read_cif_atoms(os.path.join(RAW, "AF-P38398.cif"))
    af = [a for a in af_all if a.resnum <= 103]

    # the NMR structure must be BRCA1 1-103 with the same sequence
    three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
             "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
             "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
    exp_seq = {a.resnum: three[a.resname] for a in exp if a.chain == "A" and a.name == "CA"}
    mismatches = [r for r, aa in exp_seq.items() if prot[r - 1] != aa]
    af_seq = {a.resnum: three[a.resname] for a in af if a.name == "CA"}
    assert all(prot[r - 1] == aa for r, aa in af_seq.items()), "AlphaFold sequence mismatch"

    lig = zinc_ligands(exp, "A")
    zn_atoms = np.array([a.xyz for k, a in enumerate(x for x in exp if x.element.upper() == "ZN") if k in lig])
    bard1 = np.array([a.xyz for a in exp if a.chain == "B" and not a.is_het])
    exp_ca = ca_coords(exp, "A")
    af_ca = ca_coords(af, "A")
    af_pl = ca_bfactors(af, "A")

    # zinc sites in the AlphaFold model (which has no ions): centroid of the same ligand atoms
    af_index = {(a.resnum, a.name): a.xyz for a in af}
    af_sites = np.array([np.mean([af_index[p] for p in pairs if p in af_index], axis=0) for pairs in lig.values()])

    feats = {}
    for r in range(START, END + 1):
        ra = residue_atoms(exp, "A", r)
        feats[r] = {
            "exp_contacts": contact_count(exp_ca, r),
            "exp_zn_dist": round(min_distance(ra, zn_atoms), 3),
            "exp_bard1_dist": round(min_distance(ra, bard1), 3),
            "af_contacts": contact_count(af_ca, r),
            "af_zn_dist": round(min_distance(residue_atoms(af, "A", r), af_sites), 3),
            "af_plddt": af_pl[r],
            "zn_ligand": int(any(r == p[0] for pairs in lig.values() for p in pairs)),
        }
    info = {
        "nmr_model": 1,
        "nmr_seq_mismatches": mismatches,
        "zinc_ligands_nmr": {f"zinc_{k + 1}": [f"{prot[p[0] - 1]}{p[0]}:{p[1]}" for p in v] for k, v in enumerate(lig.values())},
    }
    return feats, info


def main() -> None:
    cds = read_fasta(os.path.join(RAW, "NM_007294.3_cds.fa"))
    prot = read_fasta(os.path.join(RAW, "NP_009225.1.fa"))
    assert translate(cds).rstrip("*") == prot

    allv = missense_variants(os.path.join(RAW, "brca1_sge_scores.csv"), cds, START, END)
    feats, info = position_features(prot)
    msa = read_msa(MSA)
    assert msa[0] == prot[:103], "MSA query row is not BRCA1 1-103"
    cols = column_counts(msa)
    blosum = substitution_matrices.load("BLOSUM62")

    rows = []
    for v in allv:
        row = {"variant": v.name, "pos": v.pos, "wt": v.wt, "mut": v.mut, "sge_score": round(v.score, 4),
               "rna_score": round(v.rna_score, 4), "n_snvs": v.n_snvs, "label": v.label,
               "msa_logodds": round(msa_logodds(cols, v.pos - 1, v.wt, v.mut), 4),
               "blosum62": blosum_harm(blosum, v.wt, v.mut)}
        row.update(feats[v.pos])
        row["eligible"] = int(v.label in ("LOF", "FUNC") and v.rna_score >= RNA_MIN)
        rows.append(row)

    os.makedirs(RESULTS, exist_ok=True)
    with open(os.path.join(RESULTS, "variants.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    el = [r for r in rows if r["eligible"]]
    y = np.array([r["label"] == "LOF" for r in el], dtype=int)
    pos = np.array([r["pos"] for r in el])

    def col(c):
        return np.array([float(r[c]) for r in el])

    singles = {}
    for name, (c, sign) in FEATURES.items():
        s = sign * col(c)
        a, lo, hi = bootstrap_auroc(s[y == 1], s[y == 0])
        singles[name] = {"auroc": round(a, 3), "ci95": [round(lo, 3), round(hi, 3)]}

    # Cross-validated models, folds grouped by position, repeated over seeds
    models, oof = {}, {}
    for name, cs in MODELS.items():
        X = np.column_stack([col(c) for c in cs])
        per_seed = []
        for sd in range(N_CV_SEEDS):
            p = grouped_cv_predict(X, y, pos, k=5, seed=sd, l2=1.0)
            per_seed.append(auroc(p[y == 1], p[y == 0]))
            if sd == 0:
                oof[name] = p
        a0, lo, hi = bootstrap_auroc(oof[name][y == 1], oof[name][y == 0])
        models[name] = {"features": cs, "auroc_seed0": round(a0, 3), "ci95_seed0": [round(lo, 3), round(hi, 3)],
                        "auroc_mean_over_seeds": round(float(np.mean(per_seed)), 3),
                        "auroc_sd_over_seeds": round(float(np.std(per_seed)), 3)}

    # Paired bootstrap for the gain from adding structure (same variants in each resample)
    rng = np.random.default_rng(0)
    base = oof["conservation only"]
    gains = {}
    for name in ("conservation + NMR structure", "conservation + AlphaFold structure"):
        other = oof[name]
        diffs = []
        li, ni = np.where(y == 1)[0], np.where(y == 0)[0]
        for _ in range(2000):
            bl, bn = rng.choice(li, len(li)), rng.choice(ni, len(ni))
            diffs.append(auroc(other[bl], other[bn]) - auroc(base[bl], base[bn]))
        gains[name] = {"auroc_gain": round(auroc(other[y == 1], other[y == 0]) - auroc(base[y == 1], base[y == 0]), 3),
                       "ci95": [round(float(np.percentile(diffs, 2.5)), 3), round(float(np.percentile(diffs, 97.5)), 3)]}

    # Where do the models disagree? Look at broken variants at the top/bottom of each ranking.
    def rank_frac(p):
        order = p.argsort().argsort()
        return order / (len(p) - 1)

    rb, rs = rank_frac(base), rank_frac(oof["conservation + NMR structure"])
    missed_by_cons = [(el[i]["variant"], round(float(rb[i]), 2), round(float(rs[i]), 2))
                      for i in np.where(y == 1)[0] if rb[i] < 0.5]
    missed_by_cons.sort(key=lambda t: t[1])

    zn_lig = col("zn_ligand").astype(bool)
    by_zone = {}
    for zname, mask in (("zinc-binding residues", zn_lig), ("all other residues", ~zn_lig)):
        by_zone[zname] = {"variants": int(mask.sum()), "LOF": int(y[mask].sum()),
                          "LOF_rate": round(float(y[mask].mean()), 3) if mask.any() else None}
    near = col("exp_zn_dist") <= 6.0
    for zname, mask in (("within 6 A of a zinc (NMR)", near), ("farther than 6 A", ~near)):
        by_zone[zname] = {"variants": int(mask.sum()), "LOF": int(y[mask].sum()),
                          "LOF_rate": round(float(y[mask].mean()), 3) if mask.any() else None}

    # conservation AUROC inside each zone: does it still sort variants where structure says "far from zinc"?
    within = {}
    for zname, mask in (("within 6 A of a zinc", near), ("farther than 6 A", ~near)):
        s = col("msa_logodds")[mask]
        yy = y[mask]
        a, lo, hi = bootstrap_auroc(s[yy == 1], s[yy == 0])
        within[zname] = {"auroc_conservation": round(a, 3), "ci95": [round(lo, 3), round(hi, 3)],
                         "n_LOF": int(yy.sum()), "n_FUNC": int((1 - yy).sum())}

    summary = {
        "domain": f"BRCA1 residues {START}-{END}",
        "missense_changes_in_domain": len(rows),
        "labels_all": {k: sum(r["label"] == k for r in rows) for k in ("LOF", "INT", "FUNC")},
        "dropped_low_rna": sum(1 for r in rows if r["label"] in ("LOF", "FUNC") and r["rna_score"] < RNA_MIN),
        "eligible": {"LOF": int(y.sum()), "FUNC": int((1 - y).sum()), "positions": int(len(set(pos)))},
        "msa_depth": len(msa),
        "structures": info,
        "single_feature_auroc": singles,
        "cv_models": models,
        "gain_over_conservation": gains,
        "lof_rate_by_zone": by_zone,
        "conservation_within_zone": within,
        "lof_ranked_low_by_conservation": {"count": len(missed_by_cons), "of": int(y.sum()),
                                           "examples_(variant, cons_rank, cons+NMR_rank)": missed_by_cons[:15]},
        "settings": {"rna_min": RNA_MIN, "cv_folds": 5, "cv_seeds": N_CV_SEEDS, "l2": 1.0,
                     "contact_radius_A": 10.0, "zinc_cutoff_A": 3.0, "bootstrap": 2000},
    }
    with open(os.path.join(RESULTS, "summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)

    # per-position table for the report
    with open(os.path.join(RESULTS, "positions.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["pos", "wt", "n_variants", "n_LOF", "mean_sge", "exp_contacts", "exp_zn_dist",
                    "exp_bard1_dist", "af_plddt", "zn_ligand", "mean_msa_logodds"])
        for r in range(START, END + 1):
            vs = [x for x in rows if x["pos"] == r]
            if not vs:
                continue
            w.writerow([r, prot[r - 1], len(vs), sum(x["label"] == "LOF" for x in vs),
                        round(float(np.mean([x["sge_score"] for x in vs])), 3),
                        feats[r]["exp_contacts"], feats[r]["exp_zn_dist"], feats[r]["exp_bard1_dist"],
                        feats[r]["af_plddt"], feats[r]["zn_ligand"],
                        round(float(np.mean([x["msa_logodds"] for x in vs])), 3)])
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
