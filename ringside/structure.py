"""Read protein structures (mmCIF) and measure where each residue sits."""
from __future__ import annotations

import shlex
from dataclasses import dataclass

import numpy as np


@dataclass
class Atom:
    chain: str
    resnum: int
    resname: str
    name: str
    element: str
    xyz: np.ndarray
    is_het: bool
    bfactor: float


def read_cif_atoms(path: str, model: int = 1) -> list[Atom]:
    """Minimal mmCIF reader for the _atom_site loop.

    Keeps only one model (NMR files hold many) and uses author chain and residue numbers.
    """
    with open(path) as fh:
        lines = fh.read().splitlines()
    atoms: list[Atom] = []
    i = 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith("_atom_site."):
            cols = []
            j = i + 1
            while j < len(lines) and lines[j].startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1])
                j += 1
            idx = {c: k for k, c in enumerate(cols)}
            while j < len(lines):
                line = lines[j].strip()
                if not line or line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
                    break
                f = shlex.split(line, posix=True)
                j += 1
                if "pdbx_PDB_model_num" in idx and int(f[idx["pdbx_PDB_model_num"]]) != model:
                    continue
                seq_field = f[idx.get("auth_seq_id", idx["label_seq_id"])]
                atoms.append(Atom(
                    chain=f[idx.get("auth_asym_id", idx["label_asym_id"])],
                    resnum=int(seq_field) if seq_field not in (".", "?") else 0,
                    resname=f[idx["label_comp_id"]],
                    name=f[idx.get("auth_atom_id", idx["label_atom_id"])].strip('"'),
                    element=f[idx["type_symbol"]],
                    xyz=np.array([float(f[idx["Cartn_x"]]), float(f[idx["Cartn_y"]]), float(f[idx["Cartn_z"]])]),
                    is_het=f[idx["group_PDB"]] == "HETATM",
                    bfactor=float(f[idx["B_iso_or_equiv"]]) if "B_iso_or_equiv" in idx else float("nan"),
                ))
            break
        i += 1
    if not atoms:
        raise ValueError(f"no _atom_site atoms found in {path}")
    return atoms


def ca_coords(atoms: list[Atom], chain: str) -> dict[int, np.ndarray]:
    return {a.resnum: a.xyz for a in atoms if a.chain == chain and a.name == "CA" and not a.is_het}


def ca_bfactors(atoms: list[Atom], chain: str) -> dict[int, float]:
    return {a.resnum: a.bfactor for a in atoms if a.chain == chain and a.name == "CA" and not a.is_het}


def neighbors(ca: dict[int, np.ndarray], center: int, radius: float = 10.0) -> list[int]:
    """Residues whose CA is within `radius` angstroms of the center residue's CA (includes itself)."""
    c = ca[center]
    return sorted(r for r, x in ca.items() if np.linalg.norm(x - c) <= radius)


def contact_count(ca: dict[int, np.ndarray], center: int, radius: float = 10.0) -> int:
    """How buried a residue is: other residues' CAs within `radius` angstroms."""
    return len(neighbors(ca, center, radius)) - 1


def residue_atoms(atoms: list[Atom], chain: str, resnum: int) -> np.ndarray:
    return np.array([a.xyz for a in atoms if a.chain == chain and a.resnum == resnum and not a.is_het])


def min_distance(points: np.ndarray, targets: np.ndarray) -> float:
    """Smallest distance between any point and any target."""
    if len(points) == 0 or len(targets) == 0:
        return float("nan")
    d = points[:, None, :] - targets[None, :, :]
    return float(np.sqrt((d ** 2).sum(-1)).min())


def zinc_ligands(atoms: list[Atom], chain: str, cutoff: float = 3.0) -> dict[int, list[tuple[int, str]]]:
    """For each zinc ion, the (residue, atom) pairs of `chain` within cutoff of it.

    Only S, N and O atoms count, since those are what hold a zinc.
    """
    zns = [a for a in atoms if a.element.upper() == "ZN"]
    out: dict[int, list[tuple[int, str]]] = {}
    for k, z in enumerate(zns):
        hits = sorted(
            (a.resnum, a.name) for a in atoms
            if a.chain == chain and not a.is_het and a.element.upper() in ("S", "N", "O")
            and np.linalg.norm(a.xyz - z.xyz) <= cutoff
        )
        if hits:
            out[k] = hits
    return out
