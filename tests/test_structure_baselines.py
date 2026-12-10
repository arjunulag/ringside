import numpy as np

from ringside.baselines import column_counts, msa_logodds, read_msa
from ringside.structure import (
    ca_bfactors,
    ca_coords,
    contact_count,
    min_distance,
    neighbors,
    read_cif_atoms,
    residue_atoms,
    zinc_ligands,
)

CIF = """data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N CYS A 1 0.0 0.0 0.0 90.0 1 A N 1
ATOM 2 C CA CYS A 1 1.0 0.0 0.0 90.0 1 A CA 1
ATOM 3 S SG CYS A 1 2.0 1.0 0.0 90.0 1 A SG 1
ATOM 4 C CA GLY A 2 4.8 0.0 0.0 40.0 2 A CA 1
HETATM 5 ZN ZN ZN C . 2.0 3.0 0.0 0.0 . C ZN 1
ATOM 6 C CA CYS A 1 50.0 0.0 0.0 90.0 1 A CA 2
#
"""


def _atoms(tmp_path, model=1):
    p = tmp_path / "t.cif"
    p.write_text(CIF)
    return read_cif_atoms(str(p), model=model)


def test_read_cif_keeps_one_model(tmp_path):
    atoms = _atoms(tmp_path)
    assert len(atoms) == 5
    assert atoms[4].is_het and atoms[4].element == "ZN"
    assert ca_coords(_atoms(tmp_path, model=2), "A")[1][0] == 50.0


def test_bfactors_hold_plddt(tmp_path):
    assert ca_bfactors(_atoms(tmp_path), "A") == {1: 90.0, 2: 40.0}


def test_zinc_ligands(tmp_path):
    # SG is 2.0 A from the zinc; the backbone N is about 3.6 A away
    assert zinc_ligands(_atoms(tmp_path), "A", cutoff=3.0) == {0: [(1, "SG")]}


def test_min_distance(tmp_path):
    atoms = _atoms(tmp_path)
    zn = np.array([a.xyz for a in atoms if a.element == "ZN"])
    assert abs(min_distance(residue_atoms(atoms, "A", 1), zn) - 2.0) < 1e-9
    assert np.isnan(min_distance(np.empty((0, 3)), zn))


def test_neighbors_and_contacts():
    ca = {1: np.zeros(3), 2: np.array([5.0, 0, 0]), 3: np.array([20.0, 0, 0])}
    assert neighbors(ca, 1, 10.0) == [1, 2]
    assert contact_count(ca, 1, 10.0) == 1
    assert contact_count(ca, 3, 10.0) == 0


def test_msa_logodds(tmp_path):
    p = tmp_path / "m.a3m"
    # query plus 3 hits; column 0 is always C, lowercase insertion dropped
    p.write_text(">q\nCA\n>h1\nCaA\n>h2\nCG\n>h3\nC-\n")
    msa = read_msa(str(p))
    assert msa == ["CA", "CA", "CG", "C-"]
    cols = column_counts(msa)
    assert cols[0]["C"] == 4
    # replacing a fully conserved C is worse than a swap seen in the MSA
    assert msa_logodds(cols, 0, "C", "W") > msa_logodds(cols, 1, "A", "G") > 0


def test_read_csv_msa(tmp_path):
    p = tmp_path / "m.csv"
    p.write_text("key,sequence\n-1,CA\n1,CG\n")
    assert read_msa(str(p)) == ["CA", "CG"]
