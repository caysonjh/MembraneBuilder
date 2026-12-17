"""insert_protein must keep each atom's own serial and each residue's own number, and run_builder must work
with no protein (the README's membrane-only mode)."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import memb_builder as mb


def atom_line(serial, name, resname, chain, resseq, x, y, z):
    return "ATOM  %5d  %-3s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00           %s\n" % (
        serial, name, resname, chain, resseq, x, y, z, name[0])


def test_insert_protein_numbers_atoms_and_residues(tmp_path):
    protein = str(tmp_path / "prot.pdb")
    out = str(tmp_path / "out.pdb")
    rows = [("N", "ALA", "A", 1), ("CA", "ALA", "A", 1), ("N", "GLY", "A", 2), ("CA", "GLY", "A", 2),
            ("N", "SER", "B", 1), ("CA", "SER", "B", 1)]
    with open(protein, "w") as f:
        for i, (name, resname, chain, resseq) in enumerate(rows[:4], start=1):
            f.write(atom_line(i, name, resname, chain, resseq, i, 0, 0))
        f.write("TER       5      GLY A   2\n")
        for i, (name, resname, chain, resseq) in enumerate(rows[4:], start=6):
            f.write(atom_line(i, name, resname, chain, resseq, i, 0, 0))
        f.write("TER       8      SER B   1\nEND\n")
    open(out, "w").close()

    atom_num, res_num = mb.insert_protein(protein, out, atom_number=1, res_number=1)

    atoms = [l for l in open(out) if l.startswith("ATOM")]
    assert [int(l[6:11]) for l in atoms] == [1, 2, 3, 4, 6, 7]
    assert [int(l[22:26]) for l in atoms] == [1, 1, 2, 2, 3, 3]
    assert res_num == 4  # the next residue (lipids or another protein) gets a new number
    assert atom_num == 9  # six atoms and two TER records


def test_membrane_only_runs(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with open("LIP.pdb", "w") as f:
        for i, (name, x, y, z) in enumerate([("C", 0, 0, 0), ("O", 0.5, 0, 0.3), ("N", -0.3, 0.4, -0.3)], start=1):
            f.write(atom_line(i, name, "LIP", "A", 1, x, y, z))
    np.random.seed(0)
    mb.run_builder(["LIP"], [1], "membrane.pdb", 20)
    assert any(l.startswith("ATOM") for l in open("membrane.pdb"))
