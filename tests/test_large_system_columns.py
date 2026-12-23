"""Fixed-width PDB fields must stay in their columns when a membrane has more than 9999 lipids.

The residue number has four columns (23-26) and the atom serial five (7-11). If a number overflows its field,
every later field on the line shifts and a reader takes wrong coordinates from columns 31-54.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import memb_builder as mb

ATOMS = [("C", 0.0, 0.0, 0.0), ("O", 0.4, 0.0, 0.3), ("N", -0.2, 0.3, -0.3), ("S", -0.2, -0.3, 1.0)]


def test_columns_stay_fixed_above_9999_lipids(tmp_path):
    lipid = str(tmp_path / "LIP.pdb")
    out = str(tmp_path / "membrane.pdb")
    with open(lipid, "w") as f:
        for i, (name, x, y, z) in enumerate(ATOMS, start=1):
            f.write("ATOM  %5d  %-3s LIP A   1    %8.3f%8.3f%8.3f  1.00  0.00           %s\n" % (i, name, x, y, z, name[0]))
    open(out, "w").close()

    np.random.seed(0)
    box = 160
    _, res_number = mb.insert_lipids([lipid], box, {lipid: 1}, [], out, z=0, buffer=1)
    assert res_number > 10000, "the test needs more than 9999 lipids"

    lines = [l for l in open(out) if l.startswith("ATOM")]
    for l in lines:
        int(l[6:11])                       # atom serial field holds a plain integer
        int(l[22:26])                      # residue number field holds a plain integer
        assert l[17:20] == "LIP" and l[12:16].strip() in {"C", "O", "N", "S"}
        x, y, z = float(l[30:38]), float(l[38:46]), float(l[46:54])
        assert abs(x) <= box and abs(y) <= box and abs(z) < 10
