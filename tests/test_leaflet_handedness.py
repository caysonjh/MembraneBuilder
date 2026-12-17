"""Both leaflets must keep the handedness of the input lipid.

The lower leaflet is made by turning each lipid upside down. A proper rotation keeps every stereocenter;
a mirror reflection inverts it. This test builds a small membrane from a four-atom chiral "lipid" and checks
the sign of the signed volume at its stereocenter in every inserted copy.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import memb_builder as mb

# A chiral center C with three distinct neighbors, centered at the origin and longer in z (like a lipid).
ATOMS = [("C", 0.0, 0.0, 0.0), ("O", 1.0, 0.0, 0.5), ("N", -0.5, 0.9, -0.5), ("S", -0.5, -0.9, 2.0)]


def write_lipid(path):
    with open(path, "w") as f:
        for i, (name, x, y, z) in enumerate(ATOMS, start=1):
            f.write("ATOM  %5d  %-3s LIP A   1    %8.3f%8.3f%8.3f  1.00  0.00           %s\n" % (i, name, x, y, z, name[0]))
        f.write("END\n")


def signed_volume(c, a, b, d):
    return float(np.dot(a - c, np.cross(b - c, d - c)))


def read_copies(path):
    copies = {}
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            res = int(line[22:26])
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            copies.setdefault(res, {})[line[12:16].strip()] = xyz
    return copies


def test_both_leaflets_keep_handedness(tmp_path):
    lipid = str(tmp_path / "LIP.pdb")
    out = str(tmp_path / "membrane.pdb")
    write_lipid(lipid)
    open(out, "w").close()

    np.random.seed(0)
    mb.insert_lipids([lipid], 12, {lipid: 1}, [], out, z=0, buffer=2)

    ref = {name: np.array([x, y, z]) for name, x, y, z in ATOMS}
    ref_sign = np.sign(signed_volume(ref["C"], ref["O"], ref["N"], ref["S"]))

    copies = read_copies(out)
    z_c = [c["C"][2] for c in copies.values()]
    assert min(z_c) < 0.5 * (min(z_c) + max(z_c)) < max(z_c), "expected two leaflets"
    for c in copies.values():
        assert np.sign(signed_volume(c["C"], c["O"], c["N"], c["S"])) == ref_sign
    # The lower leaflet is upside down: its tail atom S lies below the center C.
    lower = [c for c in copies.values() if c["C"][2] < 0.5 * (min(z_c) + max(z_c))]
    assert lower and all(c["S"][2] < c["C"][2] for c in lower)
