#!/usr/bin/env python3
"""Generate the multi-site Mn fixture (F1 / defect D1 regression data).

Creates a minimal rigid receptor PDBQT with TWO parametrized Mn2+ ions 40 A
apart (chains A and B), each with a distinct coordination sphere, plus a
rigid 2-atom ligand whose only donor O coordinates site A.

Purpose: regression test for the multi-site coordinate-attribution defect
(interaction_profile.cpp): every metal site must report the coordinates of
ITS OWN ion, taken from the receptor PDBQT records, not the coordinates of
the first parametrized ion found in grid_atoms.

Usage: tests/gen_multi_site_fixture.py [output-dir]
"""

import os
import sys


def pdbqt_atom(serial, name, resname, chain, resnum, x, y, z, q, ptype):
    # PDBQT fixed columns, mirroring the bundled examples/glft2 records:
    # serial 7-11, atom name 13-16 (leading space, left-just), resname 18-20
    # (left-just), chain 22, resSeq 23-26 (right-just), x/y/z 31-54, occupancy
    # 55-60, b-factor 61-66, charge ending col 76, AD type 78-79.
    return ("ATOM  " + "%5d" % serial + " " + " %-3s" % name + " " + "%-3s" % resname
            + " " + chain + "%4d" % resnum + "    "
            + "%8.3f" % x + "%8.3f" % y + "%8.3f" % z
            + "  1.00  0.00" + "%10.3f" % q + " " + "%-2s" % ptype).rstrip() + "\n"


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else \
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(outdir, exist_ok=True)

    # ---- receptor: two Mn2+ 40 A apart, distinct spheres ---------------
    # site A: MN at (10,10,10) + Asp20 bidentate + His21
    # site B: MN at (50,10,10) + Asp120 + His121
    # donor distances are all 2.0-2.4 A (inside the 3.1 A shell by design)
    rec = []
    rec.append("REMARK  Vina-Ion-Metal test fixture: two Mn2+ ions 40 A apart\n")
    rec.append("REMARK  F1/D1 multi-site coordinate attribution regression data\n")
    s = 1
    for line in [
        # name res chain resnum        x       y       z     charge  type
        ("MN ", "MN ", 'A', 500,        10.000, 10.000, 10.000, 2.000, "Mn"),
        ("OD1", "ASP", 'A',  20,        12.100, 10.000, 10.000, 0.000, "OA"),
        ("OD2", "ASP", 'A',  20,        10.000, 12.200, 10.000, 0.000, "OA"),
        ("NE2", "HIS", 'A',  21,        10.000, 10.000, 12.300, 0.000, "NA"),
        ("MN ", "MN ", 'B', 500,        50.000, 10.000, 10.000, 2.000, "Mn"),
        ("OD1", "ASP", 'B', 120,        50.000,  8.000, 10.000, 0.000, "OA"),
        ("NE2", "HIS", 'B', 121,        50.000, 10.000,  7.600, 0.000, "NA"),
    ]:
        name, resname, chain, resnum, x, y, z, q, t = line
        rec.append(pdbqt_atom(s, name, resname, chain, resnum, x, y, z, q, t))
        s += 1
    with open(os.path.join(outdir, "multi_site_receptor.pdbqt"), "w") as fh:
        fh.writelines(rec)

    # ---- ligand: rigid, single coordination donor O at 2.6 A of site A --
    lig = ["ROOT\n"]
    s = 1
    for name, x, y, z, q, t in [
        ("O",  12.600, 10.000, 10.000, -0.500, "OA"),
        ("C",  13.700, 10.000, 10.000,  0.500, "A"),
    ]:
        lig.append(pdbqt_atom(s, name, "UNL", " ", 1, x, y, z, q, t))
        s += 1
    lig.append("ENDROOT\n")
    lig.append("TORSDOF 0\n")
    with open(os.path.join(outdir, "multi_site_ligand.pdbqt"), "w") as fh:
        fh.writelines(lig)

    print("written:", os.path.join(outdir, "multi_site_receptor.pdbqt"))
    print("written:", os.path.join(outdir, "multi_site_ligand.pdbqt"))


if __name__ == "__main__":
    main()
