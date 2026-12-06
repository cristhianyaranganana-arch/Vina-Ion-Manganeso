#!/usr/bin/env python3
"""Generate the F5 taxonomy/geometry fixture data (defects D6 + D7).

Fixtures (written into tests/data/):

  tax_receptor_octa.pdbqt      Mn at the origin + 6 Asp OD1 donors at the exact
      octahedral vertex directions (2.15 A on +-x/+-y/+-z): the perfect sphere
      for the D7 metric (with the carbon-only ligand: also the level-6 pose).
  tax_receptor_octa_rot.pdbqt  the same 6 donors rigidly rotated (37 deg about
      (1,2,3)): a perfect but arbitrarily oriented sphere -> RMS must stay ~0
      (rotation invariance of the metric).
  tax_receptor_octa_pert.pdbqt 5 perfect donors + 1 donor rotated 25 deg away
      from its vertex -> RMS must respond to the distortion (D7 sensitivity).
  tax_receptor_under.pdbqt    only 2 opposite donors (vacancies = 4).
  tax_receptor_over.pdbqt     6 octahedral donors + 1 extra at (1,1,0)/sqrt2
      (over-coordination: extra donors = 1).
  tax_receptor_l3.pdbqt        Mn + one rigid Asp OD1 at (2.15,0,0); used with
      tax_ligand_acetate.pdbqt (donor O at (0,2.15,0), 90 deg from the rigid
      donor): geometric+chemical+energetic evidence agree -> level 3.
  tax_receptor_l2.pdbqt        bare Mn; used with tax_ligand_ether.pdbqt (an
      ether O without REMARK SMILES: element-fallback chemistry) -> level 2.
  tax_receptor_l7.pdbqt        bare Mn; used with tax_ligand_thiol.pdbqt (S at
      1.5 A << d_S 2.45: severe overlap) -> level 7 (ambiguous).
  tax_receptor_water.pdbqt     Mn + a coordinating water; ligand O at 5.4 A
      H-bonds the water (3.2 A) -> water-mediated (level 4).
  tax_receptor_second.pdbqt    Mn + Met SD at 5.0 A (outside the shell, inside
      the neighborhood) -> second-sphere residue (level 5).
  tax_receptor_dentate.pdbqt   1.1.5.1: monodentate Asp (OD2 at 2.15 A, OD1 at
      3.30 A), bidentate Asp (OD1+OD2 at 2.20 A + backbone O at 4.3 A),
      monodentate His (NE2 at 2.49 A, ND1 at 4.20 A) + genuine Met SD at 5.0 A:
      the coordinating residues must NOT appear as second sphere.
  Ligands: tax_ligand_acetate.pdbqt (Meeko REMARK SMILES, carboxylate donor),
      tax_ligand_ether.pdbqt, tax_ligand_thiol.pdbqt, tax_ligand_far.pdbqt,
      tax_ligand_second.pdbqt, tax_ligand_carbon.pdbqt (no donors).
  tax_profile_ligand_cn.json  site profile with an EXPLICIT ligand_cn_target=1
      (D6: flexible receptor donors must not count against it).

Usage: tests/gen_taxonomy_fixture.py [output-dir]
"""

import math
import os
import sys


def pdbqt_atom(serial, name, resname, chain, resnum, x, y, z, q, ptype):
    # PDBQT fixed columns, mirroring the bundled examples/glft2 records.
    return ("ATOM  " + "%5d" % serial + " " + " %-3s" % name + " " + "%-3s" % resname
            + " " + chain + "%4d" % resnum + "    "
            + "%8.3f" % x + "%8.3f" % y + "%8.3f" % z
            + "  1.00  0.00" + "%10.3f" % q + " " + "%-2s" % ptype).rstrip() + "\n"


def mn_record(serial):
    return pdbqt_atom(serial, "MN", "MN", "A", 700, 0.0, 0.0, 0.0, 2.000, "Mn")


def receptor(path, donor_positions, remark):
    """Bare-Mn receptor with Asp OD1 donors at the given positions."""
    lines = ["REMARK  Vina-Ion-Metal F5 fixture: %s\n" % remark]
    lines.append(mn_record(1))
    s = 2
    for i, (x, y, z) in enumerate(donor_positions):
        lines.append(pdbqt_atom(s, "OD1", "ASP", "A", 10 + i, x, y, z, -0.550, "OA"))
        s += 1
    with open(path, "w") as fh:
        fh.writelines(lines)
    print("written:", path)


def ligand(path, atoms, smiles=None, smiles_idx=None, remark="F5 fixture ligand"):
    """atoms: list of (name, resname, x, y, z, charge, ptype)."""
    lines = ["REMARK  Vina-Ion-Metal F5 fixture: %s\n" % remark]
    if smiles:
        lines.append("REMARK SMILES %s\n" % smiles)
        lines.append("REMARK SMILES IDX %s\n" % smiles_idx)
        lines.append("REMARK H PARENT\n")
    lines.append("ROOT\n")
    for s, (name, resname, x, y, z, q, t) in enumerate(atoms, start=1):
        lines.append(pdbqt_atom(s, name, resname, " ", 1, x, y, z, q, t))
    lines.append("ENDROOT\n")
    lines.append("TORSDOF 0\n")
    with open(path, "w") as fh:
        fh.writelines(lines)
    print("written:", path)


def rot(v, axis, deg):
    """Rodrigues rotation of v about the unit axis by deg degrees."""
    a = [c / math.sqrt(sum(c * c for c in axis)) for c in axis]
    th = math.radians(deg)
    cross = [a[1] * v[2] - a[2] * v[1], a[2] * v[0] - a[0] * v[2], a[0] * v[1] - a[1] * v[0]]
    dot = sum(a[i] * v[i] for i in range(3))
    return [math.cos(th) * v[i] + math.sin(th) * cross[i]
            + (1 - math.cos(th)) * dot * a[i] for i in range(3)]


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else \
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(outdir, exist_ok=True)
    j = os.path.join

    R = 2.15  # donor distance from Mn (element-level d_O)

    # ---- D7 metric receptors -------------------------------------------
    octa = [(R, 0, 0), (-R, 0, 0), (0, R, 0), (0, -R, 0), (0, 0, R), (0, 0, -R)]
    receptor(j(outdir, "tax_receptor_octa.pdbqt"), octa,
             "perfect octahedral sphere (6 donors at the vertex directions)")

    axis, ang = (1, 2, 3), 37.0
    rot_octa = [rot(v, axis, ang) for v in octa]
    receptor(j(outdir, "tax_receptor_octa_rot.pdbqt"), rot_octa,
             "perfect octahedral sphere rigidly rotated (%s deg about (1,2,3))" % ang)

    pert = [(R, 0, 0), (-R, 0, 0), (0, R, 0), (0, -R, 0), (0, 0, R),
            rot((0, 0, R), (0, 1, 0), 25.0)]  # 6th donor 25 deg off its vertex
    receptor(j(outdir, "tax_receptor_octa_pert.pdbqt"), pert,
             "octahedral sphere with one donor rotated 25 deg off its vertex")

    receptor(j(outdir, "tax_receptor_under.pdbqt"), [(R, 0, 0), (-R, 0, 0)],
             "under-coordinated sphere (2 opposite donors, 4 vacancies)")

    over = octa + [(R / math.sqrt(2), R / math.sqrt(2), 0)]
    receptor(j(outdir, "tax_receptor_over.pdbqt"), over,
             "over-coordinated sphere (6 octahedral donors + 1 extra)")

    # ---- taxonomy receptors ---------------------------------------------
    receptor(j(outdir, "tax_receptor_l3.pdbqt"), [(R, 0, 0)],
             "one rigid Asp donor at +x (90 deg from the ligand donor at +y)")

    with open(j(outdir, "tax_receptor_l2.pdbqt"), "w") as fh:
        fh.write("REMARK  Vina-Ion-Metal F5 fixture: bare Mn (level-2 ligand)\n")
        fh.write(mn_record(1))
    print("written:", j(outdir, "tax_receptor_l2.pdbqt"))

    with open(j(outdir, "tax_receptor_l7.pdbqt"), "w") as fh:
        fh.write("REMARK  Vina-Ion-Metal F5 fixture: bare Mn (level-7 ligand)\n")
        fh.write(mn_record(1))
    print("written:", j(outdir, "tax_receptor_l7.pdbqt"))

    # water-mediated: HOH oxygen at (2.2,0,0) coordinating the metal
    with open(j(outdir, "tax_receptor_water.pdbqt"), "w") as fh:
        fh.write("REMARK  Vina-Ion-Metal F5 fixture: Mn + coordinating water\n")
        fh.write(mn_record(1))
        fh.write(pdbqt_atom(2, "O", "HOH", "A", 801, 2.2, 0.0, 0.0, -0.650, "OA"))
    print("written:", j(outdir, "tax_receptor_water.pdbqt"))

    # second sphere: Met SD at 5.0 A (outside the 3.1 A shell, inside 6 A)
    with open(j(outdir, "tax_receptor_second.pdbqt"), "w") as fh:
        fh.write("REMARK  Vina-Ion-Metal F5 fixture: Mn + Met SD at 5.0 A (second sphere)\n")
        fh.write(mn_record(1))
        fh.write(pdbqt_atom(2, "SD", "MET", "A", 340, 5.0, 0.0, 0.0, -0.100, "SA"))
    print("written:", j(outdir, "tax_receptor_second.pdbqt"))

    # 1.1.5.1 closing fix of F5: residues with a first-sphere donor must NOT
    # be reported as second sphere. Monodentate Asp (OD2 coordinates at
    # 2.15 A, OD1 3.30 A = O-O 2.2 A), bidentate Asp (OD1+OD2 at 2.20 A,
    # bite 2.77 A, plus its backbone O at 4.3 A), monodentate His (NE2
    # coordinates at 2.49 A, ND1 at 4.20 A with ring N-N 2.3 A) and a
    # genuine second-sphere Met (SD at 5.0 A). Used with the carbon-only
    # ligand at (0,0,7): no clash with any receptor atom (all >= 7.8 A).
    with open(j(outdir, "tax_receptor_dentate.pdbqt"), "w") as fh:
        fh.write("REMARK  Vina-Ion-Metal F5 fixture: monodentate/bidentate first-sphere residues + genuine Met\n")
        fh.write(mn_record(1))
        fh.write(pdbqt_atom(2, "OD2", "ASP", "A", 256, 2.15, 0.0, 0.0, -0.550, "OA"))
        fh.write(pdbqt_atom(3, "OD1", "ASP", "A", 256, 2.48, 2.17, 0.0, -0.550, "OA"))
        fh.write(pdbqt_atom(4, "OD1", "ASP", "A", 258, 0.0, 1.707, 1.386, -0.550, "OA"))
        fh.write(pdbqt_atom(5, "OD2", "ASP", "A", 258, 0.0, 1.707, -1.386, -0.550, "OA"))
        fh.write(pdbqt_atom(6, "O", "ASP", "A", 258, 0.0, 4.30, 0.0, -0.550, "OA"))
        fh.write(pdbqt_atom(7, "NE2", "HIS", "A", 396, -2.49, 0.0, 0.0, -0.400, "NA"))
        fh.write(pdbqt_atom(8, "ND1", "HIS", "A", 396, -3.725, 1.939, 0.0, -0.400, "NA"))
        fh.write(pdbqt_atom(9, "SD", "MET", "A", 340, 0.0, -5.0, 0.0, -0.100, "SA"))
    print("written:", j(outdir, "tax_receptor_dentate.pdbqt"))

    # ---- ligands ---------------------------------------------------------
    # acetate with Meeko REMARK SMILES: the -O donor at (0, 2.15, 0), the =O
    # at 4.4 A (level-1 proximity), carbonyl C between them, methyl beyond.
    ligand(j(outdir, "tax_ligand_acetate.pdbqt"), [
        ("C", "UNL", 0.0, 4.80, 0.0, 0.063, "C"),
        ("C", "UNL", 0.0, 3.30, 0.0, 0.038, "C"),
        ("O", "UNL", 0.61, 4.36, 0.0, -0.550, "OA"),
        ("O", "UNL", 0.0, 2.15, 0.0, -0.550, "OA"),
    ], smiles="CC(=O)[O-]", smiles_idx="1 1 2 2 3 3 4 4",
        remark="acetate; -O at (0,2.15,0), =O beyond the shell")

    # ether without REMARK SMILES: element-fallback chemistry (level 2)
    ligand(j(outdir, "tax_ligand_ether.pdbqt"), [
        ("C", "UNL", 0.0, 3.30, 0.0, 0.100, "C"),
        ("O", "UNL", 0.0, 2.15, 0.0, -0.400, "OA"),
        ("C", "UNL", 0.0, 1.00, 0.0, 0.100, "C"),
    ], remark="ether without SMILES records (element fallback)")

    # thiol: S at 1.5 A (severe overlap vs d_S 2.45) -> ambiguous (level 7)
    ligand(j(outdir, "tax_ligand_thiol.pdbqt"), [
        ("C", "UNL", 2.5, 0.0, 0.0, 0.100, "C"),
        ("S", "UNL", 1.5, 0.0, 0.0, -0.200, "SA"),
    ], remark="thiol with S at 1.5 A (severe overlap)")

    # water-bridge partner: O at 5.4 A from Mn, 3.2 A from the water oxygen
    ligand(j(outdir, "tax_ligand_far.pdbqt"), [
        ("O", "UNL", 5.4, 0.0, 0.0, -0.400, "OA"),
        ("C", "UNL", 6.5, 0.0, 0.0, 0.100, "C"),
    ], remark="donor O beyond the shell, H-bonding the coordinating water")

    # second-sphere ligand: O at 4.0 A (proximity only, no coordination)
    ligand(j(outdir, "tax_ligand_second.pdbqt"), [
        ("O", "UNL", 0.0, 4.0, 0.0, -0.400, "OA"),
        ("C", "UNL", 0.0, 5.1, 0.0, 0.100, "C"),
    ], remark="donor O at 4.0 A (proximity only)")

    # carbon-only ligand at 7 A: binding without any metal interaction (level 6)
    ligand(j(outdir, "tax_ligand_carbon.pdbqt"), [
        ("C", "UNL", 0.0, 0.0, 7.0, 0.100, "C"),
        ("C", "UNL", 0.0, 1.4, 7.0, 0.100, "C"),
    ], remark="carbon-only ligand near the site (no donors)")

    # ---- D6 profile: explicit ligand CN target --------------------------
    with open(j(outdir, "tax_profile_ligand_cn.json"), "w") as fh:
        fh.write("""{
  "_comment": "F5 (D6) fixture profile: explicit ligand CN target. Only LIGAND donors count toward it: flexible receptor donors neither fill nor deplete a ligand-specific target.",
  "sites": [
    {
      "element": "Mn",
      "description": "F5 explicit ligand CN target fixture",
      "ligand_cn_target": 1
    }
  ]
}
""")
    print("written:", j(outdir, "tax_profile_ligand_cn.json"))


if __name__ == "__main__":
    main()
