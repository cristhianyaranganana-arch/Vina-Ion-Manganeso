#!/usr/bin/env python3
"""Generate the F6 fixtures: class-level target distances for Mn2+.

Fixtures (checked in under tests/data/, regenerated with REAL Meeko output):

  f6_receptor_water.pdbqt     Mn2+ at the origin + one rigid HOH oxygen at
      2.19 A (the MESPEUS water_O class target): the water must classify as
      water_O and enter the receptor-bound CN count, WITHOUT contributing
      pair energy (rigid donors are not pair donors).
  f6_receptor_bare.pdbqt      the same receptor without the water (pair-energy
      invariance control).
  f6_lig_phenol.pdbqt         Meeko phenol, hydroxyl O placed at 2.17 A
                              (hydroxyl_O class target).
  f6_lig_imidazole.pdbqt      Meeko imidazole, pyridine-like N placed at
                              2.21 A (imidazole_N class target).
  f6_lig_ethanethiol.pdbqt    Meeko ethanethiol, S placed at 2.35 A
                              (thiol_S class target).
  f6_lig_acetate.pdbqt        Meeko acetate, carboxylate O at 2.15 A
                              (class target == element d_O: control).
  f6_profile_hydroxyl.json   site profile with d_hydroxyl_O = 2.30
                              (profile > ion-class precedence).
  f6_params_hydroxyl.json     --metal_params override with
                              Mn2+.d_hydroxyl_O = 2.40.

Usage: python3 tests/gen_f6_fixture.py   (needs rdkit + meeko + gemmi)
"""
import os
import sys

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy
except ImportError as e:
    print("This generator needs rdkit+meeko (pip install rdkit meeko gemmi):", e)
    sys.exit(1)

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "data")

# (name, SMILES, AD type of the atom to place, class target distance in A)
MOLS = [
    ("phenol",      "Oc1ccccc1", "OA", 2.17),  # hydroxyl_O
    ("imidazole",   "c1ncc[nH]1", "NA", 2.21),  # imidazole_N
    ("ethanethiol", "CCS",        "SA", 2.35),  # thiol_S
    ("acetate",     "CC(=O)[O-]", "OA", 2.15),  # carboxylate_O
]


def embed_pdbqt(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise RuntimeError(f"cannot parse SMILES {smiles}")
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=42) != 0:
        AllChem.EmbedMolecule(mol, useRandomCoords=True, randomSeed=42)
    prep = MoleculePreparation()
    setups = prep(mol)
    if len(setups) != 1:
        raise RuntimeError(f"expected one setup for {smiles}")
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"meeko failed for {smiles}: {err}")
    return pdbqt


def place_donor(pdbqt, target_ad, r_target):
    """Translate the whole pose so the first atom of target_ad type sits at
    (r_target, 0, 0); the Mn of the paired receptor is at the origin."""
    serial = None
    for ln in pdbqt.splitlines():
        if ln.startswith(("ATOM", "HETATM")) and len(ln) >= 79 \
                and ln[77:79] == target_ad:
            serial = int(ln[6:11])
            break
    if serial is None:
        raise RuntimeError(f"no {target_ad} atom in the PDBQT")
    target_xyz = None
    for ln in pdbqt.splitlines():
        if ln.startswith(("ATOM", "HETATM")) and int(ln[6:11]) == serial:
            target_xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
    tx, ty, tz = r_target - target_xyz[0], -target_xyz[1], -target_xyz[2]
    out = []
    for ln in pdbqt.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            x, y, z = float(ln[30:38]) + tx, float(ln[38:46]) + ty, float(ln[46:54]) + tz
            out.append(ln[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + ln[54:])
        else:
            out.append(ln)
    return "\n".join(out) + "\n"


def main():
    os.makedirs(OUT, exist_ok=True)
    for name, smi, ad, r_t in MOLS:
        pdbqt = embed_pdbqt(smi)
        text = place_donor(pdbqt, ad, r_t)
        with open(os.path.join(OUT, f"f6_lig_{name}.pdbqt"), "w") as f:
            f.write(text)
        print(f"wrote f6_lig_{name}.pdbqt (donor {ad} at {r_t} A)")

    # receptor with a rigid coordinating water at the water_O class target
    with open(os.path.join(OUT, "f6_receptor_water.pdbqt"), "w") as f:
        f.write(
            "REMARK  Vina-Ion-Metal F6 fixture: Mn2+ + coordinating water at 2.19 A\n"
            "ATOM      1  MN  MN  A 700       0.000   0.000   0.000  1.00  0.00    +2.000 Mn\n"
            "ATOM      2  O   HOH A 701       2.190   0.000   0.000  1.00  0.00    -0.400 OA\n"
            "ATOM      3  H1  HOH A 701       1.520   0.760   0.000  1.00  0.00    +0.200 HD\n"
            "ATOM      4  H2  HOH A 701       1.520  -0.760   0.000  1.00  0.00    +0.200 HD\n"
        )
    print("wrote f6_receptor_water.pdbqt (Mn + water at 2.19 A)")
    with open(os.path.join(OUT, "f6_receptor_bare.pdbqt"), "w") as f:
        f.write(
            "REMARK  Vina-Ion-Metal F6 fixture: bare Mn2+ (pair-energy control)\n"
            "ATOM      1  MN  MN  A 700       0.000   0.000   0.000  1.00  0.00    +2.000 Mn\n"
        )
    print("wrote f6_receptor_bare.pdbqt (bare Mn)")

    # site profile overriding ONLY the hydroxyl class (precedence test)
    with open(os.path.join(OUT, "f6_profile_hydroxyl.json"), "w") as f:
        f.write(
            "{\n"
            '  "_comment": "F6 fixture profile: d_hydroxyl_O 2.30 must beat the ion-level class default 2.17.",\n'
            '  "sites": [\n'
            "    {\n"
            '      "element": "Mn",\n'
            '      "description": "F6 class-target precedence fixture",\n'
            '      "d_hydroxyl_O": 2.30\n'
            "    }\n"
            "  ]\n"
            "}\n"
        )
    # --metal_params override for the same class (ion-table level)
    with open(os.path.join(OUT, "f6_params_hydroxyl.json"), "w") as f:
        f.write(
            "{\n"
            '  "Mn2+": {\n'
            '    "d_hydroxyl_O": 2.40\n'
            "  }\n"
            "}\n"
        )
    print("wrote f6_profile_hydroxyl.json / f6_params_hydroxyl.json")


if __name__ == "__main__":
    main()
