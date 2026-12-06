#!/usr/bin/env python3
"""Generate the F4 (defect D5) ligand-chemistry fixtures with REAL Meeko output.

The fixtures are checked in under tests/data/; this script documents how they
were produced and regenerates them. It requires rdkit and meeko
(pip install rdkit meeko gemmi) - the engine itself has NO Python/Meeko
dependency: it only reads the REMARK SMILES / REMARK SMILES IDX records that
Meeko writes into the PDBQT.

Molecules (each placed with one coordination donor at 2.0 A from the Mn2+,
which sits at the origin of the receptor fixture):
  acetate    CC(=O)[O-]            both O -> carboxylate_O
  phenol     Oc1ccccc1             the O -> hydroxyl_O
  phosphate  O=P([O-])(O)c1ccccc1 the O's -> phosphate_O
  imidazole  c1ncc[nH]1            the pyridine-like N -> imidazole_N

Also produced:
  donor_chem_acetate_nosmiles.pdbqt / donor_chem_phenol_nosmiles.pdbqt:
      same poses with the REMARK SMILES / REMARK SMILES IDX / REMARK H PARENT
      records stripped (a hand-made PDBQT: exercises the element-level
      fallback path)
  donor_chem_receptor.pdbqt: a single Mn2+ at the origin
  donor_chem_flex_asp.pdbqt: a flexible Asp side chain with OD1/OD2 inside
      the coordination shell (exercises the flex-record classification)
  donor_chem_profile.json: per-donor-class target distances deliberately
      different from the Mn element defaults (d_O 2.15 / d_N 2.20)

Usage: python3 tests/gen_donor_chemistry_fixture.py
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

R_TARGET = 2.0  # A; donor-Mn distance of the placed atom (Mn at the origin)

MOLS = [
    # name, SMILES, AD type of the donor atom to place at R_TARGET
    # (RDKit canonicalizes the SMILES before writing it, so the target is
    # identified by its PDBQT AD type, not by a fragile SMILES atom index;
    # the class does not depend on which of the equivalent donors is placed)
    ("acetate",   "CC(=O)[O-]",           "OA"),  # a carboxylate O
    ("phenol",    "Oc1ccccc1",            "OA"),  # the hydroxyl O
    ("phosphate", "O=P([O-])(O)c1ccccc1",  "OA"),  # a phosphate O
    ("imidazole", "c1ncc[nH]1",           "NA"),  # the pyridine-like N
]


def parse_remark_idx(text):
    """{pdbqt_serial_1based: smiles_atom_1based} from REMARK SMILES IDX lines."""
    pairs = {}
    for line in text.splitlines():
        if line.startswith("REMARK SMILES IDX"):
            toks = line[len("REMARK SMILES IDX"):].split()
            for i in range(0, len(toks) - 1, 2):
                pairs[int(toks[i + 1])] = int(toks[i])
    return pairs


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


def main():
    os.makedirs(OUT, exist_ok=True)
    for name, smi, target_ad in MOLS:
        pdbqt = embed_pdbqt(smi)
        idx = parse_remark_idx(pdbqt)
        # the PDBQT serial of the first atom of the requested AD type
        # (columns 78-79 of the atom record)
        serial = None
        for ln in pdbqt.splitlines():
            if ln.startswith(("ATOM", "HETATM")) and len(ln) >= 79 \
                    and ln[77:79] == target_ad:
                serial = int(ln[6:11])
                break
        if serial is None:
            raise RuntimeError(f"{name}: no {target_ad} atom in the PDBQT")
        # coordinates of the target atom, then translate the whole pose so it
        # sits at (R_TARGET, 0, 0) from the Mn at the origin
        target_xyz = None
        for ln in pdbqt.splitlines():
            if ln.startswith(("ATOM", "HETATM")) and int(ln[6:11]) == serial:
                target_xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        if target_xyz is None:
            raise RuntimeError(f"{name}: serial {serial} not in the PDBQT atoms")
        tx, ty, tz = R_TARGET - target_xyz[0], -target_xyz[1], -target_xyz[2]
        out_lines = []
        for ln in pdbqt.splitlines():
            if ln.startswith(("ATOM", "HETATM")):
                x, y, z = float(ln[30:38]) + tx, float(ln[38:46]) + ty, float(ln[46:54]) + tz
                out_lines.append(ln[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + ln[54:])
            else:
                out_lines.append(ln)
        text = "\n".join(out_lines) + "\n"
        with open(os.path.join(OUT, f"donor_chem_{name}.pdbqt"), "w") as f:
            f.write(text)
        print(f"wrote donor_chem_{name}.pdbqt "
              f"({len(idx)} REMARK SMILES IDX pairs, target serial {serial})")
        if name in ("acetate", "phenol"):
            nos = [ln for ln in out_lines
                   if not ln.startswith("REMARK SMILES")
                   and not ln.startswith("REMARK H PARENT")]
            with open(os.path.join(OUT, f"donor_chem_{name}_nosmiles.pdbqt"), "w") as f:
                f.write("\n".join(nos) + "\n")
            print(f"wrote donor_chem_{name}_nosmiles.pdbqt (chemistry records stripped)")

    # receptor: a single Mn2+ at the origin (empty sphere: the LENIENT CN
    # default does not penalize the unoccupied site, so the pair potential is
    # the only metal energy of the fixtures)
    with open(os.path.join(OUT, "donor_chem_receptor.pdbqt"), "w") as f:
        f.write("ATOM      1  MN  MN  A 701       0.000   0.000   0.000  "
                "1.00  0.00    +2.000 Mn\n")
    print("wrote donor_chem_receptor.pdbqt (single Mn2+ at the origin)")

    # flexible Asp side chain with OD1/OD2 inside the coordination shell
    with open(os.path.join(OUT, "donor_chem_flex_asp.pdbqt"), "w") as f:
        f.write(
            "BEGIN_RES ASP A 256\n"
            "ROOT\n"
            "ATOM      1  CA  ASP A 256       4.200   1.400   0.000  1.00  0.00    +0.100 C \n"
            "ATOM      2  CB  ASP A 256       4.200   2.900   0.000  1.00  0.00    +0.100 C \n"
            "ENDROOT\n"
            "BRANCH   1   3\n"
            "ATOM      3  CG  ASP A 256       2.800   1.400   0.000  1.00  0.00    +0.100 C \n"
            "ATOM      4  OD1 ASP A 256       2.050   0.600   0.000  1.00  0.00    -0.550 OA\n"
            "ATOM      5  OD2 ASP A 256       2.350   1.850   0.000  1.00  0.00    -0.550 OA\n"
            "ENDBRANCH   1   3\n"
            "END_RES ASP A 256\n"
        )
    print("wrote donor_chem_flex_asp.pdbqt (flexible Asp, OD1/OD2 in the shell)")

    # per-donor-class target distances clearly different from the Mn element
    # defaults (d_O 2.15, d_N 2.20): the pair potential minimum must move for
    # the class but not for the element-level fallback
    with open(os.path.join(OUT, "donor_chem_profile.json"), "w") as f:
        f.write(
            "{\n"
            '  "_comment": "F4 (D5) fixture profile: per-donor-class distances deliberately different from the Mn element defaults (d_O 2.15, d_N 2.20, d_S 2.45). Used with tests/data/donor_chem_* to prove that the ligand donor chemistry comes from the Meeko REMARK SMILES graph.",\n'
            '  "sites": [\n'
            "    {\n"
            '      "element": "Mn",\n'
            '      "description": "F4 donor-chemistry fixture profile",\n'
            '      "d_carboxylate_O": 1.80,\n'
            '      "d_hydroxyl_O": 1.80,\n'
            '      "d_phosphate_O": 1.80,\n'
            '      "d_imidazole_N": 1.90,\n'
            '      "d_carbonyl_O": 1.70,\n'
            '      "d_thiol_S": 2.30\n'
            "    }\n"
            "  ]\n"
            "}\n"
        )
    print("wrote donor_chem_profile.json (class distance overrides)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
