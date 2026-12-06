#!/usr/bin/env python3
"""Matriz de validación química del plan maestro V2 §7 (1.1.7-i).

Cada grupo químico de la taxonomía de donadores, con control positivo y
negativo: el átomo mapeado se coloca a ~2.2 A del Mn2+ y el perfil JSON
reporta su clase y su admisión.

  Grupo              Positivo (debe donar / clase)         Negativo (NO debe)
  ----               ----                                  ----
  imidazol           n piridínico -> imidazole_N           [nH] pirrólico -> other_N
  piridina           n1ccccc1 -> pyridine_N                piridinio [nH+] -> other_N
  carboxilato        CC(=O)[O-] -> carboxylate_O           -
  fosfato            OP(=O)(O)O -> phosphate_O             -
  hidroxilo          CCO -> hydroxyl_O                     -
  carbonilo          CC=O (C=O) -> carbonyl_O              -
  sulfóxido          O de CS(=O)C -> sulfoxide_O           S de CS(=O)C -> other_S
  sulfona            O de CS(=O)(=O)C -> sulfone_O         -
  azufre tioéter     CSC -> thiol_S                        -
  agua               O suelto "O" -> water_O               -

Los átomos acompañantes de cada ligando se listan en el ORDEN del SMILES
para que el validador elemento-mapeo acepte el grafo completo.

Uso: tests/test_donor_element_matrix.py <vina-binary>
"""
import json
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pdbqt_util import pdbqt_atom, ligand_pdbqt

RECEPTOR = (
    pdbqt_atom(1, "MN", "MN", "A", 701, 0.0, 0.0, 0.0, 1.0, 0.0, 2.000, "Mn") + "\n"
    + pdbqt_atom(2, "OD1", "ASP", "A", 10, 2.15, 0.0, 0.0, 1.0, 0.0, -0.500, "OA") + "\n"
    + pdbqt_atom(3, "O", "HOH", "A", 20, 0.0, 2.19, 0.0, 1.0, 0.0, -0.400, "OA") + "\n"
    + pdbqt_atom(4, "NE2", "HIS", "A", 30, 0.0, 0.0, -2.21, 1.0, 0.0, -0.300, "NA") + "\n"
    + pdbqt_atom(5, "C", "LYS", "A", 2, -6.0, 0.0, 0.0, 1.0, 0.0, 0.000, "C") + "\n"
)

# (label, smiles, mapped_smi_atom, atoms, expected, mode)
# atoms: (element, ad_type, x, y, z, charge) for serials 1..n; serial 1 is
# the mapped donor at ~2.2 A; the remaining serials receive the remaining
# SMILES atoms IN ORDER (element must match - the validator rejects the
# whole mapping otherwise). mode: "exact" = class must equal; "never" =
# class must never be that (may be absent or XS-admitted as other_*).
CASES = [
    # c1cnc[nH]1: smi 1=c 2=c 3=n 4=c 5=[nH]
    ("imidazol piridínico", "c1cnc[nH]1", 3,
     [("N", "N", 0.0, 2.20, 0.0, -0.30),
      ("C", "A", 1.3, 2.7, 0.0, 0.16),
      ("C", "A", -1.3, 2.7, 0.0, 0.16)],
     "imidazole_N", "exact"),
    ("imidazol pirrólico [nH]", "c1cnc[nH]1", 5,
     [("N", "N", 0.0, 2.20, 0.0, -0.30),
      ("C", "A", 1.3, 2.7, 0.0, 0.16),
      ("C", "A", -1.3, 2.7, 0.0, 0.16)],
     "imidazole_N", "never"),
    # n1ccccc1: smi 1=N 2=c ... 6=c
    ("piridina", "n1ccccc1", 1,
     [("N", "N", 0.0, 2.20, 0.0, -0.30),
      ("C", "A", 1.3, 2.7, 0.0, 0.16),
      ("C", "A", -1.3, 2.7, 0.0, 0.16)],
     "pyridine_N", "exact"),
    # [nH+]1ccccc1: protonated - never a donor
    ("piridinio [nH+]", "[nH+]1ccccc1", 1,
     [("N", "N", 0.0, 2.20, 0.0, -0.30),
      ("C", "A", 1.3, 2.7, 0.0, 0.16),
      ("C", "A", -1.3, 2.7, 0.0, 0.16)],
     "pyridine_N", "never"),
    # CC(=O)[O-]: smi 1=C 2=C 3=O(=) 4=[O-]; serial 1 -> smi 4 (la O-);
    # serial 2 -> smi 1 (C), serial 3 -> smi 2 (C)
    ("acetato (carboxilato)", "CC(=O)[O-]", 4,
     [("O", "OA", 0.0, 2.20, 0.0, -0.65),
      ("C", "A", 1.4, 2.2, 0.0, 0.30),
      ("C", "A", 0.0, 2.2, 1.4, 0.10)],
     "carboxylate_O", "exact"),
    # OP(=O)(O)O: smi 1=O 2=P 3=O 4=O 5=O; serial 1 -> smi 1 (la O-P);
    # serial 2 -> smi 2 (P, tipo P), serial 3 -> smi 3 (O)
    ("fosfato", "OP(=O)(O)O", 1,
     [("O", "OA", 0.0, 2.20, 0.0, -0.55),
      ("P", "P", 1.7, 2.2, 0.0, 0.30),
      ("O", "OA", 0.0, 2.2, 1.7, -0.55)],
     "phosphate_O", "exact"),
    # CCO: smi 1=C 2=C 3=O; serial 1 -> smi 3; serial 2 -> smi 1 (C)
    ("etanol (hidroxilo)", "CCO", 3,
     [("O", "OA", 0.0, 2.20, 0.0, -0.45),
      ("C", "A", 1.4, 2.2, 0.0, 0.10)],
     "hydroxyl_O", "exact"),
    # CC=O: smi 1=C 2=C 3=O; serial 1 -> smi 3; serial 2 -> smi 1 (C)
    ("acetaldehído (carbonilo)", "CC=O", 3,
     [("O", "OA", 0.0, 2.20, 0.0, -0.40),
      ("C", "A", 1.3, 2.2, 0.0, 0.25)],
     "carbonyl_O", "exact"),
    # CS(=O)C: smi 1=C 2=S 3=O; serial 1 -> smi 3; serial 2 -> smi 1 (C),
    # serial 3 -> smi 2 (S)
    ("DMSO (sulfóxido)", "CS(=O)C", 3,
     [("O", "OA", 0.0, 2.20, 0.0, -0.44),
      ("C", "A", 1.43, 2.2, 0.0, 0.00),
      ("S", "SA", 0.0, 2.2, 1.8, 0.09)],
     "sulfoxide_O", "exact"),
    # CS(=O)C con el S mapeado (smi 2): su clase debe ser other_S si el XS
    # lo admite (SA), NUNCA thiol_S
    ("DMSO azufre (negativo)", "CS(=O)C", 2,
     [("S", "SA", 0.0, 2.20, 0.0, -0.15),
      ("C", "A", 1.43, 2.2, 0.0, 0.00),
      ("O", "OA", 0.0, 2.2, 1.8, -0.44)],
     "thiol_S", "never"),
    # CS(=O)(=O)C: smi 1=C 2=S 3=O; serial 1 -> smi 3; serial 2 -> smi 1 (C),
    # serial 3 -> smi 2 (S)
    ("sulfona", "CS(=O)(=O)C", 3,
     [("O", "OA", 0.0, 2.20, 0.0, -0.44),
      ("C", "A", 1.43, 2.2, 0.0, 0.00),
      ("S", "SA", 0.0, 2.2, 1.8, 0.09)],
     "sulfone_O", "exact"),
    # CSC: smi 1=C 2=S 3=C; serial 1 -> smi 2; serial 2 -> smi 1 (C)
    ("tioéter dimetílico", "CSC", 2,
     [("S", "SA", 0.0, 2.20, 0.0, -0.15),
      ("C", "A", 1.8, 2.2, 0.0, 0.00)],
     "thiol_S", "exact"),
    # O: single water molecule
    ("agua suelta", "O", 1,
     [("O", "OA", 0.0, 2.20, 0.0, -0.40)],
     "water_O", "exact"),
]


def run_case(vina, smiles, smi_atom, atoms, tmp):
    n = len(atoms)
    atom_lines = [pdbqt_atom(i + 1, el, "LIG", "Z", 1, x, y, z, 1.0, 0.0, q, ad)
                  for i, (el, ad, x, y, z, q) in enumerate(atoms)]
    mapping = [(smi_atom, 1)]
    cursor = 1
    for serial in range(2, n + 1):
        while cursor == smi_atom:
            cursor += 1
        mapping.append((cursor, serial))
        cursor += 1
    lig_text = ligand_pdbqt(smiles, mapping, atom_lines)
    rec = os.path.join(tmp, "r.pdbqt")
    lig = os.path.join(tmp, "l.pdbqt")
    with open(rec, "w") as f:
        f.write(RECEPTOR)
    with open(lig, "w") as f:
        f.write(lig_text)
    r = subprocess.run([vina, "--receptor", rec, "--ligand", lig,
                        "--metals", "auto",
                        "--center_x", "0", "--center_y", "0", "--center_z", "0",
                        "--size_x", "22", "--size_y", "22", "--size_z", "22",
                        "--score_only", "--seed", "42", "--write_profile",
                        os.path.join(tmp, "prof")],
                       capture_output=True, text=True, timeout=120)
    if r.returncode != 0 or not os.path.exists(os.path.join(tmp, "prof.json")):
        return None, r.stdout + r.stderr
    with open(os.path.join(tmp, "prof.json")) as f:
        doc = json.load(f)
    sites = doc.get("metal_sites", [])
    if not sites:
        return None, "no sites"
    # the mapped donor is PDBQT serial 1: identify it by element + distance
    lig_donors = [d for d in sites[0].get("movable_donors", [])
                  if d.get("origin") == "ligand"]
    mapped_el = atoms[0][0]
    mapped = [d for d in lig_donors
              if d.get("atom", "").strip().upper() == mapped_el
              and abs(float(d.get("distance_A", 99)) - 2.20) < 0.05]
    return mapped, r.stdout


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    vina = sys.argv[1]
    ok = True
    for label, smiles, smi_atom, atoms, expected, mode in CASES:
        with tempfile.TemporaryDirectory() as tmp:
            donors, out = run_case(vina, smiles, smi_atom, atoms, tmp)
            if donors is None:
                print(f"[{label:26s}] FAIL: {str(out)[-200:]}")
                ok = False
                continue
            got = donors[0]["donor_class"] if donors else "(absent)"
            if mode == "exact":
                status = "PASS" if got == expected else "FAIL"
                if got != expected:
                    ok = False
            else:  # never
                status = "PASS" if got != expected else "FAIL"
                if got == expected:
                    ok = False
            print(f"[{label:26s}] class={got:14s} "
                  f"{'==' if mode == 'exact' else '!='}{expected:14s} {status}")
    print()
    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

