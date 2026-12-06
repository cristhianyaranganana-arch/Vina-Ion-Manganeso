#!/usr/bin/env python3
"""Prueba de química S=O del plan maestro V2 §3.3-3.4 (defectos 3.3/3.4, 1.1.7-i).

Casos (todos con grafo SMILES activo, átomo mapeado a ~2.2 A de Mn2+):

  DMSO        CS(=O)C        -> O -> sulfoxide_O (NUNCA carbonyl_O);
                                  S -> other_S (NUNCA thiol_S)
  Sulfona     CS(=O)(=O)C    -> O -> sulfone_O (NUNCA carbonyl_O);
                                  S -> other_S (NUNCA thiol_S)
  Sulfuro     CSC            -> S -> thiol_S (tioéter, sin S=O)
  Etanotiol   CCS            -> S -> thiol_S (tiol)

Hasta 1.1.7-dev: cualquier S era thiol_S (defecto 3.3) y los O de S=O
heredaban carbonyl_O, la estadística MESPEUS del carbonilo amídico
(2.15 A, n=1242) - una población química distinta (defecto 3.4).

Nota de fixture: cada átomo PDBQT debe corresponder en ELEMENTO al átomo
SMILES que el IDX le asigna (el validador rechaza el grafo completo si un
par elemento-mapeo no cuadra y toda la química degrada a other_*) - la
primera versión de este test lo ignoraba y fallaba por eso, no por el
motor.

Uso: tests/test_so_chemistry.py <vina-binary>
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
# atoms: (element, ad_type, x, y, z, charge) for serials 1..n. Serial 1 is
# the mapped donor at ~2.2 A; the remaining serials receive the remaining
# SMILES atoms IN ORDER (skipping the mapped one), so their ELEMENT must
# match that SMILES atom (the graph validator rejects the whole mapping on
# any element mismatch and the chemistry degrades - learned the hard way).
# mode: "exact"   -> the mapped atom MUST appear with exactly that class
#       "never"   -> the mapped atom must NEVER carry that class (it may be
#                    absent, or present with another class: e.g. the S of
#                    DMSO typed SA is XS-admitted - allowed by policy §3.4.1
#                    "solo XS si el tipo lo respalda" - but its class must
#                    be other_S, never thiol_S)
CASES = [
    # CS(=O)C: smi 1=C 2=S 3=O(=S) 4=C. Serial 1 mapea a smi 3 (el O del S=O);
    # serial 2 -> smi 1 (C), serial 3 -> smi 2 (S).
    ("DMSO_O", "CS(=O)C", 3,
     [("O", "OA", 0.0, 2.20, 0.0, -0.44),
      ("C", "A", 1.43, 2.20, 0.0, 0.00),
      ("S", "SA", 0.0, 2.20, 1.80, 0.09)],
     "sulfoxide_O", "exact"),
    # CS(=O)C con serial 1 mapeando al S (smi 2): clase other_S (nunca thiol_S)
    ("DMSO_S", "CS(=O)C", 2,
     [("S", "SA", 0.0, 2.20, 0.0, -0.15),
      ("C", "A", 1.43, 2.20, 0.0, 0.00),
      ("O", "OA", 0.0, 2.20, 1.80, -0.44)],
     "thiol_S", "never"),
    # CS(=O)(=O)C: smi 1=C 2=S 3=O 4=O 5=C. Serial 1 mapea a smi 3;
    # serial 2 -> smi 1 (C), serial 3 -> smi 2 (S).
    ("SULFONE_O", "CS(=O)(=O)C", 3,
     [("O", "OA", 0.0, 2.20, 0.0, -0.44),
      ("C", "A", 1.43, 2.20, 0.0, 0.00),
      ("S", "SA", 0.0, 2.20, 1.80, 0.09)],
     "sulfone_O", "exact"),
    # CSC: smi 1=C 2=S 3=C. Serial 1 mapea al S (smi 2); serial 2 -> smi 1 (C).
    ("SULFIDE_S", "CSC", 2,
     [("S", "SA", 0.0, 2.20, 0.0, -0.15),
      ("C", "A", 1.80, 2.20, 0.0, 0.00)],
     "thiol_S", "exact"),
    # CCS: smi 1=C 2=C 3=S. Serial 1 mapea al S (smi 3); serial 2 -> smi 1 (C).
    ("THIOL_S", "CCS", 3,
     [("S", "SA", 0.0, 2.20, 0.0, -0.15),
      ("C", "A", 1.80, 2.20, 0.0, 0.00)],
     "thiol_S", "exact"),
]


def run_case(vina, smiles, smi_atom, atoms, tmp):
    n = len(atoms)
    atom_lines = [pdbqt_atom(i + 1, el, "LIG", "Z", 1, x, y, z, 1.0, 0.0, q, ad)
                  for i, (el, ad, x, y, z, q) in enumerate(atoms)]
    # IDX: serial 1 -> smi_atom; remaining serials -> remaining smi atoms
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
    if r.returncode != 0:
        return None, r.stdout + r.stderr
    prof = os.path.join(tmp, "prof.json")
    if not os.path.exists(prof):
        return None, r.stdout + r.stderr
    with open(prof) as f:
        doc = json.load(f)
    sites = doc.get("metal_sites", [])
    if not sites:
        return None, "no metal sites in profile"
    # the mapped donor is PDBQT serial 1: identify it by its atom name (the
    # first atom of the ligand, e.g. "O" or "S") at ~2.2 A of the Mn
    lig_donors = [d for d in sites[0].get("movable_donors", [])
                  if d.get("origin") == "ligand"]
    mapped_el = atoms[0][0]  # element of serial 1
    mapped = [d for d in lig_donors
              if d.get("atom", "").strip().upper() == mapped_el
              and abs(float(d.get("distance_A", 99)) - 2.20) < 0.05]
    all_lig = [d.get("donor_class") for d in lig_donors]
    return (mapped, all_lig), r.stdout


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    vina = sys.argv[1]
    ok = True
    for name, smiles, smi_atom, atoms, expected, mode in CASES:
        with tempfile.TemporaryDirectory() as tmp:
            res, out = run_case(vina, smiles, smi_atom, atoms, tmp)
            if res is None:
                print(f"[{name}] FAIL: {str(out)[-300:]}")
                ok = False
                continue
            mapped, all_lig = res
            if mode == "exact":
                got = mapped[0]["donor_class"] if mapped else "(absent)"
                status = "PASS" if got == expected else "FAIL"
                if got != expected:
                    ok = False
            else:  # never: the class must never appear on the mapped atom
                got = mapped[0]["donor_class"] if mapped else "(absent)"
                status = "PASS" if got != expected else "FAIL"
                if got == expected:
                    ok = False
            print(f"[{name:11s}] smiles={smiles:14s} mapped class = {got:14s} "
                  f"must{'=' if mode == 'exact' else '!='}{expected:14s} {status}")
    print()
    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

