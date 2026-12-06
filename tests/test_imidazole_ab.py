#!/usr/bin/env python3
"""Prueba A/B del plan maestro V2 §3.1 (defecto 3.1, 1.1.7-i).

Con el MISMO anillo de imidazol (c1cnc[nH]1), mapear individualmente cada
nitrógeno al átomo N del ligando PDBQT y demostrar:

  (1) el N piridínico (n, sin H, neutro, par libre) es reconocido como
      candidato donador imidazole_N con energía metálica no nula;
  (2) el N pirrólico [nH] del mismo anillo NO es reconocido como donador
      directo (other_N; sin término metálico del ligando);
  (3) las clasificaciones difieren;
  (4) la contribución energética corresponde al átomo correcto;
  (5) coincide con el control químico esperado.

Hasta 1.1.7-dev is_imidazole_nitrogen() no consultaba hcount ni charge:
ambos N producían exactamente la misma energía (-0.483 kcal/mol en este
fixture), verificado empíricamente en el dictamen (D-3.1).

Uso: tests/test_imidazole_ab.py <vina-binary>
"""
import os
import re
import subprocess
import sys
import tempfile

RECEPTOR = """ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn
ATOM      2  OD1 ASP A  10       2.150   0.000   0.000  1.00  0.00    -0.500 OA
ATOM      3  O   HOH A  20       0.000   2.190   0.000  1.00  0.00    -0.400 OA
ATOM      4  NE2 HIS A  30       0.000   0.000  -2.210  1.00  0.00    -0.300 NA
ATOM      5  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C
"""

# c1cnc[nH]1 SMILES atoms: 1=c 2=c 3=n (PYRIDINIC) 4=c 5=[nH] (PYRROLIC).
# IDX pairs are (smiles_idx, pdbqt_serial) - the Meeko convention read by
# parse_pdbqt.cpp.
SMILES = "c1cnc[nH]1"

LIG_ATOMS = [
    "ATOM      1  N   LIG Z   1       0.000   2.210   0.000  1.00  0.00    -0.300 N",
    "ATOM      2  C   LIG Z   1       1.300   2.700   0.000  1.00  0.00     0.160 A",
    "ATOM      3  C   LIG Z   1      -1.300   2.700   0.000  1.00  0.00     0.160 A",
]


def make_lig(mapping):
    """mapping: list of (smiles_idx_1based, pdbqt_serial_1based) pairs."""
    idx = "REMARK SMILES IDX " + " ".join(f"{s} {p}" for s, p in mapping)
    return f"REMARK SMILES {SMILES}\n{idx}\nROOT\n" + \
        "\n".join(LIG_ATOMS) + "\nENDROOT\nTORSDOF 0\n"


def run_score(vina, lig_text, tmp):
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
    return r


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    vina = sys.argv[1]
    ok = True

    # ---------- A: pyridine-like n (smiles atom 3) mapped ----------
    with tempfile.TemporaryDirectory() as tmp:
        r = run_score(vina, make_lig([(3, 1), (2, 2), (4, 3)]), tmp)
        text = r.stdout + r.stderr
        m = re.search(r"Metal coordination \(Mn/..\)\s*:\s*([+-]?\d+\.\d+)", text)
        e_a = float(m.group(1)) if m else None
        prof = os.path.join(tmp, "prof.json")
        cls_a = None
        if os.path.exists(prof):
            import json
            with open(prof) as f:
                doc = json.load(f)
            for d in doc.get("metal_sites", [{}])[0].get("movable_donors", []):
                if d.get("origin") == "ligand":
                    cls_a = d.get("donor_class")
        donor_a = e_a is not None and abs(e_a) > 0.0
        print(f"[A: pyridinic n]   metal energy = {e_a} | ligand class = {cls_a} | donor = {donor_a}")
        if not donor_a:
            print("  FAIL: the pyridine-like n must be a donor (imidazole_N)")
            ok = False
        if cls_a is not None and cls_a != "imidazole_N":
            print(f"  FAIL: class must be imidazole_N, got {cls_a}")
            ok = False

    # ---------- B: pyrrolic [nH] (smiles atom 5) mapped ----------
    with tempfile.TemporaryDirectory() as tmp:
        r = run_score(vina, make_lig([(5, 1), (1, 2), (2, 3)]), tmp)
        text = r.stdout + r.stderr
        m = re.search(r"Metal coordination \(Mn/..\)\s*:\s*([+-]?\d+\.\d+)", text)
        e_b = float(m.group(1)) if m else None
        prof = os.path.join(tmp, "prof.json")
        cls_b = None
        if os.path.exists(prof):
            import json
            with open(prof) as f:
                doc = json.load(f)
            for d in doc.get("metal_sites", [{}])[0].get("movable_donors", []):
                if d.get("origin") == "ligand":
                    cls_b = d.get("donor_class")
        donor_b = e_b is not None and abs(e_b) > 0.0
        print(f"[B: pyrrolic nH]   metal energy = {e_b} | ligand class = {cls_b} | donor = {donor_b}")
        if donor_b:
            print("  FAIL: the pyrrolic [nH] must NOT be a direct donor")
            ok = False

    # ---------- (3) the classifications differ ----------
    if cls_a is not None and cls_b is not None:
        if cls_a == cls_b:
            print(f"  FAIL: classes must differ (A={cls_a}, B={cls_b})")
            ok = False
        else:
            print(f"[A/B] classes differ: {cls_a} vs {cls_b}")

    # ---------- (4)/(5) energy accounting ----------
    # The rigid donors (ASP OD1, HOH O, HIS NE2) contribute the same in A
    # and B; the difference must come ONLY from the ligand N. If B has no
    # ligand contribution, e_a must be more negative than e_b.
    if e_a is not None and e_b is not None and e_a >= e_b:
        print(f"  FAIL: pyridinic energy ({e_a}) must be more attractive than pyrrolic ({e_b})")
        ok = False
    else:
        print(f"[A/B] pyridinic {e_a} < pyrrolic {e_b}: the donation comes from the right atom")

    print()
    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
