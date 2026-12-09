#!/usr/bin/env python3
"""Prueba del hallazgo E (§5.1/§5.2): filtro de cadena en expected-residue
validation, con residuos homónimos en cadenas A y B.

Estrategia: receptor PDBQT con MN y ASP256 en cadena A (coordinante,
cerca del metal) y ASP256 homónimo en cadena B (lejos). Perfil
metal_profiles con expected_residues exigiendo ASP256 de cadena A.
El perfil se pasa con --metal_profile; verificamos que el estado de
validación reporta el residuo de la cadena CORRECTA (distancia corta,
'coordinating') y NO el de la cadena B (que en 1.1.6 se colaría por el
cortocircuito defectuoso).
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
# Binary: argv[1] if given (CTest passes $<TARGET_FILE:vina>; the local runner
# passes an explicit path), else the repo's direct-g++ sandbox build.
BIN = (sys.argv[1] if len(sys.argv) > 1
       else os.path.join(ROOT, "build_sandbox", "vina"))
if len(sys.argv) > 1:
    sys.argv = [sys.argv[0]]  # main() takes no further arguments

RECEPTOR = """ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn
ATOM      2  OD1 ASP A 256       2.150   0.000   0.000  1.00  0.00    -0.500 OA
ATOM      3  OD2 ASP A 256       2.950   1.000   0.000  1.00  0.00    -0.500 OA
ATOM      4  CG  ASP A 256       2.800   0.900   0.000  1.00  0.00     0.160 C
ATOM      5  OD1 ASP B 256      22.150   0.000   0.000  1.00  0.00    -0.500 OA
ATOM      6  OD2 ASP B 256      22.950   1.000   0.000  1.00  0.00    -0.500 OA
ATOM      7  CG  ASP B 256      22.800   0.900   0.000  1.00  0.00     0.160 C
ATOM      8  O   HOH A  20       0.000   2.190   0.000  1.00  0.00    -0.400 OA
ATOM      9  NE2 HIS A  30       0.000   0.000  -2.210  1.00  0.00    -0.300 NA
ATOM     10  N   HIS A  30       0.000   0.000  -3.510  1.00  0.00    -0.300 NA
"""

LIGAND = """REMARK SMILES
ROOT
ATOM      1  O   LIG Z   1       0.000   2.150   2.100  1.00  0.00    -0.500 OA
ATOM      2  C   LIG Z   1       0.000   2.150   3.000  1.00  0.00     0.160 C
ENDROOT
TORSDOF 0
"""

PROFILE = {
    "_comment": "chain-filter regression (hallazgo E): ASP256 A coordinates at ~2.15 A; the homonymous ASP256 B sits ~22 A away and must NOT satisfy the chain-A expectation",
    "sites": [
        {
            "element": "Mn",
            "chain": "A",
            "resnum": "701",
            "resname": "MN",
            "description": "chain-filter regression site",
            "source_pdb": "synthetic",
            "expected_residues": [
                {"chain": "A", "resnum": "256", "resname": "ASP", "role": "coordinating"},
                {"chain": "B", "resnum": "256", "resname": "ASP", "role": "near"}
            ]
        }
    ]
}

import json

def main():
    ok = True
    with tempfile.TemporaryDirectory() as tmp:
        rec = os.path.join(tmp, "receptor.pdbqt")
        lig = os.path.join(tmp, "ligand.pdbqt")
        prof = os.path.join(tmp, "profile.json")
        with open(rec, "w") as f:
            f.write(RECEPTOR)
        with open(lig, "w") as f:
            f.write(LIGAND)
        with open(prof, "w") as f:
            json.dump(PROFILE, f)
        out = os.path.join(tmp, "out.pdbqt")
        cmd = [BIN, "--receptor", rec, "--ligand", lig,
               "--metal_profile", prof,
               "--center_x", "0", "--center_y", "0", "--center_z", "0",
               "--size_x", "22", "--size_y", "22", "--size_z", "22",
               "--score_only", "--seed", "42"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        text = r.stdout + r.stderr
        print(text)
        # assertions: ASP256 A must be reported coordinating (distance ~2.15);
        # ASP256 B must be reported NOT FOUND in its chain (or found only at
        # ~22 A). With the 1.1.6 short-circuit bug, the B validation could be
        # satisfied by the A residue (both chains) - the bug symptom is a
        # 'found' with a SHORT distance for the B expectation.
        import re
        # find validation lines
        val_lines = re.findall(r"ASP[^\n]*256[^\n]*", text)
        print("---- ASP256 validation lines found:", len(val_lines))
        for l in val_lines:
            print("   |", l.strip())
        # Check A expectation satisfied with a near distance:
        a_ok = any("A" in l and ("2.1" in l or "2.2" in l) and "coordinating" in l for l in val_lines)
        # Check B expectation NOT satisfied by a near distance (the wrong-chain
        # bug would give 'coordinating ... 2.1' for the B entry too):
        b_wrong = any("B" in l and "coordinating" in l and ("2.1" in l or "2.2" in l) for l in val_lines)
        b_ok = not b_wrong
        if a_ok:
            print("PASS: ASP256 chain A reported coordinating at the true distance")
        else:
            print("FAIL: ASP256 chain A validation missing/incorrect")
            ok = False
        if b_ok:
            print("PASS: ASP256 chain B NOT validated by the chain-A residue (chain filter works)")
        else:
            print("FAIL: chain filter bug reproduced - B expectation satisfied by chain A residue")
            ok = False
    print("OVERALL:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
