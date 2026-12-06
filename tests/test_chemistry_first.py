#!/usr/bin/env python3
"""Prueba del hallazgo F (§6.1) + 1.1.7-i (plan maestro V2 §3.1-3.2, §14.1).

Un donador quimicamente válido con XS NO donador (N_P/O_P) debe ser admitido
por el motor cuando su entorno molecular (grafos SMILES) lo respalda, y NO
debe serlo cuando no lo respalda.

ACTUALIZADO 1.1.7-i (§14.1 del plan maestro V2 - excepción documentada):
los casos 1 y 2 originales codificaban el DEFECTO 3.1/3.2: el fixture
"imidazol" usaba el SMILES [nH]1ccnc1 (N PIRRÓLICO, cuyo par está en el
sexteto aromático) esperando energía no nula, y la piridina (N con par
libre, donador legítimo de Mn2+) se esperaba inerte. Ambas expectativas
estaban invertidas químicamente. Ahora:

1. Ligando con imidazol: el N PIRIDÍNICO (n, sin H, neutro) del anillo
   DEBE aparecer como donador imidazole_N con energía metálica no nula;
   el N PIRRÓLICO [nH] del mismo anillo NO debe donar.
2. Ligando con piridina (SMILES activo): N aromático de anillo de 6 con
   par libre -> donador pyridine_N, interacción metálica presente.
3. Ligando con furano (O aromático no donador): other_O, sin interacción.
4. Ligando manual sin SMILES (fallback): N_P sigue excluido (comportamiento
   1.1.6 conservador, esperado).
5. Carbonyl classes (hallazgo H, §6.2): la función test_carbonyl_classes
   estaba definida DESPUÉS de main() y jamás se ejecutaba; además llamaba
   al binario con --ligand /dev/null. Ahora se ejecuta con fixtures válidos:
   carbonyl_O (amida lateral) y carbonyl_backbone_O deben aparecer como
   clases distintas en el perfil del receptor rígido.
"""
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
# Binary: argv[1] if given (the runner and the §14.1 proof pass explicit
# paths), else the repo build (CTest registration passes only the binary).
BIN = (sys.argv[1] if len(sys.argv) > 1
       else os.path.join(ROOT, "build_sandbox", "vina"))
if len(sys.argv) > 1:
    sys.argv = [sys.argv[0]]  # main() takes no further arguments

RECEPTOR = """ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn
ATOM      2  OD1 ASP A  10       2.150   0.000   0.000  1.00  0.00    -0.500 OA
ATOM      3  O   HOH A  20       0.000   2.190   0.000  1.00  0.00    -0.400 OA
ATOM      4  NE2 HIS A  30       0.000   0.000  -2.210  1.00  0.00    -0.300 NA
ATOM      5  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C
"""

def make_ligand(name, smiles, atom_lines, smiles_map):
    """Ligando PDBQT con REMARK SMILES/IDX estilo Meeko.
    smiles_map: lista de pares (smiles_atom_index_1based, pdbqt_atom_index_1based)
    — la convención de Meeko leída por parse_pdbqt.cpp: smiles primero."""
    remark_smiles = f"REMARK SMILES {smiles}"
    remark_idx = "REMARK SMILES IDX " + " ".join(f"{s} {p}" for s, p in smiles_map)
    out = [remark_smiles, remark_idx, "ROOT"]
    out.extend(atom_lines)
    out.extend(["ENDROOT", "TORSDOF 0"])
    return "\n".join(out) + "\n"

# Case 1a: imidazole ligand, the PYRIDINE-LIKE N is SMILES atom 3 of
# c1cnc[nH]1 (1=c 2=c 3=n 4=c 5=[nH]); mapped to PDBQT atom 1 (typed N,
# XS N_P). The 1.1.7-i chemistry-first admission must recover it as
# imidazole_N (donor).
LIG_IMID_PYRIDINIC = make_ligand(
    "imid_pyridinic", "c1cnc[nH]1",
    ["ATOM      1  N   LIG Z   1       0.000   2.210   0.000  1.00  0.00    -0.300 N",
     "ATOM      2  C   LIG Z   1       1.300   2.700   0.000  1.00  0.00     0.160 A",
     "ATOM      3  C   LIG Z   1      -1.300   2.700   0.000  1.00  0.00     0.160 A"],
    [(3, 1), (2, 2), (4, 3)],
)
# Case 1b: SAME ring, the PYRROLIC N ([nH], SMILES atom 5) mapped to atom 1:
# its lone pair sustains the aromatic sextet, NOT a direct donor -> other_N
# -> no metal energy (until 1.1.7-dev this atom produced the same energy as
# the pyridinic one: defect 3.1).
LIG_IMID_PYRROLIC = make_ligand(
    "imid_pyrrolic", "c1cnc[nH]1",
    ["ATOM      1  N   LIG Z   1       0.000   2.210   0.000  1.00  0.00    -0.300 N",
     "ATOM      2  C   LIG Z   1       1.300   2.700   0.000  1.00  0.00     0.160 A",
     "ATOM      3  C   LIG Z   1      -1.300   2.700   0.000  1.00  0.00     0.160 A"],
    [(5, 1), (1, 2), (2, 3)],
)
# Case 2: pyridine (aromatic 6-ring N, free lone pair): a genuine Mn2+
# donor -> pyridine_N class, metal energy present (until 1.1.7-dev the
# graph path classified it other_N and the metal term stayed at zero:
# defect 3.2).
LIG_PYRID = make_ligand(
    "pyrd", "n1ccccc1",
    ["ATOM      1  N   LIG Z   1       0.000   2.210   0.000  1.00  0.00    -0.300 N",
     "ATOM      2  C   LIG Z   1       1.300   2.700   0.000  1.00  0.00     0.160 A",
     "ATOM      3  C   LIG Z   1      -1.300   2.700   0.000  1.00  0.00     0.160 A"],
    [(1, 1), (2, 2), (3, 3)],
)
# Case 3: furan O (aromatic O): other_O, not a donor: metal energy ~0.
LIG_FURAN = make_ligand(
    "fura", "o1cccc1",
    ["ATOM      1  O   LIG Z   1       0.000   2.210   0.000  1.00  0.00    -0.300 O",
     "ATOM      2  C   LIG Z   1       1.300   2.700   0.000  1.00  0.00     0.160 A",
     "ATOM      3  C   LIG Z   1      -1.300   2.700   0.000  1.00  0.00     0.160 A"],
    [(1, 1), (2, 2), (3, 3)],
)
# Case 4: no SMILES records: N_P stays excluded (conservative fallback kept).
LIG_NOSMI = "ROOT\n" + \
"ATOM      1  N   LIG Z   1       0.000   2.210   0.000  1.00  0.00    -0.300 N\n" + \
"ATOM      2  C   LIG Z   1       1.300   2.700   0.000  1.00  0.00     0.160 A\n" + \
"ATOM      3  C   LIG Z   1      -1.300   2.700   0.000  1.00  0.00     0.160 A\n" + \
"ENDROOT\nTORSDOF 0\n"


def run_case(lig_text, label, expect_donor):
    with tempfile.TemporaryDirectory() as tmp:
        rec = os.path.join(tmp, "receptor.pdbqt")
        lig = os.path.join(tmp, "ligand.pdbqt")
        with open(rec, "w") as f:
            f.write(RECEPTOR)
        with open(lig, "w") as f:
            f.write(lig_text)
        cmd = [BIN, "--receptor", rec, "--ligand", lig,
               "--center_x", "0", "--center_y", "0", "--center_z", "0",
               "--size_x", "22", "--size_y", "22", "--size_z", "22",
               "--score_only", "--seed", "42"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        text = r.stdout + r.stderr
        has_metal = "Metal coordination" in text
        m = re.search(r"Metal coordination \(Mn/..\)\s*:\s*([+-]\d+\.\d+)", text)
        metal_e = float(m.group(1)) if m else None
        if metal_e is None:
            # interaction table: check donor listing in profile output if printed
            pass
        ok = (metal_e is not None and abs(metal_e) > 0.0) == expect_donor
        print(f"[{label}] metal term: {metal_e} | expected donor: {expect_donor} | "
              f"{'PASS' if ok else 'FAIL'}")
        return ok, metal_e, text


def run_carbonyl_classes():
    """§6.2 hallazgo H (rescatado 1.1.7-i §14.1): backbone carbonyl (2.19)
    vs side-chain amide (2.15) deben reportarse como clases DISTINTAS.
    Hasta 1.1.7-dev esta función estaba definida tras main() (nunca se
    ejecutaba) y usaba --ligand /dev/null."""
    rec_lines = ("ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn\n"
                 "ATOM      2  OD1 ASN A  10       2.150   0.000   0.000  1.00  0.00    -0.500 OA\n"
                 "ATOM      3  O   GLY A  20      -2.190   0.000   0.000  1.00  0.00    -0.500 OA\n"
                 "ATOM      4  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n")
    lig_text = ("ROOT\n"
                "ATOM      1  O   LIG Z   1       0.000   2.190   2.000  1.00  0.00    -0.500 OA\n"
                "ATOM      2  C   LIG Z   1       1.300   2.190   2.500  1.00  0.00     0.160 A\n"
                "ENDROOT\nTORSDOF 0\n")
    with tempfile.TemporaryDirectory() as tmp:
        rec = os.path.join(tmp, "r.pdbqt")
        lig = os.path.join(tmp, "l.pdbqt")
        with open(rec, "w") as f:
            f.write(rec_lines)
        with open(lig, "w") as f:
            f.write(lig_text)
        r = subprocess.run([BIN, "--receptor", rec, "--ligand", lig,
                            "--center_x", "0", "--center_y", "0", "--center_z", "0",
                            "--size_x", "22", "--size_y", "22", "--size_z", "22",
                            "--score_only", "--seed", "42"],
                           capture_output=True, text=True)
        text = r.stdout + r.stderr
        # the run must succeed before looking for classes
        if r.returncode != 0:
            print("[carbonyl classes] binary failed:", text[-400:])
            return False
        ok_amide = "carbonyl_O" in text
        ok_backbone = "carbonyl_backbone_O" in text
        print(f"[carbonyl classes] carbonyl_O (side-chain amide): {ok_amide} | "
              f"carbonyl_backbone_O: {ok_backbone} | "
              f"{'PASS' if (ok_amide and ok_backbone) else 'FAIL'}")
        return ok_amide and ok_backbone


def main():
    ok = True
    # 1a) imidazole PYRIDINIC N (no H, neutral) with graph: MUST be admitted
    o1a, e1a, t1a = run_case(LIG_IMID_PYRIDINIC,
                             "imidazole pyridinic n (donor, imidazole_N)", True)
    ok = ok and o1a
    # 1b) imidazole PYRROLIC [nH] N: NOT a direct donor -> no metal energy
    o1b, e1b, t1b = run_case(LIG_IMID_PYRROLIC,
                             "imidazole pyrrolic [nH] (NOT a donor)", False)
    ok = ok and o1b
    # 2) pyridine N: free lone pair -> donor (pyridine_N)
    o2, e2, t2 = run_case(LIG_PYRID, "pyridine N (donor, pyridine_N)", True)
    ok = ok and o2
    # 3) furan O_P: not a donor: metal energy ~0
    o3, e3, t3 = run_case(LIG_FURAN, "furan O (O_P, not a donor)", False)
    ok = ok and o3
    # 4) no SMILES: N_P stays excluded (1.1.6 conservative behavior kept)
    o4, e4, t4 = run_case(LIG_NOSMI, "N_P without SMILES (fallback)", False)
    ok = ok and o4
    # 5) carbonyl classes of the rigid receptor (hallazgo H, rescued)
    ok5 = run_carbonyl_classes()
    ok = ok and ok5
    print()
    print("OVERALL:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
