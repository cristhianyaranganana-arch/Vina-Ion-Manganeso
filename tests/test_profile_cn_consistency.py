#!/usr/bin/env python3
"""Prueba de consistencia perfil↔motor del plan maestro V2 §4 (defecto 4, 1.1.7-i).

Un donador móvil a distancia r del Mn2+ (cn_cutoff = 3.1 A) debe reportar en
el JSON de perfil un smooth_weight IGUAL al que el motor usa en su término de
CN: la sigmoide COMPACTA (sigmoide histórica × taper quíntico), no la sigmoide
histórica desnuda. Igualmente, coordination_number.movable_smooth debe ser la
suma de esos pesos compactos.

Verificación numérica independiente: este test reimplementa en Python la
misma fórmula del motor (metal_scoring.cpp: metal_cn_shell_weight_compact) y
la compara con el valor del JSON a <= 1e-9 relativo.

Hasta 1.1.7-dev interaction_profile.cpp usaba metal_cn_shell_weight (la
sigmoide histórica): a 3.0 A de un corte 3.1 A el perfil reportaba 0.001773
mientras el motor puntuaba 0.000372 (discrepancia 4.76x).

Distancias de barrido: 2.15, 2.70, 2.90, 3.00, 3.05, 3.09, 3.10 A (borde) y
más allá del corte (excluido del perfil).

Uso: tests/test_profile_cn_consistency.py <vina-binary>
"""
import json
import math
import os
import subprocess
import sys
import tempfile

# constants of the engine (metal_scoring.cpp / metal_scoring.h)
CN_SIGMA = 0.15
CN_EDGE_SIGMAS = 7.0
CN_TAIL_WIDTH = 0.3
CN_CUTOFF = 3.1   # Mn2+ production cutoff (metal_parameters.cpp)


def cn_sigmoid(r, r_mid):
    return 1.0 / (1.0 + math.exp((r - r_mid) / CN_SIGMA))


def shell_r_mid(cn_cutoff):
    return cn_cutoff - CN_EDGE_SIGMAS * CN_SIGMA


def bump(cn_cutoff, r):
    if r >= cn_cutoff:
        return 0.0
    if r <= cn_cutoff - CN_TAIL_WIDTH:
        return 1.0
    t = (r - (cn_cutoff - CN_TAIL_WIDTH)) / CN_TAIL_WIDTH
    return 1.0 - t * t * t * (10.0 + t * (-15.0 + 6.0 * t))


def compact_weight(cn_cutoff, r):
    """metal_cn_shell_weight_compact: sigmoid inside, quintic-tapered to 0."""
    if r >= cn_cutoff:
        return 0.0
    if r <= cn_cutoff - CN_TAIL_WIDTH:
        return cn_sigmoid(r, shell_r_mid(cn_cutoff))
    return cn_sigmoid(r, shell_r_mid(cn_cutoff)) * bump(cn_cutoff, r)


def historical_weight(cn_cutoff, r):
    """metal_cn_shell_weight (the WRONG one the profile used to report)."""
    return cn_sigmoid(r, shell_r_mid(cn_cutoff))


SWEEP = [2.15, 2.70, 2.90, 3.00, 3.05, 3.09, 3.10]

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pdbqt_util import pdbqt_atom, ligand_pdbqt

RECEPTOR = (
    pdbqt_atom(1, "MN", "MN", "A", 701, 0.0, 0.0, 0.0, 1.0, 0.0, 2.000, "Mn") + "\n"
    + pdbqt_atom(2, "OD1", "ASP", "A", 10, 2.15, 0.0, 0.0, 1.0, 0.0, -0.500, "OA") + "\n"
    + pdbqt_atom(3, "O", "HOH", "A", 20, 0.0, 2.19, 0.0, 1.0, 0.0, -0.400, "OA") + "\n"
    + pdbqt_atom(4, "NE2", "HIS", "A", 30, 0.0, 0.0, -2.21, 1.0, 0.0, -0.300, "NA") + "\n"
    + pdbqt_atom(5, "C", "LYS", "A", 2, -6.0, 0.0, 0.0, 1.0, 0.0, 0.000, "C") + "\n"
)


def ligand_at(r):
    """One pyridine N donor (chemistry-admitted) at distance r on +Y.
    IDX pairs follow the Meeko convention (smiles_idx, pdbqt_serial)."""
    atom_lines = [
        pdbqt_atom(1, "N", "LIG", "Z", 1, 0.0, r, 0.0, 1.0, 0.0, -0.300, "N"),
        pdbqt_atom(2, "C", "LIG", "Z", 1, 1.3, r + 0.5, 0.0, 1.0, 0.0, 0.160, "A"),
        pdbqt_atom(3, "C", "LIG", "Z", 1, -1.3, r + 0.5, 0.0, 1.0, 0.0, 0.160, "A"),
    ]
    return ligand_pdbqt("n1ccccc1", [(1, 1), (2, 2), (3, 3)], atom_lines)


def run(vina, lig_text, tmp):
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
    prof = os.path.join(tmp, "prof.json")
    if r.returncode != 0 or not os.path.exists(prof):
        return None, r.stdout + r.stderr
    with open(prof) as f:
        return json.load(f), r.stdout


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    vina = sys.argv[1]
    ok = True
    for r_target in SWEEP:
        with tempfile.TemporaryDirectory() as tmp:
            doc, out = run(vina, ligand_at(r_target), tmp)
            if doc is None:
                print(f"[r={r_target:.2f}] FAIL: {str(out)[-200:]}")
                ok = False
                continue
            sites = doc.get("metal_sites", [])
            if not sites:
                print(f"[r={r_target:.2f}] FAIL: no metal site")
                ok = False
                continue
            lig_donors = [d for d in sites[0].get("movable_donors", [])
                          if d.get("origin") == "ligand"]
            if r_target >= CN_CUTOFF:
                # beyond the cutoff: excluded from the profile entirely
                if lig_donors:
                    print(f"[r={r_target:.2f}] FAIL: donor listed beyond cn_cutoff")
                    ok = False
                else:
                    print(f"[r={r_target:.2f}] PASS: beyond cutoff, not listed")
                continue
            if not lig_donors:
                print(f"[r={r_target:.2f}] FAIL: ligand donor missing from profile "
                      f"(the pyridine N must be chemistry-admitted)")
                ok = False
                continue
            got = float(lig_donors[0]["smooth_weight"])
            expected = compact_weight(CN_CUTOFF, r_target)
            wrong = historical_weight(CN_CUTOFF, r_target)
            rel = abs(got - expected) / max(expected, 1e-300)
            status = "PASS" if rel <= 1e-9 else "FAIL"
            if rel > 1e-9:
                ok = False
            flag = ""
            if abs(got - wrong) <= 1e-12 and abs(wrong - expected) > 1e-12:
                flag = "  <-- PROFILE STILL REPORTS THE HISTORICAL SIGMOID"
            print(f"[r={r_target:.2f}] profile={got:.9f} engine={expected:.9f} "
                  f"(historical would say {wrong:.6f}) rel={rel:.2e} {status}{flag}")
    # the movable CN equals the compact sum for the last in-shell donor
    with tempfile.TemporaryDirectory() as tmp:
        doc, out = run(vina, ligand_at(2.90), tmp)
        if doc is None or not doc.get("metal_sites"):
            print("[movable CN] FAIL: run failed")
            ok = False
        else:
            site = doc["metal_sites"][0]
            lig_donors = [d for d in site.get("movable_donors", [])
                          if d.get("origin") == "ligand"]
            cn_mov = float(site["coordination_number"]["movable_smooth"])
            expected_cn = sum(compact_weight(CN_CUTOFF, float(d["distance_A"]))
                              for d in lig_donors)
            rel = abs(cn_mov - expected_cn) / max(expected_cn, 1e-300)
            s = "PASS" if rel <= 1e-9 else "FAIL"
            if rel > 1e-9:
                ok = False
            print(f"[movable CN] json={cn_mov:.9f} compact sum={expected_cn:.9f} {s}")
    print()
    print("OVERALL:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
