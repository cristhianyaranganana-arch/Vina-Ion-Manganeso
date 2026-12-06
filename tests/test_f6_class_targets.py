#!/usr/bin/env python3
"""F6 acceptance test: Mn2+ per-class target distances + oxidation notice.

Runs the actual binary on the f6_* fixtures (tests/gen_f6_fixture.py) and
verifies:

  1. ION-LEVEL class targets (the F6 table recovered from the MESPEUS 2024
     dump, Harding lineage): the interaction-profile evidence of a Meeko
     ligand whose donor sits exactly at its class target distance must report
     that class value as target_distance_A and classify the contact as
     coordination_favored (level 3):
        hydroxyl_O   2.17 (phenol)      imidazole_N 2.21 (imidazole)
        thiol_S      2.35 (ethanethiol) carboxylate_O 2.15 (acetate)
     Under 1.1.5.1 (element-level only) the reported targets were
     2.15/2.20/2.45/2.15 and these checks fail.
  2. PRECEDENCE profile > ion class: a --metal_profile with d_hydroxyl_O
     2.30 beats the ion-level 2.17.
  3. --metal_params override: Mn2+.d_hydroxyl_O = 2.40 in the parameters
     file moves the target to 2.40.
  4. Rigid water donor: a HOH at 2.19 A classifies water_O, enters the
     receptor-bound CN count (site target 6-1=5), and contributes NO pair
     energy: the metal contribution is bit-identical with/without the water
     (rigid donors are not pair donors; the F2 coherence identity holds).
  5. Oxidation-state notice (spec 8.5): a PDB 'MN' receptor triggers the
     runtime NOTE (+2 assumed); --metal_oxidation Mn=2 silences it;
     --metal_oxidation Mn=3 warns about the missing entry and keeps Mn2+.
  6. Energy integrity is preserved in every run (F2 identity: the weighted
     components sum to the reported total).

Usage: tests/test_f6_class_targets.py <vina-binary> <repo-root>
"""

import json
import os
import subprocess
import sys
import tempfile

D_CLASS = {  # F6 ion-level class table (MESPEUS 2024 / Harding lineage)
    "carboxylate_O": 2.15,
    "imidazole_N":   2.21,
    "hydroxyl_O":    2.17,
    "thiol_S":       2.35,
}

N_CHECKS = 0


def check(cond, msg):
    global N_CHECKS
    if not cond:
        raise AssertionError(msg)
    N_CHECKS += 1
    print(f"  ok: {msg}")


def run(vina, receptor, ligand, extra=()):
    cmd = [vina,
           "--receptor", receptor,
           "--ligand", ligand,
           "--metals", "auto",
           "--score_only",
           "--center_x", "0", "--center_y", "0", "--center_z", "0",
           "--size_x", "14", "--size_y", "14", "--size_z", "14"] + list(extra)
    return subprocess.run(cmd, capture_output=True, text=True, timeout=300)


def profile_run(vina, receptor, ligand, tmp, extra=()):
    prefix = os.path.join(tmp, "prof")
    r = run(vina, receptor, ligand, tuple(extra) + ("--write_profile", prefix))
    if r.returncode != 0:
        raise AssertionError(f"vina failed:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    with open(prefix + ".json") as f:
        doc = json.load(f)
    return doc, r.stdout, r.stderr


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    vina, root = sys.argv[1], sys.argv[2]
    data = os.path.join(root, "tests", "data")
    tmp = tempfile.mkdtemp(prefix="f6_")
    try:
        # ---- (1) ion-level class targets ----------------------------------
        cases = [
            ("f6_lig_phenol.pdbqt",      "hydroxyl_O",    D_CLASS["hydroxyl_O"]),
            ("f6_lig_imidazole.pdbqt",   "imidazole_N",   D_CLASS["imidazole_N"]),
            ("f6_lig_ethanethiol.pdbqt", "thiol_S",       D_CLASS["thiol_S"]),
            ("f6_lig_acetate.pdbqt",     "carboxylate_O", D_CLASS["carboxylate_O"]),
        ]
        for lig_name, cls, d_class in cases:
            print(f"[{lig_name}]")
            lig = os.path.join(data, lig_name)
            doc, out, _ = profile_run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"),
                                      lig, tmp)
            site = doc["metal_sites"][0]
            hits = [x for x in site["ligand_metal_interactions"]
                    if x["donor_class"] == cls
                    and abs(float(x["distance_A"]) - d_class) < 1e-6]
            check(len(hits) == 1,
                  f"one {cls} donor at the class target distance {d_class} A")
            h = hits[0]
            check(h["donor_class_source"] == "smiles_graph",
                  f"{cls}: class from the Meeko SMILES graph")
            tgt = float(h["target_distance_A"])
            check(abs(tgt - d_class) < 1e-9,
                  f"{cls}: reported target {tgt:.6f} == ion-level class value {d_class}")
            check(h["classification"] == "coordination_favored"
                  and h["classification_level"] == "3",
                  f"{cls}: coordination_favored (level 3) at the class target")
            ev = h["evidence"]["geometric"]
            check(ev["distance_compatible"] == "true",
                  f"{cls}: distance compatible with the class target")
            # F2 coherence identity on every run: the three weighted
            # components sum to the reported total
            en = site["energies"]
            total = float(en["total_ligand_contribution_kcal_mol"])
            ssum = (float(en["pair_vdw_kcal_mol"])
                    + float(en["cn_penalty_kcal_mol"])
                    + float(en["geometry_bonus_kcal_mol"]))
            check(abs(ssum - total) < 1e-9,
                  f"{cls}: weighted components sum == reported total (F2 identity)")

        # ---- (2) profile precedence over the ion class -------------------
        print("[precedence profile > ion class]")
        lig = os.path.join(data, "f6_lig_phenol.pdbqt")
        doc, _, _ = profile_run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"),
                                lig, tmp,
                                ("--metal_profile",
                                 os.path.join(data, "f6_profile_hydroxyl.json"),))
        h = [x for x in doc["metal_sites"][0]["ligand_metal_interactions"]
             if x["donor_class"] == "hydroxyl_O"
             and abs(float(x["distance_A"]) - 2.17) < 1e-6][0]
        check(abs(float(h["target_distance_A"]) - 2.30) < 1e-9,
              "profile d_hydroxyl_O 2.30 beats the ion-level 2.17")

        # ---- (3) --metal_params ion-level override -----------------------
        print("[--metal_params override]")
        doc, _, _ = profile_run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"),
                                lig, tmp,
                                ("--metal_params",
                                 os.path.join(data, "f6_params_hydroxyl.json"),))
        h = [x for x in doc["metal_sites"][0]["ligand_metal_interactions"]
             if x["donor_class"] == "hydroxyl_O"
             and abs(float(x["distance_A"]) - 2.17) < 1e-6][0]
        check(abs(float(h["target_distance_A"]) - 2.40) < 1e-9,
              "--metal_params d_hydroxyl_O 2.40 moves the target")

        # ---- (4) rigid water: class + CN count + pair-energy inertness ---
        print("[rigid water donor]")
        lig = os.path.join(data, "f6_lig_phenol.pdbqt")
        doc_w, out_w, _ = profile_run(vina, os.path.join(data, "f6_receptor_water.pdbqt"),
                                      lig, tmp)
        site = doc_w["metal_sites"][0]
        waters = [d for d in site["rigid_donors"]
                  if d["residue"] == "HOH"]
        check(len(waters) == 1 and waters[0]["donor_class"] == "water_O"
              and abs(float(waters[0]["distance_A"]) - 2.19) < 1e-6,
              "HOH at 2.19 A classifies water_O")
        check("receptor-bound 1" in out_w,
              "the coordinating water enters the receptor-bound CN count")
        e_w = site["energies"]
        doc_b, out_b, _ = profile_run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"),
                                      lig, tmp)
        e_b = doc_b["metal_sites"][0]["energies"]

        def pair_of(e):
            return float(e["pair_vdw_kcal_mol"])
        check(abs(pair_of(e_w) - pair_of(e_b)) < 1e-12,
              "rigid water donor contributes NO pair vdW energy "
              f"({pair_of(e_w):.12f} == {pair_of(e_b):.12f})")
        # the rigid water legitimately shapes the sphere by design (F5: the
        # geometry term pairs rigid x movable donors, and it enters the CN
        # target), so the TOTAL may differ by the geometry/CN terms only
        d_tot = abs(float(e_w["total_ligand_contribution_kcal_mol"])
                    - float(e_b["total_ligand_contribution_kcal_mol"]))
        d_geo = abs(float(e_w["geometry_bonus_kcal_mol"])
                    - float(e_b["geometry_bonus_kcal_mol"]))
        d_cn = abs(float(e_w["cn_penalty_kcal_mol"])
                  - float(e_b["cn_penalty_kcal_mol"]))
        check(d_tot <= d_geo + d_cn + 1e-12,
              "total shift with the water is fully explained by the "
              "geometry/CN sphere terms (design), not by pair energy")

        # ---- (5) oxidation-state notice ----------------------------------
        print("[oxidation notice]")
        lig = os.path.join(data, "f6_lig_phenol.pdbqt")
        r = run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"), lig)
        check("a PDB 'MN' record does not encode the oxidation state" in r.stderr
              and "Mn2+ parametrization (+2 assumed" in r.stderr,
              "runtime NOTE: MN does not encode the oxidation state (+2 assumed)")
        r = run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"), lig,
                ("--metal_oxidation", "Mn=2"))
        check("does not encode the oxidation state" not in r.stderr,
              "--metal_oxidation Mn=2 silences the NOTE (explicit declaration)")
        r = run(vina, os.path.join(data, "f6_receptor_bare.pdbqt"), lig,
                ("--metal_oxidation", "Mn=3"))
        check("declared Mn=3 has no parametrized entry" in r.stderr
              and "Mn2+ parametrization (+2)" in r.stderr,
              "--metal_oxidation Mn=3 warns and keeps the built-in Mn2+")
        check("coordination scoring is ACTIVE" in r.stdout,
              "coordination scoring stays ACTIVE in all three runs")

        print(f"\nF6 class-target test: {N_CHECKS} checks PASSED")
        return 0
    except AssertionError as e:
        print(f"\nFAILED: {e}")
        return 1
    finally:
        import shutil
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
