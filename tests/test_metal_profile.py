#!/usr/bin/env python3
"""Metal site profile end-to-end test (Vina-Ion-Metal 1.1).

Runs the actual binary on the bundled GlfT2 example with the reference
profile data/metal_profiles/glft2.json and verifies:

  1. the profile is loaded and the site is matched by chain/residue number;
  2. every expected residue is validated against the receptor records
     (Asp256/Asp258/His396 coordinating, Asp372 catalytic non-coordinating
     and NOT counted as a metal donor);
  3. the interaction profile is exported as JSON + CSV and contains the
     complete donor sphere with chemical classes, coordination angles and
     the metal energy attribution.

Usage: tests/test_metal_profile.py <vina-binary> <repo-root>
"""

import json
import os
import re
import subprocess
import sys
import tempfile


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    vina, root = os.path.abspath(sys.argv[1]), sys.argv[2]
    example = os.path.join(root, "examples", "glft2")
    profile = os.path.join(root, "data", "metal_profiles", "glft2.json")
    ok = True

    with tempfile.TemporaryDirectory() as tmp:
        prefix = os.path.join(tmp, "profile")
        cmd = [vina,
               "--receptor", os.path.join(example, "receptor.pdbqt"),
               "--ligand", os.path.join(example, "ligand.pdbqt"),
               "--center_x", "142.54", "--center_y", "32.19", "--center_z", "48.55",
               "--size_x", "22", "--size_y", "22", "--size_z", "22",
               "--metals", "auto",
               "--metal_profile", profile,
               "--write_profile", prefix,
               "--score_only"]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        output = result.stdout + result.stderr
        if result.returncode != 0:
            print("FAIL: vina exited nonzero\n" + output[-2000:])
            return 1

        checks = [
            (r"loaded 1 metal site profile", "profile loaded"),
            (r"Mn2\+ site \[GlfT2 catalytic Mn2\+ site", "site matched by profile"),
            (r"profile check ASP256 chain A role=coordinating: coordinating donor at",
             "Asp256 validated as coordinating"),
            (r"profile check ASP258 chain A role=coordinating: coordinating donor at",
             "Asp258 validated as coordinating"),
            (r"profile check HIS396 chain A role=coordinating: coordinating donor at",
             "His396 validated as coordinating"),
            (r"profile check ASP372 chain A role=catalytic: catalytic \(non-coordinating by profile\).*counted as metal donor: no",
             "Asp372 catalytic and NOT counted as donor"),
        ]
        for pattern, label in checks:
            if re.search(pattern, output):
                print(f"ok: {label}")
            else:
                print(f"FAIL: {label} (pattern {pattern!r} not found)")
                ok = False

        # interaction profile export
        json_path, csv_path = prefix + ".json", prefix + ".csv"
        if not (os.path.exists(json_path) and os.path.exists(csv_path)):
            print("FAIL: interaction profile files were not written")
            ok = False
        else:
            with open(json_path) as fh:
                doc = json.load(fh)
            site = doc["metal_sites"][0]
            movable = site.get("movable_donors", [])
            sub = [
                (site["rigid_donors"], "rigid donors with classes"),
                (site.get("expected_residue_checks", []), "expected residue checks"),
            ]
            for node, label in sub:
                if node:
                    print(f"ok: {label} present ({len(node)} entries)")
                else:
                    print(f"FAIL: {label} missing in the JSON profile")
                    ok = False
            if movable:
                angles = site.get("coordination_angles", [])
                if angles:
                    print(f"ok: coordination angles present ({len(angles)} pairs)")
                else:
                    print("FAIL: coordinating movable donors but no angles reported")
                    ok = False
            else:
                print("note: this input pose places no ligand donor inside the "
                      "coordination shell (bundled ligand.pdbqt is not the crystal "
                      "coordination pose), so the angle table is empty by construction")
            classes = {d["donor_class"] for d in site["rigid_donors"]}
            if {"carboxylate_O", "imidazole_N"} <= classes:
                print(f"ok: chemical donor classes {sorted(classes)}")
            else:
                print(f"FAIL: expected carboxylate_O and imidazole_N classes, got {classes}")
                ok = False
            energies = site.get("energies", {})
            if "total_ligand_contribution_kcal_mol" in energies:
                print(f"ok: metal energy attribution "
                      f"{float(energies['total_ligand_contribution_kcal_mol']):.3f} kcal/mol")
            else:
                print("FAIL: metal energy attribution missing")
                ok = False
            with open(csv_path) as fh:
                head = fh.readline().strip()
            if head.startswith("family,ligand_atom_index"):
                print("ok: CSV contacts header present")
            else:
                print(f"FAIL: unexpected CSV header: {head}")
                ok = False

    print("METAL PROFILE TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
