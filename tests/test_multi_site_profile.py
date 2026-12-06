#!/usr/bin/env python3
"""Multi-site metal coordinate attribution test (F1 / defect D1).

Vina-Ion-Metal 1.1.0 reported the coordinates of the FIRST parametrized
metal ion for every site in the interaction profile, so with two or more
parametrized ions all sites received the same position and the distances
of the other sites' donors were reported as ~40-64 A (demonstrated on
PDB 4FIY: two Mn, chains A and B).

This test runs the actual binary on the bundled two-Mn fixture
(tests/data/multi_site_*.pdbqt: two Mn2+ ions 40 A apart, chains A and B,
each with a distinct donor sphere; a ligand with a single donor O that
coordinates site A only) and verifies:

  1. exactly two metal sites are reported;
  2. EACH site reports the coordinates of ITS OWN ion, exactly matching
     the MN records of the input receptor PDBQT (not the first ion's);
  3. the two reported positions are distinct (the D1 failure signature);
  4. every rigid donor of each site belongs to that site's chain and is
     within 3.0 A of its ion (by construction 2.0-2.4 A);
  5. the ligand O appears as a movable donor of site A only (2.6 A), and
     site B has no movable donors.

Usage: tests/test_multi_site_profile.py <vina-binary> <repo-root>
"""

import json
import os
import subprocess
import sys
import tempfile


def parse_mn_records(receptor_path):
    """MN ion records (chain, x, y, z) of the input receptor PDBQT."""
    records = []
    with open(receptor_path) as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")) and line[77:79].strip() == "Mn":
                records.append((line[21:22],
                                float(line[30:38]),
                                float(line[38:46]),
                                float(line[46:54])))
    return records


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    vina, root = os.path.abspath(sys.argv[1]), sys.argv[2]
    data = os.path.join(root, "tests", "data")
    receptor = os.path.join(data, "multi_site_receptor.pdbqt")
    ligand = os.path.join(data, "multi_site_ligand.pdbqt")

    mn_records = parse_mn_records(receptor)
    ok = True

    def check(cond, label):
        nonlocal ok
        print(("ok  : " if cond else "FAIL: ") + label)
        if not cond:
            ok = False

    with tempfile.TemporaryDirectory() as tmp:
        prefix = os.path.join(tmp, "profile")
        cmd = [vina,
               "--receptor", receptor,
               "--ligand", ligand,
               "--center_x", "13", "--center_y", "10", "--center_z", "10",
               "--size_x", "20", "--size_y", "20", "--size_z", "20",
               "--score_only",
               "--write_profile", prefix]
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
        if result.returncode != 0:
            print("FAIL: vina exited nonzero\n" + (result.stdout + result.stderr)[-2000:])
            return 1

        json_path = prefix + ".json"
        if not os.path.exists(json_path):
            print("FAIL: interaction profile JSON not written")
            return 1
        with open(json_path) as fh:
            doc = json.load(fh)

        sites = doc["metal_sites"]
        # 1) exactly two sites
        check(len(sites) == 2, f"two metal sites reported (got {len(sites)})")

        # 2) each MN record of the receptor has a site reporting its exact
        #    coordinates; match by position, order-independent
        matched_sites = []
        for chain, x, y, z in mn_records:
            hit = None
            for s in sites:
                p = s["position"]
                if (abs(float(p["x"]) - x) < 1e-6
                        and abs(float(p["y"]) - y) < 1e-6
                        and abs(float(p["z"]) - z) < 1e-6):
                    hit = s
                    break
            check(hit is not None,
                  f"site at receptor MN {chain} record ({x:.3f},{y:.3f},{z:.3f}) "
                  "reports its own exact coordinates")
            if hit is not None:
                matched_sites.append((chain, hit))

        # 3) no two sites share a position (D1 signature: all sites used the
        #    first ion's coordinates)
        positions = set()
        for s in sites:
            p = s["position"]
            positions.add((float(p["x"]), float(p["y"]), float(p["z"])))
        check(len(positions) == len(sites),
              f"site positions are pairwise distinct ({len(positions)}/{len(sites)})")

        # 4/5) donor attribution per site
        for chain, site in matched_sites:
            rigid = site.get("rigid_donors", [])
            movable = site.get("movable_donors", [])
            check(len(rigid) >= 2, f"chain {chain} site has >=2 rigid donors (got {len(rigid)})")
            bad = [d for d in rigid if d["chain"] != chain]
            check(not bad, f"chain {chain} site: all rigid donors belong to chain {chain}")
            far = [d for d in rigid if not (0.0 < float(d["distance_A"]) < 3.0)]
            check(not far, f"chain {chain} site: all rigid donors within 3.0 A "
                  "(by construction 2.0-2.4 A; got far="
                  + str([round(float(d["distance_A"]), 3) for d in far]) + ")")
            if chain == "A":
                lig_donors = [d for d in movable if d.get("origin") == "ligand"]
                check(len(lig_donors) == 1,
                      f"chain A site: exactly one ligand donor in the shell (got {len(lig_donors)})")
                if lig_donors:
                    check(abs(float(lig_donors[0]["distance_A"]) - 2.6) < 0.05,
                          f"chain A site: ligand O at 2.6 A (got {float(lig_donors[0]['distance_A']):.3f})")
            else:
                check(len(movable) == 0,
                      f"chain B site: no movable donors (the ligand is 37 A away; "
                      f"got {len(movable)})")

        for chain, site in matched_sites:
            check(site.get("ion") == "Mn2+", f"chain {chain} site ion is Mn2+")

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
