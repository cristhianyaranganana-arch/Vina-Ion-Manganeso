#!/usr/bin/env python3
"""Final-score metal inclusion test (Vina-Ion-Metal 1.1 energy-accounting fix).

VinaMetal/Vina-Ion-Metal 1.0 cancelled the metal coordination energy out of
the FINAL reported affinity: the full metal term entered both
cache/non_cache::eval() (all_grids) and ::eval_intra() (flex_grids), so
lig_grids = all_grids - flex_grids dropped it, while the same term leaked into
the unbound reference and cancelled there as well. The search was metal-aware
but the reported "Estimated Free Energy of Binding" was metal-free.

This test builds a minimal Mn2+ receptor with a complete rigid coordination
sphere (Asp carboxylate O, water O, His N) and a one-donor ligand placed at
the ideal Mn-O distance, then asserts through the ACTUAL binary that:

  1. the affinity reported with --metals auto DIFFERS from --metals off
     (before the fix they differed only by the map-exclusion side effect
     and the metal coordination contribution was exactly zero);
  2. the reported "Metal coordination" component is present, negative and
     consistent with the AD4 12-6 pair value at the ideal distance;
  3. the pose output carries a REMARK VIM METAL line with the ligand
     metal-coordination contribution;
  4. no phantom "Flex - Receptor" energy appears for a receptor without
     flexible residues (the 1.0 symptom of the leaked metal term).

1.1.2 (defect D2: weighted/unweighted report coherence) adds:

  5. the score report's weighted components sum to the "Metal coordination"
     header (which is the included energy), and the weights line reports the
     defaults (1.2/0.5/1.0);
  6. with custom --weight_metal_* the reported weights follow the CLI, the
     weighted components equal weight x unweighted, the unweighted
     components are INVARIANT under weight changes, and the weighted sum
     still equals the header;
  7. REMARK VIM METAL: weighted components sum to the REMARK total, and the
     REMARK VIM METAL WEIGHTS line reports the active weights;
  8. the interaction-profile JSON energies node: weighted terms sum to the
     total, the total equals the pose node's metal_ligand_contribution, the
     unweighted sub-node is self-consistent and the weights block matches.

Usage: tests/test_final_score_metal.py <vina-binary>
"""

import json
import math
import os
import re
import subprocess
import sys
import tempfile

RECEPTOR = """\
ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn
ATOM      2  OD1 ASP A  10       2.150   0.000   0.000  1.00  0.00    -0.500 OA
ATOM      3  CG  ASP A  10       3.100   0.700   0.000  1.00  0.00     0.300 C
ATOM      4  O   HOH A  20       0.000   2.100   0.000  1.00  0.00    -0.400 OA
ATOM      5  NE2 HIS A  30       0.000   0.000  -2.200  1.00  0.00    -0.300 N
ATOM      6  CE1 HIS A  30       0.000   1.100  -2.200  1.00  0.00     0.000 A
ATOM      7  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C
"""

# one-donor ligand completing the octahedron at the ideal Mn-O distance (2.15 A)
LIGAND = """\
ROOT
ATOM      1  O   ACA A   1       0.000   0.000   2.150  1.00  0.00    -0.500 OA
ATOM      2  C   ACA A   1       1.200   0.000   2.700  1.00  0.00     0.300 C
ENDROOT
TORSDOF 0
"""

# expected pair energy at r = d0 = 2.15: -epsij with epsij = sqrt(0.875*0.200)
EXPECTED_PAIR = -math.sqrt(0.875 * 0.200)

# printed values use 3 decimals: 4 terms -> max rounding drift ~0.002
TOL = 0.0021


def run(vina, receptor, ligand, extra, out=None):
    cmd = [vina, "--receptor", receptor, "--ligand", ligand,
           "--center_x", "0", "--center_y", "0", "--center_z", "0",
           "--size_x", "16", "--size_y", "16", "--size_z", "16"] + extra
    if out:
        cmd += ["--out", out]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=300)


def parse_score_report(stdout):
    """Parse the show_score metal block into weighted/unweighted/weights."""
    def nums(pattern):
        m = re.search(pattern, stdout)
        return [float(x) for x in m.groups()] if m else None
    report = {}
    m = re.search(r"Metal coordination \(Mn/\.\.\)\s+:\s+([-\d.]+)", stdout)
    report["header"] = float(m.group(1)) if m else None
    report["weighted"] = nums(r"pair vdW / CN / geometry\s*:\s*"
                              r"([-\d.]+)\s*/\s*([-\d.]+)\s*/\s*([-\d.]+)")
    report["unweighted"] = nums(r"unweighted vdW/CN/geometry:\s*"
                                r"([-\d.]+)\s*/\s*([-\d.]+)\s*/\s*([-\d.]+)")
    report["weights"] = nums(r"metal weights vdw/cn/geom\s*:\s*"
                            r"([-\d.]+)\s*/\s*([-\d.]+)\s*/\s*([-\d.]+)")
    return report


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    vina = os.path.abspath(sys.argv[1])
    ok = True

    with tempfile.TemporaryDirectory() as tmp:
        rec = os.path.join(tmp, "receptor.pdbqt")
        lig = os.path.join(tmp, "ligand.pdbqt")
        with open(rec, "w") as fh:
            fh.write(RECEPTOR)
        with open(lig, "w") as fh:
            fh.write(LIGAND)

        r_on = run(vina, rec, lig, ["--metals", "auto", "--score_only"])
        r_off = run(vina, rec, lig, ["--metals", "off", "--score_only"])
        if r_on.returncode != 0 or r_off.returncode != 0:
            print("FAIL: vina exited nonzero")
            print((r_on.stdout + r_on.stderr)[-1500:])
            return 1

        def affinity(result):
            m = re.search(r"Estimated Free Energy of Binding\s+:\s+([-\d.]+)", result.stdout)
            return float(m.group(1)) if m else None

        def metal_component(result):
            m = re.search(r"Metal coordination .*:\s+([-\d.]+)", result.stdout)
            return float(m.group(1)) if m else None

        a_on, a_off = affinity(r_on), affinity(r_off)
        e_metal = metal_component(r_on)
        print(f"affinity metals=auto: {a_on}   metals=off: {a_off}   reported metal component: {e_metal}")

        # 1) the final affinity must differ by roughly the metal contribution
        diff = a_on - a_off
        if abs(diff) < 0.1:
            print(f"FAIL (1): affinities differ only by {diff:.4f}: the metal "
                  "term is not entering the final score (the 1.0 cancellation bug)")
            ok = False
        else:
            print(f"ok (1): final affinity includes the metal term (delta {diff:+.3f})")

        # 2) reported metal component present, negative, near the pair value
        if e_metal is None:
            print("FAIL (2): no 'Metal coordination' line in the score report")
            ok = False
        elif not (1.8 * EXPECTED_PAIR < e_metal < -0.1):
            print(f"FAIL (2): metal component {e_metal} outside the expected range "
                  f"(pair at ideal distance + bounded geometry bonus)")
            ok = False
        else:
            print(f"ok (2): metal component {e_metal:.3f} (pair term at ideal "
                  f"distance alone is {EXPECTED_PAIR:.3f})")

        # 3) REMARK VIM METAL in the pose output of a short docking run
        outpdb = os.path.join(tmp, "pose.pdbqt")
        r_loc = run(vina, rec, lig,
                    ["--metals", "auto", "--exhaustiveness", "2", "--num_modes", "1",
                     "--seed", "42", "--out", outpdb])
        remark = ""
        if os.path.exists(outpdb):
            with open(outpdb) as fh:
                remark = fh.read()
        m = re.search(r"REMARK VIM METAL:\s+([-\d.]+)", remark)
        if not m:
            print("FAIL (3): no REMARK VIM METAL line in the output pose")
            ok = False
        else:
            print(f"ok (3): pose carries REMARK VIM METAL = {m.group(1)}")

        # 4) no phantom Flex - Receptor energy in a receptor without flex
        flex_e = re.search(r"Flex   - Receptor\s+:\s+([-\d.]+)", r_on.stdout)
        if flex_e and abs(float(flex_e.group(1))) > 1e-6:
            print(f"FAIL (4): phantom 'Flex - Receptor' = {flex_e.group(1)} "
                  "in a receptor without flexible residues (1.0 symptom)")
            ok = False
        else:
            print("ok (4): no phantom Flex - Receptor energy")

        # ---------------- D2 (1.1.2): report coherence ------------------

        # 5) weighted components sum to the header; weights are the defaults
        rep = parse_score_report(r_on.stdout)
        if None in (rep["header"], rep["weighted"], rep["unweighted"], rep["weights"]):
            print("FAIL (5): incomplete metal report block in the score output")
            print(r_on.stdout[-800:])
            ok = False
        else:
            wsum = sum(rep["weighted"])
            if abs(wsum - rep["header"]) <= TOL:
                print(f"ok (5): weighted components sum to the header "
                      f"({wsum:.3f} == {rep['header']:.3f})")
            else:
                print(f"FAIL (5): weighted components sum {wsum:.3f} != header "
                      f"{rep['header']:.3f} (printed components must sum to the "
                      "included energy)")
                ok = False
            if rep["weights"] == [1.2, 0.5, 1.0]:
                print("ok (5): weights line reports the defaults 1.2/0.5/1.0")
            else:
                print(f"FAIL (5): expected default weights 1.2/0.5/1.0, got {rep['weights']}")
                ok = False

        # 6) custom weights: reported weights follow the CLI; unweighted terms
        #    are invariant; weighted = weight x unweighted
        custom = [2.0, 0.25, 0.75]
        r_cust = run(vina, rec, lig,
                     ["--metals", "auto", "--score_only",
                      "--weight_metal_vdw", str(custom[0]),
                      "--weight_metal_cn", str(custom[1]),
                      "--weight_metal_geom", str(custom[2])])
        if r_cust.returncode != 0:
            print("FAIL (6): custom-weights run exited nonzero")
            ok = False
        else:
            rep_c = parse_score_report(r_cust.stdout)
            if None in (rep_c["header"], rep_c["weighted"], rep_c["unweighted"], rep_c["weights"]):
                print("FAIL (6): incomplete metal report block with custom weights")
                ok = False
            else:
                if rep_c["weights"] == custom:
                    print(f"ok (6): reported weights follow the CLI ({custom})")
                else:
                    print(f"FAIL (6): expected weights {custom}, got {rep_c['weights']}")
                    ok = False
                drift = max(abs(a - b) for a, b in zip(rep_c["unweighted"], rep["unweighted"]))
                if drift <= 5e-4:
                    print("ok (6): unweighted components invariant under weight changes "
                          f"(max drift {drift:.1e})")
                else:
                    print(f"FAIL (6): unweighted components changed with the weights "
                          f"(drift {drift:.3e}; they are geometry-only quantities)")
                    ok = False
                bad = [abs(w * u - v) for w, u, v in
                       zip(custom, rep_c["unweighted"], rep_c["weighted"])]
                if max(bad) <= 2e-3:
                    print("ok (6): weighted components == weight x unweighted")
                else:
                    print(f"FAIL (6): weighted != weight x unweighted (deltas {bad})")
                    ok = False
                wsum_c = sum(rep_c["weighted"])
                if abs(wsum_c - rep_c["header"]) <= TOL:
                    print(f"ok (6): custom-weight weighted sum == header "
                          f"({wsum_c:.3f} == {rep_c['header']:.3f})")
                else:
                    print(f"FAIL (6): custom-weight weighted sum {wsum_c:.3f} != "
                          f"header {rep_c['header']:.3f}")
                    ok = False

        # 7) REMARK VIM METAL coherence + REMARK VIM METAL WEIGHTS
        m = re.search(r"REMARK VIM METAL:\s+([-\d.]+)\s+pair_vdw\s+([-\d.]+)\s+"
                      r"cn\s+([-\d.]+)\s+geom\s+([-\d.]+)", remark)
        if not m:
            print("FAIL (7): REMARK VIM METAL lacks the per-term components")
            ok = False
        else:
            total, vdw, cn, geom = (float(x) for x in m.groups())
            if abs(vdw + cn + geom - total) <= TOL:
                print(f"ok (7): REMARK weighted components sum to the total "
                      f"({vdw:.3f}+{cn:.3f}+{geom:.3f} == {total:.3f})")
            else:
                print(f"FAIL (7): REMARK components sum {vdw+cn+geom:.3f} != total "
                      f"{total:.3f}")
                ok = False
        wm = re.search(r"REMARK VIM METAL WEIGHTS:\s+vdw\s+([\d.]+)\s+cn\s+([\d.]+)\s+"
                       r"geom\s+([\d.]+)", remark)
        if wm and [float(x) for x in wm.groups()] == [1.2, 0.5, 1.0]:
            print("ok (7): REMARK VIM METAL WEIGHTS reports 1.2/0.5/1.0")
        else:
            print(f"FAIL (7): REMARK VIM METAL WEIGHTS missing or wrong: "
                  f"{wm.groups() if wm else None}")
            ok = False

        # 8) interaction-profile JSON energies coherence
        prefix = os.path.join(tmp, "profile")
        r_prof = run(vina, rec, lig, ["--metals", "auto", "--score_only",
                                       "--write_profile", prefix])
        json_path = prefix + ".json"
        if r_prof.returncode != 0 or not os.path.exists(json_path):
            print("FAIL (8): interaction profile not produced")
            ok = False
        else:
            with open(json_path) as fh:
                doc = json.load(fh)
            pose = doc["poses"][0]
            en = doc["metal_sites"][0]["energies"]
            tot = float(en["total_ligand_contribution_kcal_mol"])
            wsum_j = (float(en["pair_vdw_kcal_mol"])
                      + float(en["cn_penalty_kcal_mol"])
                      + float(en["geometry_bonus_kcal_mol"]))
            pose_tot = float(pose["metal_ligand_contribution_kcal_mol"])
            if abs(wsum_j - tot) <= 1e-9:
                print(f"ok (8): JSON weighted terms sum to the total ({wsum_j:.6f})")
            else:
                print(f"FAIL (8): JSON weighted terms sum {wsum_j:.6f} != total {tot:.6f}")
                ok = False
            if abs(tot - pose_tot) <= 1e-9:
                print(f"ok (8): JSON total == pose metal_ligand_contribution ({tot:.6f})")
            else:
                print(f"FAIL (8): JSON energies total {tot:.6f} != pose node "
                      f"{pose_tot:.6f}")
                ok = False
            uw = en["unweighted"]
            uwsum = (float(uw["pair_vdw_kcal_mol"]) + float(uw["cn_penalty_kcal_mol"])
                     + float(uw["geometry_bonus_kcal_mol"]))
            if abs(uwsum - float(uw["total_kcal_mol"])) <= 1e-9:
                print(f"ok (8): JSON unweighted sub-node self-consistent ({uwsum:.6f})")
            else:
                print("FAIL (8): JSON unweighted sub-node not self-consistent")
                ok = False
            wj = en["weights"]
            if [float(wj["vdw"]), float(wj["cn"]), float(wj["geom"])] == [1.2, 0.5, 1.0]:
                print("ok (8): JSON weights block reports 1.2/0.5/1.0")
            else:
                print(f"FAIL (8): JSON weights block wrong: {wj}")
                ok = False

    print("FINAL SCORE METAL TEST:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

