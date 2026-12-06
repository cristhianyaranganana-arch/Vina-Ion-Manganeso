#!/usr/bin/env python3
"""End-to-end check of the automatic receptor-occupancy CN adjustment.

Runs the actual Vina-Ion-Metal binary with --score_only on the bundled examples and
checks the logged CN target line produced by metal_scoring::report_cn_targets().

Expected lines (recorded during validation; Vina-Ion-Metal 1.1 reports the
complete rigid donor set with its chemical classes after the same line):
  examples/glft2 : Mn2+ site CN target = ideal 6 - receptor-bound 4 = 2
  examples/1s63  : Zn2+ site CN target = ideal 4 - receptor-bound 4 = 0

1.1 note: the 1s63 count went from 3 to 4 donors because His362 NE2 is typed
plain N (XS N_P) and is now counted by the residue-chemistry rule; the
1.0 code missed it (the exact XS-typing gap the donor-chemistry audit
addressed). The crystal site is Asp297 bidentate + Cys299 SG + His362 NE2.

Usage:
  tests/test_cn_detection.py <vina-binary> <repo-root>
"""

import os
import re
import subprocess
import sys

GRID = {
    "glft2": ("142.54", "32.19", "48.55", "22", "22", "22"),
    "1s63": ("18", "134", "0", "20", "20", "22"),
}

EXPECTED = {
    "glft2": r"Mn2\+ site CN target = ideal 6 - receptor-bound 4 = 2",
    "1s63": r"Zn2\+ site CN target = ideal 4 - receptor-bound 4 = 0",
}

# 1.1: the complete rigid donor set is reported with chemical classes
EXPECTED_DONORS = {
    "glft2": [r"ASP256:OD2\(carboxylate_O\)", r"ASP258:OD1\(carboxylate_O\)",
              r"ASP258:OD2\(carboxylate_O\)", r"HIS396:NE2\(imidazole_N\)"],
    "1s63": [r"ASP297:OD1\(carboxylate_O\)", r"ASP297:OD2\(carboxylate_O\)",
             r"CYS299:SG\(thiol_S\)", r"HIS362:NE2\(imidazole_N\)"],
}


def run_example(vina, root, name):
    example = os.path.join(root, "examples", name)
    cx, cy, cz, sx, sy, sz = GRID[name]
    cmd = [
        vina,
        "--receptor", os.path.join(example, "receptor.pdbqt"),
        "--ligand", os.path.join(example, "ligand.pdbqt"),
        "--center_x", cx, "--center_y", cy, "--center_z", cz,
        "--size_x", sx, "--size_y", sy, "--size_z", sz,
        "--metals", "auto",
        "--score_only",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    output = result.stdout + result.stderr
    if result.returncode != 0:
        raise AssertionError(
            f"{name}: vina exited with {result.returncode}\n{output[-2000:]}"
        )
    match = re.search(r"Vina-Ion-Metal: .*CN target.*", output)
    if not match:
        raise AssertionError(f"{name}: no CN target line in output\n{output[-2000:]}")
    line = match.group(0)
    print(f"{name}: {line}")
    if not re.search(EXPECTED[name], line):
        raise AssertionError(f"{name}: expected /{EXPECTED[name]}/, got '{line}'")
    donors = re.search(r"Vina-Ion-Metal:\s+rigid donors: (.*)", output)
    if EXPECTED_DONORS[name] and donors:
        for pattern in EXPECTED_DONORS[name]:
            if not re.search(pattern, donors.group(1)):
                raise AssertionError(
                    f"{name}: expected rigid donor {pattern} in '{donors.group(1)}'")
        print(f"{name}: rigid donors with chemical classes verified")


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    vina, root = sys.argv[1], sys.argv[2]
    for name in GRID:
        run_example(vina, root, name)
    print("CN DETECTION: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
