#!/usr/bin/env python3
"""F6 profile regeneration: crystal + top-1 + every docked MODEL of the base
configuration, for metrics M5 (ligand-site CN) and M6 (conditional
coordination across all evaluated poses).

For each system:
  - crystal ligand  -> score_only --write_profile <sys>_crystal
  - base.pdbqt MODEL k (k=1..9) -> score_only --write_profile <sys>_m<k>
Outputs: /home/z/my-project/work/f6_runs2/profiles/<tag>_{crystal,m1..m9}.json

Usage: python3 f6_profiles.py <systems-dir> <runs-dir>
"""
import json
import os
import subprocess
import sys

VINA = os.environ.get("VINA_BIN", "/home/z/my-project/work/Vina-Ion-Metal-main/build_sandbox/vina")


def parse_models(path):
    """Full MODEL blocks (ROOT/BRANCH/ATOM...), not just atom lines: a
    score_only ligand PDBQT needs the torsion-tree records to parse."""
    models, cur = [], None
    for line in open(path):
        ls = line.rstrip("\n")
        if line.startswith("MODEL"):
            cur = []
        elif line.startswith("ENDMDL"):
            models.append(cur)
            cur = None
        elif cur is not None:
            cur.append(ls)
    return models


def score_profile(receptor, ligand_text, box, prefix):
    tmp = prefix + ".pdbqt"
    with open(tmp, "w") as f:
        f.write(ligand_text)
    cmd = [VINA, "--receptor", receptor, "--ligand", tmp,
           "--score_only",
           "--center_x", str(box[0][0]), "--center_y", str(box[0][1]),
           "--center_z", str(box[0][2]),
           "--size_x", str(box[1][0]), "--size_y", str(box[1][1]),
           "--size_z", str(box[1][2]),
           "--write_profile", prefix]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
    if r.returncode != 0:
        return None, r
    with open(prefix + ".json") as f:
        return json.load(f), r


def main():
    sysdir, rundir = sys.argv[1], sys.argv[2]
    manifest = json.load(open(os.path.join(sysdir, "manifest.json")))
    outdir = os.path.join(rundir, "profiles")
    os.makedirs(outdir, exist_ok=True)
    for tag in sorted(manifest):
        info = manifest[tag]
        rec = os.path.join(sysdir, info["receptor"])
        lig = os.path.join(sysdir, info["ligand"])
        box = (info["box_center"], info["box_size"])

        # crystal profile
        prefix = os.path.join(outdir, tag + "_crystal")
        if not os.path.exists(prefix + ".json"):
            doc, r = score_profile(rec, open(lig).read(), box, prefix)
            if doc is None:
                print(tag, "crystal profile FAILED", r.stdout[-200:])
                continue
        # per-model profiles of the base run
        base = os.path.join(rundir, tag, "base.pdbqt")
        models = parse_models(base)
        for k, md in enumerate(models, 1):
            prefix = os.path.join(outdir, f"{tag}_m{k}")
            if not os.path.exists(prefix + ".json"):
                text = "\n".join(md) + "\n"
                doc, r = score_profile(rec, text, box, prefix)
                if doc is None:
                    print(tag, f"m{k} profile FAILED", r.stdout[-200:])
        print(tag, "profiles:", 1 + len(models), flush=True)
    print("done")


if __name__ == "__main__":
    main()
