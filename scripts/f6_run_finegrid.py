#!/usr/bin/env python3
"""F6 campaign extension: fine w_vdw grid (1.30-1.60) + re-centered stability.

Runs, for each of the 13 benchmark systems, the SAME redocking protocol as
f6_run_campaign.py (seed 42, exhaustiveness 8, num_modes 9, same box) under
these weight configurations:

  original 7 (re-run to regenerate pose files after the sandbox recycle):
    base (), vdw_hi 1.44, vdw_lo 0.96, cn_hi 1.0, cn_lo 0.25, geom_hi 2.0,
    geom_lo 0.5
  fine grid (user request: w_vdw between 1.3 and 1.6, 1.44 already covered
    by vdw_hi):
    fg130 1.30, fg135 1.35, fg140 1.40, fg150 1.50, fg155 1.55, fg160 1.60
  re-centered stability around the documented candidate w_vdw = 1.44
    (triplet center 1.44/0.5/1.0, single-factor perturbations):
    rc_vdw_hi 1.728 (=1.44*1.2), rc_vdw_lo 1.152 (=1.44*0.8),
    rc_cn_hi (1.44, cn 1.0), rc_cn_lo (1.44, cn 0.25),
    rc_geom_hi (1.44, geom 2.0), rc_geom_lo (1.44, geom 0.5)

Per-config JSON results are cached in <runs>/<sys>/<config>.run.json so the
script is restartable. A summary campaign2.json is written at the end.

Usage: python3 f6_run_finegrid.py <systems-dir> <runs-dir>
"""
import json
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f6_run_campaign import (VINA, parse_pdbqt_atoms, parse_models,
                             mn_positions, heavy_rmsd, contacts_of_pose)
from rdkit import Chem

# graceful time budget (sandbox kills background processes between shell
# calls; run this script in chunks with a per-chunk wall-clock budget)
BUDGET = float(os.environ.get("F6_TIME_BUDGET", "0"))  # seconds; 0 = none

CONFIGS = [
    # (tag, argv) -- single factor perturbations around 1.2/0.5/1.0 (orig.)
    ("base", ()),
    ("vdw_hi", ("--weight_metal_vdw", "1.44")),
    ("vdw_lo", ("--weight_metal_vdw", "0.96")),
    ("cn_hi", ("--weight_metal_cn", "1.0")),
    ("cn_lo", ("--weight_metal_cn", "0.25")),
    ("geom_hi", ("--weight_metal_geom", "2.0")),
    ("geom_lo", ("--weight_metal_geom", "0.5")),
    # fine grid around the vdw candidate region 1.3-1.6
    ("fg130", ("--weight_metal_vdw", "1.30")),
    ("fg135", ("--weight_metal_vdw", "1.35")),
    ("fg140", ("--weight_metal_vdw", "1.40")),
    ("fg150", ("--weight_metal_vdw", "1.50")),
    ("fg155", ("--weight_metal_vdw", "1.55")),
    ("fg160", ("--weight_metal_vdw", "1.60")),
    # re-centered single-factor stability around the 1.44/0.5/1.0 triplet
    ("rc_vdw_hi", ("--weight_metal_vdw", "1.728")),
    ("rc_vdw_lo", ("--weight_metal_vdw", "1.152")),
    ("rc_cn_hi", ("--weight_metal_vdw", "1.44",
                  "--weight_metal_cn", "1.0")),
    ("rc_cn_lo", ("--weight_metal_vdw", "1.44",
                  "--weight_metal_cn", "0.25")),
    ("rc_geom_hi", ("--weight_metal_vdw", "1.44",
                    "--weight_metal_geom", "2.0")),
    ("rc_geom_lo", ("--weight_metal_vdw", "1.44",
                    "--weight_metal_geom", "0.5")),
]


def main():
    sysdir, rundir = sys.argv[1], sys.argv[2]
    manifest = json.load(open(os.path.join(sysdir, "manifest.json")))
    os.makedirs(rundir, exist_ok=True)
    summary = {}
    t_start = time.time()
    stopped = False
    for tag in sorted(manifest):
        info = manifest[tag]
        rec = os.path.join(sysdir, info["receptor"])
        lig = os.path.join(sysdir, info["ligand"])
        mns = mn_positions(rec)
        if not mns:
            print(f"{tag}: NO MN in receptor?! skip")
            continue

        ref = Chem.MolFromMolFile(os.path.join(sysdir, info["reference"]),
                                  removeHs=True)
        if ref is None:
            print(f"{tag}: cannot read reference SDF")
            continue
        in_atoms = parse_pdbqt_atoms(open(lig).read())
        heavy_in = [(i, a) for i, a in enumerate(in_atoms)
                    if a["adtype"] not in ("HD", "H", "")]
        conf = ref.GetConformer()
        coord_map = []
        used = set()
        for i, a in heavy_in:
            best_j, best_d = None, 1e9
            for j in range(ref.GetNumAtoms()):
                if j in used:
                    continue
                sym = ref.GetAtomWithIdx(j).GetSymbol()
                if sym != a["element"][:1].upper() \
                        and not (sym == "B" and a["element"][:1] == "C"):
                    continue
                p = conf.GetAtomPosition(j)
                d = ((a["x"] - p.x) ** 2 + (a["y"] - p.y) ** 2
                     + (a["z"] - p.z) ** 2) ** 0.5
                if d < best_d:
                    best_d, best_j = d, j
            if best_j is not None and best_d < 0.05:
                coord_map.append((i, best_j))
                used.add(best_j)
        if len(coord_map) != ref.GetNumAtoms():
            print(f"{tag}: heavy-atom mapping incomplete; skip")
            continue

        sysdir_out = os.path.join(rundir, tag)
        os.makedirs(sysdir_out, exist_ok=True)
        cx, cy, cz = info["box_center"]
        sx, sy, sz = info["box_size"]
        results = {}
        for wtag, wargs in CONFIGS:
            if BUDGET and time.time() - t_start > BUDGET:
                stopped = True
                break
            out_path = os.path.join(sysdir_out, wtag + ".pdbqt")
            run_json = os.path.join(sysdir_out, wtag + ".run.json")
            if os.path.exists(run_json):
                results[wtag] = json.load(open(run_json))
                continue
            t0 = time.time()
            cmd = [VINA, "--receptor", rec, "--ligand", lig,
                   "--out", out_path, "--seed", "42",
                   "--exhaustiveness", "8", "--num_modes", "9",
                   "--center_x", str(cx), "--center_y", str(cy),
                   "--center_z", str(cz),
                   "--size_x", str(sx), "--size_y", str(sy),
                   "--size_z", str(sz)] + list(wargs)
            r = subprocess.run(cmd, capture_output=True, text=True,
                               timeout=1800)
            if r.returncode != 0 or not os.path.exists(out_path):
                print(f"{tag}/{wtag}: DOCKING FAILED: "
                      f"{r.stdout[-300:]} {r.stderr[-300:]}")
                continue
            models = parse_models(out_path)
            per_model = []
            for mi, md in enumerate(models):
                try:
                    rms = heavy_rmsd(md["lines"], ref, coord_map)
                except Exception:
                    rms = None
                ct = contacts_of_pose(md["lines"], mns)
                per_model.append({
                    "model": mi + 1,
                    "rmsd_heavy": None if rms is None else round(rms, 3),
                    "affinity": md["affinity"],
                    "metal_total": md["metal"],
                    "metal_components": md["metal_components"],
                    "contacts": [list(c) for c in ct],
                })
            top = per_model[0] if per_model else {}
            results[wtag] = {
                "cmd_args": list(wargs),
                "seconds": round(time.time() - t0, 1),
                "top1": top,
                "models": per_model,
                "n_modes": len(models),
            }
            with open(run_json, "w") as f:
                json.dump(results[wtag], f)
            print(f"{tag}/{wtag}: {results[wtag]['seconds']}s "
                  f"top1 RMSD {top.get('rmsd_heavy')} A, affinity "
                  f"{top.get('affinity')}", flush=True)
        summary[tag] = results
        if stopped:
            break
    # rebuild the summary from disk state (cached run.json files) so the
    # campaign2.json snapshot is always consistent with what exists
    summary = {}
    for tag in sorted(manifest):
        sysdir_out = os.path.join(rundir, tag)
        res = {}
        for wtag, _ in CONFIGS:
            rj = os.path.join(sysdir_out, wtag + ".run.json")
            if os.path.exists(rj):
                res[wtag] = json.load(open(rj))
        summary[tag] = res
    with open(os.path.join(rundir, "campaign2.json"), "w") as f:
        json.dump(summary, f, indent=1)
    n_run = sum(len(v) for v in summary.values())
    n_exp = len(CONFIGS) * len(summary)
    print(f"campaign snapshot: {n_run}/{n_exp} configs"
          + (" (STOPPED on time budget, resume me)" if stopped else ""))
    if not stopped:
        print("campaign complete:", len(summary), "systems",
              len(CONFIGS), "configs")


if __name__ == "__main__":
    main()
