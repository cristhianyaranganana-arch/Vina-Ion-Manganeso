#!/usr/bin/env python3
"""F6 calibration campaign: redocking + weight-perturbation stability runs.

Protocol (pre-registered in docs/F6_CALIBRACION.md section 3, amended
before the first run: exhaustiveness 8 instead of 16 for wall-clock
feasibility; identical across ALL runs and weight configs; seed 42):
  baseline weights (vdw 1.2 / cn 0.5 / geom 1.0) + 6 single-factor
  perturbations: vdw x1.44 / x0.96, cn x2 / x0.5, geom x2 / x0.5.

Outputs /tmp/f6_runs/<sys>/<tag>/{out.pdbqt, run.json}; a summary JSON is
written at the end. Metrics (RMSD symmetry-aware via RDKit GetBestRMSD on
heavy atoms, contact recall/precision vs the crystal contacts, top-1
affinity) are computed here; site-level profiles and M8 displacement
controls live in f6_metrics.py.

Usage: python3 f6_run_campaign.py <systems-dir> <runs-dir>
"""
import json
import os
import subprocess
import sys
import time

from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import rdMolAlign

VINA = os.environ.get("VINA_BIN", "/home/z/my-project/work/Vina-Ion-Metal-main/build_sandbox/vina")

WEIGHT_CONFIGS = [
    ("base", ()),                                    # defaults 1.2/0.5/1.0
    ("vdw_hi", ("--weight_metal_vdw", "1.44")),      # +20%
    ("vdw_lo", ("--weight_metal_vdw", "0.96")),      # -20%
    ("cn_hi", ("--weight_metal_cn", "1.0")),         # +100%
    ("cn_lo", ("--weight_metal_cn", "0.25")),         # -50%
    ("geom_hi", ("--weight_metal_geom", "2.0")),      # +100%
    ("geom_lo", ("--weight_metal_geom", "0.5")),     # -50%
]

DONOR_TYPES = {"OA", "NA", "SA", "OS", "NS", "O", "N", "S"}  # AD donor types

# AD type -> element symbol (Meeko/Vina typing: A is aromatic carbon)
AD_ELEM = {"A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "O": "O",
           "OA": "O", "OS": "O", "S": "S", "SA": "S", "P": "P", "F": "F",
           "Cl": "Cl", "BR": "Br", "B": "B", "I": "I"}


def parse_pdbqt_atoms(text):
    """(element, adtype, name, x, y, z) per ATOM/HETATM record, in order."""
    out = []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            adt = line[77:79].strip()
            elem = AD_ELEM.get(adt, adt[:1].upper() if adt else "?")
            out.append({
                "element": elem,
                "adtype": adt,
                "name": line[12:16].strip(),
                "x": float(line[30:38]), "y": float(line[38:46]),
                "z": float(line[46:54]),
            })
    return out


def parse_models(path):
    """Docked PDBQT -> list of dicts: atom lines + per-model REMARK data."""
    models, cur = [], None
    for line in open(path):
        ls = line.rstrip("\n")
        if line.startswith("MODEL"):
            cur = {"lines": [], "affinity": None, "metal": None,
                   "metal_components": None, "contacts_count": None}
        elif line.startswith("REMARK VINA RESULT"):
            toks = ls.split()
            if cur is not None and len(toks) >= 4:
                cur["affinity"] = float(toks[3])
        elif line.startswith("REMARK VIM METAL:"):
            toks = ls.replace(":", " ").split()
            if cur is not None:
                try:
                    i = toks.index("pair_vdw")
                    cur["metal"] = float(toks[i - 1])
                    cur["metal_components"] = {
                        "vdw": float(toks[i + 1]),
                        "cn": float(toks[toks.index("cn") + 1]),
                        "geom": float(toks[toks.index("geom") + 1]),
                    }
                    cur["contacts_count"] = int(toks[-1])
                except (ValueError, IndexError):
                    pass
        elif line.startswith(("ATOM", "HETATM")):
            if cur is not None:
                cur["lines"].append(ls)
        elif line.startswith("ENDMDL"):
            models.append(cur)
            cur = None
    return models


def mn_positions(receptor_pdbqt):
    out = []
    for line in open(receptor_pdbqt):
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == "MN" \
                and line[12:16].strip() == "MN":
            out.append((float(line[30:38]), float(line[38:46]),
                        float(line[46:54])))
    return out


def heavy_rmsd(pose_lines, ref_mol, coord_map):
    """Symmetry-aware heavy-atom RMSD of one docked MODEL vs the reference."""
    pose = []
    for line in pose_lines:
        pose.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    m = Chem.Mol(ref_mol)
    conf = Chem.Conformer(m.GetNumAtoms())
    for li, ref_idx in coord_map:
        x, y, z = pose[li]
        conf.SetAtomPosition(ref_idx, (x, y, z))
    m.RemoveAllConformers()
    m.AddConformer(conf, assignId=True)
    return rdMolAlign.GetBestRMS(Chem.Mol(ref_mol), m)


def contacts_of_pose(pose_lines, mns, cutoff=3.1):
    """Ligand donor atoms (AD type O/N/S) within cutoff of any Mn."""
    res = []
    for i, line in enumerate(pose_lines):
        adt = line[77:79].strip()
        if adt[:1] in ("O", "N", "S"):
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            for mn in mns:
                d = ((x - mn[0]) ** 2 + (y - mn[1]) ** 2 + (z - mn[2]) ** 2) ** 0.5
                if d <= cutoff:
                    res.append((line[12:16].strip(), round(d, 3)))
                    break
    return sorted(res, key=lambda t: t[1])


def main():
    sysdir, rundir = sys.argv[1], sys.argv[2]
    manifest = json.load(open(os.path.join(sysdir, "manifest.json")))
    os.makedirs(rundir, exist_ok=True)
    summary = {}
    for tag in sorted(manifest):
        info = manifest[tag]
        rec = os.path.join(sysdir, info["receptor"])
        lig = os.path.join(sysdir, info["ligand"])
        mns = mn_positions(rec)
        if not mns:
            print(f"{tag}: NO MN in receptor?! skip")
            continue

        # ---- reference mol + coordinate mapping (input pdbqt -> ref) ----
        ref = Chem.MolFromMolFile(os.path.join(sysdir, info["reference"]),
                                  removeHs=True)
        if ref is None:
            print(f"{tag}: cannot read reference SDF")
            continue
        in_atoms = parse_pdbqt_atoms(open(lig).read())
        heavy_in = [(i, a) for i, a in enumerate(in_atoms)
                    if a["adtype"] not in ("HD", "H", "")]
        conf = ref.GetConformer()
        coord_map = []  # (input pdbqt line index, ref atom index)
        used = set()
        for i, a in heavy_in:
            best_j, best_d = None, 1e9
            for j in range(ref.GetNumAtoms()):
                if j in used:
                    continue
                sym = ref.GetAtomWithIdx(j).GetSymbol()
                # benchmark adaptation (ABH boronate of 7EUN): the ligand
                # boron was typed C because Vina has no B atom type; map it
                # onto the reference boron by coordinates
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
            print(f"{tag}: heavy-atom mapping incomplete "
                  f"({len(coord_map)}/{ref.GetNumAtoms()}); skip")
            continue

        sysdir_out = os.path.join(rundir, tag)
        os.makedirs(sysdir_out, exist_ok=True)
        cx, cy, cz = info["box_center"]
        sx, sy, sz = info["box_size"]
        results = {}
        for wtag, wargs in WEIGHT_CONFIGS:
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
            r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
            if r.returncode != 0 or not os.path.exists(out_path):
                print(f"{tag}/{wtag}: DOCKING FAILED: {r.stdout[-300:]} "
                      f"{r.stderr[-300:]}")
                continue
            # per-model data parsed from the output PDBQT remarks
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
                  f"{top.get('affinity')}, contacts "
                  f"{[c[0] for c in top.get('contacts', [])][:6]}")
        summary[tag] = results
    with open(os.path.join(rundir, "campaign.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("campaign complete:", len(summary), "systems")


if __name__ == "__main__":
    main()
