#!/usr/bin/env python3
"""F6 metrics: site-level profiles + M8 displacement controls + aggregation.

Per system (baseline weights):
  - crystal-pose profile (score_only --write_profile on the crystal ligand):
    E_metal(crystal), site CN, per-donor class targets (M3/M5 inputs);
  - top-1 redocked-pose profile (the first MODEL of base.pdbqt re-scored):
    coordination number of the recovered pose, classification;
  - M8: 20 random rigid displacements of the crystal pose (translation
    0.5-2.0 A + rotation up to 30 deg) -> E_metal distribution; the
    crystal E_metal must be below the displaced mean.

Aggregation: reads campaign.json + the profiles and prints the M1-M8
criterion table of docs/F6_CALIBRACION.md section 4.

Usage: python3 f6_metrics.py <systems-dir> <runs-dir>
"""
import json
import math
import os
import random
import subprocess
import sys

VINA = os.environ.get("VINA_BIN", "/home/z/my-project/work/Vina-Ion-Metal-main/build_sandbox/vina")
N_DISP = 20


def run_score(vina, receptor, ligand, extra=(), box=None):
    cmd = [vina, "--receptor", receptor, "--ligand", ligand,
           "--score_only"] + list(extra)
    if box:
        cmd += ["--center_x", str(box[0][0]), "--center_y", str(box[0][1]),
                "--center_z", str(box[0][2]), "--size_x", str(box[1][0]),
                "--size_y", str(box[1][1]), "--size_z", str(box[1][2])]
    return subprocess.run(cmd, capture_output=True, text=True, timeout=600)


def metal_total_from_stdout(stdout):
    for line in stdout.splitlines():
        if "Metal coordination" in line:
            try:
                return float(line.split(":")[1].split("(")[0])
            except (ValueError, IndexError):
                pass
    return None


def profile_run(vina, receptor, ligand, box, tmp, tag, extra=()):
    prefix = os.path.join(tmp, tag)
    r = run_score(vina, receptor, ligand, extra + ("--write_profile", prefix),
                  box=box)
    if r.returncode != 0:
        return None, r
    with open(prefix + ".json") as f:
        return json.load(f), r


def extract_model1(pose_path, out_path):
    """First MODEL of a docked PDBQT -> standalone ligand PDBQT."""
    lines, in_model = [], False
    for line in open(pose_path):
        if line.startswith("MODEL"):
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            break
        if in_model:
            lines.append(line)
    with open(out_path, "w") as f:
        f.writelines(lines)
    return out_path


def displaced_ligand(in_pdbqt, out_pdbqt, dx, dy, dz, ax, ay, az, angle_deg):
    """Rigid displacement of every ATOM record: rotation (axis through the
    centroid) + translation. File line ORDER is preserved exactly (REMARK
    SMILES, ROOT/BRANCH tree interleaved with the atoms)."""
    lines = list(open(in_pdbqt))
    atoms = []
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            atoms.append((float(line[30:38]), float(line[38:46]),
                          float(line[46:54])))
    if not atoms:
        raise RuntimeError("no atoms")
    cx = sum(a[0] for a in atoms) / len(atoms)
    cy = sum(a[1] for a in atoms) / len(atoms)
    cz = sum(a[2] for a in atoms) / len(atoms)

    def rot(p):
        # rotate around a fixed axis by the given angle (Rodrigues)
        vx, vy, vz = p[0] - cx, p[1] - cy, p[2] - cz
        kx, ky, kz = ax, ay, az
        n = math.sqrt(kx * kx + ky * ky + kz * kz)
        if n == 0:
            return (vx + cx, vy + cy, vz + cz)
        kx, ky, kz = kx / n, ky / n, kz / n
        th = math.radians(angle_deg)
        c, s = math.cos(th), math.sin(th)
        dot = kx * vx + ky * vy + kz * vz
        crx = ky * vz - kz * vy
        cry = kz * vx - kx * vz
        crz = kx * vy - ky * vx
        rx = vx * c + crx * s + kx * dot * (1 - c)
        ry = vy * c + cry * s + ky * dot * (1 - c)
        rz = vz * c + crz * s + kz * dot * (1 - c)
        return (rx + cx + dx, ry + cy + dy, rz + cz + dz)

    out = []
    ai = 0
    for line in lines:
        if line.startswith(("ATOM", "HETATM")):
            x, y, z = rot(atoms[ai])
            ai += 1
            out.append(line[:30] + "%8.3f%8.3f%8.3f" % (x, y, z) + line[54:])
        else:
            out.append(line)
    with open(out_pdbqt, "w") as f:
        f.writelines(out)
    return out_pdbqt


def main():
    sysdir, rundir = sys.argv[1], sys.argv[2]
    manifest = json.load(open(os.path.join(sysdir, "manifest.json")))
    camp = json.load(open(os.path.join(rundir, "campaign.json")))
    tmp = "/tmp/f6_metrics"
    os.makedirs(tmp, exist_ok=True)
    rng = random.Random(42)
    out = {}
    for tag in sorted(manifest):
        info = manifest[tag]
        rec = os.path.join(sysdir, info["receptor"])
        lig = os.path.join(sysdir, info["ligand"])
        box = (info["box_center"], info["box_size"])
        entry = {}

        # crystal-pose profile
        doc, r = profile_run(VINA, rec, lig, box, tmp, tag + "_crystal")
        if doc is None:
            print(tag, "crystal profile failed", r.stdout[-200:])
            continue
        site = doc["metal_sites"][0]
        en = site["energies"]
        entry["crystal_metal_total"] = float(en["total_ligand_contribution_kcal_mol"])
        entry["crystal_site_cn"] = site.get("coordination_number")
        entry["crystal_contacts"] = [
            (x["atom"], float(x["distance_A"]), float(x["target_distance_A"]))
            for x in site["ligand_metal_interactions"]
            if x["in_coordination_shell"] == "true"]
        entry["crystal_cn_policy"] = doc.get("metal_cn_policy")

        # top-1 redocked pose profile
        base_pdbqt = os.path.join(rundir, tag, "base.pdbqt")
        if os.path.exists(base_pdbqt):
            top_lig = extract_model1(base_pdbqt, os.path.join(tmp, tag + "_top1.pdbqt"))
            doc2, r2 = profile_run(VINA, rec, top_lig, box, tmp, tag + "_top1")
            if doc2 is not None:
                site2 = doc2["metal_sites"][0]
                entry["top1_site_cn"] = site2.get("coordination_number")
                entry["top1_pose_class"] = doc2.get("pose_metal_classification")
                entry["top1_contacts"] = [
                    (x["atom"], float(x["distance_A"]), float(x["target_distance_A"]))
                    for x in site2["ligand_metal_interactions"]
                    if x["in_coordination_shell"] == "true"]

        # M8 displacement control
        metals = []
        for d in range(N_DISP):
            dx, dy, dz = (rng.uniform(0.5, 2.0) * rng.choice((-1, 1)) for _ in range(3))
            ax, ay, az = rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)
            ang = rng.uniform(5, 30)
            dp = displaced_ligand(lig, os.path.join(tmp, tag + "_d%d.pdbqt" % d),
                                  dx, dy, dz, ax, ay, az, ang)
            r = run_score(VINA, rec, dp, box=box)
            if r.returncode != 0:
                continue
            mt = metal_total_from_stdout(r.stdout)
            if mt is not None:
                metals.append(mt)
        entry["displaced_metal"] = {
            "n": len(metals),
            "mean": sum(metals) / len(metals) if metals else None,
            "min": min(metals) if metals else None,
            "max": max(metals) if metals else None,
            "values": [round(m, 4) for m in metals],
        }
        out[tag] = entry
        print(tag, "crystal E_metal", entry["crystal_metal_total"], "| displaced mean",
              entry["displaced_metal"]["mean"], "| crystal CN",
              entry["crystal_site_cn"])
    with open(os.path.join(rundir, "metrics.json"), "w") as f:
        json.dump(out, f, indent=1)

    # ---------------- aggregation: criteria M1-M8 ------------------------
    print("\n===== CRITERIA AGGREGATION (baseline weights) =====")
    cal = [t for t in out if t != "4FIY"]
    n = len(cal)
    # M1 pose recovery
    m1_pass = [t for t in cal
               if camp[t]["base"]["top1"].get("rmsd_heavy") is not None
               and camp[t]["base"]["top1"]["rmsd_heavy"] <= 2.0]
    print(f"M1 pose recovery top1<=2.0A: {len(m1_pass)}/{n} "
          f"({'PASS' if len(m1_pass) >= 8 else 'FAIL'}) "
          f"({', '.join(t + ':' + str(camp[t]['base']['top1']['rmsd_heavy']) for t in cal)})")
    # M2 coordination RMSD handled via contact recall below (donor subset)
    # M3 distance fidelity
    devs = []
    for t in cal:
        for (a, d, d0) in out[t].get("top1_contacts", []):
            devs.append(abs(d - d0))
    devs.sort()
    med = devs[len(devs) // 2] if devs else None
    print(f"M3 |d - target| median = {med} (<=0.35A required) "
          f"n={len(devs)} "
          f"{'PASS' if med is not None and med <= 0.35 else 'FAIL'}")
    # M4 recall/precision vs crystal donor set (names, <=3.1A)
    recs, precs = [], []
    for t in cal:
        crystal = set(a for (a, d, d0) in out[t]["crystal_contacts"])
        pred = set(a for (a, d, d0) in out[t].get("top1_contacts", []))
        print(f"  [M4 {t}] crystal {sorted(crystal)} vs top1 {sorted(pred)}")
        if not pred and not crystal:
            continue
        inter = crystal & pred
        if crystal:
            recs.append(len(inter) / len(crystal))
        if pred:
            precs.append(len(inter) / len(pred))
    recall = sum(recs) / len(recs) if recs else 0
    prec = sum(precs) / len(precs) if precs else 0
    print(f"M4 contact recall {recall:.2f} / precision {prec:.2f} "
          f"(both >= 0.80 required) "
          f"{'PASS' if recall >= 0.8 and prec >= 0.8 else 'FAIL'}")
    # M5 CN fidelity: integer donor count within the cutoff, crystal vs top1
    cn_ok = 0
    cn_tot = 0
    def cn_int(v):
        if isinstance(v, dict):
            return int(v.get("integer_within_cutoff", v.get("rigid")))
        return int(v)
    for t in cal:
        a = out[t].get("crystal_site_cn")
        b = out[t].get("top1_site_cn")
        if a is None or b is None:
            continue
        cn_tot += 1
        if abs(cn_int(a) - cn_int(b)) <= 1:
            cn_ok += 1
    print(f"M5 site CN within +-1: {cn_ok}/{cn_tot} "
          f"({'PASS' if cn_tot and cn_ok / cn_tot >= 0.8 else 'FAIL'})")
    # M8 crystal vs displaced
    m8_ok = sum(1 for t in cal
                if out[t]["crystal_metal_total"] <
                out[t]["displaced_metal"]["mean"])
    print(f"M8 E_metal(crystal) < displaced mean: {m8_ok}/{n} "
          f"({'PASS' if m8_ok >= 0.8 * n else 'FAIL'})")
    # M7 stability
    stable = 0
    stab_tot = 0
    for t in cal:
        base_r = camp[t]["base"]["top1"].get("rmsd_heavy")
        base_c = set(a for a, _ in camp[t]["base"]["top1"].get("contacts", []))
        if base_r is None:
            continue
        for w in ("vdw_hi", "vdw_lo", "cn_hi", "cn_lo", "geom_hi", "geom_lo"):
            pr = camp[t][w]["top1"].get("rmsd_heavy")
            pc = set(a for a, _ in camp[t][w]["top1"].get("contacts", []))
            stab_tot += 1
            if pr is not None and abs(pr - base_r) <= 0.5 and pc == base_c:
                stable += 1
    frac = stable / stab_tot if stab_tot else 0
    print(f"M7 stability under perturbation: {stable}/{stab_tot} "
          f"({frac:.0%}) (>= 70% required) "
          f"{'PASS' if frac >= 0.7 else 'FAIL'}")


if __name__ == "__main__":
    main()
