#!/usr/bin/env python3
"""F6 M8 control, full version: 100 rigid displacements per system
(protocol as pre-registered: "E_metal(100 poses desplazadas 0.5-2.0 A)").

Replays the exact displacement generator of f6_metrics.py (random.Random(42),
same draw order), so the first 20 of the 100 reproduce the original run's
stream; clash filtering (E_metal < 50) and aggregation follow the same
convention as the campaign evidence (crystal E_metal vs clash-free
displaced mean; criterion >= 80% of systems).

Outputs: <runs-dir>/m8_full.json (per system: crystal total, 100 displaced
values, clash-free subset statistics).

Usage: python3 f6_m8_full.py <systems-dir> <runs-dir>
"""
import json
import math
import os
import random
import subprocess
import sys
import time

VINA = os.environ.get("VINA_BIN", "/home/z/my-project/work/Vina-Ion-Metal-main/build_sandbox/vina")
N_DISP = 100
BUDGET = float(__import__("os").environ.get("F6_TIME_BUDGET", "0"))


def metal_total_from_stdout(stdout):
    for line in stdout.splitlines():
        if "Metal coordination" in line:
            try:
                return float(line.split(":")[1].split("(")[0])
            except (ValueError, IndexError):
                pass
    return None


def displaced_ligand(in_pdbqt, out_pdbqt, dx, dy, dz, ax, ay, az, angle_deg):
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


def crystal_metal_total(profile_json):
    with open(profile_json) as f:
        doc = json.load(f)
    return float(doc["metal_sites"][0]["energies"]
                 ["total_ligand_contribution_kcal_mol"])


def draw(rng):
    """One displacement from the RNG stream (same draw order as the original
    campaign's f6_metrics.py)."""
    dx, dy, dz = (rng.uniform(0.5, 2.0) * rng.choice((-1, 1))
                  for _ in range(3))
    ax, ay, az = (rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1))
    ang = rng.uniform(5, 30)
    return dx, dy, dz, ax, ay, az, ang


def main():
    sysdir, rundir = sys.argv[1], sys.argv[2]
    manifest = json.load(open(os.path.join(sysdir, "manifest.json")))
    tmp = "/home/z/my-project/work/f6_m8tmp"
    os.makedirs(tmp, exist_ok=True)
    t_start = time.time()
    out = {}
    stopped = False
    for tag in sorted(manifest):
        cache = os.path.join(rundir, "m8_%s.json" % tag)
        if os.path.exists(cache):
            out[tag] = json.load(open(cache))
            continue
        if BUDGET and time.time() - t_start > BUDGET:
            stopped = True
            break
        info = manifest[tag]
        rec = os.path.join(sysdir, info["receptor"])
        lig = os.path.join(sysdir, info["ligand"])
        box = (info["box_center"], info["box_size"])
        crystal = crystal_metal_total(
            os.path.join(rundir, "profiles", tag + "_crystal.json"))
        # Faithful completion of the pre-registered 100: the original control
        # drew 20 displacements per system from ONE Random(42) stream
        # continuing across the sorted systems; replay that stream up to this
        # system's block so its first 20 values ARE the original ones, then
        # draw the remaining 80 continuing the same stream.
        sys_order = sorted(manifest)
        idx = sys_order.index(tag)
        rng = random.Random(42)
        for _ in range(idx * 20):
            draw(rng)
        metals = []
        for d in range(N_DISP):
            dx, dy, dz, ax, ay, az, ang = draw(rng)
            dp = displaced_ligand(
                lig, os.path.join(tmp, f"{tag}_d{d}.pdbqt"),
                dx, dy, dz, ax, ay, az, ang)
            cmd = [VINA, "--receptor", rec, "--ligand", dp,
                   "--score_only",
                   "--center_x", str(box[0][0]), "--center_y", str(box[0][1]),
                   "--center_z", str(box[0][2]),
                   "--size_x", str(box[1][0]), "--size_y", str(box[1][1]),
                   "--size_z", str(box[1][2])]
            r = subprocess.run(cmd, capture_output=True, text=True,
                               timeout=600)
            if r.returncode != 0:
                continue
            mt = metal_total_from_stdout(r.stdout)
            if mt is not None:
                metals.append(mt)
        cf = [m for m in metals if m < 50]
        entry = {
            "crystal_metal_total": crystal,
            "n_displaced": len(metals),
            "n_clash_free": len(cf),
            "clash_free_mean": (sum(cf) / len(cf)) if cf else None,
            "clash_free_min": min(cf) if cf else None,
            "clash_free_max": max(cf) if cf else None,
            "values": [round(m, 4) for m in metals],
        }
        out[tag] = entry
        with open(cache, "w") as f:
            json.dump(entry, f)
        ok = crystal < entry["clash_free_mean"] if entry["clash_free_mean"] is not None else None
        print(f"{tag}: crystal {crystal:.3f} vs clash-free mean "
              f"{entry['clash_free_mean']:.3f} (n={len(cf)}/"
              f"{len(metals)}) {'OK' if ok else 'NOT-OK'}", flush=True)
        if BUDGET and time.time() - t_start > BUDGET:
            stopped = True
            break
    with open(os.path.join(rundir, "m8_full.json"), "w") as f:
        json.dump(out, f, indent=1)
    cal = [t for t in out if t != "4FIY"]
    m8_ok = sum(1 for t in cal
                if out[t]["clash_free_mean"] is not None
                and out[t]["crystal_metal_total"] < out[t]["clash_free_mean"])
    print(f"M8 (100 displacements): {m8_ok}/{len(cal)} systems "
          f"({'PASS' if m8_ok >= 0.8 * len(cal) else 'FAIL'})"
          + (" [STOPPED on budget -- resume me]" if stopped else ""))


if __name__ == "__main__":
    main()
