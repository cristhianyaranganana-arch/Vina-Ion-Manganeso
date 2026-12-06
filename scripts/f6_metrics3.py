#!/usr/bin/env python3
"""F6 metrics v3: the corrected/complete evaluation requested in the F6
review. Reads the regenerated campaign (campaign2.json), the per-pose
profiles (<tag>_{crystal,m1..m9}.json) and m8_full.json, and computes:

  M1  pose recovery per weight configuration (top-1 heavy RMSD <= 2.0 A);
  M2  BOTH operationalizations:
        (orig)  donor-subset RMSD, in-place, symmetry-corrected
                (automorphism-minimized), for EVERY base-config pose passing
                M1 -- the metric as pre-registered in F6_CALIBRACION sec. 4
                (<= 1.0 A);
        (impl)  median |d_pose - d_crystal| to the nearest Mn over crystal
                donors (top-1), as introduced by f6_metrics2.py -- with the
        0.50 A threshold that replaced the original 1.0 A;
  M3  |d(crystal) - class target| median at the LIGAND site (and the
        site[0] variant for comparison with the saved campaign evidence);
  M4  positional contact recall/precision per weight configuration
        (top-1, 1.5 A matching tolerance);
  M5  site coordination number within +-1 at the metal site actually
        associated with the ligand (crystal-selected, tracked to top-1 by
        Mn position) -- the multi-Mn fix;
  M6  conditional coordination across ALL evaluated poses (crystal + the 9
        docked models of the base configuration): no ligand donor > 4 A
        classified as direct coordination (level 2/3); sites without ligand
        contact remain no_ligand_contact;
  M7  stability: original perturbations around 1.2/0.5/1.0 AND the
        re-centered perturbations around the 1.44/0.5/1.0 candidate;
  M8  full control: crystal E_metal vs clash-free displaced mean
        (100 rigid displacements per system, from m8_full.json).

Writes <runs-dir>/metrics3.json and prints the criterion report.

Usage: python3 f6_metrics3.py <systems-dir> <runs-dir>
"""
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from f6_run_campaign import (parse_pdbqt_atoms, parse_models,
                             mn_positions)
from rdkit import Chem
from rdkit.Chem import rdMolAlign

CUTOFF = 3.1
LEVELS_DIRECT = {"2", "3"}
M6_FAR = 4.0


def d(p, q):
    return math.sqrt((p[0] - q[0])**2 + (p[1] - q[1])**2 + (p[2] - q[2])**2)


def donor_indices(atoms, mns, cutoff=CUTOFF):
    out = set()
    for i, a in enumerate(atoms):
        if a["adtype"][:1] in ("O", "N", "S"):
            for mn in mns:
                if d((a["x"], a["y"], a["z"]), mn) <= cutoff:
                    out.add(i)
                    break
    return out


def donor_positions(atoms, idxs):
    return [(atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]) for i in idxs]


def positional_recall_precision(crys_pos, top_pos, tol=1.5):
    if not crys_pos:
        return None, None
    rec = sum(1 for cp in crys_pos
              if any(d(cp, q) <= tol for q in top_pos)) / len(crys_pos)
    if top_pos:
        prec = sum(1 for q in top_pos
                   if any(d(cp, q) <= tol for cp in crys_pos)) / len(top_pos)
    else:
        prec = None
    return rec, prec


def subset_rmsd_sym(crys_conf, pose_pos, donor_labels, automorphisms):
    """In-place donor-subset RMSD, minimized over the automorphism group.

    crys_conf: ref-index -> (x,y,z) crystal position
    pose_pos:  ref-index -> (x,y,z) pose position
    donor_labels: iterable of ref indices (crystal donor subset D)
    """
    if not donor_labels:
        return None
    D = list(donor_labels)
    best = None
    for m in automorphisms:
        inv = [0] * len(m)
        for i, j in enumerate(m):
            inv[j] = i
        s = 0.0
        for lab in D:
            pp = pose_pos.get(inv[lab])
            if pp is None:
                return None
            s += d(crys_conf[lab], pp) ** 2
        r = math.sqrt(s / len(D))
        if best is None or r < best:
            best = r
    return best


def site_of_ligand(profile):
    """Index of the metal site associated with the ligand: most ligand
    donors in the coordination shell; tie-break by shortest donor distance."""
    best, best_key = None, None
    for i, s in enumerate(profile["metal_sites"]):
        shell = [x for x in s["ligand_metal_interactions"]
                 if x["in_coordination_shell"] == "true"]
        if not shell:
            continue
        mind = min(float(x["distance_A"]) for x in shell)
        key = (-len(shell), mind)
        if best_key is None or key < best_key:
            best, best_key = i, key
    return best


def cn_int(site):
    return int(site["coordination_number"]["integer_within_cutoff"])


def main():
    sysdir, rundir = sys.argv[1], sys.argv[2]
    manifest = json.load(open(os.path.join(sysdir, "manifest.json")))
    camp = json.load(open(os.path.join(rundir, "campaign2.json")))
    profdir = os.path.join(rundir, "profiles")
    m8 = json.load(open(os.path.join(rundir, "m8_full.json")))

    CONFIGS = [c for c in camp[next(iter(camp))]]  # tags from first system
    cal = [t for t in sorted(manifest) if t != "4FIY"]

    per_sys = {}
    for tag in sorted(manifest):
        info = manifest[tag]
        rec = os.path.join(sysdir, info["receptor"])
        lig = os.path.join(sysdir, info["ligand"])
        mns = mn_positions(rec)
        in_atoms = parse_pdbqt_atoms(open(lig).read())

        ref = Chem.MolFromMolFile(os.path.join(sysdir, info["reference"]),
                                  removeHs=True)
        conf = ref.GetConformer()
        coord_map = []
        used = set()
        heavy_in = [(i, a) for i, a in enumerate(in_atoms)
                    if a["adtype"] not in ("HD", "H", "")]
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
                dd = d((a["x"], a["y"], a["z"]), (p.x, p.y, p.z))
                if dd < best_d:
                    best_d, best_j = dd, j
            if best_j is not None and best_d < 0.05:
                coord_map.append((i, best_j))
                used.add(best_j)
        in2ref = dict(coord_map)
        ref2in = {j: i for i, j in coord_map}

        crys_conf = {j: (conf.GetAtomPosition(j).x, conf.GetAtomPosition(j).y,
                          conf.GetAtomPosition(j).z)
                     for j in range(ref.GetNumAtoms())}
        automorphisms = list(ref.GetSubstructMatches(ref, uniquify=False))

        crys_in = donor_indices(in_atoms, mns)
        D_ref = sorted(in2ref[i] for i in crys_in if i in in2ref)
        crys_pos = donor_positions(in_atoms, crys_in)

        entry = {"n_crystal_donors": len(D_ref)}

        # ---- per-config top-1 analysis (M1/M4 + M2-impl per config) ----
        per_config = {}
        for cfg in CONFIGS:
            top = camp[tag].get(cfg, {}).get("top1", {})
            models = camp[tag].get(cfg, {}).get("models", [])
            top_atoms = None
            base_path = os.path.join(rundir, tag, cfg + ".pdbqt")
            if os.path.exists(base_path):
                mods = parse_models(base_path)
                if mods:
                    top_atoms = parse_pdbqt_atoms("\n".join(mods[0]["lines"]))
            if top_atoms is None:
                per_config[cfg] = {"rmsd": top.get("rmsd_heavy")}
                continue
            top_in = donor_indices(top_atoms, mns)
            top_pos = donor_positions(top_atoms, top_in)
            rec_, prec_ = positional_recall_precision(crys_pos, top_pos)
            # implemented-M2 deviation per crystal donor (nearest Mn)
            def dmin(p):
                return min(d(p, mn) for mn in mns)
            ddevs = []
            for i in crys_in:
                dc = dmin((in_atoms[i]["x"], in_atoms[i]["y"],
                           in_atoms[i]["z"]))
                dp = dmin((top_atoms[i]["x"], top_atoms[i]["y"],
                           top_atoms[i]["z"]))
                ddevs.append(abs(dp - dc))
            # original-M2 (subset RMSD) for this config's top-1
            pose_pos = {}
            for i, a in enumerate(top_atoms):
                j = in2ref.get(i)
                if j is not None:
                    pose_pos[j] = (a["x"], a["y"], a["z"])
            sub_rmsd = subset_rmsd_sym(crys_conf, pose_pos, D_ref,
                                       automorphisms)
            ip_rmsd = subset_rmsd_sym(crys_conf, pose_pos,
                                      range(ref.GetNumAtoms()),
                                      automorphisms)
            per_config[cfg] = {
                "rmsd": top.get("rmsd_heavy"),
                "recall": rec_, "precision": prec_,
                "ddevs": [round(x, 3) for x in ddevs],
                "top1_subset_rmsd": None if sub_rmsd is None else round(sub_rmsd, 3),
                "top1_inplace_rmsd": None if ip_rmsd is None else round(ip_rmsd, 3),
            }
        entry["per_config"] = per_config

        # ---- M2-original over every base-config pose passing M1 ----
        base_models = camp[tag].get("base", {}).get("models", [])
        base_path = os.path.join(rundir, tag, "base.pdbqt")
        mods = parse_models(base_path) if os.path.exists(base_path) else []
        m2_orig = {"poses_evaluated": 0, "max_subset_rmsd": None,
                   "per_pose": []}
        for k, md in enumerate(zip(base_models, mods), 1):
            r = md[0]["rmsd_heavy"]
            if r is None or r > 2.0:
                continue
            patoms = parse_pdbqt_atoms("\n".join(md[1]["lines"]))
            pose_pos = {}
            for i, a in enumerate(patoms):
                j = in2ref.get(i)
                if j is not None:
                    pose_pos[j] = (a["x"], a["y"], a["z"])
            sr = subset_rmsd_sym(crys_conf, pose_pos, D_ref, automorphisms)
            m2_orig["poses_evaluated"] += 1
            if sr is not None:
                if m2_orig["max_subset_rmsd"] is None or sr > m2_orig["max_subset_rmsd"]:
                    m2_orig["max_subset_rmsd"] = sr
                m2_orig["per_pose"].append(
                    {"model": k, "rmsd_heavy": r,
                     "subset_rmsd": round(sr, 3)})
        entry["m2_original"] = m2_orig

        # ---- profiles: M3 (ligand site + site[0] variant), M5, M6 ----
        cry_prof = json.load(open(os.path.join(profdir, tag + "_crystal.json")))
        lig_site = site_of_ligand(cry_prof)
        entry["ligand_site_index"] = lig_site
        entry["ligand_site_pos"] = cry_prof["metal_sites"][lig_site]["position"] \
            if lig_site is not None else None
        devs_lig, devs_s0 = [], []
        for s_idx, s in enumerate(cry_prof["metal_sites"]):
            for x in s["ligand_metal_interactions"]:
                if x["in_coordination_shell"] == "true":
                    dev = abs(float(x["distance_A"]) - float(x["target_distance_A"]))
                    if s_idx == lig_site:
                        devs_lig.append(dev)
                    if s_idx == 0:
                        devs_s0.append(dev)
        entry["m3_devs_ligand_site"] = [round(x, 3) for x in devs_lig]
        entry["m3_devs_site0"] = [round(x, 3) for x in devs_s0]

        # M5: crystal CN at the ligand site; top-1 CN at the SAME site
        # (matched by Mn position, which is rigid-receptor-invariant).
        m5 = None
        if lig_site is not None:
            c_cn = cn_int(cry_prof["metal_sites"][lig_site])
            pos = cry_prof["metal_sites"][lig_site]["position"]
            top_prof = json.load(open(os.path.join(profdir, tag + "_m1.json")))
            match = min(top_prof["metal_sites"],
                        key=lambda s: d((float(s["position"]["x"]),
                                         float(s["position"]["y"]),
                                         float(s["position"]["z"])),
                                        (float(pos["x"]), float(pos["y"]),
                                         float(pos["z"]))))
            t_cn = cn_int(match)
            m5 = {"crystal_cn": c_cn, "top1_cn": t_cn,
                  "delta": t_cn - c_cn}
        entry["m5"] = m5

        # M6: over crystal + all 9 docked model profiles
        m6 = {"poses": 0, "far_direct_violations": [],
              "no_contact_sites": 0, "no_contact_inconsistent": 0}
        pose_files = [tag + "_crystal"] + [f"{tag}_m{k}" for k in range(1, 10)]
        for pf in pose_files:
            path = os.path.join(profdir, pf + ".json")
            if not os.path.exists(path):
                continue
            doc = json.load(open(path))
            m6["poses"] += 1
            for s in doc["metal_sites"]:
                for x in s["ligand_metal_interactions"]:
                    if x["classification_level"] in LEVELS_DIRECT \
                            and float(x["distance_A"]) > M6_FAR:
                        m6["far_direct_violations"].append(
                            {"pose": pf, "atom": x["atom"],
                             "distance": round(float(x["distance_A"]), 3)})
                if s["classification"] == "no_ligand_contact":
                    m6["no_contact_sites"] += 1
                    if s["ligand_metal_interactions"]:
                        m6["no_contact_inconsistent"] += 1
        entry["m6"] = m6
        per_sys[tag] = entry

    # =================== aggregation ===================
    out = {"per_system": per_sys}
    print("===== F6 REVIEW METRICS (12 calibrators; 4FIY reported) =====")

    # M1 + M4 + M2-impl per config
    print("\n-- per weight configuration (top-1 of each run) --")
    print(f"{'config':12s} {'w_vdw':>6s} {'meanRMSD':>9s} {'#<=2A':>6s} "
          f"{'recall':>7s} {'prec':>7s} {'med|dd|':>8s} {'subRMSD':>8s}")
    cfg_stats = {}
    for cfg in CONFIGS:
        rs = [per_sys[t]["per_config"][cfg]["rmsd"] for t in cal
              if per_sys[t]["per_config"][cfg].get("rmsd") is not None]
        if not rs:
            continue
        recs = [per_sys[t]["per_config"][cfg]["recall"] for t in cal
               if per_sys[t]["per_config"][cfg]["recall"] is not None]
        precs = [per_sys[t]["per_config"][cfg]["precision"] for t in cal
                 if per_sys[t]["per_config"][cfg]["precision"] is not None]
        dd = [x for t in cal
              for x in per_sys[t]["per_config"][cfg]["ddevs"]]
        dd.sort()
        dd_med = dd[len(dd) // 2] if dd else None
        sr = [per_sys[t]["per_config"][cfg]["top1_subset_rmsd"] for t in cal
              if per_sys[t]["per_config"][cfg]["top1_subset_rmsd"] is not None]
        ip = [per_sys[t]["per_config"][cfg]["top1_inplace_rmsd"] for t in cal
              if per_sys[t]["per_config"][cfg]["top1_inplace_rmsd"] is not None]
        argv = camp[cal[0]].get(cfg, {}).get("cmd_args", [])
        wvv = argv[argv.index("--weight_metal_vdw") + 1] \
            if "--weight_metal_vdw" in argv else "1.2"
        st = {"mean_rmsd": round(sum(rs) / len(rs), 3),
              "n_le2": sum(1 for r in rs if r <= 2.0), "n": len(rs),
              "recall": round(sum(recs) / len(recs), 3) if recs else None,
              "precision": round(sum(precs) / len(precs), 3) if precs else None,
              "median_ddev": round(dd_med, 3) if dd_med is not None else None,
              "n_donors": len(dd),
              "subset_rmsd_max": max(sr) if sr else None,
              "inplace_le2": sum(1 for x in ip if x <= 2.0),
              "inplace_mean": round(sum(ip) / len(ip), 3) if ip else None}
        cfg_stats[cfg] = st
        print(f"{cfg:12s} {wvv:>6s} {st['mean_rmsd']:9.3f} "
              f"{st['n_le2']:6d} "
              f"{('%7.3f' % st['recall']) if st['recall'] is not None else '   --- '}"
              f"{('%7.3f' % st['precision']) if st['precision'] is not None else '   --- '}"
              f"{('%8.3f' % st['median_ddev']) if st['median_ddev'] is not None else '     --- '}"
              f"{('%8.3f' % st['subset_rmsd_max']) if st['subset_rmsd_max'] is not None else '     --- '}")
    out["per_config"] = cfg_stats

    # M2 original
    print("\n-- M2 ORIGINAL (donor-subset RMSD, in-place, symmetry-corrected; "
          "every base pose passing M1; threshold 1.0 A) --")
    worst = 0.0
    poses = 0
    top1_ok = 0
    for t in cal:
        m2o = per_sys[t]["m2_original"]
        if m2o["max_subset_rmsd"] is not None:
            worst = max(worst, m2o["max_subset_rmsd"])
        poses += m2o["poses_evaluated"]
        top1_sub = per_sys[t]["per_config"]["base"].get("top1_subset_rmsd")
        top1_ok += 1 if top1_sub is not None and top1_sub <= 1.0 else 0
        print(f"  {t}: {m2o['poses_evaluated']} poses, "
              f"max subset RMSD {round(m2o['max_subset_rmsd'], 3)}, "
              f"top-1 subset RMSD {top1_sub}"
              f"{' (<=1.0)' if top1_sub is not None and top1_sub <= 1.0 else ''}")
    print(f"M2-original: worst over {poses} poses = "
          f"{round(worst, 3)} A -> "
          f"{'PASS' if worst <= 1.0 else 'FAIL'}; "
          f"top-1-only systems <= 1.0 A: {top1_ok}/{len(cal)}")
    out["m2_original"] = {"poses": poses, "worst": round(worst, 3),
                          "pass": worst <= 1.0, "top1_ok": top1_ok,
                          "top1_detail": {t: per_sys[t]["per_config"]["base"].get("top1_subset_rmsd")
                                          for t in cal}}

    # M2 implemented (base config): pooled median over all donors
    b = cfg_stats.get("base", {})
    print(f"M2-implemented (median |d_pose-d_crystal| over {b.get('n_donors')} donors, "
          f"base top-1): {b.get('median_ddev')} A (threshold 0.50) "
          f"{'PASS' if b.get('median_ddev') is not None and b['median_ddev'] <= 0.5 else 'FAIL'}")
    print("\n-- diagnostic: M1 convention (GetBestRMS = superposition RMSD) vs "
          "in-place top-1 RMSD (receptor frame) --")
    for t in cal:
        pc = per_sys[t]["per_config"]["base"]
        print(f"  {t}: aligned {pc.get('rmsd')} vs in-place "
              f"{pc.get('top1_inplace_rmsd')} | donor-subset {pc.get('top1_subset_rmsd')}")
    n_ip = cfg_stats.get("base", {}).get("inplace_le2")
    print(f"  in-place top-1 <= 2.0 A: {n_ip}/12 systems "
          "(aligned criterion: 12/12)")

    # M3
    dl = sorted(x for t in cal for x in per_sys[t]["m3_devs_ligand_site"])
    d0 = sorted(x for t in cal for x in per_sys[t]["m3_devs_site0"])
    m3l = dl[len(dl)//2] if dl else None
    m3s0 = d0[len(d0)//2] if d0 else None
    print(f"M3 |d-target| median, LIGAND site: {m3l} over {len(dl)} donors "
          f"{'PASS' if m3l is not None and m3l <= 0.35 else ''} "
          f"(site[0] variant: {m3s0} over {len(d0)} donors)")
    out["m3"] = {"ligand_site_median": m3l, "n_donors": len(dl),
                 "site0_median": m3s0, "n_donors_site0": len(d0)}

    # M4 (already per config above); explicit criterion line:
    for cfg in ("base", "vdw_hi"):
        st = cfg_stats.get(cfg, {})
        print(f"M4 {cfg}: recall {st.get('recall')} / precision "
              f"{st.get('precision')} (>= 0.80) "
              f"{'PASS' if (st.get('recall') or 0) >= 0.8 and (st.get('precision') or 0) >= 0.8 else 'FAIL'}")

    # M5
    ok = sum(1 for t in cal if per_sys[t]["m5"] and
             abs(per_sys[t]["m5"]["delta"]) <= 1)
    tot = sum(1 for t in cal if per_sys[t]["m5"])
    print("\n-- M5 (site = ligand-associated metal site) --")
    for t in cal:
        m5 = per_sys[t]["m5"]
        if m5:
            print(f"  {t}: site idx {per_sys[t]['ligand_site_index']} "
                  f"CN crystal {m5['crystal_cn']} -> top1 {m5['top1_cn']} "
                  f"(delta {m5['delta']:+d})")
    print(f"M5 ligand-site CN within +-1: {ok}/{tot} "
          f"{'PASS' if tot and ok / tot >= 0.8 else 'FAIL'}")
    out["m5"] = {"ok": ok, "total": tot}

    # M6
    vio = sum(len(per_sys[t]["m6"]["far_direct_violations"])
              for t in cal + ["4FIY"])
    poses6 = sum(per_sys[t]["m6"]["poses"] for t in cal + ["4FIY"])
    noc = sum(per_sys[t]["m6"]["no_contact_sites"] for t in cal + ["4FIY"])
    noc_bad = sum(per_sys[t]["m6"]["no_contact_inconsistent"]
                  for t in cal + ["4FIY"])
    print(f"\nM6 conditional coordination: {poses6} poses evaluated "
          f"(crystal + 9 docked models x 13 systems); "
          f"far(>4A) level-2/3 contacts: {vio}; "
          f"no_ligand_contact sites: {noc}, inconsistent: {noc_bad} -> "
          f"{'PASS' if vio == 0 and noc_bad == 0 else 'FAIL'}")
    for t in cal + ["4FIY"]:
        for v in per_sys[t]["m6"]["far_direct_violations"]:
            print("   VIOLATION", t, v)
    out["m6"] = {"poses": poses6, "violations": vio,
                 "no_contact_sites": noc, "no_contact_inconsistent": noc_bad}

    # M7 original + re-centered
    def stability(center_cfg, perturb_cfgs, label):
        stable = tot = 0
        for t in cal:
            base_r = camp[t].get(center_cfg, {}).get("top1", {}).get("rmsd_heavy")
            base_c = set(a for a, _ in camp[t][center_cfg]["top1"].get("contacts", []))
            if base_r is None:
                continue
            for w in perturb_cfgs:
                pr = camp[t].get(w, {}).get("top1", {}).get("rmsd_heavy")
                pc = set(a for a, _ in camp[t][w]["top1"].get("contacts", []))
                tot += 1
                if pr is not None and abs(pr - base_r) <= 0.5 and pc == base_c:
                    stable += 1
        frac = stable / tot if tot else 0
        print(f"M7 stability {label}: {stable}/{tot} ({frac:.0%}) "
              f"{'PASS' if frac >= 0.7 else 'FAIL'}")
        return {"stable": stable, "total": tot, "frac": round(frac, 3)}
    print()
    out["m7_original"] = stability(
        "base", ("vdw_hi", "vdw_lo", "cn_hi", "cn_lo", "geom_hi", "geom_lo"),
        "around 1.2/0.5/1.0")
    out["m7_recentred"] = stability(
        "vdw_hi", ("rc_vdw_hi", "rc_vdw_lo", "rc_cn_hi", "rc_cn_lo",
                   "rc_geom_hi", "rc_geom_lo"),
        "re-centered around 1.44/0.5/1.0")

    # M8
    ok = sum(1 for t in cal if m8[t]["clash_free_mean"] is not None
             and m8[t]["crystal_metal_total"] < m8[t]["clash_free_mean"])
    tot = len(cal)
    print(f"\nM8 (100 displacements/system, clash-filtered): {ok}/{tot} "
          f"{'PASS' if ok >= 0.8 * tot else 'FAIL'}")
    out["m8"] = {"ok": ok, "total": tot}

    with open(os.path.join(rundir, "metrics3.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("\nwritten:", os.path.join(rundir, "metrics3.json"))


if __name__ == "__main__":
    main()
