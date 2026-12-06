#!/usr/bin/env python3
"""F6 audit: recover the MESPEUS target-distance table for Mn and compute
fresh per-donor-class statistics from the MESPEUS 2024 database dump.

Data: /tmp/mespeus_data/csv/metal/MN.csv  (MESPEUS 2024, Lin et al., NAR 52:D483)
Downloaded from https://mespeus.nchu.edu.tw/metal_sites.tar.gz on 2026-11-28.

Method mirrors the MESPEUS paper: 'target distance' = observed distance - the
reported Difference column; statistics recomputed at resolution <= 1.25 A.
Donor classes follow the Vina-Ion-Metal classification.
"""
import csv
import statistics as st
from collections import defaultdict
import os

CSV = os.environ.get('MESPEUS_MN_CSV', '/tmp/mespeus_data/csv/metal/MN.csv')

STANDARD_AA = set("""
ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL
ASH GLH HID HIE HIP LYN CYX CYM ASH GLH HSD HSE HSP MSE SEC PYL CSO CSS CSD CME
CYS-CYM
""".split())

def donor_class(resname, atom):
    r = (resname or '').strip().upper()
    a = (atom or '').strip().upper()
    if r == 'HOH' or r == 'DOD' or r == 'WAT':
        return 'water_O'
    if r in ('ASP', 'ASH', 'ASP4'):
        return 'carboxylate_O'
    if r == 'GLU' or r == 'GLH' or r == 'GLU4':
        return 'carboxylate_O'
    if r == 'HIS' or r in ('HID', 'HIE', 'HIP', 'HSD', 'HSE', 'HSP'):
        return 'imidazole_N'
    if r == 'MET' or r == 'MSE':
        return 'thiol_S'          # thioether S (Met SD / MSE SE) -> project convention
    if r == 'CYS' or r in ('CYX', 'CYM', 'CSO', 'CSS', 'CSD', 'CME'):
        return 'thiol_S' if a == 'SG' else 'other'
    if a == 'O' and r in STANDARD_AA:
        return 'backbone_carbonyl_O'
    if r == 'SER' and a == 'OG':
        return 'hydroxyl_O'
    if r == 'THR' and a == 'OG1':
        return 'hydroxyl_O'
    if r == 'TYR' and a == 'OH':
        return 'hydroxyl_O'
    if r in ('ASN', 'GLN') and a in ('OD1', 'OE1'):
        return 'carbonyl_O'       # amide side-chain carbonyl
    if r == 'ASN' and a == 'ND2': return 'other'
    if r == 'GLN' and a == 'NE2': return 'other'
    if a in ('OD1', 'OD2', 'OE1', 'OE2') and r in STANDARD_AA:
        return 'carboxylate_O'     # modified Asp/Glu variants
    if a in ('ND1', 'NE2') and r in STANDARD_AA:
        return 'imidazole_N'       # modified His variants
    if a in ('SD', 'SEG', 'SE') and r in STANDARD_AA:
        return 'thiol_S'
    if r in STANDARD_AA:
        return 'other'
    return 'ligand_' + r          # non-standard residue: ligand/nucleotide donor

rows = []
with open(CSV) as f:
    rd = csv.DictReader(f)
    for r in rd:
        try:
            dist = float(r['Distance'])
            diff = float(r['Difference'])
            res = float(r['Resolution'] or '999')
        except (ValueError, KeyError):
            continue
        cls = donor_class(r.get(' Donor Residue') or r.get('Donor Residue'),
                          r.get('Donor Atom Name'))
        rows.append((dist, diff, res, cls, r.get('PDB')))

print(f"total parsed rows: {len(rows)}")

# --- 1. recover the MESPEUS target per class (all resolutions) -----------------
by_class = defaultdict(list)
for dist, diff, res, cls, pdb in rows:
    by_class[cls].append(round(dist - diff, 2))

print("\n=== MESPEUS target values (dist - diff), frequency per class ===")
for cls in sorted(by_class, key=lambda c: -len(by_class[c])):
    vals = by_class[cls]
    cnt = defaultdict(int)
    for v in vals:
        cnt[v] += 1
    top = sorted(cnt.items(), key=lambda kv: -kv[1])[:4]
    print(f"{cls:24s} n={len(vals):6d}  targets: {top}")

# --- 2. fresh statistics per class at resolution <= 1.25 A --------------------
HI = [r for r in rows if r[2] <= 1.25]
print(f"\nrows at resolution <= 1.25 A: {len(HI)}")
stats = defaultdict(list)
for dist, diff, res, cls, pdb in HI:
    stats[cls].append(dist)

print("\n=== observed Mn-donor distances, res <= 1.25 A ===")
print(f"{'class':24s} {'n':>6s} {'mean':>7s} {'median':>7s} {'sd':>6s} {'p10':>7s} {'p90':>7s}")
for cls in sorted(stats, key=lambda c: -len(stats[c])):
    d = sorted(stats[cls])
    if len(d) < 10:
        continue
    n = len(d)
    print(f"{cls:24s} {n:6d} {st.mean(d):7.3f} {st.median(d):7.3f} {st.stdev(d):6.3f} "
          f"{d[int(0.10*(n-1))]:7.3f} {d[int(0.90*(n-1))]:7.3f}")

# --- 3. same statistics restricted to sites whose site-level target is met ----
# (rows where |dist - target| small) to approximate well-modeled Mn2+ sites
print("\n=== observed distances, res <= 1.25 A, |dist-target| <= 0.35 A ===")
stats2 = defaultdict(list)
for dist, diff, res, cls, pdb in HI:
    if abs(dist - (dist - diff)) <= 0.35:  # always true; placeholder guard
        stats2[cls].append(dist)
