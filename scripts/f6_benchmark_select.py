#!/usr/bin/env python3
"""F6 benchmark selection: mine the MESPEUS 2024 dump for Mn sites whose
coordinating donors include a small-molecule ligand (non-standard residue,
not water/ion/nucleic-acid-backbone-only), ranked by resolution and donor count.

Output: candidate PDB entries with ligand resname, number of ligand donors,
closest Mn-ligand distance and resolution.
"""
import csv
from collections import defaultdict
import os

CSV = os.environ.get('MESPEUS_MN_CSV', '/tmp/mespeus_data/csv/metal/MN.csv')
EXCLUDE = set('HOH DOD WAT'.split())  # waters handled separately
NA = set('A G C U DA DG DC DT'.split())
IONIC = set('MN PO4 SO4 CL NA K CA MG ZN FE CO NI CU F BR I OOC ACT FMT'.split())
# standard amino acids and frequent modified variants are NOT ligands
AA = set('''
ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL
ASH GLH HID HIE HIP HSD HSE HSP LYN CYX CYM MSE SEC PYL
CSO CSS CSD CME CSX OCS CME SEC SEP TPO PTR KCX MLY MLZ M3L ALY SMY SNC
CSW HCY CSD CAS CS3 SCE M3S CME CML CSU2 SNN CSU H2S KCX LLP TYY TRN QMM PMM
CAS2 CYG CHC PCA CSW2 SAH AHC CAY CSO2 CGU MVA FME SVA DAL LEU2 TRQ
'''.split())
NOT_LIGAND = EXCLUDE | NA | IONIC | AA

sites = defaultdict(list)  # (pdb, metal_chain, metal_resid) -> [rows]
with open(CSV) as f:
    rd = csv.DictReader(f)
    for r in rd:
        try:
            dist = float(r['Distance'])
            res = float(r['Resolution'] or '999')
        except ValueError:
            continue
        key = (r['PDB'], r['Metal Chain ID'], r['Metal Residue ID'])
        sites[key].append({
            'dist': dist,
            'res': res,
            'donor_res': (r.get(' Donor Residue') or r.get('Donor Residue')).strip(),
            'donor_atom': r['Donor Atom Name'].strip(),
            'cn': r['Coordination Number'],
            'shape': r['Shape'].strip(),
        })

cands = []
for key, rows in sites.items():
    pdb = key[0]
    resn = rows[0]['res']
    # ligand donors: non-standard residue, not water, not simple ion, not NA
    lig_donors = [r for r in rows
                  if r['donor_res'] not in NOT_LIGAND
                  and r['donor_res'] not in ('MN',)]
    if not lig_donors:
        continue
    lig_names = sorted(set(r['donor_res'] for r in lig_donors))
    # keep only molecules with a real "medicinal" feel: skip single-element
    # ionic leftovers like GOL? keep GOL as glycerol is a real molecule (3 atoms +)
    prot_donors = [r for r in rows if r['donor_res'] in AA]
    water_donors = [r for r in rows if r['donor_res'] in EXCLUDE]
    cands.append({
        'pdb': pdb, 'res': resn, 'lig': ','.join(lig_names),
        'n_lig': len(lig_donors),
        'min_lig': min(r['dist'] for r in lig_donors),
        'max_lig': max(r['dist'] for r in lig_donors),
        'n_prot': len(prot_donors), 'n_water': len(water_donors),
        'cn': rows[0]['cn'], 'shape': rows[0]['shape'],
    })

# quality ranking: resolution <= 2.0, >= 2 ligand donors or (1 donor <= 2.3 A)
ranked = [c for c in cands if c['res'] <= 2.0]
strong = [c for c in ranked if c['n_lig'] >= 2 or c['min_lig'] <= 2.30]
# prefer diverse ligand identities, sort by resolution then donor count
strong.sort(key=lambda c: (c['res'], -c['n_lig']))

print(f"candidates res<=2.0 with ligand donors: {len(ranked)}; strong: {len(strong)}")
print(f"{'pdb':6s} {'res':>5s} {'ligand':12s} {'nL':>3s} {'min':>5s} {'max':>5s} "
      f"{'prot':>4s} {'wat':>4s} {'cn':>3s} shape")
for c in strong[:60]:
    print(f"{c['pdb']:6s} {c['res']:5.2f} {c['lig']:12s} {c['n_lig']:3d} "
          f"{c['min_lig']:5.2f} {c['max_lig']:5.2f} {c['n_prot']:4d} "
          f"{c['n_water']:4d} {str(c['cn']):>3s} {c['shape']}")

# aggregate by ligand identity for diversity choice
by_lig = defaultdict(list)
for c in strong:
    for l in c['lig'].split(','):
        by_lig[l].append(c['pdb'])
print("\n=== distinct ligand chemotypes among candidates ===")
for l in sorted(by_lig, key=lambda x: -len(by_lig[x]))[:40]:
    print(f"{l:8s} n_sites={len(by_lig[l]):3d}  e.g. {by_lig[l][:6]}")
