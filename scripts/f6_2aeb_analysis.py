#!/usr/bin/env python3
"""F6: why 2AEB was substituted by 7EUN — reproducible preparation analysis.

Runs the EXACT ligand-preparation path of scripts/f6_prepare_systems.py on
the 2AEB (human arginase I + ABH) crystallographic ligand and reports the
failure that motivated the substitution, then the same path on 7EUN's ABH for
contrast. No docking is performed; this documents a preparation-level fact.

Usage: python3 f6_2aeb_analysis.py <pdb-dir> <out-log>
"""
import json
import os
import sys

from rdkit import Chem
from rdkit.Chem import AllChem

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
         "THR TRP TYR VAL".split())


def parse_pdb(path):
    atoms = []
    for line in open(path):
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append({
                "kind": line[:6].strip(),
                "name": line[12:16].strip(),
                "resn": line[17:20].strip(),
                "chain": line[21],
                "resi": line[22:26].strip(),
                "x": float(line[30:38]), "y": float(line[38:46]),
                "z": float(line[46:54]),
                "element": line[76:78].strip(),
            })
    return atoms


def ligand_pdb_block(atoms, ccd, chain, resi):
    lines = []
    serial = 1
    for a in atoms:
        if a["kind"] == "HETATM" and a["resn"] == ccd and a["chain"] == chain \
                and a["resi"] == resi:
            el = a["element"] or a["name"][0]
            lines.append("ATOM  %5d %-4s %3s %s%4s    %8.3f%8.3f%8.3f  1.00 "
                         "0.00          %2s" % (serial, a["name"], ccd, chain,
                                                a["resi"], a["x"], a["y"],
                                                a["z"], el))
            serial += 1
    return "\n".join(lines) + "\nTER\nEND\n"


def smiles_for(smi_dir, ccd):
    d = json.load(open(os.path.join(smi_dir, ccd + ".json")))
    items = d.get("pdbx_chem_comp_descriptor") or []
    for item in items:
        if item.get("program") in ("ACDLabs", "OpenEye OEToolkits"):
            return item["descriptor"]
    return None


def try_prepare(pdb_path, smi_dir, ccd, chain, resi, log):
    atoms = parse_pdb(pdb_path)
    # find the ligand records actually present
    cands = sorted(set((a["chain"], a["resi"]) for a in atoms
                       if a["resn"] == ccd))
    print(f"  {ccd} residues in {os.path.basename(pdb_path)}: {cands}",
          file=log)
    target = (chain, resi) if (chain, resi) in cands else cands[0]
    block = ligand_pdb_block(atoms, ccd, target[0], target[1])
    smi = smiles_for(smi_dir, ccd)
    print(f"  CCD SMILES ({ccd}): {smi}", file=log)
    pdbmol = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False)
    if pdbmol is None:
        print("  RESULT: RDKit cannot parse the ligand PDB block", file=log)
        return
    try:
        Chem.SanitizeMol(pdbmol)
        print("  sanitization of the raw PDB block: OK "
              f"({pdbmol.GetNumAtoms()} atoms)", file=log)
    except Exception as e:
        print(f"  sanitization of the raw PDB block FAILED: {e}", file=log)
    templ = Chem.MolFromSmiles(smi)
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(templ, pdbmol)
        print(f"  template assignment: OK "
              f"({mol.GetNumAtoms()} atoms, "
              f"{sum(b.GetBondTypeAsDouble() > 1 for b in mol.GetBonds())} "
              f"multiple bonds)", file=log)
    except Exception as e:
        print(f"  template assignment FAILED: {type(e).__name__}: {e}",
              file=log)
    # show the local valence environment of every N atom for diagnosis
    for a in pdbmol.GetAtoms():
        if a.GetSymbol() == "N":
            nbrs = [(n.GetSymbol(), str(pdbmol.GetBondBetweenAtoms(
                a.GetIdx(), n.GetIdx()).GetBondTypeAsDouble()))
                    for n in a.GetNeighbors()]
            print(f"  N atom {a.GetProp('_TriposAtomName') if a.HasProp('_TriposAtomName') else a.GetIdx()}"
                  f" raw-PDB bond order sum {a.GetDegree()} neighbors {nbrs}",
                  file=log)


def main():
    pdb_dir = sys.argv[1]
    out_log = sys.argv[2]
    smi_dir = "/home/z/my-project/work/f6_ligsmiles"
    with open(out_log, "w") as log:
        print("=== 2AEB (human arginase I + ABH) preparation replay ===",
              file=log)
        try_prepare(os.path.join(pdb_dir, "2AEB.pdb"), smi_dir, "ABH",
                    "A", "300", log)
        print("\n=== 7EUN (ABH, the substitute actually used) ===",
              file=log)
        try_prepare(os.path.join(pdb_dir, "7EUN.pdb"), smi_dir, "ABH",
                    "B", "405", log)
    print(open(out_log).read())


if __name__ == "__main__":
    main()
