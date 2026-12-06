#!/usr/bin/env python3
"""F6 benchmark: prepare the 13 redocking systems.

For each PDB entry:
  - receptor PDBQT: scripts/prepare_receptor.py --backend meeko
    --waters coordinating --het auto, fed the entry PDB with the docking
    ligand's HETATM records removed (the crystallographic ligand is the
    redocking target, everything else near the metal is kept by policy).
  - ligand PDBQT: the crystallographic ligand pose, bond orders assigned
    from the official RCSB CCD SMILES (RDKit AssignBondOrdersFromTemplate),
    prepared with Meeko (REMARK SMILES records present -> graph chemistry).
  - reference SDF: the same pose (RMSD reference for the metrics).
  - system manifest: box center/size (ligand extent + 8 A margin, min 22.5),
    crystal contact donors (PDB-parsed Mn-donor distances <= 3.2 A) and
    metadata for the metric suite.

Usage: python3 f6_prepare_systems.py <pdb-dir> <out-dir>
"""
import json
import os
import subprocess
import sys

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy

REPO = os.environ.get('VIM_REPO', '/home/z/my-project/work/Vina-Ion-Metal-main')

# system table (benchmark design doc F6_CALIBRACION.md section 2)
SYSTEMS = [
    # pdb, ligand_ccd, ligand_chain, ligand_resi
    ("6GX2", "UDP", "A", "402"),
    ("8K07", "CIT", "A", "402"),
    ("6F4Q", "OGA", "A", "502"),
    ("5VKB", "AKG", "A", "402"),
    ("1S5N", "XYL", "A", "1001"),
    ("1NKI", "PPF", "A", "5001"),
    ("1LQP", "FCN", "A", "4002"),
    ("7EUN", "ABH", "B", "405"),
    ("3A7J", "ADP", "A", "500"),
    ("8A7J", "ZOL", "A", "506"),
    ("5EL9", "5DL", "A", "303"),
    ("4GMU", "GTP", "A", "701"),
    ("4FIY", "UDP", "A", "701"),
]

AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER "
         "THR TRP TYR VAL".split())


def parse_pdb(path):
    atoms = []  # (kind, name, resn, chain, resi, x, y, z, element)
    for line in open(path):
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append({
                "kind": line[:6].strip(),
                "name": line[12:16].strip(),
                "resn": line[17:20].strip(),
                "chain": line[21],
                "resi": line[22:26].strip(),
                "x": float(line[30:38]),
                "y": float(line[38:46]),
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
        serial_line = lines[-1] if lines else None
        if serial_line:
            serial += 1
    return "\n".join(lines) + "\nTER\nEND\n", [a for a in atoms
        if a["kind"] == "HETATM" and a["resn"] == ccd and a["chain"] == chain
        and a["resi"] == resi]


def receptor_pdb_text(path, ccd, chain, resi):
    """Entry PDB without the docking ligand records (keep header/END)."""
    out = []
    for line in open(path):
        if line.startswith("HETATM"):
            if line[17:20].strip() == ccd and line[21] == chain \
                    and line[22:26].strip() == resi:
                continue
            out.append(line)
        else:
            out.append(line)
    return "".join(out)


def smiles_for(ccd):
    f = os.environ.get("F6_LIGSMILES_DIR", "/tmp/f6_ligsmiles") + "/%s.json" % ccd
    if os.path.exists(f):
        d = json.load(open(f))
        items = d.get("pdbx_chem_comp_descriptor") or []
        if isinstance(items, dict):
            items = items.get("SMILES", [])
        for item in items:
            if item.get("program") in ("ACDLabs", "OpenEye OEToolkits"):
                return item["descriptor"]
    return None


def crystal_contacts(atoms, ccd, chain, resi, cutoff=3.2):
    """(donor_atom_name, distance) of ligand atoms within cutoff of ANY MN."""
    mns = [a for a in atoms if a["resn"] == "MN" and a["name"] == "MN"]
    lig = [a for a in atoms if a["kind"] == "HETATM" and a["resn"] == ccd
           and a["chain"] == chain and a["resi"] == resi]
    out = []
    for l in lig:
        for m in mns:
            d = ((l["x"] - m["x"]) ** 2 + (l["y"] - m["y"]) ** 2
                 + (l["z"] - m["z"]) ** 2) ** 0.5
            if d <= cutoff:
                out.append((l["name"], round(d, 3)))
    return sorted(out, key=lambda t: t[1])


def meeko_pdbqt(mol):
    prep = MoleculePreparation()
    setups = prep(mol)
    if len(setups) != 1:
        raise RuntimeError("expected one meeko setup")
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError("meeko failed: %s" % err)
    return pdbqt


def main():
    pdb_dir, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    manifest = {}
    for pdb, ccd, chain, resi in SYSTEMS:
        tag = pdb
        print("=== %s (%s %s/%s) ===" % (pdb, ccd, chain, resi))
        path = os.path.join(pdb_dir, pdb + ".pdb")
        atoms = parse_pdb(path)
        smi = smiles_for(ccd)
        if not smi:
            print("  !! no SMILES for %s; skip" % ccd)
            continue

        # ---- ligand: crystal pose + template bond orders ----
        block, lig_atoms = ligand_pdb_block(atoms, ccd, chain, resi)
        pdbmol = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False)
        if pdbmol is None:
            print("  !! RDKit cannot parse the ligand PDB block")
            continue
        try:
            Chem.SanitizeMol(pdbmol)
        except Exception:
            pass
        templ = Chem.MolFromSmiles(smi)
        if templ is None:
            print("  !! cannot parse CCD SMILES", smi)
            continue
        try:
            mol = AllChem.AssignBondOrdersFromTemplate(templ, pdbmol)
        except Exception as e:
            print("  !! template assignment failed:", e)
            continue
        mol = Chem.AddHs(mol, addCoords=True)

        # reference SDF (crystal conformer, correct topology)
        ref_sdf = os.path.join(out_dir, tag + "_ref.sdf")
        w = Chem.SDWriter(ref_sdf)
        mol.SetProp("_Name", "%s_%s" % (pdb, ccd))
        w.write(mol)
        w.close()

        pdbqt = meeko_pdbqt(mol)
        # benchmark adaptation (7EUN / ABH boronate): Meeko emits the boron
        # with AutoDock type "B", which Vina has no atom type for. The
        # original campaign typed it B->C (documented in
        # docs/F6_CALIBRACION.md section 7 and WORKLOG); this step makes
        # that adaptation a reproducible part of the versioned pipeline.
        if "\nB \n" in pdbqt or " B \r" in pdbqt or pdbqt.endswith(" B \n") \
                or any(line[77:79].strip() == "B"
                       for line in pdbqt.splitlines()
                       if line.startswith(("ATOM", "HETATM"))):
            out_lines = []
            n_b = 0
            for line in pdbqt.splitlines():
                if line.startswith(("ATOM", "HETATM")) \
                        and line[77:79].strip() == "B":
                    n_b += 1
                    line = line[:77] + "C " + line[79:]
                out_lines.append(line)
            pdbqt = "\n".join(out_lines) + "\n"
            print("  !! %d boron atom(s) retyped B->C "
                  "(Vina has no B atom type; documented adaptation)" % n_b)
        lig_pdbqt = os.path.join(out_dir, tag + "_lig.pdbqt")
        with open(lig_pdbqt, "w") as f:
            f.write(pdbqt)

        # ---- receptor: entry PDB minus the ligand, project policy ----
        rec_pdb = os.path.join(out_dir, tag + "_rec.pdb")
        with open(rec_pdb, "w") as f:
            f.write(receptor_pdb_text(path, ccd, chain, resi))
        rec_pdbqt = os.path.join(out_dir, tag + "_rec.pdbqt")
        r = subprocess.run(
            ["python3", os.path.join(REPO, "scripts", "prepare_receptor.py"),
             "--pdb", rec_pdb, "--out", rec_pdbqt, "--backend", "simple",
             "--waters", "coordinating", "--het", "auto"],
            capture_output=True, text=True, timeout=600)
        if r.returncode != 0 or not os.path.exists(rec_pdbqt):
            print("  !! receptor prep failed:", r.stdout[-400:], r.stderr[-400:])
            continue

        # ---- box from the crystal pose ----
        xs = [a["x"] for a in lig_atoms]; ys = [a["y"] for a in lig_atoms]
        zs = [a["z"] for a in lig_atoms]
        cx, cy, cz = sum(xs) / len(xs), sum(ys) / len(ys), sum(zs) / len(zs)
        ex = max(xs) - min(xs); ey = max(ys) - min(ys); ez = max(zs) - min(zs)
        size = [max(22.5, ex + 8), max(22.5, ey + 8), max(22.5, ez + 8)]

        contacts = crystal_contacts(atoms, ccd, chain, resi)
        nmn = len(set((a["chain"], a["resi"]) for a in atoms
                      if a["resn"] == "MN" and a["name"] == "MN"))
        manifest[tag] = {
            "pdb": pdb, "ligand_ccd": ccd, "ligand_atoms": len(lig_atoms),
            "n_mn": nmn, "crystal_contacts_3.2A": contacts,
            "box_center": [round(cx, 3), round(cy, 3), round(cz, 3)],
            "box_size": [round(s, 3) for s in size],
            "receptor": tag + "_rec.pdbqt", "ligand": tag + "_lig.pdbqt",
            "reference": tag + "_ref.sdf",
            "receptor_prep_tail": r.stdout.strip().splitlines()[-6:],
        }
        print("  ligand %d heavy atoms | %d Mn | contacts<=3.2A: %s | box %s %s"
              % (len(lig_atoms), nmn, contacts[:4],
                 manifest[tag]["box_center"], manifest[tag]["box_size"]))
    with open(os.path.join(out_dir, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=1)
    print("prepared %d/%d systems" % (len(manifest), len(SYSTEMS)))


if __name__ == "__main__":
    main()
