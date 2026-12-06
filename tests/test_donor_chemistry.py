#!/usr/bin/env python3
"""Ligand donor chemistry via the Meeko REMARK SMILES graph (F4 / defect D5).

Runs the actual binary on the donor_chem_* fixtures (generated with REAL
Meeko output by tests/gen_donor_chemistry_fixture.py) and verifies:

  1. the REMARK SMILES / REMARK SMILES IDX records are recovered (the JSON
     ligand_chemistry node reports the SMILES and the active graph);
  2. the SMILES<->PDBQT atom mapping is consistent (every donor class comes
     from the atom it maps to);
  3. the chemical classification matches the molecular graph: acetate ->
     carboxylate_O (both COO oxygens), phenol -> hydroxyl_O, phenyl
     phosphate -> phosphate_O (all three O), imidazole -> imidazole_N;
  4. the pair interaction energy uses the CLASS target distance: the JSON
     pair_vdw matches an independent reimplementation of the AD4 12-6 pair
     potential to <1e-9, with d_class when the profile sets it and the
     element-level d_O otherwise (the potential minimum moves with the class);
  5. the fallback works without REMARK SMILES (hand-made PDBQT): classes fall
     back to other_O (element level) and the class distances are NOT used;
  6. molecules without any chemistry information keep a defined, safe
     behavior: a CORRUPTED REMARK SMILES IDX mapping (element mismatch)
     degrades to the element-level fallback WITH a warning instead of
     producing a wrong class;
  7. flexible side chains classify through their PDBQT records (flexible Asp
     OD1/OD2 -> carboxylate_O, source flex_record), same chemistry as the
     rigid residue donors.

Usage: tests/test_donor_chemistry.py <vina-binary> <repo-root>
"""

import json
import math
import os
import shutil
import subprocess
import sys
import tempfile

W_VDW = 1.2                    # default metal vdw weight (heuristic, docs/USAGE.md)
EPS_MN = 0.875                 # AD4.1_bound.dat, atom_kind_data "Mn"
EPS_OA = 0.200                 # AD4.1_bound.dat, atom_kind_data "OA"
EPS_NA = 0.160                 # AD4.1_bound.dat, atom_kind_data "NA"
D_O = 2.15                      # Mn element-level O distance (Harding)
D_N = 2.20                      # Mn element-level N distance (Harding)
D_CLASS = {                     # tests/data/donor_chem_profile.json
    "carboxylate_O": 1.80,
    "hydroxyl_O": 1.80,
    "phosphate_O": 1.80,
    "imidazole_N": 1.90,
}


def pair_energy(r, d0, epsij):
    x6 = (d0 / r) ** 6
    x12 = x6 * x6
    return min(epsij * (x12 - 2.0 * x6), 100000.0)


def ligand_donor_distances(ligand_path):
    """Distances of the ligand donor atoms to the receptor Mn fixture (Mn at
    the origin), with their AD types. Donor AD types (atom_typing):
    OA/NA plus the polar N (N, NS) and S (S, SA) donors."""
    rs = []
    for ln in open(ligand_path):
        if ln.startswith(("ATOM", "HETATM")):
            ad = ln[77:79].strip()
            if ad in ("OA", "NA", "N", "NS", "S", "SA"):
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                rs.append((math.sqrt(x * x + y * y + z * z), ad))
    return rs


def expected_pair_vdw(ligand_path, d0_by_class=None):
    """Weighted pair energy with the element-level or per-class distances."""
    total = 0.0
    for r, ad in ligand_donor_distances(ligand_path):
        epsii = EPS_OA if ad in ("OA", "SA", "S") else EPS_NA
        epsij = math.sqrt(EPS_MN * epsii)
        if d0_by_class is None:
            d0 = D_O if ad in ("OA", "SA", "S") else D_N
        else:
            d0 = d0_by_class
        total += pair_energy(r, d0, epsij)
    return W_VDW * total


def expected_pair_vdw_imidazole(ligand_path):
    """1.1.7-i (§3.1): the imidazole fixture maps BOTH ring N's. The
    PYRIDINE-like N (donor_class imidazole_N, chemistry-admitted) uses the
    class target d_imidazole_N. The PYRROLIC [nH] is other_N (chemistry
    does NOT admit it), but its PDBQT AD type N maps to XS N_A (acceptor),
    so the HISTORICAL XS path still admits it at the ELEMENT level d_N -
    exactly what policy §3.4.1 defines ("XS decides" when chemistry does
    not admit). What changed vs 1.1.7-dev: the pyrrolic no longer receives
    imidazole_N/d_imidazole_N (verified: class other_N); its contribution
    is the plain element-level pair.
    donor_chem_imidazole.pdbqt (SMILES c1c[nH]cn1): serial 2 N (NA) =
    pyridinic (smi 4), serial 5 N (N) = pyrrolic (smi 2)."""
    total = 0.0
    for ln in open(ligand_path):
        if ln.startswith(("ATOM", "HETATM")):
            ad = ln[77:79].strip()
            x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
            r = math.sqrt(x * x + y * y + z * z)
            if ad == "NA":
                # pyridine-like: class target from the profile
                epsij = math.sqrt(EPS_MN * EPS_NA)
                total += pair_energy(r, D_CLASS["imidazole_N"], epsij)
            elif ad == "N":
                # pyrrolic [nH]: other_N (chemistry) but XS N_A admits it
                # at the element level d_N (policy §3.4.1)
                epsij = math.sqrt(EPS_MN * EPS_NA)
                total += pair_energy(r, D_N, epsij)
    return W_VDW * total


def run(vina, receptor, ligand, extra=()):
    cmd = [vina,
           "--receptor", receptor,
           "--ligand", ligand,
           "--metals", "auto",
           "--score_only",
           "--center_x", "0", "--center_y", "0", "--center_z", "0",
           "--size_x", "14", "--size_y", "14", "--size_z", "14"] + list(extra)
    return subprocess.run(cmd, capture_output=True, text=True, timeout=300)


def score_with_profile(vina, root, ligand, tmp, extra=(), profile=None):
    """Runs score_only + write_profile; returns (json, stdout, stderr)."""
    prefix = os.path.join(tmp, "prof")
    args = ["--write_profile", prefix]
    if profile:
        args += ["--metal_profile", profile]
    r = run(vina, os.path.join(root, "tests", "data", "donor_chem_receptor.pdbqt"),
            ligand, extra + tuple(args))
    if r.returncode != 0:
        raise AssertionError(f"vina failed:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    with open(prefix + ".json") as f:
        return json.load(f), r.stdout, r.stderr


def movable_donors(doc):
    return doc["metal_sites"][0]["movable_donors"]


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)
    print(f"  ok: {msg}")


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        return 2
    vina, root = sys.argv[1], sys.argv[2]
    data = os.path.join(root, "tests", "data")
    profile = os.path.join(data, "donor_chem_profile.json")
    receptor = os.path.join(data, "donor_chem_receptor.pdbqt")
    tmp = tempfile.mkdtemp(prefix="donor_chem_")
    try:
        # ---- (1)/(2)/(3)/(4) acetate: SMILES graph + class distances ----
        lig = os.path.join(data, "donor_chem_acetate.pdbqt")
        doc, out, _ = score_with_profile(vina, root, lig, tmp, profile=profile)
        lchem = doc["ligand_chemistry"][0]
        check(lchem["records_found"] == "true", "REMARK SMILES record recovered (acetate)")
        check(lchem["graph_active_for_donor_classification"] == "true",
              "SMILES graph active for the donor classification")
        check(lchem["smiles"] == "CC(=O)[O-]", f"SMILES string recovered: {lchem['smiles']}")
        donors = movable_donors(doc)
        check(len(donors) == 2, f"both acetate O donors present ({len(donors)})")
        check(all(d["donor_class"] == "carboxylate_O" for d in donors),
              "both COO oxygens classified carboxylate_O from the graph")
        check(all(d["donor_class_source"] == "smiles_graph" for d in donors),
              "donor class source = smiles_graph")
        check(any(abs(float(d["distance_A"]) - 2.0) < 0.002 for d in donors),
              "the mapped donor sits at the 2.0 A fixture distance")
        # (4) the pair energy uses d_carboxylate_O
        e_class = float(doc["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp_class = expected_pair_vdw(lig, D_CLASS["carboxylate_O"])
        check(abs(e_class - exp_class) < 1e-9,
              f"pair_vdw uses d_carboxylate_O: {e_class:.9f} == {exp_class:.9f}")
        doc_np, _, _ = score_with_profile(vina, root, lig, tmp)
        e_elem = float(doc_np["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp_elem = expected_pair_vdw(lig)
        check(abs(e_elem - exp_elem) < 1e-9,
              f"pair_vdw without profile uses d_O: {e_elem:.9f} == {exp_elem:.9f}")
        check(e_class != e_elem, "the class distance actually changes the energy")
        # the difference enters the affinity exactly once
        aff_c = float(doc["poses"][0]["affinity_kcal_mol"])
        aff_e = float(doc_np["poses"][0]["affinity_kcal_mol"])
        check(abs((aff_c - aff_e) - (e_class - e_elem)) < 1e-6,
              "affinity moves exactly by the class-distance energy change")
        check(all(d["donor_class"] == "carboxylate_O"
                  for d in movable_donors(doc_np)),
              "classification is independent of the profile")

        # ---- phenol: hydroxyl class + d_hydroxyl_O ----
        lig = os.path.join(data, "donor_chem_phenol.pdbqt")
        doc, _, _ = score_with_profile(vina, root, lig, tmp, profile=profile)
        donors = movable_donors(doc)
        check(len(donors) == 1 and donors[0]["donor_class"] == "hydroxyl_O"
              and donors[0]["donor_class_source"] == "smiles_graph",
              "phenol O classified hydroxyl_O from the graph")
        e = float(doc["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp = expected_pair_vdw(lig, D_CLASS["hydroxyl_O"])
        check(abs(e - exp) < 1e-9, f"pair_vdw uses d_hydroxyl_O: {e:.9f} == {exp:.9f}")

        # ---- phenyl phosphate: the O donors are phosphate_O ----
        # (the JSON movable_donors lists donors inside the coordination shell
        # (3.1 A): the placed O; the other two O's sit at 3.5 A - outside the
        # shell but inside the 8 A pair cutoff, so their class is verified
        # through the pair energy below)
        lig = os.path.join(data, "donor_chem_phosphate.pdbqt")
        doc, _, _ = score_with_profile(vina, root, lig, tmp, profile=profile)
        donors = movable_donors(doc)
        check(len(donors) == 1 and donors[0]["donor_class"] == "phosphate_O"
              and donors[0]["donor_class_source"] == "smiles_graph",
              "the in-shell phosphate O classified phosphate_O from the graph")
        e = float(doc["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp = expected_pair_vdw(lig, D_CLASS["phosphate_O"])
        check(abs(e - exp) < 1e-9,
              f"pair_vdw uses d_phosphate_O for ALL O's: {e:.9f} == {exp:.9f}")

        # ---- imidazole: ONLY the pyridine-like N is an imidazole_N donor ----
        # 1.1.7-i (plan maestro V2 §3.1, §14.1 - expectativas corregidas):
        # el fixture SMILES c1cnc[nH]cn1... el real es c1cnc[nH]c1 - el N
        # escrita 'n' (sin H, neutra, par libre) es imidazole_N donante; el
        # [nH] pirrólico usa su par en el sexteto aromático -> other_N, NO
        # dona directo. Hasta 1.1.7-dev el test exigía que AMBOS donaran
        # (codificaba el defecto 3.1); la energía debe usar d_imidazole_N
        # SOLO para el N piridínico y d_N elemental para el pirrólico si
        # el XS lo admite (NA -> sí); el par pirrólico contribuye al
        # término con el nivel elemental (NA XS-donante) pero NO con la
        # clase imidazole_N.
        lig = os.path.join(data, "donor_chem_imidazole.pdbqt")
        doc, _, _ = score_with_profile(vina, root, lig, tmp, profile=profile)
        donors = movable_donors(doc)
        classes = sorted(d["donor_class"] for d in donors)
        imid_n = [d for d in donors if d["donor_class"] == "imidazole_N"]
        pyrr_n = [d for d in donors if d["donor_class"] == "other_N"]
        check(len(imid_n) == 1,
              f"exactly ONE pyridine-like imidazole N classified imidazole_N "
              f"(got {classes})")
        check(all(d["donor_class_source"] == "smiles_graph" for d in imid_n),
              "the imidazole_N donor is classified from the graph")
        # the pyrrolic [nH]: either excluded (XS N_P) or other_N - NEVER
        # imidazole_N
        check(all(d["donor_class"] != "imidazole_N" for d in donors
                  if d is not imid_n[0] if donors and imid_n),
              "the pyrrolic [nH] N is never classified imidazole_N")
        # the pair energy uses d_imidazole_N for the pyridinic N; the
        # pyrrolic (NA, XS-admitted) enters at element level d_N
        e = float(doc["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp = expected_pair_vdw_imidazole(lig)
        check(abs(e - exp) < 1e-9, f"pair_vdw (pyridinic d_class + pyrrolic excluded): {e:.9f} == {exp:.9f}")

        # ---- (5) fallback without REMARK SMILES (hand-made PDBQT) ----
        lig = os.path.join(data, "donor_chem_acetate_nosmiles.pdbqt")
        doc, _, _ = score_with_profile(vina, root, lig, tmp, profile=profile)
        lchem = doc["ligand_chemistry"][0]
        check(lchem["records_found"] == "false",
              "no REMARK SMILES records: records_found=false")
        check(lchem["graph_active_for_donor_classification"] == "false",
              "graph inactive without records")
        donors = movable_donors(doc)
        check(all(d["donor_class"] == "other_O" for d in donors)
              and all(d["donor_class_source"] == "fallback_element" for d in donors),
              "no records: donors fall back to other_O (element level)")
        e = float(doc["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp = expected_pair_vdw(lig)   # d_O, NOT d_carboxylate_O
        check(abs(e - exp) < 1e-9,
              f"fallback uses d_O (class distance ignored): {e:.9f} == {exp:.9f}")
        ligp = os.path.join(data, "donor_chem_phenol.pdbqt")
        lig_nos = os.path.join(data, "donor_chem_phenol_nosmiles.pdbqt")
        doc_a, _, _ = score_with_profile(vina, root, lig_nos, tmp, profile=profile)
        doc_b, _, _ = score_with_profile(vina, root, lig_nos, tmp)
        e_a = float(doc_a["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        e_b = float(doc_b["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        check(abs(e_a - e_b) < 1e-12,
              "fallback energy is independent of the class-distance profile")

        # ---- (6) corrupted mapping: safe degradation, never a wrong class ----
        bad = os.path.join(tmp, "donor_chem_acetate_badmap.pdbqt")
        with open(os.path.join(data, "donor_chem_acetate.pdbqt")) as f:
            text = f.read()
        # serial 1 (a carbon) mapped to SMILES atom 3 (an oxygen): element
        # mismatch -> the graph must be rejected with a warning
        text = text.replace("REMARK SMILES IDX 1 1 2 2 3 3 4 4",
                           "REMARK SMILES IDX 3 1 2 2 1 3 4 4")
        with open(bad, "w") as f:
            f.write(text)
        doc, _, err = score_with_profile(vina, root, bad, tmp, profile=profile)
        check("WARNING" in err and "falls back" in err,
              "corrupted mapping warns on stderr")
        donors = movable_donors(doc)
        check(all(d["donor_class"] == "other_O" and
                  d["donor_class_source"] == "fallback_element" for d in donors),
              "corrupted mapping degrades to the element fallback (no wrong class)")
        e = float(doc["metal_sites"][0]["energies"]["pair_vdw_kcal_mol"])
        exp = expected_pair_vdw(bad)
        check(abs(e - exp) < 1e-9, "corrupted mapping: energy at element level")

        # ---- (7) flexible side chains classify through their records ----
        flex = os.path.join(data, "donor_chem_flex_asp.pdbqt")
        doc, _, _ = score_with_profile(vina, root, ligp, tmp,
                                       extra=("--flex", flex), profile=profile)
        donors = movable_donors(doc)
        flex_d = [d for d in donors if d["origin"] == "flex"]
        lig_d = [d for d in donors if d["origin"] == "ligand"]
        check(len(flex_d) == 2 and all(d["donor_class"] == "carboxylate_O"
                                       for d in flex_d),
              "flexible Asp OD1/OD2 classified carboxylate_O")
        check(all(d["donor_class_source"] == "flex_record" for d in flex_d),
              "flex donor class source = flex_record (residue chemistry)")
        check(all(d["residue"] == "ASP" for d in flex_d),
              "flex donors carry their residue identity")
        check(len(lig_d) == 1 and lig_d[0]["donor_class"] == "hydroxyl_O"
              and lig_d[0]["donor_class_source"] == "smiles_graph",
              "ligand and flex donors classify through their own sources")
        print("DONOR CHEMISTRY: PASS")
        return 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
