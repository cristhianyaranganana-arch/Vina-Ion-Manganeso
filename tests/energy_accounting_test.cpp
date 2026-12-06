/*

  Vina-Ion-Metal - energy accounting regression test (v1.1 correction)

  Regression guard for the final-score metal cancellation bug:

  VinaMetal/Vina-Ion-Metal 1.0 evaluated the FULL metal term in BOTH
  cache/non_cache::eval() (all_grids) and ::eval_intra() (flex_grids), so

      lig_grids = all_grids - flex_grids

  cancelled the ligand-metal coordination energy, and the same full term
  leaked into the unbound reference (eval_intramolecular -> eval_intra).
  The final reported affinity therefore contained NO metal contribution,
  while the search/optimizer was still driven by it.

  This test pins the corrected identities (docs/ENERGY_ACCOUNTING.md):

    (A) lig_grids (eval - eval_intra) carries the LIGAND metal contribution
        = metal(ALL donors) - metal(FLEX donors), i.e. the change of the
        metal-site energy when the ligand binds;
    (B) the unbound reference carries only the receptor-side metal energy
        metal(FLEX donors) - no ligand-metal term;
    (C) the final score identity  total = inter + intra - unbound  then
        contains the ligand metal contribution exactly once.

  Fixtures:
    1) Mn2+ receptor + two acetate-like ligand donors at ideal Mn-O distance
       (no flexible residues - the common GlfT2/B4GalT1 rigid setup);
    2) same receptor + one flexible His side chain (flex PDBQT) so the
       flex_grids path is non-trivial and the FLEX donor subset is exercised.

*/

#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <string>
#include <vector>
#include <cstdlib>
#include "model.h"
#include "parse_pdbqt.h"
#include "precalculate.h"
#include "non_cache.h"
#include "cache.h"
#include "scoring_function.h"
#include "metal_scoring.h"
#include "metal_parameters.h"
#include "conf.h"

// Mn2+ ion at the origin + a distant carbon so the receptor is not empty
static const char* RECEPTOR_MN =
"ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn\n"
"ATOM      2  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n";

// rigid-receptor donors that fill part of the Mn sphere: Asp-like carboxylate O
// and a water O (typed OA), plus a His N typed plain "N" (N_P in XS - the
// residue-chemistry rule must still count it as an imidazole donor).
static const char* RECEPTOR_MN_RICH =
"ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn\n"
"ATOM      2  OD1 ASP A  10       2.150   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      3  CG  ASP A  10       3.000   0.900   0.000  1.00  0.00     0.300 C\n"
"ATOM      4  O   HOH A  20       0.000   2.100   0.000  1.00  0.00    -0.400 OA\n"
"ATOM      5  NE2 HIS A  30       0.000   0.000  -2.200  1.00  0.00    -0.300 N\n"
"ATOM      6  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n";

// root-only ligand with two O donors placed at the ideal Mn-O distance (2.15 A)
static const char* LIGAND_TWO_DONORS =
"ROOT\n"
"ATOM      1  O   ACA A   1       2.150   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   ACA A   1       2.700   1.300   0.200  1.00  0.00     0.300 C\n"
"ATOM      3  O   ACB A   1      -0.356   2.019   0.300  1.00  0.00    -0.500 OA\n"
"ATOM      4  C   ACB A   1       0.844   2.419   0.000  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// flexible His side chain (PDBQT flex format, AutoDock convention:
// BEGIN_RES ... ROOT ... ENDROOT ... BRANCH ... movable atoms ... ENDBRANCH
// ... END_RES) whose movable NE2 sits in the Mn sphere
static const char* FLEX_HIS =
"BEGIN_RES HIS A 50\n"
"ROOT\n"
"ATOM      1  N   HIS A  50       5.000   3.000   3.000  1.00  0.00    -0.300 N\n"
"ATOM      2  CA  HIS A  50       5.100   2.000   2.300  1.00  0.00     0.100 C\n"
"ENDROOT\n"
"BRANCH   2   3\n"
"ATOM      3  CB  HIS A  50       4.000   1.200   1.600  1.00  0.00     0.000 C\n"
"ATOM      4  CG  HIS A  50       3.200   0.300   1.000  1.00  0.00     0.000 A\n"
"ATOM      5  NE2 HIS A  50       2.150   0.000   0.400  1.00  0.00    -0.300 NA\n"
"ATOM      6  CD2 HIS A  50       1.100   0.200   0.100  1.00  0.00     0.000 A\n"
"ENDBRANCH   2   3\n"
"END_RES\n";

static std::string write_temp_pdbqt(const char* content, const char* tag) {
    static int counter = 0;
    std::string path = std::string("/tmp/vim_acct_") + tag + char('0' + counter++) + ".pdbqt";
    std::ofstream out(path.c_str());
    out << content;
    out.close();
    return path;
}

struct ctx {
    ScoringFunction* sf;
    precalculate* p_type;
    precalculate_byatom* p_byatom;
    ctx(const model& m) : sf(NULL), p_type(NULL), p_byatom(NULL) {
        flv w;
        w.push_back(-0.035579); w.push_back(-0.005156); w.push_back(0.840245);
        w.push_back(-0.035069); w.push_back(-0.587439); w.push_back(50.0);
        w.push_back(0.05846);
        sf = new ScoringFunction(SF_VINA, w);
        p_type = new precalculate(*sf);
        p_byatom = new precalculate_byatom(*sf, m);
    }
    ~ctx() { delete p_byatom; delete p_type; delete sf; }
};

static int failures = 0;

static void check(const std::string& label, fl value, fl expected, fl tol) {
    const fl err = std::fabs(value - expected);
    const bool ok = err <= tol;
    std::cout << std::setw(58) << std::left << label
              << " value " << std::setw(12) << std::setprecision(6) << value
              << " expected " << std::setw(12) << std::setprecision(6) << expected
              << " err " << std::setw(12) << std::setprecision(2) << err
              << (ok ? "  ok" : "  FAIL") << "\n";
    if (!ok) ++failures;
}

static void run_case(const char* receptor_str, bool with_flex, const char* label) {
    std::cout << "\n[" << label << "]\n";
    atom_type::t atype = atom_type::XS;
    std::string rec_path = write_temp_pdbqt(receptor_str, "rec");
    std::string lig_path = write_temp_pdbqt(LIGAND_TWO_DONORS, "lig");
    std::string flex_path = with_flex ? write_temp_pdbqt(FLEX_HIS, "flex") : std::string();

    model m = parse_receptor_pdbqt(rec_path, flex_path, atype);
    m.append(parse_ligand_pdbqt_from_file(lig_path, atype));

    metal_parameters params;
    metal_scoring ms(&params, 1.2, 0.5, 1.0, false); // default weights
    ms.prepare(m);

    ctx c(m);
    grid_dims gd;
    VINA_FOR_IN(i, gd) { gd[i].begin = -30; gd[i].end = 30; gd[i].n_voxels = 120; }

    non_cache nc_with(m, gd, c.p_type, 1e6);
    nc_with.set_metal_scoring(&ms);
    non_cache nc_without(m, gd, c.p_type, 1e6); // no metal scoring: pure Vina

    const vec authentic_v(1000, 1000, 1000);

    // ---- quantities of the Vina::score decomposition ----
    const fl all_with    = nc_with.eval(m, authentic_v[1]);
    const fl all_without = nc_without.eval(m, authentic_v[1]);
    const fl flex_with    = nc_with.eval_intra(m, authentic_v[1]);
    const fl flex_without = nc_without.eval_intra(m, authentic_v[1]);

    const fl lig_grids_with    = all_with - flex_with;     // (1) ligand - receptor
    const fl lig_grids_without = all_without - flex_without;

    const fl metal_all  = ms.eval(m, NULL, metal_scoring::ALL_DONORS);
    const fl metal_flex = ms.eval(m, NULL, metal_scoring::FLEX_DONORS);
    const fl metal_ligand = metal_all - metal_flex;

    // ---- unbound reference ----
    const fl unbound_with    = m.eval_intramolecular(*c.p_byatom, nc_with, authentic_v);
    const fl unbound_without = m.eval_intramolecular(*c.p_byatom, nc_without, authentic_v);

    // ---- final score identity ----
    const fl inter = lig_grids_with + m.eval_inter(*c.p_byatom, authentic_v);
    const fl intra = flex_with + m.evalo(*c.p_byatom, authentic_v) + m.evali(*c.p_byatom, authentic_v);
    const fl total = inter + intra - unbound_with;
    // conventional-only counterpart (metal scoring disabled everywhere)
    const fl inter0 = lig_grids_without + m.eval_inter(*c.p_byatom, authentic_v);
    const fl intra0 = flex_without + m.evalo(*c.p_byatom, authentic_v) + m.evali(*c.p_byatom, authentic_v);
    const fl total0 = inter0 + intra0 - unbound_without;

    // ---- conventional metal-donor pair energies that the metal scoring
    // REPLACES (excluded from the standard tables when active: no double
    // counting). Computed with the same precalculated tables non_cache uses.
    fl conv_metal_pairs_lig = 0;   // ligand donors x metal ions
    fl conv_metal_pairs_flex = 0;  // flex donors x metal ions
    {
        VINA_FOR(j, m.num_grid_atoms()) {
            const atom& b = m.get_atom(atom_index(j, true));
            if (!ms.is_metal_ion(b)) continue;
            const vec& bc = m.atom_coords(atom_index(j, true));
            VINA_FOR(i, m.num_movable_atoms()) {
                const atom_base& a = m.movable_atom(i);
                if (!metal_scoring::is_coordination_donor_type(a.xs)) continue;
                vec diff; diff = m.movable_coords(i) - bc;
                const fl r2 = sqr(diff);
                if (r2 >= c.p_type->cutoff_sqr()) continue;
                const sz tpi = get_type_pair_index(atom_type::XS, a, b);
                const fl e = c.p_type->eval_fast(tpi, r2);
                if (m.is_atom_in_ligand(i)) conv_metal_pairs_lig += e;
                else conv_metal_pairs_flex += e;
            }
        }
    }

    // (A) lig_grids carries the ligand metal contribution REPLACING the
    // conventional ligand-metal pair energies (no double counting). Tolerance
    // 1e-2: the per-atom curl of repulsive contacts (curl.h, v=authentic)
    // rescales slightly when the metal pairs leave the per-atom sum - a
    // bounded artifact of Vina's per-atom curl, not an accounting error.
    check("lig_grids: replaced pairs + metal_ligand (A)",
          (lig_grids_with - lig_grids_without) + conv_metal_pairs_lig, metal_ligand, 1e-2);
    // (B) unbound carries only the receptor-side metal energy (flex donors),
    // replacing the conventional flex-metal pairs
    check("unbound: replaced pairs + metal_flex (B)",
          (unbound_with - unbound_without) + conv_metal_pairs_flex, metal_flex, 1e-4);
    // leak guard: the unbound must NOT carry the full bound-state metal term
    // (metal_all) - that leak is exactly the 1.0 cancellation bug
    {
        const fl unbound_metal = (unbound_with - unbound_without) + conv_metal_pairs_flex;
        const fl leak = std::fabs(unbound_metal - metal_all);
        const bool leak_ok = (std::fabs(metal_ligand) < 1e-3) || (leak > 0.5 * std::fabs(metal_ligand));
        std::cout << std::setw(58) << std::left << "unbound does not contain metal(ALL) (leak guard)"
                  << " |unbound-metal_all| " << std::setprecision(6) << leak
                  << " (needs > " << 0.5 * std::fabs(metal_ligand) << ")"
                  << (leak_ok ? "  ok" : "  FAIL") << "\n";
        if (!leak_ok) ++failures;
    }
    // (C) the final score contains the ligand metal contribution exactly
    // once, replacing the conventional ligand-metal pairs (same 1e-2 curl
    // tolerance as (A))
    check("total: replaced pairs + metal_ligand (C)",
          (total - total0) + conv_metal_pairs_lig, metal_ligand, 1e-2);

    std::cout << "    [reported] metal(ALL)=" << metal_all << " metal(FLEX)=" << metal_flex
              << " ligand contribution=" << metal_ligand << "\n";
}

int main() {
    // Case 1: rigid receptor only (GlfT2-style rigid setup)
    run_case(RECEPTOR_MN, false, "rigid Mn receptor, 2 ligand donors");
    // Case 2: rigid receptor with rigid protein/water/His donors in the sphere
    // (complete coordination sphere: carboxylate + water + imidazole-N typed N_P)
    run_case(RECEPTOR_MN_RICH, false, "complete rigid sphere (Asp/HOH/His-N_P)");
    // Case 3: with a flexible His side chain coordinating (FLEX donor subset)
    run_case(RECEPTOR_MN, true, "rigid Mn receptor + flex His");

    std::cout << "\n==== " << (failures == 0 ? "ENERGY ACCOUNTING: PASS"
                                             : "ENERGY ACCOUNTING: FAIL")
              << " (" << failures << " failures) ====\n";
    return failures == 0 ? 0 : 1;
}
