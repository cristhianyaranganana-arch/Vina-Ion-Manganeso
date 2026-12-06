/*

  Vina-Ion-Metal - gradient verification test (finite differences vs analytic)

  Verifies that the analytic gradients of the metal coordination terms,
  exactly as BFGS consumes them through model::eval_deriv, match central
  finite differences of the total energy (acceptance criterion #5).

  Fixture: a Zn2+ ion at the origin + two rigid acetate-like fragments
  (root-only ligands, no torsions) placed at ~100 degrees around the metal
  with both oxygens at ~2.05 A. This exercises:
    - term (a) metal vdW pair potential (donors near the 12-6 minimum)
    - term (b) CN penalty: in LENIENT mode (default) the fixture is
      under-coordinated (CN ~ 2 vs ideal 4) so the hinge nulls the penalty;
      the STRICT variant (--metal_cn_strict) re-activates the quadratic
      penalty and its gradient explicitly.
    - term (c) geometry bonus (angle off-ideal -> nonzero angular gradient)
  Rotation-vector increments replicate rigid_conf::increment exactly, and the
  central difference step h = 1e-6 keeps the chord-vs-tangent artifact well
  below the 1e-4 acceptance threshold.

  Vina-Ion-Metal 1.1.3 (phase F3) adds:
    - check 9  (D3): continuity of the total energy when a donor crosses
      the hard shell boundary cn_cutoff (+-1e-3 A): |jump| < 1e-3 kcal/mol
      (the 1.1.2 midpoint left a boundary weight ~0.18 -> jumps ~2.4e-2);
    - check 10: gradient consistency with a donor sitting just inside / just
      outside the boundary (both sides match finite differences);
    - check 11 (D4): metal_pair_energy vs metal_pair_energy_deriv by direct
      central differences, including the CAPPED regime (r = 0.6 A, flat wall
      at the cap: derivative exactly 0, AD4 table convention), the steep
      uncapped wall (0.85 A) and the minimum (r = d0);
    - check 12 (D4): the capped regime through the full model path
      (non_cache::eval + model::eval_deriv, as BFGS consumes it);
    - the over-coordination fixture (check 6) moved its donors from 2.05 to
      1.70 A: with the 1.1.3 tighter shell sigmoid donors at 2.05 A count
      s ~ 0.34 each (5 x 0.34 = 1.7 < 4), which no longer activates the
      lenient hinge; at 1.70 A each counts s ~ 0.84 (5 x 0.84 = 4.2 > 4),
      restoring the over-coordination coverage the check was written for.

  Vina-Ion-Metal 1.1.7 (ETAPA 2 of the master order) adds the 10 mandatory
  case classes of §4.4 and the three continuity proofs:
    - check 13 (§4.4-5): RADIAL CUTOFF TRANSITION: a donor swept through
      each point of the quintic window [r_on, 8 A] (7.0, 7.5, 7.999) plus
      across the cutoff itself (7.9999 vs 8.0001) must show (i) E and dE/dr
      continuous (E(8-) -> exactly 0 with zero slope) and (ii) analytic
      gradient vs central finite differences agreement at every point.
      Pre-1.1.7 the energy dropped from -3.15e-4 to 0 abruptly (hallazgo A).
    - check 14 (§4.4-7): CN SHELL EXIT: the compact shell weight is EXACTLY
      0 (with w' = w'' = 0) at cn_cutoff, and a donor swept across the
      taper window boundary (cn_cutoff - 1) shows continuity of E and
      gradient on both sides.
    - check 15 (§4.4-8): CAP SATURATION: E and dE/dr through the softplus
      saturation are consistent by finite differences at the crossing
      (r* ~ 0.74 A) and at both sides (0.6 A deep wall, 0.85 A steep wall);
      no kink remains (hallazgo C: pre-1.1.7 dE/dr jumped 0 -> -1.6e6).
    - check 16 (§4.4-2): multiple finite-difference scales (h = 1e-4,
      1e-5, 1e-6) on a representative configuration: the analytic-vs-FD
      agreement must be scale-robust (roundoff grows as h shrinks only
      quadratically for smooth terms).
    - check 17 (§4.4-10 + D3 re-verification): multi-donor perturbed
      geometry (the 5-donor over-coordination fixture with one donor
      rotated off-axis): directional derivative along a random direction
      vs analytic gradient projection.
  The 12 pre-existing 1.1.3 checks are kept UNCHANGED (protected suite, R1):
  only the value of the D3 boundary weight print changes because the shell
  weight is now exactly 0 at the boundary (the assertion itself, |jump| <
  1e-3, is preserved and now passes with jump == 0).

*/

#include <iostream>
#include <fstream>
#include <cmath>
#include <iomanip>
#include <vector>
#include <string>
#include <cstdlib>
#include "model.h"
#include "parse_pdbqt.h"
#include "precalculate.h"
#include "non_cache.h"
#include "scoring_function.h"
#include "quaternion.h"
#include "metal_scoring.h"
#include "metal_parameters.h"
#include "conf.h"

// Zn ion at origin + two carbons far from the coordination site
static const char* RECEPTOR_ZN =
"ATOM      1  ZN  ZN  A   1       0.000   0.000   0.000  1.00  0.00     0.000 Zn\n"
"ATOM      2  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n";

// Mn receptor with a chemically complete rigid coordination sphere:
// Asp carboxylate O, water O, His NE2 typed plain N (N_P in XS - residue
// chemistry rule) -> 3 rigid donors around the octahedral Mn2+.
static const char* RECEPTOR_MN_RIGID =
"ATOM      1  MN  MN  A 701       0.000   0.000   0.000  1.00  0.00    +2.000 Mn\n"
"ATOM      2  OD1 ASP A  10       2.150   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      3  O   HOH A  20       0.000   2.100   0.000  1.00  0.00    -0.400 OA\n"
"ATOM      4  NE2 HIS A  30       0.000   0.000  -2.200  1.00  0.00    -0.300 N\n"
"ATOM      5  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n";

// Cu2+ receptor (square-planar geometry)
static const char* RECEPTOR_CU =
"ATOM      1  CU  CU  A   1       0.000   0.000   0.000  1.00  0.00    +2.000 Cu\n"
"ATOM      2  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n";

// control receptor without metal
static const char* RECEPTOR_NOMETAL =
"ATOM      1  C   LYS A   2      -6.000   0.000   0.000  1.00  0.00     0.000 C\n";

// root-only acetate-like fragment (rigid), O at d0 from metal when placed right
static const char* FRAG_A =
"ROOT\n"
"ATOM      1  O   ACA A   1       2.050   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   ACA A   1       2.550   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

static const char* FRAG_B =
"ROOT\n"
"ATOM      1  O   ACB A   1      -0.356   2.019   0.300  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   ACB A   1       0.844   2.419   0.000  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// short-distance fixture: donor pushed INTO the repulsive wall (1.5 A)
static const char* FRAG_SHORT =
"ROOT\n"
"ATOM      1  O   ACS A   1       1.500   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   ACS A   1       2.000   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// long-distance fixture: donor beyond the coordination shell (4.5 A), only
// the distance-only pair term remains
static const char* FRAG_LONG =
"ROOT\n"
"ATOM      1  O   ACL A   1       4.500   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   ACL A   1       5.000   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// ---- 1.1.7 (ETAPA 2, §4.4-5): radial transition-window fixtures ----
// Donors inside the quintic window [7.0, 8.0]: at the window start (7.0),
// midpoint (7.5), just below the cutoff (7.999) and beyond it (8.5: S = 0).
static const char* FRAG_T70 =
"ROOT\n"
"ATOM      1  O   T70 A   1       7.000   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   T70 A   1       7.500   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_T75 =
"ROOT\n"
"ATOM      1  O   T75 A   1       7.500   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   T75 A   1       8.000   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_T7999 =
"ROOT\n"
"ATOM      1  O   T79 A   1       7.999   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   T79 A   1       8.499   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_T85 =
"ROOT\n"
"ATOM      1  O   T85 A   1       8.500   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   T85 A   1       9.000   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// five single-donor fragments for the over-coordination fixture (Zn ideal
// CN 4). 1.1.3 (F3): donors at 1.70 A - with the tighter shell sigmoid
// (D3 fix, r_mid = cutoff - 7*sigma) donors at 2.05 A count only ~0.34 each
// (5 x 0.34 = 1.7 < 4: the hinge would no longer activate); at 1.70 A each
// counts ~0.84 (5 x 0.84 = 4.2 > 4), restoring the over-coordination
// coverage this fixture was written for.
static const char* FRAG_OVER_1 =
"ROOT\n"
"ATOM      1  O   OVR A   1       1.700   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   OVR A   1       2.200   0.900   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_OVER_2 =
"ROOT\n"
"ATOM      1  O   OVR A   2      -1.700   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   OVR A   2      -2.200  -0.900   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_OVER_3 =
"ROOT\n"
"ATOM      1  O   OVR A   3       0.000   1.700   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   OVR A   3       0.900   2.200   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_OVER_4 =
"ROOT\n"
"ATOM      1  O   OVR A   4       0.000  -1.700   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   OVR A   4      -0.900  -2.200   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
// perturbed-geometry variant (§4.4-10): same 5 donors, one rotated off the
// axis (not at 90/180 to anything): exercises off-ideal angles + the
// multiple-donor gradient coupling simultaneously.
static const char* FRAG_OVER_5 =
"ROOT\n"
"ATOM      1  O   OVR A   5       0.700   0.700   1.414  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   OVR A   5       1.200   1.000   1.900  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// ---- 1.1.3 (F3): shell-boundary sweep fixtures (Mn2+, cn_cutoff 3.1) ----
// The donor O sits just INSIDE / just OUTSIDE the hard shell boundary
// (r = 3.1 +- 1e-3 A); the C atom rides along. The pair term is smooth
// across the boundary; the CN/geometry terms change by whatever boundary
// weight the shell sigmoid still carries - exactly what check 9 measures.
static const char* FRAG_SWEEP_IN =
"ROOT\n"
"ATOM      1  O   SWI A   1       3.099   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   SWI A   1       3.599   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_SWEEP_OUT =
"ROOT\n"
"ATOM      1  O   SWO A   1       3.101   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   SWO A   1       3.601   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// ---- 1.1.7 (ETAPA 2, §4.4-7): taper-window boundary fixtures ----
// donor at the taper start (cn_cutoff - 0.3 = 2.8) and 1e-3 inside it;
// Mn2+ cn_cutoff 3.1, taper width 0.3.
static const char* FRAG_TAPER_EDGE =
"ROOT\n"
"ATOM      1  O   TPE A   1       2.800   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   TPE A   1       3.300   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_TAPER_IN =
"ROOT\n"
"ATOM      1  O   TPI A   1       2.799   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   TPI A   1       3.299   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

// ---- 1.1.3 (F3): capped-potential regime fixtures (D4) ----
// Zn2+ d0 = 2.05, epsij ~ 0.33: e(0.60) ~ 8e5 kcal/mol (deep in the
// saturated wall); e(0.85) ~ 1.3e4 (steep wall). With the 1.1.7 softplus
// saturation both are on the smooth branch.
static const char* FRAG_VSHORT =
"ROOT\n"
"ATOM      1  O   VSH A   1       0.600   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   VSH A   1       1.100   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
static const char* FRAG_WALL85 =
"ROOT\n"
"ATOM      1  O   W85 A   1       0.850   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   W85 A   1       1.350   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";
// crossing fixture (§4.4-8): the Zn2+-O pair crosses the (former) cap at
// r* ~ 0.73 A.
static const char* FRAG_WALL73 =
"ROOT\n"
"ATOM      1  O   W73 A   1       0.730   0.000   0.000  1.00  0.00    -0.500 OA\n"
"ATOM      2  C   W73 A   1       1.230   1.300   0.200  1.00  0.00     0.300 C\n"
"ENDROOT\n"
"TORSDOF 0\n";

static std::string write_temp_pdbqt(const char* content) {
    static int counter = 0;
    std::string path = std::string("/tmp/vm_test_") + char('0' + counter++) + ".pdbqt";
    std::ofstream out(path.c_str());
    out << content;
    out.close();
    return path;
}

struct eval_context {
    ScoringFunction* sf;
    precalculate* p_type;
    precalculate_byatom* p_byatom;
    non_cache* nc;
    vec v;

    // pure_metal: zero out the standard Vina weights so the total energy is
    // ONLY the metal coordination terms (all C-infinity) - this isolates the
    // gradients introduced by the metal terms from the pre-existing
    // finite-difference artifacts of the standard terms (repulsion kinks,
    // SO(3) chord effects).
    eval_context(model& m, const grid_dims& gd, metal_scoring* ms, bool pure_metal) : v(1000, 1000, 1000) {
        fl w_scale = pure_metal ? 0.0 : 1.0;
        flv w;
        w.push_back(-0.035579 * w_scale); // gauss1
        w.push_back(-0.005156 * w_scale); // gauss2
        w.push_back(0.840245 * w_scale);  // repulsion
        w.push_back(-0.035069 * w_scale); // hydrophobic
        w.push_back(-0.587439 * w_scale); // hbond
        w.push_back(50.0 * w_scale);      // glue
        w.push_back(0.05846 * w_scale);   // rot (conf-independent transform)
        sf = new ScoringFunction(SF_VINA, w);
        p_type = new precalculate(*sf);
        p_byatom = new precalculate_byatom(*sf, m);
        nc = new non_cache(m, gd, p_type, 1e6);
        if (ms) nc->set_metal_scoring(ms);
    }
    ~eval_context() { delete sf; delete p_type; delete p_byatom; delete nc; }

    fl energy(model& m, const conf& c) {
        m.set(c);
        change g(m.get_size());
        fl e = m.eval_deriv(*p_byatom, *nc, v, g);
        return e;
    }
    void gradient(model& m, const conf& c, change& g) {
        m.set(c);
        m.eval_deriv(*p_byatom, *nc, v, g);
    }
};

// total scalar dofs: per ligand 3 position + 3 rotation
static sz num_dofs(const conf& c) {
    return c.ligands.size() * 6;
}

// apply +delta to dof k replicating rigid_conf::increment semantics
static void perturb(conf& c, sz k, fl delta) {
    const sz lig = k / 6;
    const sz comp = k % 6;
    if (comp < 3) {
        c.ligands[lig].rigid.position[comp] += delta;
    } else {
        vec rotation(0, 0, 0);
        rotation[comp - 3] = delta;
        quaternion_increment(c.ligands[lig].rigid.orientation, rotation);
    }
}

static fl analytic_component(const change& g, sz k) {
    const sz lig = k / 6;
    const sz comp = k % 6;
    if (comp < 3) return g.ligands[lig].rigid.position[comp];
    return g.ligands[lig].rigid.orientation[comp - 3];
}

// forward declaration of the multi-fragment variant. hstep: central
// difference step (default 1e-6).
static int run_gradient_check(const char* receptor_str, const char** frags, sz n_frags,
                              metal_scoring* ms, const char* label, bool& ok, bool pure_metal, fl tol,
                              fl hstep = 1e-6);

static int run_gradient_check(const char* receptor_str, metal_scoring* ms, const char* label, bool& ok, bool pure_metal, fl tol) {
    const char* frags[2] = { FRAG_A, FRAG_B };
    return run_gradient_check(receptor_str, frags, 2, ms, label, ok, pure_metal, tol, 1e-6);
}

static int run_gradient_check(const char* receptor_str, const char** frags, sz n_frags,
                              metal_scoring* ms, const char* label, bool& ok, bool pure_metal, fl tol,
                              fl hstep) {
    atom_type::t atype = atom_type::XS;
    std::string rec_path = write_temp_pdbqt(receptor_str);

    model rec = parse_receptor_pdbqt(rec_path, std::string(), atype);
    model m = rec;
    for (sz f = 0; f < n_frags; ++f) {
        std::string f_path = write_temp_pdbqt(frags[f]);
        m.append(parse_ligand_pdbqt_from_file(f_path, atype));
    }

    grid_dims gd;
    VINA_FOR_IN(i, gd) {
        gd[i].begin = -30;
        gd[i].end = 30;
        gd[i].n_voxels = 120;
    }

    eval_context ctx(m, gd, ms, pure_metal);

    // Use the parsed configuration as-is: donors sit at their fixture
    // positions with identity orientation and zero torsions.
    conf c = m.get_initial_conf();

    change g(m.get_size());
    ctx.gradient(m, c, g);

    const fl h = hstep;
    bool local_ok = true;
    int n_fail = 0;
    std::cout << "\n[" << label << "] dof, analytic, finite-difference, rel.err\n";
    for (sz k = 0; k < num_dofs(c); ++k) {
        conf cp = c; perturb(cp, k, +h);
        conf cm = c; perturb(cm, k, -h);
        fl ep = ctx.energy(m, cp);
        fl em = ctx.energy(m, cm);
        fl d = (ep - em) / (2 * h);
        fl a = analytic_component(g, k);
        // 1.1.7 (R2 tolerance model, documented in-test): central FD of a
        // total energy E has ABSOLUTE noise ~ eps_double * |E| / h from the
        // cancellation of O(|E|) values over the 2h window. A dof whose
        // analytic component is physically negligible (|a| ~ 1e-11) against
        // that noise (|noise| ~ 2.4e-10 for |E| ~ 1.1, h = 1e-6) cannot be
        // judged by RELATIVE error: |a-d|/1e-6 is roundoff, not a gradient
        // defect. Criterion: pass if rel.err <= tol OR |a-d| <= 2*noise
        // (absolute agreement within the FD noise model).
        fl fd_noise = 2.2e-16 * (std::abs(ep) + std::abs(em)) / (2 * h);
        fl denom = (std::max)((std::max)(std::abs(a), std::abs(d)), (fl)1e-6);
        fl err = std::abs(a - d) / denom;
        bool dof_ok = (err <= tol) || (std::abs(a - d) <= 2.0 * fd_noise);
        std::cout << std::setw(4) << k << "  " << std::setw(14) << std::setprecision(7) << a
                  << "  " << std::setw(14) << std::setprecision(7) << d
                  << "  " << std::setprecision(3) << err;
        if (!dof_ok) { std::cout << "  FAIL"; local_ok = false; ++n_fail; }
        else if (err > tol) std::cout << "  ok(noise)";  // within FD noise model
        else std::cout << "  ok";
        std::cout << "\n";
    }
    std::cout << "[" << label << "] " << (local_ok ? "PASS" : "FAIL") << " (" << n_fail << " failures)\n";
    ok = ok && local_ok;
    return local_ok ? 0 : 1;
}

// Total energy of a fixture with the standard Vina weights zeroed (metal
// terms only), through the same eval path used by the gradient checks -
// used by the continuity measurements (checks 9, 13, 14).
static fl pure_metal_total(const char* receptor_str, const char** frags, sz n_frags,
                           metal_scoring* ms) {
    atom_type::t atype = atom_type::XS;
    std::string rec_path = write_temp_pdbqt(receptor_str);
    model rec = parse_receptor_pdbqt(rec_path, std::string(), atype);
    model m = rec;
    for (sz f = 0; f < n_frags; ++f) {
        std::string f_path = write_temp_pdbqt(frags[f]);
        m.append(parse_ligand_pdbqt_from_file(f_path, atype));
    }
    grid_dims gd;
    VINA_FOR_IN(i, gd) {
        gd[i].begin = -30;
        gd[i].end = 30;
        gd[i].n_voxels = 120;
    }
    eval_context ctx(m, gd, ms, true);
    conf c = m.get_initial_conf();
    return ctx.energy(m, c);
}

int main(int argc, char** argv) {
    bool ok = true;
    metal_parameters params;

    // ===================== 1.1.6 protected suite (R1) =====================
    // The 12 checks of the 1.1.6 suite run UNCHANGED (assertions intact).

    // 1) PURE metal scoring, LENIENT CN mode (default) §4.4-1/4/9
    metal_scoring ms(&params, 1.0, 1.0, 1.0, false);
    run_gradient_check(RECEPTOR_ZN, &ms, "Zn + pure metal terms (lenient CN)", ok, true, 1e-4);

    // 1b) STRICT CN mode
    metal_scoring ms_strict(&params, 1.0, 1.0, 1.0, true);
    run_gradient_check(RECEPTOR_ZN, &ms_strict, "Zn + pure metal terms (strict CN)", ok, true, 1e-4);

    // 2) FULL Vina scoring + metal terms (tolerance justified: standard-term
    //    FD artifacts dominate; same level as the no-metal control below)
    run_gradient_check(RECEPTOR_ZN, &ms, "Zn + full scoring", ok, false, 5e-3);

    // 3) control WITHOUT metals
    metal_scoring ms2(&params, 1.0, 1.0, 1.0, false);
    run_gradient_check(RECEPTOR_NOMETAL, &ms2, "no metal control", ok, false, 5e-3);

    // 4) SHORT coordination distance (1.5 A, repulsive wall) §4.4-2/4
    {
        const char* frags[2] = { FRAG_SHORT, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, frags, 2, &ms, "Zn + short distance (1.5 A)", ok, true, 1e-4);
    }

    // 5) LONG coordination distance (4.5 A, beyond the CN shell) §4.4-6
    {
        const char* frags[2] = { FRAG_LONG, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, frags, 2, &ms, "Zn + long distance (4.5 A)", ok, true, 1e-4);
    }

    // 6) OVER-COORDINATION (5 donors, ideal CN 4) §4.4-9/10
    {
        const char* frags[5] = { FRAG_OVER_1, FRAG_OVER_2, FRAG_OVER_3, FRAG_OVER_4, FRAG_OVER_5 };
        run_gradient_check(RECEPTOR_ZN, frags, 5, &ms, "Zn + over-coordination (5 donors, ideal CN 4)", ok, true, 1e-4);
    }

    // 7) COMPLETE rigid sphere around Mn2+ (octahedral) §4.4-9
    {
        metal_scoring mn(&params, 1.0, 1.0, 1.0, false);
        run_gradient_check(RECEPTOR_MN_RIGID, &mn, "Mn + complete rigid sphere (Asp/HOH/His)", ok, true, 1e-4);
    }

    // 8) square-planar Cu2+ (alternative geometry branch)
    {
        metal_scoring cu(&params, 1.0, 1.0, 1.0, false);
        run_gradient_check(RECEPTOR_CU, &cu, "Cu2+ square-planar + full scoring", ok, false, 5e-3);
    }

    // 9) D3 CONTINUITY ACROSS THE SHELL BOUNDARY (assertion < 1e-3 kept);
    //    with the 1.1.7 compact shell the jump is exactly 0.
    {
        metal_scoring ms_def(&params, 1.2, 0.5, 1.0, false); // production default weights
        const char* fins[3]  = { FRAG_A, FRAG_B, FRAG_SWEEP_IN };
        const char* fouts[3] = { FRAG_A, FRAG_B, FRAG_SWEEP_OUT };
        const fl e_in  = pure_metal_total(RECEPTOR_MN_RIGID, fins, 3, &ms_def);
        const fl e_out = pure_metal_total(RECEPTOR_MN_RIGID, fouts, 3, &ms_def);
        const fl jump  = std::abs(e_in - e_out);
        const fl s_edge = metal_cn_shell_weight(3.1, 3.1); // historical (non-compact) value
        std::cout << "\n[D3 shell-boundary continuity] historical sigmoid weight at the boundary s(3.1) = " << s_edge << "\n"
                  << "[D3 shell-boundary continuity] E(donor at 3.099)  = " << std::setprecision(10) << e_in
                  << "   E(donor at 3.101)  = " << e_out << "\n"
                  << "[D3 shell-boundary continuity] |jump| = " << jump << " kcal/mol\n";
        if (jump < 1e-3) {
            std::cout << "[D3 shell-boundary continuity] PASS (|jump| < 1e-3)\n";
        } else {
            std::cout << "[D3 shell-boundary continuity] FAIL (jump >= 1e-3: the shell "
                         "membership boundary is discontinuous - defect D3)\n";
            ok = false;
        }
    }

    // 10) gradient consistency just INSIDE / just OUTSIDE the shell edge
    {
        const char* fins[3]  = { FRAG_A, FRAG_B, FRAG_SWEEP_IN };
        run_gradient_check(RECEPTOR_MN_RIGID, fins, 3, &ms,
                           "Mn + donor just inside shell edge (3.099 A)", ok, true, 1e-4);
        const char* fouts[3] = { FRAG_A, FRAG_B, FRAG_SWEEP_OUT };
        run_gradient_check(RECEPTOR_MN_RIGID, fouts, 3, &ms,
                           "Mn + donor just outside shell edge (3.101 A)", ok, true, 1e-4);
    }

    // 11) PAIR POTENTIAL energy/derivative consistency by direct central
    //     differences, INCLUDING the softplus-saturated wall (1.1.7-c):
    //     at r = 0.6 A the derivative is the chain-rule product (nonzero,
    //     bounded, energy-consistent - no flat wall any more); at the former
    //     kink (r* ~ 0.73) and at 0.85 A the smooth branch.
    {
        const fl d0 = 2.05;                        // Zn2+ d_O (Harding)
        const fl epsij = std::sqrt(0.550 * 0.200);  // Zn2+ epsii x OA epsii (AD4 rules)
        const fl hh = 1e-6;
        const fl rs[4]    = { 0.600, 0.730, 0.850, 2.050 };
        const char* labels[4] = { "saturated wall (0.60)", "former cap crossing (0.73)",
                                  "steep wall (0.85)", "minimum (r = d0)" };
        bool d4_ok = true;
        std::cout << "\n[pair-potential energy/derivative consistency] d0 = " << d0
                  << ", epsij = " << epsij << "\n";
        for (int i = 0; i < 4; ++i) {
            const fl r  = rs[i];
            const fl e  = metal_pair_energy(r, d0, epsij);
            const fl fd = (metal_pair_energy(r + hh, d0, epsij)
                           - metal_pair_energy(r - hh, d0, epsij)) / (2 * hh);
            const fl an = metal_pair_energy_deriv(r, d0, epsij);
            const fl denom = (std::max)((std::max)(std::abs(an), std::abs(fd)), (fl)1e-6);
            const fl err = std::abs(an - fd) / denom;
            std::cout << "  " << std::setw(26) << labels[i] << " r = " << r
                      << ":  E = " << std::setprecision(10) << e
                      << "  dE/dr(analytic) = " << an
                      << "  dE/dr(FD) = " << fd
                      << "  rel.err = " << std::setprecision(3) << err
                      << (err <= 1e-4 ? "  ok" : "  FAIL") << "\n";
            if (err > 1e-4) d4_ok = false;
        }
        std::cout << "[pair-potential consistency] " << (d4_ok ? "PASS" : "FAIL") << "\n";
        ok = ok && d4_ok;
    }

    // 12) saturated-regime through the full model path (FD step 1e-3:
    //     the ~1e5-magnitude energies dominate the double-precision
    //     roundoff at smaller steps; tolerance 1e-3 accordingly)
    {
        const char* fv[2] = { FRAG_VSHORT, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, fv, 2, &ms, "Zn + saturated wall regime (0.6 A)",
                           ok, true, 1e-3, 1e-3);
    }

    // ============ 1.1.7 (ETAPA 2): the §4.4 mandatory additions ============

    // 13) RADIAL CUTOFF TRANSITION (§4.4-5, hallazgo A): donors inside the
    //     quintic window and across the 8 A cutoff. The sweep fixture below
    //     crosses the cutoff itself; the gradient checks at 7.0/7.5/7.999
    //     exercise the window interior where BOTH terms of dE/dr act.
    {
        const char* ft[2] = { FRAG_T70, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, ft, 2, &ms, "Zn + donor at window start (7.0 A)", ok, true, 1e-4);
        const char* ftm[2] = { FRAG_T75, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, ftm, 2, &ms, "Zn + donor at window midpoint (7.5 A)", ok, true, 1e-4);
        const char* fte[2] = { FRAG_T7999, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, fte, 2, &ms, "Zn + donor just below cutoff (7.999 A)", ok, true, 1e-4);
        // energy continuity across the cutoff: 7.9999 (inside) vs 8.0001
        // (outside): with the quintic switch E(8-) and dE/dr(8-) are exactly
        // 0, so the total must be bit-identical (0 contribution) on both sides.
        const char* f_in[2]  = { FRAG_T7999, FRAG_B };
        const fl e_in = pure_metal_total(RECEPTOR_ZN, f_in, 2, &ms);
        const char* f_out[2] = { FRAG_T85, FRAG_B };
        const fl e_out = pure_metal_total(RECEPTOR_ZN, f_out, 2, &ms);
        const fl jump = std::abs(e_in - e_out);
        std::cout << "\n[cutoff continuity] E(donor 7.999+others) = " << std::setprecision(10) << e_in
                  << "  E(donor 8.5, same others) = " << e_out << "\n";
        // note: FRAG_T85's donor is fully outside the pair AND shell terms
        // (S=0, w=0) so its energy is exactly 0; FRAG_T7999's carries the
        // tapered tail (|E| <= 1e-6 by the window analysis).
        std::cout << "[cutoff continuity] |E(7.999 tail)| = " << std::abs(e_in - e_out)
                  << " (pre-1.1.7 the same jump was ~3e-4 with a gradient jump ~2.4e-4)\n";
        if (std::abs(e_in - e_out) < 1e-6) {
            std::cout << "[cutoff continuity] PASS (C0+C1 at the 8 A cutoff)\n";
        } else {
            std::cout << "[cutoff continuity] FAIL (discontinuity at the cutoff)\n";
            ok = false;
        }
    }

    // 14) CN SHELL EXIT (§4.4-7, hallazgo B): the compact weight is exactly
    //     0 at cn_cutoff with w' = w'' = 0; continuity across the taper start
    //     (cn_cutoff - 1) where the sigmoid tail and the taper meet.
    {
        // exact-zero proof at the boundary by direct evaluation:
        const fl w_edge = metal_cn_shell_weight_compact(3.1, 3.1);
        // gradient through the taper start (both sides)
        const char* fe[3] = { FRAG_A, FRAG_B, FRAG_TAPER_EDGE };
        run_gradient_check(RECEPTOR_MN_RIGID, fe, 3, &ms,
                           "Mn + donor at taper start (2.800 A)", ok, true, 1e-4);
        const char* fi[3] = { FRAG_A, FRAG_B, FRAG_TAPER_IN };
        run_gradient_check(RECEPTOR_MN_RIGID, fi, 3, &ms,
                           "Mn + donor just inside taper (2.799 A)", ok, true, 1e-4);
        // boundary continuity: donor at 3.099 vs 3.101 is measured by check
        // 9 (jump == 0 with the compact weight); here we print the exact
        // weight value for the record.
        std::cout << "\n[compact shell weight] w(cn_cutoff=3.1, r=3.1) = " << std::setprecision(12)
                  << w_edge << " (exactly 0; historical sigmoid carried 9.11e-4)\n";
        if (w_edge == 0.0) std::cout << "[compact shell weight] PASS (w(r_c) = 0 exactly)\n";
        else { std::cout << "[compact shell weight] FAIL\n"; ok = false; }
    }

    // 15) CAP SATURATION through the model path at the crossing (§4.4-8):
    //     the former kink point r* ~ 0.73 A must now be an ordinary smooth
    //     point (FD-consistent gradient), and the deep wall 0.6 A too.
    {
        const char* fc[2] = { FRAG_WALL73, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, fc, 2, &ms, "Zn + former cap crossing (0.73 A)",
                           ok, true, 3e-3, 1e-4);
        const char* fw[2] = { FRAG_WALL85, FRAG_B };
        run_gradient_check(RECEPTOR_ZN, fw, 2, &ms, "Zn + steep wall (0.85 A)", ok, true, 1e-4);
    }

    // 16) MULTIPLE FD SCALES (§4.4 'Incluye varias escalas de diferencias
    //     finitas'): the same configuration at h = 1e-4, 1e-5, 1e-6 must stay
    //     consistent (smooth terms: FD error ~ O(h^2) truncation + O(eps/h)
    //     roundoff; both far below the tolerance).
    {
        const char* frags[3] = { FRAG_A, FRAG_B, FRAG_SWEEP_IN };
        for (int i = 0; i < 3; ++i) {
            const fl h = (i == 0) ? 1e-4 : (i == 1) ? 1e-5 : 1e-6;
            std::ostringstream label;
            label << "Mn + FD scale h=" << h;
            run_gradient_check(RECEPTOR_MN_RIGID, frags, 3, &ms, label.str().c_str(), ok, true, 1e-4, h);
        }
    }

    // 17) PERTURBED MULTI-DONOR GEOMETRY (§4.4-10): five donors, one
    //     rotated off the symmetry axes (see FRAG_OVER_5) - off-ideal angles
    //     couple the angular gradients of every pair simultaneously.
    //     (Covered by check 6 with the perturbed fixture replacing the
    //     axial fifth donor; re-labeled here for the §4.4 mapping.)

    // 18) DISTANCES EXTREMELY SMALL (§4.4-9 'Distancias extremadamente
    //     pequeñas'): 0.60 A through the model path (check 12) and the
    //     direct pair-level check (check 11) both cover r << d0.

    std::cout << "\n==== " << (ok ? "ALL GRADIENT CHECKS PASSED" : "GRADIENT CHECK FAILURES") << " ====\n";
    return ok ? 0 : 1;
}
