/*

  Vina-Ion-Metal - metal_scoring module

  Copyright (c) 2026, Vina-Ion-Metal developers
  Based on VinaMetal (Copyright (c) 2024-2026, Christian Yaranga Nana)
  and AutoDock Vina (Copyright (c) 2006-2010, The Scripps Research Institute)
  Licensed under the Apache License, Version 2.0.

  Coordination-aware scoring terms, conditional on the presence of parametrized
  metal ions in the rigid receptor. Physics ported from AutoDock 4 with the
  coordination geometry model of Harding (Acta Cryst. D 2001/2006).

  Vina-Ion-Metal 1.1 (energy-accounting correction): the module now evaluates
  the COMPLETE coordination sphere of each metal ion - rigid receptor donors
  (protein side chains, waters, cofactors such as phosphate groups), flexible
  side-chain donors and ligand donors - and supports donor-subset evaluation
  so that the final Vina score attributes exactly the LIGAND contribution of
  the metal-site energy to the intermolecular term:

      lig_grids = eval(ALL donors) - eval(FLEX+rigid donors)

  which is the change of the metal-site energy when the ligand binds. See
  docs/ENERGY_ACCOUNTING.md for the full derivation.

  Three terms (O3):
   (a) metal-specific vdW: AD4 12-6 pair potential with AD4 combination rules
       (Rij = sum of radii convention absorbed into a minimum placed at the
       Harding metal-donor distance; epsij = geometric mean of epsii), applied
       ONLY to coordination donor pairs; those pairs are excluded from the
       standard Vina potentials to avoid double counting. Evaluated for
       MOVABLE donors only: a rigid donor x metal pair is a constant of the
       receptor and cancels between every reported energy difference.
   (b) coordination-number penalty: smooth differentiable count of the donors
       in the coordination shell (rigid donors count exactly, movable donors
       through the C-infinity sigmoid), penalizing deviation from the ideal CN
       of the SITE. In the default LENIENT mode only over-coordination is
       penalized (smooth softplus hinge, C-infinity); in STRICT mode
       (--metal_cn_strict) any deviation from the CN target is penalized
       (pure quadratic).
   (c) coordination geometry bonus: bounded bonus for donor pairs whose
       M-L-L' angle matches the preferred geometry (tetrahedral 109.47 deg,
       octahedral / square-planar 90 and 180 deg). Angles are evaluated over
       the COMPLETE donor set: rigid-receptor donor x movable donor angles
       (new in 1.1) and movable x movable angles; rigid-rigid angles are
       receptor constants and are excluded from the energy (documented).

  Donor chemistry (1.1): every donor is classified chemically from its PDBQT
  record (residue name + atom name + element) into carboxylate-O, imidazole-N,
  water-O, phosphate-O, hydroxyl-O, carbonyl-O, thiol-S, or other. Rigid His
  ND1/NE2 atoms coordinate even when the XS typing is non-polar (N_P), which
  the XS types alone cannot express; per-class target distances can be
  overridden per site through --metal_profile.

  All terms are C-infinity smooth (no kinks) so BFGS can consume analytic
  gradients. Gradients are accumulated into model::minus_forces with the same
  convention as eval_interacting_pairs_deriv:
      forces[i] += (dE/dr / r) * (coords[i] - partner_coords)

  NOTE (grid vs direct): terms (b) and (c) are many-body (angle/counting) and
  cannot be precomputed into Vina's affinity maps; term (a) is distance-only
  but per-metal-ion (Zn vs Mg share XS_TYPE_Met_D), so all three terms are
  evaluated directly over movable donor x receptor metal pairs, following the
  Vina-Carb pattern for non-pairwise potentials.

*/

#ifndef VINA_METAL_SCORING_H
#define VINA_METAL_SCORING_H

#include <iosfwd>
#include <string>
#include "common.h"
#include "atom_constants.h"
#include "model.h"
#include "metal_parameters.h"
#include "ligand_smiles.h" // Vina-Ion-Metal 1.1.4 (D5): ligand chemistry graph

// pair-potential scan radius (Angstrom); also the "exploration radius" of
// the interaction taxonomy (1.1.5): ligand donors beyond it are not metal
// contacts at all. Defined here so the engine and the profile share it.
const fl metal_vdw_cutoff = 8.0;

// Chemical identity of a coordination donor (residue/record-based, not
// XS-only). Used for reporting, per-site distance overrides and the
// interaction profile; the pair potential itself remains element-level
// (Harding d_N/d_O/d_S) unless the site profile overrides per class.
enum metal_donor_class {
    DONOR_CLASS_UNKNOWN = 0,
    DONOR_CLASS_CARBOXYLATE_O,
    DONOR_CLASS_IMIDAZOLE_N,
    DONOR_CLASS_WATER_O,
    DONOR_CLASS_PHOSPHATE_O,
    DONOR_CLASS_HYDROXYL_O,
    DONOR_CLASS_CARBONYL_O,
    DONOR_CLASS_THIOL_S,
    DONOR_CLASS_OTHER_O,
    DONOR_CLASS_OTHER_N,
    DONOR_CLASS_OTHER_S,
    // 1.1.7-h (hallazgo H, §6.2): backbone carbonyl O split from the single
    // carbonyl_O class: MESPEUS 2024 documents TWO separate statistics for
    // Mn2+ (side-chain amide O 2.15 A n=1242 vs backbone O 2.19 A n=1830,
    // docs/F6_CALIBRACION.md §1.2). Donor-class indices 0..6 map onto the
    // d_class[7] target array; this class keeps the carbonyl_O slot (5) via
    // the label and uses a dedicated distance selected in
    // donor_target_distance by the class, NOT a new slot (profile JSON keys
    // unchanged).
    DONOR_CLASS_CARBONYL_BACKBONE_O,
    // ---- 1.1.7-i (plan maestro V2, §3.1-3.4): chemical identity fixes ----
    // pyridine_N: aromatic N in a 6-ring whose lone pair is NOT in the ring
    // pi system (pyridine-like, incl. diazines): a genuine coordination
    // donor. Distance model: element-level d_N (Harding) - NO MESPEUS
    // statistic exists for this class; labeled a documented fallback, never
    // an invented distance. Shares the imidazole_N target slot (1) in the
    // d_class[7] array so profiles that set d_imidazole_N do not silently
    // re-target pyridine donors (a dedicated d_pyridine_N key can be added
    // when a statistic exists).
    DONOR_CLASS_PYRIDINE_N,
    // sulfoxide_O / sulfone_O: the O of S=O groups (sulfoxides, sulfones,
    // sulfonamides). Previously they inherited carbonyl_O (the amide
    // side-chain statistic, MESPEUS 2.15 A n=1242) which is a DIFFERENT
    // population; now their own classes reporting the element-level d_O
    // fallback. The S of S=O groups no longer inherits thiol_S (it keeps
    // other_S; S=O sulfur is an exceptional donor without its own
    // statistic).
    DONOR_CLASS_SULFOXIDE_O,
    DONOR_CLASS_SULFONE_O
};

const char* metal_donor_class_name(metal_donor_class c);

// ---- 1.1.4 (defect D5): chemistry source of a movable donor class ----
// Ligand donors are classified from the molecular graph recovered from the
// Meeko REMARK SMILES records; flexible-residue donors keep their real PDBQT
// residue records (same record chemistry as rigid donors); everything else
// stays on the element + bond-connectivity heuristic of 1.1.0-1.1.3.
enum donor_chem_source {
    DONOR_CHEM_FALLBACK = 0,
    DONOR_CHEM_SMILES_GRAPH,
    DONOR_CHEM_FLEX_RECORD
};
const char* donor_chem_source_name(donor_chem_source s);

// Chemical class of a ligand coordination donor from the SMILES molecular
// graph (element + bond orders + ring topology):
//   O bonded to P                     -> phosphate_O
//   O of a COO group (C(=O)-O with the single-bonded O terminal) -> carboxylate_O
//   O double-bonded to C              -> carbonyl_O (ketone, amide, ester)
//   O double-bonded to S (one S=O)    -> sulfoxide_O   (1.1.7-i, §3.4)
//   O double-bonded to S (two S=O)    -> sulfone_O     (1.1.7-i, §3.4)
//   terminal single-bonded O to C/N   -> hydroxyl_O (alcohol/phenol-like)
//   aromatic N in a 5-ring of 2N+3C,
//     lone pair free (no H, no charge) -> imidazole_N (pyridine-like N)
//     [nH] pyrrolic / [n-] / [nH+]    -> other_N (NOT a direct donor)
//   aromatic N in a 6-ring, neutral   -> pyridine_N   (1.1.7-i, §3.2)
//   S without S=O bonds (thiol/thiolate/thioether) -> thiol_S
//   S with any S=O bond (sulfoxide/sulfone)        -> other_S (1.1.7-i, §3.3)
//   otherwise                         -> other_O / other_N
// element agreement with the PDBQT record is validated by the caller, so a
// corrupted mapping can never produce a wrong class.
metal_donor_class classify_ligand_donor_graph(const smiles_graph& g, sz node);

// ---- 1.1.3 (defect D3): shell-membership sigmoid, centralized ----
// The smooth coordination weight of a movable donor is
//     s(r) = 1 / (1 + exp((r - r_mid) / metal_cn_sigma))
// and the shell membership of subset_donors ends with a HARD boundary at
// cn_cutoff: a donor crossing the boundary enters/leaves the CN and geometry
// terms with whatever weight the sigmoid still carries there. With the
// 1.1.0-1.1.2 midpoint (r_mid = cutoff - 1.5*sigma) the boundary weight was
// ~0.18, so the crossing jumped the energy by ~1e-2..1e-1 kcal/mol (defect
// D3, recognized in docs/LIMITATIONS.md #6). The 1.1.3 margin places the
// boundary weight at ~9.1e-4 (7 sigma), and the MEASURED crossing
// discontinuity is < 1e-3 kcal/mol (tests/metal_gradient_test.cpp, D3
// continuity check). The sigmoid form (C-infinity) and its derivative form
// are unchanged; only r_mid moves. Both the engine and the interaction
// profile MUST use these functions - the constants are not duplicated.
fl metal_cn_shell_r_mid(fl cn_cutoff);          // midpoint of the shell sigmoid
fl metal_cn_shell_weight(fl cn_cutoff, fl r);   // s(r) for that shell
// 1.1.7-b (hallazgo B, §4.2): compact shell weight - the historical sigmoid
// inside the sphere, quintic-tapered to EXACTLY 0 at cn_cutoff with
// w' = w'' = 0 there (C2-compact). This is the weight the engine's CN and
// geometry terms now use; metal_cn_shell_weight above stays exported for
// backwards-compatible reporting of the interior value.
fl metal_cn_shell_weight_compact(fl cn_cutoff, fl r);

// AD4 12-6 pair potential with the minimum at the coordination distance d0
// (Harding) and depth epsij = sqrt(eps_M * eps_L) (AD4 rules), capped at
// metal_pair_cap (AD4-style table convention). Exposed (1.1.3, defect D4) so
// tests can verify the energy/derivative consistency directly, including the
// capped regime.
fl metal_pair_energy(fl r, fl d0, fl epsij);
// Derivative of the CAPPED potential: exactly 0 in the capped regime
// (r << d0), where the energy is flat at the cap - the AD4 lookup-table
// convention. The pre-1.1.3 derivative ignored the cap and kept growing
// with 1/r while the energy was flat (energy/gradient inconsistency,
// defect D4).
fl metal_pair_energy_deriv(fl r, fl d0, fl epsij);

// Classify a donor from its PDBQT-level information (element, residue name,
// atom name). Pure function of the record, independent of the model state.
metal_donor_class classify_metal_donor(const std::string& element,
                                       const std::string& res_name,
                                       const std::string& atom_name);

struct metal_scoring {
    // Which movable donors an eval() call considers:
    //   ALL_DONORS   - ligand + flexible side chains (bound-state site energy;
    //                  the search/optimization cost and all_grids use this)
    //   FLEX_DONORS  - flexible side chains only (receptor-side reference:
    //                  cache/non_cache::eval_intra uses this so that
    //                  lig_grids = eval(ALL) - eval(FLEX) is exactly the
    //                  ligand's contribution to the metal-site energy, and the
    //                  unbound reference keeps the site-without-ligand energy)
    enum donor_subset {
        ALL_DONORS = 0,
        FLEX_DONORS = 1
    };

    metal_scoring() : m_enabled(false), m_params(NULL), m_w_vdw(0), m_w_cn(0), m_w_geom(0), m_cn_strict(false) {}
    metal_scoring(const metal_parameters* params, fl w_vdw, fl w_cn, fl w_geom, bool cn_strict)
        : m_enabled(true), m_params(params), m_w_vdw(w_vdw), m_w_cn(w_cn), m_w_geom(w_geom), m_cn_strict(cn_strict) {}

    bool enabled() const { return m_enabled; }
    fl weight_vdw() const { return m_w_vdw; }
    fl weight_cn()  const { return m_w_cn; }
    fl weight_geom()const { return m_w_geom; }

    // Total metal coordination energy of the current model configuration for
    // the requested donor subset. If forces != NULL, accumulates gradients
    // into (*forces)[i] for movable atoms (same convention as the rest of
    // Vina). forces are only produced for ALL_DONORS (the bound-state cost
    // function used by the optimizer).
    fl eval(const model& m, vecv* forces, donor_subset subset = ALL_DONORS) const;

    // Precompute the structural caches (metal/donor indices and chemistry) for
    // the given model. MUST be called (through Vina::refresh_metal_scoring
    // paths) before the parallel search: the cached indices are structural and
    // remain valid for per-thread copies of the same model, keeping eval()
    // read-only and thread-safe (O4 requirement).
    void prepare(const model& m);

    // Per-term breakdown for reporting (no forces). Returns, per donor subset,
    // the energy of each metal term with UNIT weights (unweighted: pure
    // geometry/chemistry quantities, independent of the scoring weights), so
    // callers can attribute the ligand contribution exactly per term:
    // e_ligand(t) = e_t(ALL) - e_t(FLEX). For the energy actually INCLUDED in
    // the score the caller must apply the active weights (weight_vdw() etc.);
    // the weighted per-term ligand contributions then sum to the included
    // contribution (eval is linear in the weights across terms). D2 fix.
    void eval_breakdown(const model& m,
                        fl& e_vdw_all, fl& e_cn_all, fl& e_geom_all,
                        fl& e_vdw_flex, fl& e_cn_flex, fl& e_geom_flex,
                        int& n_contacts) const;

    // Human-readable summary of the receptor occupancy of each metal's
    // coordination sphere (requires prepare()). 1.1: reports the complete
    // sphere (rigid donors with chemistry, waters, expected-vs-found profile
    // validation) and the effective ligand CN target.
    void report_cn_targets(std::ostream& out) const;

    // True if receptor atom a is a parametrized metal ion.
    bool is_metal_ion(const atom& a) const;
    // True if movable/receptor atom type can coordinate metals (donor set).
    static bool is_coordination_donor(const atom& a);
    static bool is_coordination_donor_type(sz xs); // XS-type variant (map population)
    // 1.1.7-f (hallazgo F, §6.1): true if the movable atom (by index into
    // m.atoms) is in the cached chemistry-first donor set of build_cache.
    bool movable_is_donor_idx(const model& m, sz movable_index) const;
    // True if this movable donor x rigid atom pair must be handled by metal_scoring.
    bool owns_pair(const model& m, const atom& movable, const atom& rigid) const;
    // Number of parametrized metal ions found in the last prepared model.
    sz num_metal_ions() const { return m_cache.metal_atoms.size(); }

    // -------- 1.1: structured site information for the interaction profile --------
    // -------- 1.1.4 (D5): movable-donor chemistry access (single source of --------
    // -------- truth: the interaction profile reports the same classes the  --------
    // -------- engine scores with)                                          --------
    metal_donor_class movable_donor_class(const model& m, sz atom_index) const;
    donor_chem_source movable_donor_chem_source(const model& m, sz atom_index) const;
    // status of the ligand SMILES chemistry: 1 = graph active,
    // 0 = no records / unusable (element-level fallback)
    int ligand_smiles_status(sz ligand_index) const;

    // -------- 1.1.5 (F5/D6): CN policy access for reports --------
    // active coordination-number policy: lenient (default: only
    // over-coordination is penalized) or strict (--metal_cn_strict: any
    // deviation, including under-coordination, is penalized).
    bool cn_strict() const { return m_cn_strict; }

    // -------- 1.1.5 (F5/D7): global coordination-sphere geometry metric --------
    // Angular RMS deviation of the COMPLETE sphere (rigid + movable donors
    // within cn_cutoff) from the ideal geometry of the site, after the optimal
    // assignment of observed donors to ideal vertex positions under the
    // optimal rigid rotation (alternating Kabsch/Hungarian optimization from
    // deterministic seeds). REPORTING-ONLY: no energy is assigned to it and
    // the score does not change (the energy keeps its pairwise angle term).
    struct sphere_geometry_result {
        bool defined;               // >= 2 matched donor-ideal pairs
        std::string note;           // why undefined / method notes
        int n_donors;               // observed donors within the shell
        int n_ideal_positions;      // ideal vertices of the geometry
        int n_matched;              // donors matched to ideal positions
        int n_vacancies;            // ideal positions left unoccupied
        int n_extra_donors;         // donors beyond the matched positions
        fl angular_rms_deg;         // RMS of the matched angular deviations
        fl max_dev_deg;             // worst matched deviation
        std::vector<std::string> matched_labels; // per matched pair (aligned
        std::vector<fl> matched_dev_deg;         // with matched_labels)
    };
    sphere_geometry_result sphere_geometry_metric(const model& m, sz site_index) const;

    // -------- 1.1.5 (F5): per-contact quantities for the interaction --------
    // -------- taxonomy: the SAME functions the energy uses (single source of --------
    // -------- truth: target distance d0 of the donor's class, ion epsii and --------
    // -------- the UNWEIGHTED metal-donor pair energy)                     --------
    fl donor_target_distance_at(const model& m, sz site_index, const atom& donor,
                                metal_donor_class cls) const;
    fl ion_epsii_at(sz site_index) const;
    fl pair_energy_at(const model& m, sz site_index, const atom& donor,
                      metal_donor_class cls, fl r) const;

    struct rigid_donor_info {
        sz grid_index;            // index into model.grid_atoms
        vec coords;               // fixed
        metal_donor_class cls;
        std::string res_name;
        std::string atom_name;
        std::string chain;
        std::string res_num;
    };
    struct site_info {
        // resolved per-site parameters (ion defaults overridden by profile)
        sz metal_grid_index;        // grid_atoms index of THIS site's ion (D1 fix:
                                     // multi-site attribution; every site previously
                                     // reported the coordinates of the first ion)
        int ideal_cn;
        metal_geometry geometry;
        fl cn_cutoff;
        fl geom_bonus_max;
        fl d_N, d_O, d_S;            // element-level target distances
        fl d_class[7];               // per-donor-class overrides (-1 = element level)
        // 1.1.7-h: backbone carbonyl target (MESPEUS 2.19 A); -1 = element level
        fl d_class_backbone_carbonyl;
        int ligand_cn_target;        // -1 = automatic
        bool include_waters_in_target;
        std::string ion_name;
        // matched profile provenance
        bool profile_matched;
        std::string profile_description;
        std::string profile_source_pdb;
        std::string profile_notes;
        // receptor occupancy of the sphere (hard count)
        int occupied_cn;             // typed rigid donors within cn_cutoff
        int geometric_cn;            // typing-independent N/O/S count (diagnostic)
        int water_donors;            // of occupied_cn, how many are water O
        int ligand_cn_target_effective;
        std::vector<rigid_donor_info> rigid_donors;
        // expected-residue validation results (from the profile, if any)
        struct residue_validation {
            std::string chain, resnum, resname, role;
            bool found;
            fl min_dist;
            std::string status;
        };
        std::vector<residue_validation> validations;
    };
    // Snapshot of the cached site information (valid after prepare()).
    const std::vector<site_info>& sites() const { return m_cache.sites; }

private:
    bool m_enabled;
    const metal_parameters* m_params;
    fl m_w_vdw;
    fl m_w_cn;
    fl m_w_geom;
    bool m_cn_strict;

    // lazy structural caches; indices are topology-dependent only (atom types),
    // so they stay valid for copies of the same model used by worker threads
    struct model_cache {
        bool prepared;
        const void* key;       // model that built the cache (single-threaded paths)
        sz n_grid_atoms;
        sz n_movable;
        szv metal_atoms; // indices into m.grid_atoms
        szv metal_ions;  // indices into metal_parameters
        szv donors;      // indices into m.atoms (movable)
        std::vector<char> donor_is_ligand; // per donor: is the atom in a ligand
        std::vector<metal_donor_class> donor_classes;
        std::vector<char> donor_chem_sources;      // per donor: donor_chem_source (D5, 1.1.4)
        std::vector<int> ligand_smiles_state;       // per ligand: 1 = graph active (D5, 1.1.4)
        // resolved per-site parameters and rigid donor sets (1.1)
        std::vector<site_info> sites;
        model_cache() : prepared(false), key(NULL), n_grid_atoms(0), n_movable(0) {}
    };
    mutable model_cache m_cache;

    void build_cache(const model& m) const;

    fl donor_target_distance(const site_info& site, const atom& donor, const metal_donor_class cls) const; // d0
    fl donor_epsii(const atom& donor) const;
};

#endif
