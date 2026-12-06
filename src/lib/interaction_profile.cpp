/*

  Vina-Ion-Metal - interaction profile module (post-docking analysis)

  Copyright (c) 2026, Vina-Ion-Metal developers
  Based on AutoDock Vina (Copyright (c) 2006-2010, The Scripps Research Institute)
  Licensed under the Apache License, Version 2.0.

  Produces the structural interaction report of a docked pose:
   - score components (conventional Vina terms and the metal coordination
     contribution attributed to the ligand),
   - per-metal-site coordination analysis over the COMPLETE sphere: rigid
     receptor donors (with residue/atom identity and chemical class), waters,
     cofactors, ligand donors, distances, coordination angles, coordination
     number (smooth and integer), site occupancy and profile validation,
   - conventional ligand-receptor contacts (distance + pair energy actually
     computed by the engine, with an atom-type-family attribution),
   - geometric hydrogen-bond candidates and hydrophobic contacts,
   - catalytic residue proximity (from the site profile, when provided).

  Every reported item separates GEOMETRIC identification from the ENERGY
  actually computed by the engine: entries that the scoring function does not
  evaluate (e.g. electrostatics in vina/vinardo) are reported as
  "not_calculated" instead of an invented number.

  Output: <prefix>.json (structured) and <prefix>.csv (flat contacts table).

*/

#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <boost/algorithm/string.hpp>
#include <algorithm>
#include <vector>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <cmath>

#include "vina.h"

namespace {

// ---------------------------------------------------------------------------
// small helpers
// ---------------------------------------------------------------------------

bool xs_is_polar(sz xs) {
    switch (xs) {
        case XS_TYPE_N_A: case XS_TYPE_N_DA: case XS_TYPE_N_D:
        case XS_TYPE_O_A: case XS_TYPE_O_DA: case XS_TYPE_O_D:
        case XS_TYPE_S_P:
            return true;
        default:
            return false;
    }
}

bool xs_is_carbon(sz xs) {
    switch (xs) {
        case XS_TYPE_C_H: case XS_TYPE_C_P:
        case XS_TYPE_C_H_CG0: case XS_TYPE_C_H_CG1:
        case XS_TYPE_C_H_CG2: case XS_TYPE_C_H_CG3:
        case XS_TYPE_C_P_CG0: case XS_TYPE_C_P_CG1:
        case XS_TYPE_C_P_CG2: case XS_TYPE_C_P_CG3:
            return true;
        default:
            return false;
    }
}

const char* xs_name(sz xs) {
    switch (xs) {
        case XS_TYPE_C_H: return "C_H";
        case XS_TYPE_C_P: return "C_P";
        case XS_TYPE_N_P: return "N_P";
        case XS_TYPE_N_D: return "N_D";
        case XS_TYPE_N_A: return "N_A";
        case XS_TYPE_N_DA: return "N_DA";
        case XS_TYPE_O_P: return "O_P";
        case XS_TYPE_O_D: return "O_D";
        case XS_TYPE_O_A: return "O_A";
        case XS_TYPE_O_DA: return "O_DA";
        case XS_TYPE_S_P: return "S_P";
        case XS_TYPE_P_P: return "P_P";
        case XS_TYPE_Met_D: return "Met_D";
        default: return "other";
    }
}

// approximate family attribution from atom types (the Vina pair potential is
// a single weighted sum; there is no discrete hbond/hydrophobic energy)
std::string contact_family(const atom& la, const atom& ra, fl e) {
    if (e > 0.05) return "repulsive";
    if (xs_is_polar(la.xs) && xs_is_polar(ra.xs)) return "hbond_family";
    if (xs_is_carbon(la.xs) && xs_is_carbon(ra.xs)) return "hydrophobic_family";
    return "vdw_family";
}

std::string fmt3(fl x) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(3) << x;
    return os.str();
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal 1.1.5 (F5/D6+D7): interaction taxonomy helpers
// ---------------------------------------------------------------------------

// recognized chemical donor classes carry coordination-chemistry meaning
// (class-specific target distances, residue chemistry or a SMILES graph);
// other_*/unknown are element-level fallbacks: proximity alone proves nothing.
bool donor_class_recognized(metal_donor_class c) {
    switch (c) {
        case DONOR_CLASS_CARBOXYLATE_O: case DONOR_CLASS_IMIDAZOLE_N:
        case DONOR_CLASS_WATER_O:       case DONOR_CLASS_PHOSPHATE_O:
        case DONOR_CLASS_HYDROXYL_O:   case DONOR_CLASS_CARBONYL_O:
        case DONOR_CLASS_THIOL_S:
            return true;
        default:
            return false;
    }
}

// taxonomy thresholds: REPORTING heuristics only (documented in
// docs/LIMITATIONS.md); they never enter the energy. The distance window
// (asymmetric: donors much SHORTER than the class target are a severe
// overlap; up to 1 A longer is still a weak coordination contact) and the
// orientation tolerance against the ideal angles of the site geometry.
const fl tax_tol_short = 0.5;      // A below the class target distance
const fl tax_tol_long  = 1.0;      // A above the class target distance
const fl tax_orient_tol_deg = 30.0;
const fl tax_water_bridge_dist_A = 3.5;  // water-ligand H-bond-like distance
const fl tax_second_sphere_A = 6.0;     // residue neighborhood of the metal

// classification level ordering used to pick the strongest evidence of a
// site/pose: favored > plausible > ambiguous > water-mediated (a real, though
// indirect, metal interaction) > proximity > no interaction.
int taxonomy_level_rank(int level) {
    switch (level) {
        case 3: return 8;
        case 2: return 7;
        case 7: return 6;
        case 4: return 5;
        case 1: return 4;
        case 6: return 2;
        default: return 1; // 0 / unclassified
    }
}

const char* taxonomy_level_name(int level) {
    switch (level) {
        case 1: return "proximity_contact";
        case 2: return "coordination_plausible";
        case 3: return "coordination_favored";
        case 4: return "water_mediated";
        case 5: return "second_sphere";
        case 6: return "no_metal_interaction";
        case 7: return "ambiguous";
        default: return "unclassified";
    }
}

} // namespace

// ---------------------------------------------------------------------------
// Vina::write_interaction_profile
// ---------------------------------------------------------------------------
void Vina::write_interaction_profile(const std::string& prefix, int n_poses) {
    if (!m_ligand_initialized) {
        std::cerr << "WARNING: cannot write interaction profile: no ligand.\n";
        return;
    }

    boost::property_tree::ptree root;
    root.put("tool", "Vina-Ion-Metal");
    root.put("scoring_function",
            m_sf_choice == SF_VINA ? "vina" : (m_sf_choice == SF_VINARDO ? "vinardo" : "ad4"));
    root.put("metal_scoring", m_metal_scoring.enabled() ? "enabled" : "disabled");
    root.put("note_geometric_vs_energy",
             "items marked geometric_only were identified geometrically; the "
             "engine does not compute a separate discrete energy for them");

    // ---- poses summary -----------------------------------------------------
    boost::property_tree::ptree poses_node;
    const sz n_report = m_poses.empty() ? 1 : (std::min)((sz)n_poses, m_poses.size());
    for (sz p = 0; p < n_report; ++p) {
        if (!m_poses.empty()) m_model.set(m_poses[p].c);
        boost::property_tree::ptree pose_node;
        pose_node.put("index", p + 1);
        if (m_poses.empty()) {
            // score_only / local_only path: score the current pose directly
            try {
                std::vector<double> energies = score();
                pose_node.put("affinity_kcal_mol", energies[0]);
                pose_node.put("inter_kcal_mol", energies[1] + energies[2]);
                pose_node.put("intra_kcal_mol", energies[3] + energies[4] + energies[5]);
                pose_node.put("torsion_kcal_mol", energies[6]);
                pose_node.put("unbound_kcal_mol", energies[7]);
            } catch (const vina_runtime_error& e) {
                pose_node.put("affinity_kcal_mol", 0.0);
                pose_node.put("note", std::string("scoring failed: ") + e.what());
            }
        } else {
            pose_node.put("affinity_kcal_mol", m_poses[p].e);
            pose_node.put("inter_kcal_mol", m_poses[p].inter);
            pose_node.put("intra_kcal_mol", m_poses[p].intra);
            pose_node.put("torsion_kcal_mol", m_poses[p].conf_independent);
            pose_node.put("unbound_kcal_mol", m_poses[p].unbound);
        }
        pose_node.put("metal_ligand_contribution_kcal_mol", metal_ligand_contribution());
        poses_node.push_back(std::make_pair("", pose_node));
    }
    root.add_child("poses", poses_node);

    // ---- ligand chemistry from the Meeko REMARK SMILES records (D5, 1.1.4) ----
    // reports what the engine actually uses: the SMILES of each ligand, and
    // whether its molecular graph is ACTIVE for the donor classification
    // (1) or the chemistry fell back to the element level (0: hand-made
    // PDBQT without REMARK SMILES, unparseable SMILES or atom-mapping
    // mismatch - each case warns on stderr at load time).
    {
        boost::property_tree::ptree lchem_node;
        for (sz l = 0; l < m_model.num_ligands(); ++l) {
            boost::property_tree::ptree ln;
            ln.put("ligand_index", l);
            const std::string& smi = m_model.ligands[l].smiles;
            ln.put("smiles", smi.empty() ? "" : smi);
            ln.put("source", "REMARK SMILES (Meeko)");
            ln.put("records_found", !smi.empty());
            ln.put("graph_active_for_donor_classification",
                   m_metal_scoring.ligand_smiles_status(l) == 1);
            lchem_node.push_back(std::make_pair("", ln));
        }
        root.add_child("ligand_chemistry", lchem_node);
    }

    // best pose for the detailed sections
    if (!m_poses.empty()) m_model.set(m_poses[0].c);

    // ---- metal sites (complete coordination sphere) ------------------------
    // F5 (1.1.5): per-site taxonomy accumulators for the pose-level
    // classification (levels: 1 proximity / 2 plausible / 3 favored /
    // 4 water-mediated / 5 second sphere / 6 no interaction / 7 ambiguous)
    struct site_tax_info { std::string ion; int level; };
    std::vector<site_tax_info> site_tax;
    int tax_count_l1 = 0, tax_count_l2 = 0, tax_count_l3 = 0, tax_count_l7 = 0;
    int tax_count_bridges = 0, tax_count_second_sphere = 0;
    boost::property_tree::ptree sites_node;
    const std::vector<metal_scoring::site_info>& sites = m_metal_scoring.sites();
    for (std::size_t k = 0; k < sites.size(); ++k) {
        const metal_scoring::site_info& site = sites[k];
        // per-site ion coordinates: the cache stores the grid_atoms index of
        // THIS site's ion (D1 fix: previously every site scanned grid_atoms
        // from the start and took the FIRST parametrized ion, so with 2+ ions
        // every site reported the coordinates and donors of site 1)
        vec mc(0, 0, 0);
        bool found_m = false;
        if (site.metal_grid_index < m_model.grid_atoms.size()) {
            const atom& a = m_model.grid_atoms[site.metal_grid_index];
            if (a.el == EL_TYPE_Met && m_metal_scoring.is_metal_ion(a)) {
                mc = a.coords;
                found_m = true;
            }
        }
        if (!found_m) continue;

        boost::property_tree::ptree site_node;
        site_node.put("ion", site.ion_name);
        boost::property_tree::ptree pos_node;
        pos_node.put("x", mc[0]); pos_node.put("y", mc[1]); pos_node.put("z", mc[2]);
        site_node.add_child("position", pos_node);
        site_node.put("ideal_cn", site.ideal_cn);
        site_node.put("geometry", metal_geometry_name(site.geometry));
        site_node.put("cn_cutoff_A", site.cn_cutoff);
        site_node.put("site_occupancy.typed_rigid_donors", site.occupied_cn);
        site_node.put("site_occupancy.geometric_nos_count", site.geometric_cn);
        site_node.put("site_occupancy.water_donors", site.water_donors);
        site_node.put("site_occupancy.ligand_cn_target", site.ligand_cn_target_effective);
        site_node.put("profile.matched", site.profile_matched);
        if (site.profile_matched) {
            site_node.put("profile.description", site.profile_description);
            site_node.put("profile.source_pdb", site.profile_source_pdb);
            if (!site.profile_notes.empty()) site_node.put("profile.notes", site.profile_notes);
        }

        // ---- donors of the complete sphere, with chemistry ------
        // (a) rigid receptor donors
        boost::property_tree::ptree rd_node;
        fl cn_rigid = 0;
        for (std::size_t d = 0; d < site.rigid_donors.size(); ++d) {
            const metal_scoring::rigid_donor_info& rd = site.rigid_donors[d];
            const fl dist = std::sqrt(sqr(rd.coords - mc));
            if (site.include_waters_in_target || rd.cls != DONOR_CLASS_WATER_O) cn_rigid += 1.0;
            boost::property_tree::ptree d_node;
            d_node.put("atom", rd.atom_name.empty() ? "?" : rd.atom_name);
            d_node.put("residue", rd.res_name.empty() ? "?" : rd.res_name);
            d_node.put("resnum", rd.res_num.empty() ? "?" : rd.res_num);
            d_node.put("chain", rd.chain.empty() ? "-" : rd.chain);
            d_node.put("donor_class", metal_donor_class_name(rd.cls));
            d_node.put("distance_A", dist);
            d_node.put("origin", "rigid_receptor");
            rd_node.push_back(std::make_pair("", d_node));
        }
        site_node.add_child("rigid_donors", rd_node);

        // (b) movable donors of the current pose (ligand and flex side chains)
        boost::property_tree::ptree md_node;
        flv movable_r;
        szv movable_idx;
        for (sz i = 0; i < m_model.num_movable_atoms(); ++i) {
            const atom& a = m_model.atoms[i];
            // 1.1.7-f: same chemistry-first membership as the engine
            if (!m_metal_scoring.movable_is_donor_idx(m_model, i)) continue;
            vec diff; diff = m_model.coords[i] - mc;
            const fl r = std::sqrt(sqr(diff));
            if (r >= site.cn_cutoff) continue;
            // D3 fix (1.1.3) + 1.1.7-i (§4 del plan V2): the shell weight is
            // the SAME centralized COMPACT function the engine consumes
            // (metal_cn_shell_weight_compact: historical sigmoid inside the
            // sphere, quintic-tapered to exactly 0 at cn_cutoff). Until
            // 1.1.7-dev the profile reported the bare historical sigmoid
            // (metal_cn_shell_weight), so a donor at 3.0 A of a 3.1 A cutoff
            // reported 0.001773 while the engine scored 0.000372 (4.76x):
            // the profile described a magnitude the engine no longer
            // computes. Engine and profile now share one truth.
            const fl s = metal_cn_shell_weight_compact(site.cn_cutoff, r);
            movable_r.push_back(r);
            movable_idx.push_back(i);
            std::string rec, aname, resname, resnum; char chain;
            const bool ctx = m_model.atom_context_info(i, false, rec, aname, resname, chain, resnum);
            boost::property_tree::ptree d_node;
            d_node.put("atom_index", i);
            d_node.put("atom", ctx ? aname : "?");
            d_node.put("residue", ctx ? resname : (m_model.is_atom_in_ligand(i) ? "ligand" : "flex"));
            d_node.put("resnum", ctx ? resnum : "-");
            d_node.put("chain", ctx ? std::string(1, chain == ' ' ? '-' : chain) : "-");
            // D5 fix (1.1.4): the class is the ENGINE's cached classification
            // (SMILES molecular graph for ligand donors, residue records for
            // flexible side chains, element fallback otherwise) - the profile
            // and the scoring share one source of truth; previously this
            // block re-implemented the element fallback and could disagree
            // with the classes the energy actually used.
            d_node.put("donor_class",
                       metal_donor_class_name(m_metal_scoring.movable_donor_class(m_model, i)));
            d_node.put("donor_class_source",
                       donor_chem_source_name(m_metal_scoring.movable_donor_chem_source(m_model, i)));
            d_node.put("distance_A", r);
            d_node.put("smooth_weight", s);
            d_node.put("origin", m_model.is_atom_in_ligand(i) ? "ligand" : "flex");
            md_node.push_back(std::make_pair("", d_node));
        }
        site_node.add_child("movable_donors", md_node);

        // coordination number of the pose (smooth movable + hard rigid).
        // D3 fix (1.1.3): centralized shell weight, same as the engine.
        // 1.1.7-i (§4 del plan V2): the COMPACT weight, matching the per-donor
        // smooth_weight above and the engine's CN term.
        fl cn_mov = 0;
        for (std::size_t d = 0; d < movable_r.size(); ++d)
            cn_mov += metal_cn_shell_weight_compact(site.cn_cutoff, movable_r[d]);
        site_node.put("coordination_number.rigid", cn_rigid);
        site_node.put("coordination_number.movable_smooth", cn_mov);
        site_node.put("coordination_number.total", cn_rigid + cn_mov);
        site_node.put("coordination_number.integer_within_cutoff",
                     (int)(site.rigid_donors.size() + movable_r.size()));

        // ---- coordination angles over the complete sphere ----------
        boost::property_tree::ptree angs_node;
        struct SphereDonor {
            vec pos; std::string label; std::string origin;
        };
        std::vector<SphereDonor> sphere;
        for (std::size_t d = 0; d < site.rigid_donors.size(); ++d) {
            const metal_scoring::rigid_donor_info& rd = site.rigid_donors[d];
            sphere.push_back(SphereDonor{rd.coords,
                rd.res_name + rd.res_num + ":" + rd.atom_name, "rigid"});
        }
        for (std::size_t d = 0; d < movable_idx.size(); ++d) {
            std::ostringstream os;
            os << (m_model.is_atom_in_ligand(movable_idx[d]) ? "lig:" : "flex:")
               << movable_idx[d];
            sphere.push_back(SphereDonor{m_model.coords[movable_idx[d]], os.str(), "movable"});
        }
        for (std::size_t a = 0; a < sphere.size(); ++a) {
            for (std::size_t b = a + 1; b < sphere.size(); ++b) {
                // skip rigid-rigid: constants of the receptor (not energies)
                if (sphere[a].origin == "rigid" && sphere[b].origin == "rigid") continue;
                vec u; u = sphere[a].pos - mc;
                vec v; v = sphere[b].pos - mc;
                const fl ru = u.norm(), rv = v.norm();
                if (ru < epsilon_fl || rv < epsilon_fl) continue;
                const fl cos_t = (u * v) / (ru * rv);
                const fl ang = std::acos((std::max)(-1.0, (std::min)(1.0, (double)cos_t))) * 180.0 / pi;
                boost::property_tree::ptree a_node;
                a_node.put("donor1", sphere[a].label);
                a_node.put("donor2", sphere[b].label);
                a_node.put("angle_deg", ang);
                a_node.put("type", (sphere[a].origin == "rigid" || sphere[b].origin == "rigid")
                              ? "rigid-movable" : "movable-movable");
                a_node.put("computed_by_engine",
                           (sphere[a].origin == "rigid" || sphere[b].origin == "rigid")
                               ? true : true); // both enter term (c) of the energy
                angs_node.push_back(std::make_pair("", a_node));
            }
        }
        site_node.add_child("coordination_angles", angs_node);

        // ---- 1.1.5 (F5/D7): global sphere-geometry metric ----------------
        // angular RMS deviation of the COMPLETE sphere from the ideal
        // geometry after the optimal donor->ideal-vertex assignment under
        // the optimal rigid rotation. REPORTING-ONLY: no energy is attached
        // to it (the energy keeps its pairwise angle term).
        {
            metal_scoring::sphere_geometry_result sg =
                m_metal_scoring.sphere_geometry_metric(m_model, k);
            boost::property_tree::ptree sg_node;
            sg_node.put("geometry", metal_geometry_name(site.geometry));
            sg_node.put("n_donors_in_shell", sg.n_donors);
            sg_node.put("n_ideal_positions", sg.n_ideal_positions);
            sg_node.put("n_matched", sg.n_matched);
            sg_node.put("n_vacancies", sg.n_vacancies);
            sg_node.put("n_extra_donors", sg.n_extra_donors);
            sg_node.put("defined", sg.defined);
            sg_node.put("angular_rms_deg", sg.defined ? sg.angular_rms_deg : -1.0);
            sg_node.put("max_deviation_deg", sg.defined ? sg.max_dev_deg : -1.0);
            sg_node.put("note", sg.note);
            sg_node.put("method",
                       "RMS angular deviation of the complete sphere from the ideal "
                       "geometry after the optimal assignment of donors to ideal "
                       "vertex positions under the optimal rigid rotation "
                       "(alternating Kabsch/Hungarian from deterministic seeds); "
                       "structural metric only, no energy attached");
            if (sg.defined) {
                boost::property_tree::ptree pairs_node;
                for (std::size_t p = 0; p < sg.matched_labels.size(); ++p) {
                    boost::property_tree::ptree pn;
                    pn.put("donor", sg.matched_labels[p]);
                    pn.put("deviation_deg", sg.matched_dev_deg[p]);
                    pairs_node.push_back(std::make_pair("", pn));
                }
                sg_node.add_child("matched_pairs", pairs_node);
            }
            site_node.add_child("sphere_geometry", sg_node);
        }

        // ---- 1.1.5 (F5): ligand-metal interaction taxonomy ------------------
        // every LIGAND coordination donor within the exploration radius of
        // this site's ion, classified with separated geometric / chemical /
        // energetic evidence; never from proximity alone. Thresholds are
        // reporting heuristics (docs/LIMITATIONS.md), not energies.
        boost::property_tree::ptree tax_node;
        flv tax_ideal_angles;
        metal_geometry_ideal_angles(site.geometry, tax_ideal_angles);
        int best_contact_level = 0, best_contact_rank = 0;
        std::string best_contact_uncertainty;
        for (sz i = 0; i < m_model.num_movable_atoms(); ++i) {
            if (!m_model.is_atom_in_ligand(i)) continue;
            const atom& la = m_model.atoms[i];
            // 1.1.7-f: same chemistry-first membership as the engine
            if (!m_metal_scoring.movable_is_donor_idx(m_model, i)) continue;
            vec d2m; d2m = m_model.coords[i] - mc;
            const fl r = std::sqrt(sqr(d2m));
            if (r >= metal_vdw_cutoff || r < epsilon_fl) continue;

            const metal_donor_class cls = m_metal_scoring.movable_donor_class(m_model, i);
            const donor_chem_source chem = m_metal_scoring.movable_donor_chem_source(m_model, i);
            const fl d0 = m_metal_scoring.donor_target_distance_at(m_model, k, la, cls);
            const fl e_pair = m_metal_scoring.pair_energy_at(m_model, k, la, cls, r);
            const bool in_shell = r < site.cn_cutoff;
            const bool too_short = r < d0 - tax_tol_short;
            const bool too_long  = r > d0 + tax_tol_long;
            const bool dist_ok = !too_short && !too_long;
            const bool chem_ok = donor_class_recognized(cls);
            const bool energy_ok = e_pair < 0;

            // orientation evidence: deviation of the angle to every OTHER
            // donor of the sphere from the nearest ideal angle of the geometry
            bool has_others = false;
            fl min_orient_dev = max_fl;
            for (std::size_t s2 = 0; s2 < sphere.size(); ++s2) {
                // skip this very donor (movable donors inside the shell are
                // in 'sphere' with their current coordinates)
                if (std::fabs(sphere[s2].pos[0] - m_model.coords[i][0]) < 1e-9
                    && std::fabs(sphere[s2].pos[1] - m_model.coords[i][1]) < 1e-9
                    && std::fabs(sphere[s2].pos[2] - m_model.coords[i][2]) < 1e-9) continue;
                vec u; u = m_model.coords[i] - mc;
                vec v; v = sphere[s2].pos - mc;
                const fl ru = u.norm(), rv = v.norm();
                if (ru < epsilon_fl || rv < epsilon_fl) continue;
                const fl cos_t = (u * v) / (ru * rv);
                const fl ang = std::acos((std::max)(-1.0, (std::min)(1.0, (double)cos_t))) * 180.0 / pi;
                fl best_dev = max_fl;
                for (std::size_t ia = 0; ia < tax_ideal_angles.size(); ++ia) {
                    const fl dev = std::fabs(ang - tax_ideal_angles[ia]);
                    if (dev < best_dev) best_dev = dev;
                }
                has_others = true;
                if (best_dev < min_orient_dev) min_orient_dev = best_dev;
            }
            const bool orient_evaluable = in_shell && has_others;
            const bool orient_ok = (!orient_evaluable) || min_orient_dev <= tax_orient_tol_deg;

            // ---- classification (explicit rules; see docs/LIMITATIONS.md) ----
            int level;
            std::string uncertainty;
            std::vector<std::string> reasons;
            if (!in_shell) {
                level = 1; uncertainty = "high";
                reasons.push_back("outside the coordination shell: proximity alone does not demonstrate coordination");
            } else if (too_short) {
                level = 7; uncertainty = "high";
                reasons.push_back("severe overlap: proximity contradicts the class target distance");
            } else if (!too_long) {
                if (chem_ok && energy_ok && orient_ok) {
                    level = 3;
                    if (chem == DONOR_CHEM_SMILES_GRAPH && orient_evaluable) {
                        uncertainty = "low";
                    } else {
                        uncertainty = "moderate";
                        if (chem != DONOR_CHEM_SMILES_GRAPH)
                            reasons.push_back("donor chemistry not from the SMILES molecular graph");
                        if (!orient_evaluable)
                            reasons.push_back("orientation not evaluable (no other donor in the sphere)");
                    }
                } else {
                    level = 2;
                    uncertainty = energy_ok ? "moderate" : "high";
                    if (!chem_ok) reasons.push_back("element-level donor chemistry (fallback class)");
                    if (!energy_ok) reasons.push_back("repulsive pair energy at this distance");
                    if (!orient_ok) reasons.push_back("orientation incompatible with the ideal angles");
                }
            } else {
                level = 1; uncertainty = "high";
                reasons.push_back("inside the coordination shell but beyond the class target distance window");
            }
            if (level == 1) ++tax_count_l1;
            else if (level == 2) ++tax_count_l2;
            else if (level == 3) ++tax_count_l3;
            else if (level == 7) ++tax_count_l7;
            {
                const int rank = taxonomy_level_rank(level);
                if (rank > best_contact_rank) {
                    best_contact_rank = rank;
                    best_contact_level = level;
                    best_contact_uncertainty = uncertainty;
                }
            }

            std::string rec, aname, resname, resnum; char chain;
            const bool ctx = m_model.atom_context_info(i, false, rec, aname, resname, chain, resnum);
            boost::property_tree::ptree c_node;
            c_node.put("atom_index", i);
            c_node.put("atom", ctx ? aname : "?");
            c_node.put("donor_class", metal_donor_class_name(cls));
            c_node.put("donor_class_source", donor_chem_source_name(chem));
            c_node.put("distance_A", r);
            c_node.put("target_distance_A", d0);
            c_node.put("in_coordination_shell", in_shell);
            c_node.put("classification", taxonomy_level_name(level));
            c_node.put("classification_level", level);
            c_node.put("uncertainty", uncertainty);
            boost::property_tree::ptree reasons_node;
            for (std::size_t rq = 0; rq < reasons.size(); ++rq) {
                boost::property_tree::ptree rn;
                rn.put("", reasons[rq]);
                reasons_node.push_back(std::make_pair("", rn));
            }
            c_node.add_child("uncertainty_reasons", reasons_node);

            boost::property_tree::ptree ev;
            boost::property_tree::ptree geo_ev;
            geo_ev.put("in_coordination_shell", in_shell);
            geo_ev.put("distance_A", r);
            geo_ev.put("target_distance_A", d0);
            geo_ev.put("distance_compatible", dist_ok);
            geo_ev.put("min_angle_deviation_deg", orient_evaluable ? min_orient_dev : -1.0);
            geo_ev.put("orientation_status", !orient_evaluable ? "not_evaluable"
                            : (orient_ok ? "compatible" : "incompatible"));
            ev.add_child("geometric", geo_ev);
            boost::property_tree::ptree chem_ev;
            chem_ev.put("donor_class", metal_donor_class_name(cls));
            chem_ev.put("donor_class_source", donor_chem_source_name(chem));
            chem_ev.put("recognized_donor_class", chem_ok);
            ev.add_child("chemical", chem_ev);
            boost::property_tree::ptree en_ev;
            en_ev.put("pair_energy_unweighted_kcal_mol", e_pair);
            en_ev.put("favorable", energy_ok);
            en_ev.put("computed_by_engine", true);
            en_ev.put("note", "unweighted AD4 12-6 pair value the engine evaluates for this "
                              "donor; its weighted contribution enters the affinity exactly "
                              "once through the site energies node");
            ev.add_child("energetic", en_ev);
            c_node.add_child("evidence", ev);
            tax_node.push_back(std::make_pair("", c_node));
        }
        site_node.add_child("ligand_metal_interactions", tax_node);

        // ---- 1.1.5 (F5): water-mediated coordination (level 4) --------------
        // rigid water coordinating the metal + ligand heavy atom within the
        // H-bond-like distance of it: geometric evidence only (the engine
        // computes no independent bridge energy for this interaction).
        boost::property_tree::ptree wb_node;
        for (std::size_t d = 0; d < site.rigid_donors.size(); ++d) {
            const metal_scoring::rigid_donor_info& rd = site.rigid_donors[d];
            if (rd.cls != DONOR_CLASS_WATER_O) continue;
            const fl r_mw = std::sqrt(sqr(rd.coords - mc));
            fl best = max_fl; sz best_i = max_sz;
            for (sz i = 0; i < m_model.num_movable_atoms(); ++i) {
                if (!m_model.is_atom_in_ligand(i)) continue;
                if (m_model.atoms[i].is_hydrogen()) continue;
                const fl dd = std::sqrt(sqr(m_model.coords[i] - rd.coords));
                if (dd < best) { best = dd; best_i = i; }
            }
            if (best_i == max_sz || best > tax_water_bridge_dist_A) continue;
            boost::property_tree::ptree b;
            b.put("water", rd.res_name + rd.res_num + ":" + rd.atom_name);
            boost::property_tree::ptree wp;
            wp.put("x", rd.coords[0]); wp.put("y", rd.coords[1]); wp.put("z", rd.coords[2]);
            b.add_child("water_position", wp);
            b.put("metal_water_distance_A", r_mw);
            b.put("ligand_atom_index", best_i);
            b.put("ligand_water_distance_A", best);
            b.put("classification", "water_mediated");
            b.put("classification_level", 4);
            b.put("evidence", "geometric_only");
            b.put("note", "the water is part of the rigid receptor and coordinates the "
                          "metal; the bridge is reported as geometric evidence and no "
                          "independent bridge energy is calculated");
            wb_node.push_back(std::make_pair("", b));
            ++tax_count_bridges;
        }
        site_node.add_child("water_bridges", wb_node);

        // ---- 1.1.5 (F5): second-sphere residues (level 5) ------------------
        // rigid N/O/S atoms OUTSIDE the coordination shell but within the
        // metal neighborhood: they shape the site environment without
        // coordinating the ion (e.g. Met340 in the B4GalT1 profile).
        // 1.1.5.1 closing fix of F5: residue-level attribution. A residue
        // that already coordinates the ion through ANY first-sphere donor
        // (rigid or flexible) is a FIRST-sphere residue and is EXCLUDED
        // from this list: its remaining N/O/S atoms (the non-coordinating
        // OD1 of a monodentate Asp, the backbone O of a bidentate Asp, ND1
        // of a His coordinating through NE2) belong to the coordination
        // sphere, not to the second-sphere environment.
        {
            // residues with at least one first-sphere donor at this site
            // (same residue identity as the profile reports: res_name +
            // res_num + chain, blank chains normalized to '-')
            std::vector<std::string> first_sphere_res;
            for (std::size_t d = 0; d < site.rigid_donors.size(); ++d) {
                const metal_scoring::rigid_donor_info& rd = site.rigid_donors[d];
                if (rd.res_name.empty() && rd.res_num.empty()) continue; // no identity
                const std::string ch = (rd.chain.empty() || rd.chain[0] == ' ')
                                     ? "-" : rd.chain;
                first_sphere_res.push_back(rd.res_name + rd.res_num + ch);
            }
            // flexible side chains coordinating the ion: same rule (the
            // ligand is not a receptor residue and is skipped)
            for (sz i = 0; i < m_model.num_movable_atoms(); ++i) {
                if (m_model.is_atom_in_ligand(i)) continue;
                // 1.1.7-f: same chemistry-first membership as the engine
                if (!m_metal_scoring.movable_is_donor_idx(m_model, i)) continue;
                vec d2m; d2m = m_model.coords[i] - mc;
                const fl dist = std::sqrt(sqr(d2m));
                if (dist >= site.cn_cutoff) continue; // first sphere only
                std::string rec, aname, resname, resnum; char chain;
                if (!m_model.atom_context_info(i, false, rec, aname, resname, chain, resnum))
                    continue;
                if (resname.empty() && resnum.empty()) continue;
                const std::string ch = (chain == ' ') ? "-" : std::string(1, chain);
                first_sphere_res.push_back(resname + resnum + ch);
            }
            struct ss_entry { std::string res, num, chain, atom; fl dist; metal_donor_class cls; };
            std::vector<ss_entry> entries;
            for (sz j = 0; j < m_model.grid_atoms.size(); ++j) {
                if (j == site.metal_grid_index) continue;
                const atom& ra = m_model.grid_atoms[j];
                if (ra.el != EL_TYPE_N && ra.el != EL_TYPE_O && ra.el != EL_TYPE_S) continue;
                vec d2m; d2m = ra.coords - mc;
                const fl dist = std::sqrt(sqr(d2m));
                if (dist <= site.cn_cutoff || dist > tax_second_sphere_A) continue;
                std::string rec, aname, resname, resnum; char chain;
                if (!m_model.atom_context_info(j, true, rec, aname, resname, chain, resnum))
                    continue;
                const std::string el_str = (ra.el == EL_TYPE_N) ? "N"
                                         : (ra.el == EL_TYPE_O) ? "O" : "S";
                ss_entry e = { resname, resnum, std::string(1, chain == ' ' ? '-' : chain),
                               aname, dist, classify_metal_donor(el_str, resname, aname) };
                entries.push_back(e);
            }
            std::sort(entries.begin(), entries.end(),
                      [](const ss_entry& a, const ss_entry& b) { return a.dist < b.dist; });
            boost::property_tree::ptree ss_node;
            std::vector<std::string> seen_res;
            for (std::size_t e = 0; e < entries.size() && seen_res.size() < 12; ++e) {
                const ss_entry& se = entries[e];
                const std::string key = se.res + se.num + se.chain;
                // residue already coordinating the ion through one of its
                // atoms: first sphere, not second sphere (1.1.5.1)
                bool first_sphere = false;
                for (std::size_t q = 0; q < first_sphere_res.size(); ++q)
                    if (first_sphere_res[q] == key) { first_sphere = true; break; }
                if (first_sphere) continue;
                bool dup = false;
                for (std::size_t q = 0; q < seen_res.size(); ++q)
                    if (seen_res[q] == key) { dup = true; break; }
                if (dup) continue;
                seen_res.push_back(key);
                boost::property_tree::ptree n;
                n.put("residue", se.res.empty() ? "?" : se.res);
                n.put("resnum", se.num.empty() ? "?" : se.num);
                n.put("chain", se.chain.empty() ? "-" : se.chain);
                n.put("atom", se.atom.empty() ? "?" : se.atom);
                n.put("donor_class", metal_donor_class_name(se.cls));
                n.put("distance_A", se.dist);
                n.put("classification", "second_sphere");
                n.put("classification_level", 5);
                n.put("evidence", "geometric_only");
                n.put("note", "residue near the metal without direct coordination and "
                              "without any first-sphere donor of its own; residues that "
                              "coordinate the ion (monodentate or bidentate) are excluded "
                              "from this list by construction");
                ss_node.push_back(std::make_pair("", n));
                ++tax_count_second_sphere;
            }
            site_node.add_child("second_sphere_residues", ss_node);
        }

        // ---- 1.1.5 (F5): site classification -------------------------------
        {
            int site_level = 0;
            std::string site_unc;
            std::string basis;
            // candidates: the strongest ligand-donor contact and, if a water
            // bridge exists, the water-mediated level (rank 5 > proximity 4)
            const bool has_bridge = !wb_node.empty();
            const int rank_contact = best_contact_rank;
            const int rank_bridge = has_bridge ? taxonomy_level_rank(4) : 0;
            if (rank_bridge > rank_contact) {
                site_level = 4;
                site_unc = "moderate";
                basis = "no direct ligand donor in the coordination shell; water "
                        "bridge(s) reported as geometric evidence (see water_bridges)";
            } else if (rank_contact > 0) {
                site_level = best_contact_level;
                site_unc = best_contact_uncertainty;
                basis = "strongest ligand-donor contact at this site "
                        "(see ligand_metal_interactions)";
            } else {
                bool lig_near = false;
                for (sz i = 0; i < m_model.num_movable_atoms() && !lig_near; ++i) {
                    if (!m_model.is_atom_in_ligand(i)) continue;
                    if (m_model.atoms[i].is_hydrogen()) continue;
                    const fl dd = std::sqrt(sqr(m_model.coords[i] - mc));
                    if (dd <= metal_vdw_cutoff) lig_near = true;
                }
                site_level = lig_near ? 6 : 0;
                basis = lig_near
                    ? "ligand atoms within the exploration radius but no coordination "
                      "evidence (no donor in the shell, no water bridge)"
                    : "no ligand atom within the exploration radius of this site";
            }
            site_node.put("classification",
                          site_level == 0 ? "no_ligand_contact" : taxonomy_level_name(site_level));
            site_node.put("classification_level", site_level);
            site_node.put("classification_basis", basis);
            if (!site_unc.empty()) site_node.put("uncertainty", site_unc);
            site_tax_info st; st.ion = site.ion_name; st.level = site_level;
            site_tax.push_back(st);
        }

        // ---- expected-residue checks (profile provenance) ----------
        if (!site.validations.empty()) {
            boost::property_tree::ptree val_node;
            for (std::size_t v = 0; v < site.validations.size(); ++v) {
                const metal_scoring::site_info::residue_validation& vv = site.validations[v];
                boost::property_tree::ptree n;
                n.put("residue", vv.resname.empty() ? "?" : vv.resname);
                n.put("resnum", vv.resnum.empty() ? "?" : vv.resnum);
                n.put("chain", vv.chain.empty() ? "-" : vv.chain);
                n.put("role", vv.role);
                n.put("found", vv.found);
                n.put("min_dist_to_metal_A", vv.min_dist == max_fl ? -1.0 : vv.min_dist);
                n.put("status", vv.status);
                val_node.push_back(std::make_pair("", n));
            }
            site_node.add_child("expected_residue_checks", val_node);
        }

        // ---- metal energies attributed to this pose's ligand ------
        // D2 fix (1.1.2): the per-term values are the WEIGHTED contributions,
        // so they sum to total_ligand_contribution == the metal energy
        // included in the pose affinity (coherent with the pose node's
        // metal_ligand_contribution_kcal_mol and with REMARK VIM METAL). The
        // unweighted terms and the active weights are reported as informative
        // sub-nodes. Previously the terms were unweighted and their sum
        // disagreed with the included total.
        {
            fl e_vdw_all, e_cn_all, e_geom_all, e_vdw_flex, e_cn_flex, e_geom_flex;
            int n_contacts_m;
            metal_breakdown(e_vdw_all, e_cn_all, e_geom_all, e_vdw_flex, e_cn_flex, e_geom_flex, n_contacts_m);
            const fl w_vdw = m_metal_scoring.weight_vdw();
            const fl w_cn  = m_metal_scoring.weight_cn();
            const fl w_geom= m_metal_scoring.weight_geom();
            const fl vdw_lig   = e_vdw_all  - e_vdw_flex;   // unweighted
            const fl cn_lig    = e_cn_all   - e_cn_flex;
            const fl geom_lig  = e_geom_all - e_geom_flex;
            boost::property_tree::ptree en;
            // weighted per-term ligand contributions: sum == included total
            en.put("pair_vdw_kcal_mol", w_vdw * vdw_lig);
            en.put("cn_penalty_kcal_mol", w_cn * cn_lig);
            en.put("geometry_bonus_kcal_mol", w_geom * geom_lig);
            en.put("total_ligand_contribution_kcal_mol",
                  w_vdw * vdw_lig + w_cn * cn_lig + w_geom * geom_lig);
            // informative: unweighted terms (geometry-only quantities,
            // independent of the scoring weights)
            en.put("unweighted.pair_vdw_kcal_mol", vdw_lig);
            en.put("unweighted.cn_penalty_kcal_mol", cn_lig);
            en.put("unweighted.geometry_bonus_kcal_mol", geom_lig);
            en.put("unweighted.total_kcal_mol", vdw_lig + cn_lig + geom_lig);
            // the active weights (same values used by the engine)
            boost::property_tree::ptree w_node;
            w_node.put("vdw", w_vdw);
            w_node.put("cn", w_cn);
            w_node.put("geom", w_geom);
            en.add_child("weights", w_node);
            en.put("computed_by_engine", true);
            en.put("attribution", "per-term WEIGHTED contributions of metal(ALL donors) - "
                  "metal(FLEX donors); the weighted terms sum to "
                  "total_ligand_contribution == the metal energy included in the "
                  "pose affinity; the unweighted values are informative");
            site_node.add_child("energies", en);
        }
        sites_node.push_back(std::make_pair("", site_node));
    }
    root.add_child("metal_sites", sites_node);

    // ---- 1.1.5 (F5): pose-level metal interaction classification ---------
    // states which of the representable situations this pose evidences:
    // direct coordination / water-mediated / binding without metal
    // interaction / proximity only / ambiguous. Second-sphere information
    // (level 5) is reported per site (second_sphere_residues).
    {
        boost::property_tree::ptree pc;
        int pose_level = 0;
        std::string pose_class;
        if (site_tax.empty()) {
            pose_class = m_metal_scoring.enabled()
                ? "no_ligand_contact" : "not_applicable";
        } else {
            int best_rank = 0;
            for (std::size_t s = 0; s < site_tax.size(); ++s) {
                const int rank = taxonomy_level_rank(site_tax[s].level);
                if (rank > best_rank) { best_rank = rank; pose_level = site_tax[s].level; }
            }
            switch (pose_level) {
                case 3: case 2: pose_class = "direct_coordination"; break;
                case 7:        pose_class = "ambiguous"; break;
                case 1:        pose_class = "proximity_only"; break;
                case 4:        pose_class = "water_mediated"; break;
                case 6:        pose_class = "no_metal_interaction"; break;
                default:       pose_class = "no_ligand_contact"; break;
            }
        }
        pc.put("classification", pose_class);
        pc.put("level", pose_level);
        boost::property_tree::ptree site_list;
        for (std::size_t s = 0; s < site_tax.size(); ++s) {
            boost::property_tree::ptree sn;
            sn.put("site", s + 1);
            sn.put("ion", site_tax[s].ion);
            sn.put("classification", site_tax[s].level == 0
                      ? "no_ligand_contact" : taxonomy_level_name(site_tax[s].level));
            sn.put("level", site_tax[s].level);
            site_list.push_back(std::make_pair("", sn));
        }
        pc.add_child("sites", site_list);
        boost::property_tree::ptree counts;
        counts.put("proximity_contacts", tax_count_l1);
        counts.put("coordination_plausible", tax_count_l2);
        counts.put("coordination_favored", tax_count_l3);
        counts.put("ambiguous", tax_count_l7);
        counts.put("water_bridges", tax_count_bridges);
        counts.put("second_sphere_residues", tax_count_second_sphere);
        pc.add_child("interaction_counts", counts);
        pc.put("note", "levels: 1 proximity contact, 2 geometrically plausible "
                       "coordination, 3 model-favored coordination, 4 water-mediated "
                       "coordination, 5 second sphere (per-site residue lists), 6 binding "
                       "without metal interaction, 7 ambiguous evidence. The four binding "
                       "situations (direct, water-mediated, second-sphere environment, no "
                       "metal interaction) are representable without forcing direct "
                       "coordination on the ligand.");
        root.add_child("pose_metal_classification", pc);
    }

    // ---- 1.1.5 (F5/D6): coordination-number policy (documented semantics) ----
    {
        boost::property_tree::ptree pol;
        pol.put("mode", m_metal_scoring.cn_strict() ? "strict" : "lenient");
        pol.put("lenient_semantics",
                "over-coordination only is penalized; under-coordination and the "
                "absence of ligand coordination are NOT penalized (a non-coordinating "
                "binding pose stays a valid outcome)");
        pol.put("strict_semantics",
                "ANY deviation from the coordination-number target is penalized, "
                "including under-coordination; an explicit opt-in via --metal_cn_strict");
        boost::property_tree::ptree tgt_list;
        for (std::size_t k = 0; k < sites.size(); ++k) {
            if (sites[k].ligand_cn_target < 0) continue;
            boost::property_tree::ptree tn;
            tn.put("site", k + 1);
            tn.put("ion", sites[k].ion_name);
            tn.put("ligand_cn_target", sites[k].ligand_cn_target);
            tn.put("semantics", "explicit ligand CN target: only LIGAND donors count "
                                "toward it; flexible receptor donors neither fill nor "
                                "deplete a ligand-specific target, and the ligand's "
                                "deviation is attributed exactly once to the ligand "
                                "contribution");
            tgt_list.push_back(std::make_pair("", tn));
        }
        pol.add_child("explicit_ligand_cn_target_sites", tgt_list);
        root.add_child("metal_cn_policy", pol);
    }

    // ---- conventional ligand-receptor contacts ------------------------------
    // every contact within 5 A of a ligand atom: distance + the pair energy
    // actually computed by the engine (attributed by atom-type family), with
    // receptor residue identity from the rigid context.
    boost::property_tree::ptree contacts_node;
    std::vector<std::string> csv_rows;
    csv_rows.push_back("family,ligand_atom_index,ligand_atom_type,receptor_atom_name,"
                       "receptor_residue,receptor_resnum,receptor_chain,distance_A,"
                       "pair_energy_kcal_mol,computed_by_engine");
    int n_hbond = 0, n_hydrophobic = 0, n_vdw = 0, n_repulsive = 0, n_metal = 0;
    for (sz i = 0; i < m_model.num_movable_atoms(); ++i) {
        if (!m_model.is_atom_in_ligand(i)) continue;
        const atom& la = m_model.atoms[i];
        if (la.is_hydrogen()) continue;
        for (sz j = 0; j < m_model.grid_atoms.size(); ++j) {
            const atom& ra = m_model.grid_atoms[j];
            if (ra.is_hydrogen()) continue;
            vec diff; diff = m_model.coords[i] - ra.coords;
            const fl r2 = sqr(diff);
            if (r2 > 25.0) continue; // 5 A scan radius
            const fl r = std::sqrt(r2);
            std::string rec, aname, resname, resnum; char chain;
            m_model.atom_context_info(j, true, rec, aname, resname, chain, resnum);
            std::string chain_s(1, chain == ' ' ? '-' : chain);

            const bool metal_pair = (ra.el == EL_TYPE_Met) && m_metal_scoring.is_metal_ion(ra)
                                    && m_metal_scoring.movable_is_donor_idx(m_model, i);
            fl pair_e = 0;
            std::string family;
            if (r2 < m_precalculated_sf.cutoff_sqr()) {
                const sz tpi = get_type_pair_index(atom_type::XS, la, ra);
                pair_e = m_precalculated_sf.eval_fast(tpi, r2);
            } else {
                pair_e = 0;
            }
            if (metal_pair) {
                family = "metal_coordination";
                n_metal++;
            } else {
                family = contact_family(la, ra, pair_e);
                if (family == "hbond_family") n_hbond++;
                else if (family == "hydrophobic_family") n_hydrophobic++;
                else if (family == "repulsive") n_repulsive++;
                else n_vdw++;
            }

            boost::property_tree::ptree c_node;
            c_node.put("ligand_atom_index", i);
            c_node.put("receptor_atom", aname.empty() ? "?" : aname);
            c_node.put("receptor_residue", resname.empty() ? "?" : resname);
            c_node.put("receptor_resnum", resnum.empty() ? "?" : resnum);
            c_node.put("receptor_chain", chain_s);
            c_node.put("distance_A", r);
            if (metal_pair) {
                // donor-metal pair: the engine replaces the standard pair by the
                // specialized potential; report the replacement explicitly
                c_node.put("pair_energy_kcal_mol", pair_e);
                c_node.put("note", "standard map value replaced at scoring time by the metal coordination potential (excluded from maps)");
                c_node.put("computed_by_engine", false);
            } else {
                c_node.put("pair_energy_kcal_mol", pair_e);
                c_node.put("computed_by_engine", true);
            }
            c_node.put("family", family);
            c_node.put("ligand_atom_type", xs_name(la.xs));
            contacts_node.push_back(std::make_pair("", c_node));

            std::ostringstream csv;
            csv << family << "," << i << "," << xs_name(la.xs) << ","
                << (aname.empty() ? "?" : aname) << "," << (resname.empty() ? "?" : resname)
                << "," << (resnum.empty() ? "?" : resnum) << "," << chain_s << ","
                << fmt3(r) << "," << fmt3(pair_e) << ","
                << (metal_pair ? "no_replaced_by_metal_potential" : "yes");
            csv_rows.push_back(csv.str());
        }
    }
    root.add_child("contacts", contacts_node);

    boost::property_tree::ptree summary;
    summary.put("metal_coordination_pairs", n_metal);
    summary.put("hbond_family_contacts", n_hbond);
    summary.put("hydrophobic_family_contacts", n_hydrophobic);
    summary.put("vdw_family_contacts", n_vdw);
    summary.put("repulsive_contacts", n_repulsive);
    summary.put("note", "families are atom-type attributions of the single Vina pair "
                         "potential, not discrete energy terms");
    root.add_child("contact_summary", summary);

    // ---- catalytic residues near the ligand (from site profiles) -----------
    boost::property_tree::ptree cat_node;
    for (std::size_t k = 0; k < sites.size(); ++k) {
        for (std::size_t v = 0; v < sites[k].validations.size(); ++v) {
            const metal_scoring::site_info::residue_validation& vv = sites[k].validations[v];
            if (vv.role != "catalytic" && vv.role.find("catalytic") == std::string::npos) continue;
            // nearest distance of that residue's atoms to any ligand atom
            fl best = max_fl;
            for (sz j = 0; j < m_model.grid_atoms.size(); ++j) {
                std::string rec, aname, resname, resnum; char chain;
                if (!m_model.atom_context_info(j, true, rec, aname, resname, chain, resnum)) continue;
                if (!vv.resname.empty() && resname != vv.resname) continue;
                if (!vv.resnum.empty() && resnum != vv.resnum) continue;
                if (!vv.chain.empty() && chain != ' ' && std::string(1, chain) != vv.chain) continue;
                for (sz i = 0; i < m_model.num_movable_atoms(); ++i) {
                    if (!m_model.is_atom_in_ligand(i)) continue;
                    const fl d = std::sqrt(sqr(m_model.coords[i] - m_model.grid_atoms[j].coords));
                    if (d < best) best = d;
                }
            }
            boost::property_tree::ptree n;
            n.put("residue", vv.resname);
            n.put("resnum", vv.resnum);
            n.put("chain", vv.chain);
            n.put("min_distance_to_ligand_A", best == max_fl ? -1.0 : best);
            n.put("profile_status", vv.status);
            cat_node.push_back(std::make_pair("", n));
        }
    }
    root.add_child("catalytic_residues", cat_node);

    // ---- honest capabilities note ------------------------------------------
    root.put("electrostatics", "not_calculated: the vina/vinardo scoring functions "
                               "do not evaluate electrostatic energies");
    root.put("metal_geometric_identification", "coordination distances/angles are "
             "geometric observations; the metal energies listed per site are the "
             "quantities actually computed by the engine");

    // ---- write outputs ------------------------------------------------------
    const std::string json_path = prefix + ".json";
    const std::string csv_path = prefix + ".csv";
    std::ofstream json_out(json_path.c_str());
    if (!json_out) {
        std::cerr << "ERROR: cannot write interaction profile '" << json_path << "'\n";
        return;
    }
    boost::property_tree::write_json(json_out, root, true);
    json_out.close();

    std::ofstream csv_out(csv_path.c_str());
    if (!csv_out) {
        std::cerr << "ERROR: cannot write interaction profile '" << csv_path << "'\n";
        return;
    }
    for (std::size_t r = 0; r < csv_rows.size(); ++r)
        csv_out << csv_rows[r] << "\n";
    csv_out.close();

    if (m_verbosity > 0) {
        std::cout << "Vina-Ion-Metal: interaction profile written: "
                  << json_path << " and " << csv_path << "\n";
    }
}
