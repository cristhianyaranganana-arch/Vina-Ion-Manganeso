/*

  Vina-Ion-Metal - metal_parameters module

  Copyright (c) 2026, Vina-Ion-Metal developers
  Based on VinaMetal (Copyright (c) 2024-2026, Christian Yaranga Nana)
  and AutoDock Vina (Copyright (c) 2006-2010, The Scripps Research Institute)
  Licensed under the Apache License, Version 2.0.

  Sources of the built-in values (DO NOT INVENT - rule of the porting):
   - Rii, epsii, vol, solpar : AutoDock4 repository, file AD4.1_bound.dat
       Mg  line 98 | Ca line 105 | Mn line 107 | Fe line 109 | Zn line 111
       donors: N/NA/NS lines 91-95 (Rii 3.50, eps 0.160), O/OA/OS lines 96-97
       (Rii 3.20, eps 0.200), S/SA lines 102-103 (Rii 4.00, eps 0.200)
   - ideal CN, geometry, metal-donor distances : Harding,
       "Geometry of metal-ligand interactions in proteins", Acta Cryst. D 57
       (2001) 401-411 and Acta Cryst. D 62 (2006) 678-682.
   - Cu2+/Ni2+ are NOT calibrated in AD4 (see Scripps "how to add new atom
       types"): values below are PLACEHOLDER-UNVALIDATED estimates and must be
       refined or overridden through --metal_params.

  Vina-Ion-Metal note (audit #8): the orphan data/AD4Zn.dat file of VinaMetal
  was removed. The full AD4Zn directional model (TZ/ZA pseudoatoms) is NOT
  ported; if porting it, take the parameters from the upstream AutoDock
  repository (AD4Zn.dat, Scripps), not from this tree.

*/

#include "metal_parameters.h"
#include <boost/optional.hpp>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/json_parser.hpp>
#include <boost/algorithm/string.hpp>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <cctype>

metal_parameters::metal_parameters() {
    add_defaults();
}

void metal_parameters::add_defaults() {
    ions.clear();
    // F6: all ions start with class-level targets disabled (-1 = element level);
    // only Mn2+ carries the verified class table (see metal_parameters.h).
    metal_ion m;

    // ---------------- Zn2+ (AD4.1_bound.dat line 111) ----------------
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Zn2+"; m.element = "Zn"; m.ad_type = AD_TYPE_Zn;
    m.Rii = 1.48; m.epsii = 0.550; m.vol = 1.70; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 4; m.geometry = METAL_GEOM_TETRAHEDRAL;       // Harding 2001: tetrahedral dominant
    m.d_N = 2.05; m.d_O = 2.05; m.d_S = 2.32;                  // Harding 2001 Table 1
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 3.0;
    m.geom_bonus_max = 1.0;                                    // PLACEHOLDER: calibrated in benchmark phase
    ions.push_back(m);

    // ---------------- Mg2+ (AD4.1_bound.dat line 98) -----------------
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Mg2+"; m.element = "Mg"; m.ad_type = AD_TYPE_Mg;
    m.Rii = 1.30; m.epsii = 0.875; m.vol = 1.56; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 6; m.geometry = METAL_GEOM_OCTAHEDRAL;        // Harding 2001: octahedral dominant
    m.d_N = 2.10; m.d_O = 2.08; m.d_S = 2.50;
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 3.0;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);

    // ---------------- Ca2+ (AD4.1_bound.dat line 105) ----------------
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Ca2+"; m.element = "Ca"; m.ad_type = AD_TYPE_Ca;
    m.Rii = 1.98; m.epsii = 0.550; m.vol = 2.77; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 6; m.geometry = METAL_GEOM_OCTAHEDRAL;        // Harding 2001: CN 6-8, we use 6
    m.d_N = 2.45; m.d_O = 2.40; m.d_S = 2.80;
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 3.3;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);

    // ---------------- Mn2+ (AD4.1_bound.dat line 107) ----------------
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Mn2+"; m.element = "Mn"; m.ad_type = AD_TYPE_Mn;
    m.Rii = 1.30; m.epsii = 0.875; m.vol = 2.14; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 6; m.geometry = METAL_GEOM_OCTAHEDRAL;
    m.d_N = 2.20; m.d_O = 2.15; m.d_S = 2.45;      // Harding 2001 element means (fallback)
    // F6 (2026-11-28): ion-level per-class targets for Mn2+, recovered from
    // the MESPEUS 2024 database dump (see metal_parameters.h for the full
    // provenance note). Order: carboxylate_O, imidazole_N, water_O,
    // phosphate_O, hydroxyl_O, carbonyl_O, thiol_S.
    m.d_class[0] = 2.15;   // carboxylate_O (n = 32 034 contacts in MESPEUS)
    m.d_class[1] = 2.21;   // imidazole_N    (n = 13 635)
    m.d_class[2] = 2.19;   // water_O        (n = 16 863)
    m.d_class[3] = 2.15;   // phosphate_O    (ligand O donors, n ~ 2 000)
    m.d_class[4] = 2.17;   // hydroxyl_O     (n = 497)
    m.d_class[5] = 2.15;   // carbonyl_O     (n = 1 242, side-chain amide)
    m.d_class[6] = 2.35;   // thiol_S        (n = 358+; replaces the coarse
    // 1.1.7-h: backbone carbonyl split (MESPEUS 2.19 A, n=1830)
    m.d_class_backbone_carbonyl = 2.19;
                           // element-level d_S 2.45 at class level)
    m.cn_cutoff = 3.1;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);

    // ---------------- Fe2+ (AD4.1_bound.dat line 109, generic Fe) ----
    // NOTE: AD4 only defines generic "Fe". Oxidation-state-specific refinement
    // is a TODO; both entries currently use the AD4 generic values.
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Fe2+"; m.element = "Fe"; m.ad_type = AD_TYPE_Fe;
    m.Rii = 1.30; m.epsii = 0.010; m.vol = 1.84; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 6; m.geometry = METAL_GEOM_OCTAHEDRAL;
    m.d_N = 2.00; m.d_O = 2.00; m.d_S = 2.25;
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 3.0;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);

    // ---------------- Fe3+ (AD4.1_bound.dat line 109, generic Fe) ----
    // TODO: oxidation-state-specific parameters pending literature validation.
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Fe3+"; m.element = "Fe"; m.ad_type = AD_TYPE_Fe;
    m.Rii = 1.30; m.epsii = 0.010; m.vol = 1.84; m.solpar = -0.00110;
    m.formal_charge = 3;
    m.ideal_cn = 6; m.geometry = METAL_GEOM_OCTAHEDRAL;
    m.d_N = 2.00; m.d_O = 2.00; m.d_S = 2.25;
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 3.0;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);

    // ---------------- Cu2+ (NOT in AD4.1_bound.dat) ------------------
    // PLACEHOLDER-UNVALIDATED: estimate consistent with AD4 metal scales.
    // Must be validated or overridden via --metal_params (porting rule).
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Cu2+"; m.element = "Cu"; m.ad_type = AD_TYPE_Cu;
    m.Rii = 1.40; m.epsii = 0.550; m.vol = 1.70; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 4; m.geometry = METAL_GEOM_SQUARE_PLANAR;     // Jahn-Teller distorted Cu2+ (also see Vina issue #368 discussion)
    m.d_N = 2.00; m.d_O = 1.98; m.d_S = 2.22;
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 2.9;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);

    // ---------------- Ni2+ (NOT in AD4.1_bound.dat) ------------------
    // PLACEHOLDER-UNVALIDATED: estimate consistent with AD4 metal scales.
    m = metal_ion();
    m.d_class_backbone_carbonyl = -1;
    m.name = "Ni2+"; m.element = "Ni"; m.ad_type = AD_TYPE_Ni;
    m.Rii = 1.36; m.epsii = 0.550; m.vol = 1.70; m.solpar = -0.00110;
    m.formal_charge = 2;
    m.ideal_cn = 6; m.geometry = METAL_GEOM_OCTAHEDRAL;        // Harding 2006: six-coordinate dominant
    m.d_N = 2.05; m.d_O = 2.05; m.d_S = 2.25;
    for (int c = 0; c < 7; ++c) m.d_class[c] = -1.0;
    m.cn_cutoff = 3.0;
    m.geom_bonus_max = 1.0;
    ions.push_back(m);
}

sz metal_parameters::index_for_ad_type(sz ad_type) const {
    // Pick the entry matching ad_type, honoring the user-selected oxidation
    // state for elements with more than one entry (default: +2).
    // NOTE (audit #7): this is a hot path (is_metal_ion / owns_pair) and stays
    // SILENT. The receptor-level diagnostic for oxidation-state fallbacks is
    // reported by Vina::check_receptor_metals() via oxidation_states_for().
    sz best = ions.size();
    VINA_FOR(i, ions.size()) {
        const metal_ion& m = ions[i];
        if (m.ad_type != ad_type) continue;
        if (has_oxidation_choice(m.element)) {
            int state = get_oxidation_state(m.element);
            if (state == 0) state = 2; // default: +2
            if (m.formal_charge == state) return i;
        } else {
            return i;
        }
        if (best == ions.size()) best = i; // fallback: first match
    }
    return best;
}

std::vector<int> metal_parameters::oxidation_states_for(const std::string& element) const {
    // Distinct formal charges parametrized for the element (sorted).
    std::vector<int> states;
    VINA_FOR(i, ions.size())
        if (ions[i].element == element) states.push_back(ions[i].formal_charge);
    std::sort(states.begin(), states.end());
    states.erase(std::unique(states.begin(), states.end()), states.end());
    return states;
}

bool metal_parameters::knows_element(const std::string& element) const {
    VINA_FOR(i, ions.size())
        if (ions[i].element == element) return true;
    return false;
}

sz metal_parameters::index_for_ad_type_with_state(sz ad_type, int state) const {
    // Exact match honoring the requested oxidation state, or size() if the
    // state has no entry (used by the fallback diagnostic, audit #7).
    sz best = ions.size();
    VINA_FOR(i, ions.size()) {
        const metal_ion& m = ions[i];
        if (m.ad_type != ad_type) continue;
        if (best == ions.size()) best = i;
        if (m.formal_charge == state) return i;
    }
    return best;
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal: per-site profiles (--metal_profile)
// ---------------------------------------------------------------------------

static bool parse_geometry_string(const std::string& g, metal_geometry& out) {
    if (g == "tetrahedral")        { out = METAL_GEOM_TETRAHEDRAL;   return true; }
    if (g == "octahedral")         { out = METAL_GEOM_OCTAHEDRAL;    return true; }
    if (g == "square-planar")      { out = METAL_GEOM_SQUARE_PLANAR; return true; }
    return false;
}

const metal_site_profile* metal_parameters::find_site_profile(const std::string& element,
                                                              const std::string& chain,
                                                              const std::string& resnum) const {
    const metal_site_profile* fallback = NULL;
    VINA_FOR(i, m_site_profiles.size()) {
        const metal_site_profile& sp = m_site_profiles[i];
        if (sp.element != element) continue;
        // optional discriminators: when the profile specifies them they must
        // match the receptor record; when omitted they match anything.
        if (!sp.chain.empty() && !chain.empty() && sp.chain != chain) continue;
        if (!sp.resnum.empty() && !resnum.empty() && sp.resnum != resnum) continue;
        if (sp.chain.empty() && sp.resnum.empty()) {
            if (!fallback) fallback = &sp; // generic entry for this element
            continue;
        }
        return &sp; // discriminated match: strongest
    }
    return fallback;
}

sz metal_parameters::load_site_profiles(const std::string& path, std::string& error) {
    error.clear();
    boost::property_tree::ptree pt;
    try {
        std::ifstream in(path.c_str());
        if (!in) {
            error = "cannot open metal profile file '" + path + "'";
            return 0;
        }
        boost::property_tree::read_json(in, pt);
    } catch (std::exception& e) {
        error = std::string("failed to parse metal profile file '") + path + "': " + e.what();
        return 0;
    }

    m_site_profiles.clear();
    boost::optional<boost::property_tree::ptree&> sites =
        pt.get_child_optional("sites");
    if (!sites) {
        error = "metal profile file has no 'sites' array";
        return 0;
    }
    for (const boost::property_tree::ptree::value_type& sv : *sites) {
        const boost::property_tree::ptree& node = sv.second;
        metal_site_profile sp;
        sp.element = boost::algorithm::to_lower_copy(node.get<std::string>("element", ""));
        if (sp.element.size() == 2) sp.element[0] = toupper(sp.element[0]);
        else if (sp.element.size() == 1) sp.element[0] = toupper(sp.element[0]);
        if (sp.element.empty() || !knows_element(sp.element)) {
            std::cerr << "WARNING: --metal_profile site without a parametrized element ('"
                      << sp.element << "'); entry ignored\n";
            continue;
        }
        sp.chain        = node.get<std::string>("chain", "");
        sp.resnum       = node.get<std::string>("resnum", "");
        sp.resname      = node.get<std::string>("resname", "");
        sp.description  = node.get<std::string>("description", "");
        sp.source_pdb   = node.get<std::string>("source_pdb", "");
        sp.notes        = node.get<std::string>("notes", "");
        sp.ideal_cn     = node.get<int>("ideal_cn", -1);
        sp.cn_cutoff    = node.get<fl>("cn_cutoff", -1.0);
        sp.include_waters_in_target = node.get<bool>("include_waters_in_target", true);
        sp.ligand_cn_target = node.get<int>("ligand_cn_target", -1);
        std::string g = node.get<std::string>("geometry", "");
        if (!g.empty()) {
            if (!parse_geometry_string(g, sp.geometry)) {
                std::cerr << "WARNING: --metal_profile site for " << sp.element
                          << ": unknown geometry '" << g << "' (expected tetrahedral|"
                          << "octahedral|square-planar); using the ion default\n";
            } else {
                sp.explicit_geometry = true;
            }
        }
        sp.d_carboxylate_O = node.get<fl>("d_carboxylate_O", -1.0);
        sp.d_imidazole_N   = node.get<fl>("d_imidazole_N",   -1.0);
        sp.d_water_O       = node.get<fl>("d_water_O",       -1.0);
        sp.d_phosphate_O   = node.get<fl>("d_phosphate_O",   -1.0);
        sp.d_hydroxyl_O    = node.get<fl>("d_hydroxyl_O",    -1.0);
        sp.d_carbonyl_O    = node.get<fl>("d_carbonyl_O",    -1.0);
        sp.d_thiol_S       = node.get<fl>("d_thiol_S",       -1.0);
        // 1.1.7-h: dedicated profile key for the backbone carbonyl class
        sp.d_carbonyl_backbone_O = node.get<fl>("d_carbonyl_backbone_O", -1.0);

        boost::optional<const boost::property_tree::ptree&> residues =
            node.get_child_optional("expected_residues");
        if (residues) {
            for (const boost::property_tree::ptree::value_type& rv : *residues) {
                const boost::property_tree::ptree& rn = rv.second;
                metal_site_residue res;
                res.chain   = rn.get<std::string>("chain", "");
                res.resnum  = rn.get<std::string>("resnum", "");
                res.resname = rn.get<std::string>("resname", "");
                res.role    = rn.get<std::string>("role", "coordinating");
                res.note    = rn.get<std::string>("note", "");
                sp.expected_residues.push_back(res);
            }
        }
        m_site_profiles.push_back(sp);
    }
    return m_site_profiles.size();
}

bool metal_parameters::has_oxidation_choice(const std::string& element) const {
    sz count = 0;
    VINA_FOR(i, ions.size())
        if (ions[i].element == element) ++count;
    return count > 1;
}

void metal_parameters::load_json(const std::string& path) {
    try {
        boost::property_tree::ptree pt;
        std::ifstream in(path.c_str());
        if (!in) {
            std::cerr << "ERROR: cannot open metal parameters file '" << path << "'\n";
            exit(EXIT_FAILURE);
        }
        boost::property_tree::read_json(in, pt);
        VINA_FOR_IN(i, ions) {
            metal_ion& m = ions[i];
            boost::optional<boost::property_tree::ptree&> node_opt =
                pt.get_child_optional(m.name);
            if (!node_opt) continue;
            const boost::property_tree::ptree& node = *node_opt;
            m.Rii     = node.get<fl>("Rii", m.Rii);
            m.epsii   = node.get<fl>("epsii", m.epsii);
            m.vol     = node.get<fl>("vol", m.vol);
            m.solpar  = node.get<fl>("solpar", m.solpar);
            m.ideal_cn = node.get<int>("ideal_cn", m.ideal_cn);
            std::string g = node.get<std::string>("geometry",
                metal_geometry_name(m.geometry));
            if (g == "tetrahedral")        m.geometry = METAL_GEOM_TETRAHEDRAL;
            else if (g == "octahedral")    m.geometry = METAL_GEOM_OCTAHEDRAL;
            else if (g == "square-planar") m.geometry = METAL_GEOM_SQUARE_PLANAR;
            m.d_N = node.get<fl>("d_N", m.d_N);
            m.d_O = node.get<fl>("d_O", m.d_O);
            m.d_S = node.get<fl>("d_S", m.d_S);
            // F6: per-class overrides through --metal_params (keys mirror
            // the site-profile names); unset keys keep the built-in values.
            m.d_class[0] = node.get<fl>("d_carboxylate_O", m.d_class[0]);
            m.d_class[1] = node.get<fl>("d_imidazole_N",   m.d_class[1]);
            m.d_class[2] = node.get<fl>("d_water_O",       m.d_class[2]);
            m.d_class[3] = node.get<fl>("d_phosphate_O",   m.d_class[3]);
            m.d_class[4] = node.get<fl>("d_hydroxyl_O",    m.d_class[4]);
            m.d_class[5] = node.get<fl>("d_carbonyl_O",    m.d_class[5]);
            m.d_class[6] = node.get<fl>("d_thiol_S",       m.d_class[6]);
            m.d_class_backbone_carbonyl = node.get<fl>("d_carbonyl_backbone_O",
                                                       m.d_class_backbone_carbonyl);
            m.cn_cutoff    = node.get<fl>("cn_cutoff", m.cn_cutoff);
            m.geom_bonus_max = node.get<fl>("geom_bonus_max", m.geom_bonus_max);
        }
    } catch (std::exception& e) {
        std::cerr << "ERROR: failed to parse metal parameters file '" << path
                  << "': " << e.what() << "\n";
        exit(EXIT_FAILURE);
    }
}
