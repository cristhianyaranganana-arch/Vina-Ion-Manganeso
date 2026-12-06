/*

  Vina-Ion-Metal - metal_scoring module

  Copyright (c) 2026, Vina-Ion-Metal developers
  Based on VinaMetal (Copyright (c) 2024-2026, Christian Yaranga Nana)
  and AutoDock Vina (Copyright (c) 2006-2010, The Scripps Research Institute)
  Licensed under the Apache License, Version 2.0.

*/

#include "metal_scoring.h"
#include "int_pow.h"
#include <cmath>
#include <algorithm>
#include <ostream>
#include <iostream> // Vina-Ion-Metal 1.1.4: donor-chemistry degradation warnings
#include <sstream>
#include <cctype>

const fl metal_pair_cap   = 100000; // AD4-style cap (potentials.h ad4_vdw)
const fl metal_cn_sigma   = 0.15;   // Angstrom; smoothness of CN sigmoid
// D3 fix (1.1.3): the shell-membership sigmoid midpoint sits this many sigma
// away from the hard shell boundary so that the weight at cn_cutoff is
// ~9.1e-4 (negligible): a donor crossing the boundary then changes the
// energy by < 1e-3 kcal/mol (measured; tests/metal_gradient_test.cpp).
// Pre-1.1.3 margin was 1.5 sigma (boundary weight ~0.18 -> jumps of
// 1e-2..1e-1 kcal/mol, defect D3). Form and derivative form unchanged.
const fl metal_cn_edge_sigmas = 7.0;
const fl metal_ang_sigma  = 0.12;   // cosine units; smoothness of angular bonus
const fl metal_hinge_delta = 0.05;  // Vina-Ion-Metal: softness of the lenient CN hinge (audit #2)

// ---------------------------------------------------------------------------
// Donor chemistry (1.1): classification from PDBQT-level records.
// Rigid-receptor atoms keep their residue/atom names, so the classes are
// exact there; Meeko ligand records use generic names ("UNL", "O"), so the
// ligand side falls back to element + bond connectivity + XS typing
// (documented limitation, see docs/LIMITATIONS.md).
// ---------------------------------------------------------------------------

static bool name_in(const std::string& name, const char* const* allowed, sz n) {
    for (sz i = 0; i < n; ++i) if (name == allowed[i]) return true;
    return false;
}

metal_donor_class classify_metal_donor(const std::string& element,
                                        const std::string& res_name,
                                        const std::string& atom_name) {
    static const char* ASP_GLU[]  = {"ASP", "GLU", "ASX", "GLX"};
    static const char* HIS_LIKE[] = {"HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP"};
    static const char* WATER_LIKE[] = {"HOH", "WAT", "DOD", "TIP3", "H2O", "TIP", "SOL"};
    static const char* PHOS_RES[] = {"PO4", "PI", "POP", "UDP", "UDP-GAL", "UDPG", "UD1",
                                     "ADP", "ATP", "AMP", "UTP", "GTP", "GDP", "GTP", "CTP",
                                     "CDP", "CMP", "GNP", "SPD", "SEP", "TPO", "PGP"};
    static const char* PHOS_ATOM[] = {"OP1", "OP2", "OP3", "O1P", "O2P", "O3P"};
    static const char* HYDROXYL_RES[] = {"SER", "THR", "TYR", "TYP"};
    static const char* HYDROXYL_ATOM[] = {"OG", "OG1", "OH"};
    static const char* AMIDE_RES[] = {"ASN", "GLN"};  // 1.1.7-h: ASN duplicate removed (bug menor H)
    static const char* CARBOX_ASP[] = {"OD1", "OD2"};
    static const char* CARBOX_GLU[] = {"OE1", "OE2"};
    static const char* CARBOX_AMIDE[] = {"OD1", "OE1"};
    static const char* HIS_ATOM[] = {"ND1", "NE2"};
    // 1.1.7-h (hallazgo H, §6.2): thiol-residue set for the thiol_S class.
    // CYS (SG) is a thiol; MET (SD) is a thioether. MESPEUS 2024 carries a
    // SINGLE S statistic for Mn2+ (2.35 A, n=358+), so the DISTANCE stays
    // shared (no invented per-subtype targets); the subtype distinction is
    // reported, not scored separately (decision G: conservar sin invención).
    static const char* THIOL_RES[] = {"CYS", "MET", "CYX", "CME", "CSS", "CSO"};
    static const char* THIOL_ATOM[] = {"SG", "SD"};

    const std::string res = res_name;
    const std::string atm = atom_name;
    const std::string el  = element;

    if (el == "O") {
        if (name_in(res, WATER_LIKE, sizeof(WATER_LIKE) / sizeof(const char*)))
            return DONOR_CLASS_WATER_O;
        if (name_in(atm, PHOS_ATOM, sizeof(PHOS_ATOM) / sizeof(const char*)) ||
            name_in(res, PHOS_RES, sizeof(PHOS_RES) / sizeof(const char*)))
            return DONOR_CLASS_PHOSPHATE_O;
        if (name_in(res, ASP_GLU, sizeof(ASP_GLU) / sizeof(const char*)) &&
            (name_in(atm, CARBOX_ASP, 2) || name_in(atm, CARBOX_GLU, 2)))
            return DONOR_CLASS_CARBOXYLATE_O;
        if (name_in(res, HYDROXYL_RES, 4) && name_in(atm, HYDROXYL_ATOM, 3))
            return DONOR_CLASS_HYDROXYL_O;
        // 1.1.7-h (hallazgo H, §6.2): side-chain amide carbonyl (Asn/Gln
        // OD1/OE1) keeps the carbonyl_O class (MESPEUS 2.15 A, n=1242);
        // the BACKBONE carbonyl O (generic atom name "O") is now its own
        // class (MESPEUS 2.19 A, n=1830) with its own target distance.
        if (name_in(res, AMIDE_RES, 2) && name_in(atm, CARBOX_AMIDE, 2))
            return DONOR_CLASS_CARBONYL_O;     // side-chain amide carbonyl
        if (atm == "O" || atm == "OXT")
            return DONOR_CLASS_CARBONYL_BACKBONE_O; // backbone carbonyl
        return DONOR_CLASS_OTHER_O;
    }
    if (el == "N") {
        if (name_in(res, HIS_LIKE, sizeof(HIS_LIKE) / sizeof(const char*)) &&
            name_in(atm, HIS_ATOM, 2))
            return DONOR_CLASS_IMIDAZOLE_N;
        return DONOR_CLASS_OTHER_N;
    }
    if (el == "S") {
        if (name_in(res, THIOL_RES, 6) && name_in(atm, THIOL_ATOM, 2))
            return DONOR_CLASS_THIOL_S;
        return DONOR_CLASS_OTHER_S;
    }
    return DONOR_CLASS_UNKNOWN;
}

const char* metal_donor_class_name(metal_donor_class c) {
    switch (c) {
        case DONOR_CLASS_CARBOXYLATE_O: return "carboxylate_O";
        case DONOR_CLASS_IMIDAZOLE_N:   return "imidazole_N";
        case DONOR_CLASS_WATER_O:       return "water_O";
        case DONOR_CLASS_PHOSPHATE_O:   return "phosphate_O";
        case DONOR_CLASS_HYDROXYL_O:    return "hydroxyl_O";
        case DONOR_CLASS_CARBONYL_O:    return "carbonyl_O";          // side-chain amide
        case DONOR_CLASS_THIOL_S:       return "thiol_S";
        case DONOR_CLASS_CARBONYL_BACKBONE_O: return "carbonyl_backbone_O"; // 1.1.7-h
        // 1.1.7-i (plan maestro V2 §3.2-3.4): new chemical identity classes
        case DONOR_CLASS_PYRIDINE_N:   return "pyridine_N";
        case DONOR_CLASS_SULFOXIDE_O:  return "sulfoxide_O";
        case DONOR_CLASS_SULFONE_O:    return "sulfone_O";
        case DONOR_CLASS_OTHER_O:       return "other_O";
        case DONOR_CLASS_OTHER_N:       return "other_N";
        case DONOR_CLASS_OTHER_S:       return "other_S";
        default:                        return "unknown";
    }
}

const char* donor_chem_source_name(donor_chem_source s) {
    switch (s) {
        case DONOR_CHEM_SMILES_GRAPH: return "smiles_graph";
        case DONOR_CHEM_FLEX_RECORD:  return "flex_record";
        default:                       return "fallback_element";
    }
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal 1.1.4 (defect D5): ligand donor chemistry from the
// heavy-atom molecular graph parsed out of the Meeko REMARK SMILES record.
// The rules are pure graph chemistry (element + bond orders + ring topology);
// element agreement with the PDBQT atom is validated by build_cache before
// any of these is used, so a corrupted mapping cannot misclassify a donor.
// ---------------------------------------------------------------------------

// element symbol of an EL_TYPE_* value (for the graph-vs-record validation)
static const char* el_type_symbol(sz el) {
    switch (el) {
        case EL_TYPE_H:  return "H";
        case EL_TYPE_C:  return "C";
        case EL_TYPE_N:  return "N";
        case EL_TYPE_O:  return "O";
        case EL_TYPE_S:  return "S";
        case EL_TYPE_P:  return "P";
        case EL_TYPE_F:  return "F";
        case EL_TYPE_Cl: return "Cl";
        case EL_TYPE_Br: return "Br";
        case EL_TYPE_I:  return "I";
        case EL_TYPE_Si: return "Si";
        case EL_TYPE_At: return "At";
        default:         return "";
    }
}

// neighbors of a node through non-hydrogen atoms (the SMILES carries the
// ligand hydrogens implicitly; explicit bracket [H] nodes are rare and must
// not count as heavy neighbors)
static void heavy_neighbors(const smiles_graph& g, sz node,
                             std::vector<smiles_bond_edge>& out) {
    out.clear();
    const std::vector<smiles_bond_edge>& bs = g.atoms[node].bonds;
    for (sz k = 0; k < bs.size(); ++k)
        if (g.atoms[bs[k].other].symbol != "H")
            out.push_back(bs[k]);
}

// number of heavy neighbors of a node
static sz heavy_degree(const smiles_graph& g, sz node) {
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, node, nb);
    return nb.size();
}

// true when 'node' is one of the two oxygens of a carboxylate-like group
// C(=O)-O with the single-bonded oxygen terminal (COO(-)/COOH/carbonate);
// esters (C(=O)-O-C, the single-bonded O has another heavy neighbor) and
// anhydrides (C(=O)-O-C(=O)) are excluded by the degree-1 condition.
static bool is_carboxylate_oxygen(const smiles_graph& g, sz node) {
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, node, nb);
    for (sz k = 0; k < nb.size(); ++k) {
        const smiles_bond_edge& e = nb[k];
        if (g.atoms[e.other].symbol != "C") continue;
        if (e.order == 1 && nb.size() == 1) {
            // node is the terminal -O of C: carboxylate iff that C is
            // double-bonded to another oxygen
            const std::vector<smiles_bond_edge>& cs = g.atoms[e.other].bonds;
            for (sz j = 0; j < cs.size(); ++j) {
                if (cs[j].other == node) continue;
                if (g.atoms[cs[j].other].symbol == "O" && cs[j].order == 2)
                    return true;
            }
        } else if (e.order == 2) {
            // node is the =O of C: carboxylate iff that C single-bonds a
            // TERMINAL oxygen
            const std::vector<smiles_bond_edge>& cs = g.atoms[e.other].bonds;
            for (sz j = 0; j < cs.size(); ++j) {
                if (cs[j].other == node) continue;
                if (g.atoms[cs[j].other].symbol == "O" && cs[j].order == 1
                    && heavy_degree(g, cs[j].other) == 1)
                    return true;
            }
        }
    }
    return false;
}

// true when 'node' is an aromatic nitrogen of an imidazole/pyrazole ring:
// a 5-membered aromatic ring of exactly 2 N + 3 C. The two ring neighbors
// must be connected by a 3-edge path avoiding this N, and the five ring
// atoms must all carry the aromatic flag (Meeko writes aromatic rings in
// the lowercase notation; a Kekulé-written ring stays other_N - documented
// safe fallback, pyridine-like N in 6-rings as well).
//
// 1.1.7-i (plan maestro V2, §3.1): the CALLER must additionally verify the
// pyridine-like character of THIS nitrogen (free lone pair): the pyrrolic
// [nH] donates its lone pair to the ring pi system and is NOT a direct
// coordination donor; so are [n-] (abnormal valence representation) and
// any positively charged N. is_imidazole_nitrogen() only answers the RING
// question; the donor question is hcount/charge-gated at the call site.
static bool is_imidazole_nitrogen(const smiles_graph& g, sz node) {
    if (!g.atoms[node].aromatic) return false;
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, node, nb);
    if (nb.size() != 2) return false;
    const sz u = nb[0].other;
    const sz v = nb[1].other;
    // u and v must be joined by a 3-edge path avoiding 'node'
    // (walk the two intermediates of that path explicitly)
    std::vector<int> dist(g.size(), -1);
    std::vector<sz> from(g.size(), max_sz);
    std::vector<sz> queue;
    queue.push_back(u);
    dist[u] = 0;
    for (sz head = 0; head < queue.size(); ++head) {
        const sz cur = queue[head];
        const std::vector<smiles_bond_edge>& bs = g.atoms[cur].bonds;
        for (sz k = 0; k < bs.size(); ++k) {
            const sz nxt = bs[k].other;
            if (nxt == node || nxt == u || g.atoms[nxt].symbol == "H") continue;
            if (dist[nxt] != -1) continue;
            dist[nxt] = dist[cur] + 1;
            from[nxt] = cur;
            if (nxt == v && dist[nxt] == 3) {
                // verify the ring composition along the walked path
                sz ring[5]; ring[0] = node; ring[1] = u; ring[4] = v;
                ring[3] = from[v]; ring[2] = from[ring[3]];
                int n_count = 0, c_count = 0;
                bool all_aromatic = true;
                for (int r = 0; r < 5; ++r) {
                    const smiles_atom_node& a = g.atoms[ring[r]];
                    if (!a.aromatic) all_aromatic = false;
                    if (a.symbol == "N") ++n_count;
                    else if (a.symbol == "C") ++c_count;
                }
                return all_aromatic && n_count == 2 && c_count == 3;
            }
            if (nxt != v) queue.push_back(nxt);
        }
    }
    return false;
}

// 1.1.7-i (plan maestro V2, §3.1): the FREE lone pair of an aromatic ring
// nitrogen. True only for a pyridine-like N: no explicit H ([nH] is
// pyrrolic - the lone pair sustains the aromatic sextet), no charge
// ([nH+]/[n+] cannot donate), no negative charge ([n-] is an abnormal
// valence representation, not admitted by default pending evidence).
// Applies to the imidazole pyridine-like N AND to the 6-ring pyridine N.
static bool aromatic_n_has_free_lone_pair(const smiles_graph& g, sz node) {
    const smiles_atom_node& a = g.atoms[node];
    return a.charge == 0 && a.hcount == 0;
}

// 1.1.7-i (plan maestro V2, §3.2): pyridine-like nitrogen - aromatic N in
// a 6-membered aromatic ring with all ring atoms in the organic subset
// (N or C only; a 6-ring with O/S keeps other_N - conservative fallback).
// Same BFS machinery as is_imidazole_nitrogen with a 4-edge path, ring
// composition check 2..6 N + rest C. The free-lone-pair gate is applied by
// the caller (aromatic_n_has_free_lone_pair).
static bool is_pyridine_nitrogen(const smiles_graph& g, sz node) {
    if (!g.atoms[node].aromatic) return false;
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, node, nb);
    if (nb.size() != 2) return false;
    const sz u = nb[0].other;
    const sz v = nb[1].other;
    std::vector<int> dist(g.size(), -1);
    std::vector<sz> from(g.size(), max_sz);
    std::vector<sz> queue;
    queue.push_back(u);
    dist[u] = 0;
    for (sz head = 0; head < queue.size(); ++head) {
        const sz cur = queue[head];
        const std::vector<smiles_bond_edge>& bs = g.atoms[cur].bonds;
        for (sz k = 0; k < bs.size(); ++k) {
            const sz nxt = bs[k].other;
            if (nxt == node || nxt == u || g.atoms[nxt].symbol == "H") continue;
            if (dist[nxt] != -1) continue;
            dist[nxt] = dist[cur] + 1;
            from[nxt] = cur;
            if (nxt == v && dist[nxt] == 4) {
                // walk the four intermediates of the 6-ring path
                sz ring[6]; ring[0] = node; ring[1] = u; ring[5] = v;
                ring[4] = from[v]; ring[3] = from[ring[4]];
                ring[2] = from[ring[3]];
                int n_count = 0, c_count = 0;
                bool all_aromatic = true;
                for (int r = 0; r < 6; ++r) {
                    const smiles_atom_node& ra = g.atoms[ring[r]];
                    if (!ra.aromatic) all_aromatic = false;
                    if (ra.symbol == "N") ++n_count;
                    else if (ra.symbol == "C") ++c_count;
                }
                // pyridine and diazines: 1..3 N, the rest C, all aromatic
                return all_aromatic && n_count >= 1 && n_count <= 3
                       && c_count == 6 - n_count;
            }
            if (nxt != v) queue.push_back(nxt);
        }
    }
    return false;
}

// 1.1.7-i (plan maestro V2, §3.3): an S=O bond exists on this sulfur.
static bool sulfur_has_so_bond(const smiles_graph& g, sz node) {
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, node, nb);
    for (sz k = 0; k < nb.size(); ++k)
        if (nb[k].order == 2 && g.atoms[nb[k].other].symbol == "O") return true;
    return false;
}

// 1.1.7-i (plan maestro V2, §3.4): count the S=O double bonds of the sulfur
// this oxygen is double-bonded to (1 -> sulfoxide, 2 -> sulfone).
static int sulfur_so_bond_count(const smiles_graph& g, sz s_node) {
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, s_node, nb);
    int count = 0;
    for (sz k = 0; k < nb.size(); ++k)
        if (nb[k].order == 2 && g.atoms[nb[k].other].symbol == "O") ++count;
    return count;
}

metal_donor_class classify_ligand_donor_graph(const smiles_graph& g, sz node) {
    if (!g.valid || node >= g.size()) return DONOR_CLASS_UNKNOWN;
    const smiles_atom_node& a = g.atoms[node];
    std::vector<smiles_bond_edge> nb;
    heavy_neighbors(g, node, nb);

    if (a.symbol == "O") {
        // (1) any oxygen bonded to phosphorus (P-O or P=O)
        for (sz k = 0; k < nb.size(); ++k)
            if (g.atoms[nb[k].other].symbol == "P") return DONOR_CLASS_PHOSPHATE_O;
        // (2) carboxylate-like COO group
        if (is_carboxylate_oxygen(g, node)) return DONOR_CLASS_CARBOXYLATE_O;
        // (3) oxo oxygen double-bonded to C (ketone, aldehyde, amide,
        //     ester carbonyl). 1.1.7-i (§3.4): the O of S=O groups is NO
        //     LONGER carbonyl_O (that statistic is the side-chain amide
        //     population of MESPEUS 2.15 A n=1242 - a different chemical
        //     environment): sulfoxides get sulfoxide_O, sulfones/
        //     sulfonamides get sulfone_O, both carrying the element-level
        //     d_O fallback (documented, never an invented distance).
        for (sz k = 0; k < nb.size(); ++k) {
            const std::string& sym = g.atoms[nb[k].other].symbol;
            if (nb[k].order != 2) continue;
            if (sym == "C") return DONOR_CLASS_CARBONYL_O;
            if (sym == "S") {
                const int n_so = sulfur_so_bond_count(g, nb[k].other);
                if (n_so >= 2) return DONOR_CLASS_SULFONE_O;
                return DONOR_CLASS_SULFOXIDE_O;
            }
        }
        // (4) terminal single-bonded oxygen on C or N: alcohol/phenol-like
        //     hydroxyl (the implicit H of the neutral form or the phenolate
        //     anion are one chemical class for the distance model)
        if (nb.size() == 1 && nb[0].order == 1
            && (g.atoms[nb[0].other].symbol == "C"
                || g.atoms[nb[0].other].symbol == "N"))
            return DONOR_CLASS_HYDROXYL_O;
        // (5) a lone oxygen atom (SMILES "O", a docked water)
        if (nb.empty()) return DONOR_CLASS_WATER_O;
        // ethers, ester single-bonded O, fused-ring oxygens, ...
        return DONOR_CLASS_OTHER_O;
    }
    if (a.symbol == "N") {
        // 1.1.7-i (§3.1): the ring question and the donor question are
        // separate. [nH] pyrrolic (lone pair in the ring pi system),
        // [n-] (abnormal valence) and any charged N are NOT direct
        // coordination donors -> other_N. The pyridine-like N of imidazole
        // (no H, neutral) keeps imidazole_N. A 6-ring aromatic N
        // (pyridine/diazines, §3.2) is pyridine_N.
        if (is_imidazole_nitrogen(g, node)) {
            if (!aromatic_n_has_free_lone_pair(g, node)) return DONOR_CLASS_OTHER_N;
            return DONOR_CLASS_IMIDAZOLE_N;
        }
        if (is_pyridine_nitrogen(g, node)) {
            if (!aromatic_n_has_free_lone_pair(g, node)) return DONOR_CLASS_OTHER_N;
            return DONOR_CLASS_PYRIDINE_N;
        }
        return DONOR_CLASS_OTHER_N;
    }
    if (a.symbol == "S") {
        // 1.1.7-i (§3.3): only thiols/thiolates/thioethers keep thiol_S
        // (the single MESPEUS S statistic, 2.35 A n=358+, covers this
        // population; Met SD included per the residue-side convention).
        // The S of a sulfoxide/sulfone (S=O bonds) is an exceptional
        // donor without its own statistic -> other_S, NOT thiol_S, and
        // therefore not admitted by the chemistry-first path (XS may
        // still admit it if its typing says so).
        if (sulfur_has_so_bond(g, node)) return DONOR_CLASS_OTHER_S;
        return DONOR_CLASS_THIOL_S;
    }
    return DONOR_CLASS_UNKNOWN;
}

// Coordination donor set (XS typing, native Vina/Vinardo scoring).
// AD4 reference set is NA/NS/OA/OS/SA/S/N - see MAPA_DE_PORTERIA.md section 4.
// HD is excluded pending the full AD4Zn directional port (TODO; see
// docs/LIMITATIONS.md - the AD4Zn pseudoatom model is NOT ported; obtain the
// original parameters from the AutoDock4 repository if porting it).
bool metal_scoring::is_coordination_donor_type(sz xs) {
    switch (xs) {
        case XS_TYPE_N_A:
        case XS_TYPE_N_DA:
        case XS_TYPE_N_D:
        case XS_TYPE_O_A:
        case XS_TYPE_O_DA:
        case XS_TYPE_O_D:
        case XS_TYPE_S_P:
            return true;
        default:
            return false;
    }
}

bool metal_scoring::is_coordination_donor(const atom& a) {
    return is_coordination_donor_type(a.xs);
}

// Rigid-receptor donor determination (1.1): XS typing OR residue chemistry.
// A His ND1/NE2 coordinates Mn/Zn regardless of its protonation-dependent XS
// type (N_P when unprotonated and untyped as acceptor); this is exactly the
// class of donors the XS types alone cannot identify (audit requirement:
// chemical identification, not XS-only).
static bool rigid_atom_is_coordination_donor(const atom& a,
                                             const std::string& res_name,
                                             const std::string& atom_name) {
    if (a.el != EL_TYPE_N && a.el != EL_TYPE_O && a.el != EL_TYPE_S) return false;
    if (metal_scoring::is_coordination_donor(a)) return true;
    if (a.el == EL_TYPE_N) {
        metal_donor_class c = classify_metal_donor("N", res_name, atom_name);
        if (c == DONOR_CLASS_IMIDAZOLE_N) return true;
    }
    return false;
}

bool metal_scoring::is_metal_ion(const atom& a) const {
    if (a.el != EL_TYPE_Met) return false;
    return (m_params->index_for_ad_type(a.ad) != m_params->size());
}

// 1.1.7-f (hallazgo F, §6.1): chemistry-aware membership for a MOVABLE atom.
// True when the atom is in the engine's cached movable donor set (the
// chemistry-first admission of build_cache: genuine graph/record donor class
// OR historical XS criterion). Mirrors build_cache exactly.
bool metal_scoring::movable_is_donor_idx(const model& m, sz movable_index) const {
    if (!m_cache.prepared) return is_coordination_donor(m.atoms[movable_index]);
    return std::find(m_cache.donors.begin(), m_cache.donors.end(), movable_index)
           != m_cache.donors.end();
}

bool metal_scoring::owns_pair(const model& m, const atom& movable, const atom& rigid) const {
    if (!m_enabled) return false;
    if (rigid.el != EL_TYPE_Met) return false;
    // the movable atom's membership in the metal donor set is decided by
    // the SAME chemistry-first rule of build_cache (the cached set): an
    // N_P/O_P ligand donor admitted by its SMILES graph hands its metal
    // pair to the metal potential and is excluded from the standard tables,
    // exactly like an XS-typed donor (no double counting in either sense).
    const sz movable_idx = &movable - &m.atoms[0];
    if (movable_idx < m.num_movable_atoms() && &m.atoms[movable_idx] == &movable) {
        if (movable_is_donor_idx(m, movable_idx)) return is_metal_ion(rigid);
    }
    return is_coordination_donor(movable) && is_metal_ion(rigid);  // fallback
}

fl metal_scoring::donor_epsii(const atom& donor) const {
    if (donor.ad < AD_TYPE_SIZE) return ad_type_property(donor.ad).depth;
    return 0; // unknown type: no metal interaction
}

fl metal_scoring::donor_target_distance(const site_info& site, const atom& donor,
                                         const metal_donor_class cls) const {
    // Harding mean metal-donor distances by donor element; per-class
    // overrides from the site profile (calibrated per structure) take
    // precedence when set.
    fl override_v = -1;
    switch (cls) {
        case DONOR_CLASS_CARBOXYLATE_O: override_v = site.d_class[0]; break;
        case DONOR_CLASS_IMIDAZOLE_N:   override_v = site.d_class[1]; break;
        case DONOR_CLASS_WATER_O:       override_v = site.d_class[2]; break;
        case DONOR_CLASS_PHOSPHATE_O:   override_v = site.d_class[3]; break;
        case DONOR_CLASS_HYDROXYL_O:    override_v = site.d_class[4]; break;
        case DONOR_CLASS_CARBONYL_O:    override_v = site.d_class[5]; break;
        case DONOR_CLASS_THIOL_S:       override_v = site.d_class[6]; break;
        // 1.1.7-h: backbone carbonyl has its own MESPEUS-documented target
        // (2.19 A, n=1830). A profile that sets the generic carbonyl_O key
        // does NOT override the backbone class (they are distinct classes);
        // a dedicated d_carbonyl_backbone_O profile key overrides it.
        case DONOR_CLASS_CARBONYL_BACKBONE_O:
            override_v = (site.d_class_backbone_carbonyl > 0)
                             ? site.d_class_backbone_carbonyl : -1;
            break;
        // 1.1.7-i (plan maestro V2 §3.2-3.4): the new classes carry NO
        // MESPEUS statistic of their own. Policy (§3.4.1): element-level
        // fallback (Harding d_N/d_O), explicitly labeled - never the
        // amide-side-chain carbonyl_O statistic as a stand-in, and never an
        // invented distance. They do NOT read the d_class[7] profile slots
        // (a profile calibrated for the old lumped classes must not
        // silently re-target them); dedicated profile keys can be added
        // when a statistic exists.
        case DONOR_CLASS_PYRIDINE_N:
        case DONOR_CLASS_SULFOXIDE_O:
        case DONOR_CLASS_SULFONE_O:
            override_v = -1;
            break;
        default: break;
    }
    if (override_v > 0) return override_v;
    switch (donor.el) {
        case EL_TYPE_N: return site.d_N;
        case EL_TYPE_O: return site.d_O;
        case EL_TYPE_S: return site.d_S;
        default:        return site.d_O; // fallback (should not happen for the donor set)
    }
}

// Smooth coordination count: sigmoid of the metal-donor distance.
// s(r) -> 1 for r << r_mid, s(r) -> 0 for r >> r_mid. C-infinity everywhere.
inline fl cn_sigmoid(fl r, fl r_mid) {
    return 1.0 / (1.0 + std::exp((r - r_mid) / metal_cn_sigma));
}
inline fl cn_sigmoid_derivative(fl r, fl r_mid, fl s) {
    return -s * (1.0 - s) / metal_cn_sigma;
}

// D3 fix (1.1.3): centralized shell-membership midpoint/weight. The engine
// (metal_scoring::eval) and the interaction profile both call these; the
// constants were previously duplicated in interaction_profile.cpp.
fl metal_cn_shell_r_mid(fl cn_cutoff) {
    return cn_cutoff - metal_cn_edge_sigmas * metal_cn_sigma;
}
fl metal_cn_shell_weight(fl cn_cutoff, fl r) {
    return cn_sigmoid(r, metal_cn_shell_r_mid(cn_cutoff));
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal 1.1.7-b (hallazgo B, §4.2 de la orden): compact smooth shell
// cutoff. The 1.1.6 shell weight was a bare sigmoid with midpoint at
// cutoff - 7 sigma: at the HARD shell boundary (r = cn_cutoff) it still
// carried w(r_c) = 9.11e-4 (not exactly 0), w'(r_c) != 0 and w''(r_c) != 0,
// so a donor crossing cn_cutoff left a residual contribution (~4.6e-4
// kcal/mol through the CN term for Mn2+ production parameters) - within the
// historical 1e-3 tolerance but not mathematically null (the hard cutoff of
// subset_donors at cn_cutoff made the pair of facts a genuine C0/C1 issue).
//
// Fix: multiply the sigmoid by a compact quintic taper T(x) that is exactly
// 1 for r <= r_taper_start and reaches 0 with T'=T''=0 at r = cn_cutoff:
//     w(r) = s(r) * T(r),   x = (r - r_taper_start)/tail_width in [0,1],
//     T(x) = 1 - (10 x^3 - 15 x^4 + 6 x^5)
// w is then C2-compact: w(r_c) = w'(r_c) = w''(r_c) = 0 EXACTLY, and inside
// the sphere (r <= r_taper_start) the weight is the UNCHANGED historical
// sigmoid, so the coordination behavior of every donor that matters
// (which donors count, under/over-coordination, rigid donors,
// multi-metal ligands) is bit-identical to 1.1.6; only the outermost tail
// is tapered. The full product-rule derivative (w' = s'T + sT') is used in
// every term that consumes the weight.
//
// Window width: 2*sigma = 0.3 A (metal_cn_tail_width). Chosen so the taper
// starts where the sigmoid still carries <= 7e-3 of its mass (x = 2 sigma
// past the midpoint at cutoff - 7 sigma): the affected region contains
// <= 0.7% of any donor's weight, so CN counts and geometry weights change
// by < 1e-2 for a donor at the taper start and by 0 in the interior -
// while a wider window (e.g. 1.0 A) would visibly reshape real donors
// sitting at 2.0-2.3 A of a 3.0 A cutoff (the gradient test caught exactly
// that during development: donors INSIDE the window lost 99% of their
// weight with the first, wrong implementation).
// ---------------------------------------------------------------------------
const fl metal_cn_tail_width = 0.3;   // taper window [cn_cutoff-0.3, cn_cutoff)

// Quintic taper factor T(r) of the compact shell weight (1 = interior,
// 0 at cn_cutoff with T' = T'' = 0 there; t = normalized position in the
// window, t = (r - (cutoff-width))/width, T(t) = 1 - (10t^3 - 15t^4 + 6t^5)).
inline fl cn_shell_bump(fl cn_cutoff, fl r) {
    if (r >= cn_cutoff) return 0.0;
    if (r <= cn_cutoff - metal_cn_tail_width) return 1.0;
    const fl t = (r - (cn_cutoff - metal_cn_tail_width)) / metal_cn_tail_width;
    return 1.0 - t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}
// dT/dr of the taper (nonzero only inside the window). T decreases 1 -> 0
// as r crosses the window, so dT/dr <= 0: dT/dr = -30 t^2 (1-t)^2 / width.
inline fl cn_shell_bump_deriv(fl cn_cutoff, fl r) {
    if (r >= cn_cutoff || r <= cn_cutoff - metal_cn_tail_width) return 0.0;
    const fl t = (r - (cn_cutoff - metal_cn_tail_width)) / metal_cn_tail_width;
    return -(30.0 * t * t * (1.0 - t) * (1.0 - t)) / metal_cn_tail_width;
}

// Compact shell weight (1.1.7-b): historical sigmoid inside the sphere,
// quintic taper to EXACT zero at cn_cutoff. Exposed in the header so the
// gradient test can assert w(r_c) == 0 directly.
fl metal_cn_shell_weight_compact(fl cn_cutoff, fl r) {
    if (r >= cn_cutoff) return 0.0;                     // w(r_c) = 0 exactly
    if (r <= cn_cutoff - metal_cn_tail_width)           // interior: unchanged
        return cn_sigmoid(r, metal_cn_shell_r_mid(cn_cutoff));
    return cn_sigmoid(r, metal_cn_shell_r_mid(cn_cutoff)) * cn_shell_bump(cn_cutoff, r);
}

// Vina-Ion-Metal (audit #2): smooth softplus-style hinge approximating
// max(0, x) while remaining C-infinity, so the LENIENT coordination-number
// penalty (over-coordination only) keeps analytic gradients with no kinks.
inline fl cn_hinge(fl x) {
    return 0.5 * (x + std::sqrt(x * x + metal_hinge_delta * metal_hinge_delta));
}
inline fl cn_hinge_derivative(fl x) {
    return 0.5 * (1.0 + x / std::sqrt(x * x + metal_hinge_delta * metal_hinge_delta));
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal 1.1.7-c (hallazgo C, §4.3 de la orden): smooth cap
// saturation. The 1.1.6 pair potential capped the repulsive wall with
// min(e, metal_pair_cap): C0-continuous but with a KINK at the crossing
// (for Mn2+-O production parameters the crossing sits at r* ~ 0.74 A and
// dE/dr jumps from 0 (capped side) to -1.6e6 kcal/mol/A). The AD4
// lookup-table convention carries the same C0 kink, but this engine is NOT
// a lookup table: BFGS consumes analytic gradients, and a kinked energy
// with a continuous-looking derivative is the exact class of defect D4
// was fixing on the other side of the cap.
//
// Fix: numerically stable softplus saturation
//     E_cap(E0) = Emax - delta * log1p(exp((Emax - E0)/delta))
// with E_cap -> Emax (E0 >> Emax), E_cap -> E0 (E0 << Emax), and the exact
// derivative dE_cap/dE0 = 1/(1+exp((E0-Emax)/delta)) = sigmoid((Emax-E0)/delta).
// delta = 25 kcal/mol chosen by numerical analysis
// (evidencia/originales/seleccion_ron_delta.txt): saturation error at the
// crossing delta*ln2 = 17.3 kcal/mol = 0.017% of the 1e5 cap; the transition
// spans delta/|dE0/dr| ~ 1.5e-5 A of radius (practically the point where
// the old kink sat), C-infinity everywhere, and no overflow because the
// implementation is the log1p/log-sum-exp form (the naive
// Emax - delta*log(1+exp(x)) overflows for large x).
// ---------------------------------------------------------------------------
const fl metal_pair_cap_delta = 25.0;  // softness of the cap saturation

// Saturated cap potential (C-infinity, stable for any E0). Branches:
//  - x = (cap - E0)/delta > 30 (attractive region, E0 << cap): return E0
//    EXACTLY. The mathematical value is E0 - delta*exp(-x) with
//    delta*exp(-x) < 2.8e-11 kcal/mol, but computing E0 as
//    cap - delta*(x + ...) cancels two ~1e5-magnitude doubles and loses
//    ~1e-11 of ABSOLUTE precision - noise that central finite differences
//    with h = 1e-6 amplify to ~1e-5 in the gradient (caught by the
//    extended gradient test during development: rel.err ~ 1e-4..1e-3 on
//    fixtures whose analytic gradients are identical to the 1.1.6 values).
//  - otherwise: the log1p form (overflow-safe; exp(x) with x <= 30 < 1e14).
inline fl metal_pair_cap_sat(fl e0) {
    const fl x = (metal_pair_cap - e0) / metal_pair_cap_delta;
    if (x > 30.0) return e0;  // exact asymptote; saturation correction < 2.8e-11
    return metal_pair_cap - metal_pair_cap_delta * std::log1p(std::exp(x));
}
// dE_cap/dE0 (exact derivative of the saturation; in (0, 1)). Branches keep
// both limits exact without overflow/underflow asymmetries:
//  - E0 << cap: 1 (exp(z) underflows to 0 anyway, but return it exactly);
//  - E0 >> cap: 0.
inline fl metal_pair_cap_sat_deriv(fl e0) {
    const fl z = (e0 - metal_pair_cap) / metal_pair_cap_delta;
    if (z > 30.0) return 0.0;   // deep in the saturated wall
    if (z < -30.0) return 1.0;  // attractive region: no saturation in effect
    return 1.0 / (1.0 + std::exp(z));
}

// AD4 12-6 pair potential with the minimum placed at the coordination
// distance d0 (Harding) and depth epsij = sqrt(eps_M * eps_L) (AD4 rules).
// E(r) = epsij * ( (d0/r)^12 - 2 (d0/r)^6 )
// 1.1.7-c: the cap is the smooth softplus saturation above (was: min(e,cap)).
fl metal_pair_energy(fl r, fl d0, fl epsij) {
    fl x6 = int_pow<6>(d0 / r);
    fl x12 = x6 * x6;
    fl e0 = epsij * (x12 - 2.0 * x6);
    return metal_pair_cap_sat(e0);
}
// Derivative of the saturated potential. D4 fix (1.1.3) kept the capped
// regime flat with dE/dr = 0; with the smooth saturation the derivative is
// the chain-rule product of the 12-6 slope and the saturation factor, which
// is nonzero but bounded (<= the 12-6 slope, -> 0 deep in the wall):
//     dE/dr = (12 epsij/r)(x6 - x12) * dE_cap/dE0
// and remains energy-consistent with metal_pair_energy everywhere (no kink,
// no flat-wall/gradient mismatch).
fl metal_pair_energy_deriv(fl r, fl d0, fl epsij) {
    fl x6 = int_pow<6>(d0 / r);
    fl x12 = x6 * x6;
    fl e0 = epsij * (x12 - 2.0 * x6);
    const fl dcap_de0 = metal_pair_cap_sat_deriv(e0);
    return (12.0 * epsij / r) * (x6 - x12) * dcap_de0;
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal 1.1.7-a (hallazgo A, §4.1 de la orden): smooth radial cutoff.
// The 1.1.6 pair term excluded donors abruptly at metal_vdw_cutoff (8 A)
// with `if (r2 >= sqr(cutoff)) continue;`: a donor sitting just inside the
// cutoff contributed E(7.999) ~ -3.2e-4 kcal/mol (Mn2+-O, production
// parameters) and its gradient ~ +2.4e-4 kcal/mol/A; crossing to 8.000 A
// dropped BOTH to exactly 0 - a genuine discontinuity of energy and gradient
// (small in magnitude, but the potential was not even C0; reproduced in
// evidencia/originales/repro_hallazgos_AD.txt).
//
// Fix: quintic transition window S(t), t = (r - r_on)/(r_cut - r_on), over
// [r_on, r_cut]:
//     S(t) = 1 - 10 t^3 + 15 t^4 - 6 t^5
// with S(0)=1, S(1)=0 and S'(0)=S'(1)=S''(0)=S''(1)=0, so E_switch =
// S(r) E0(r) is C1 at BOTH ends of the window: the energy and its first
// derivative are continuous across r_on (S multiplies an already tiny tail)
// and across r_cut (E and dE/dr reach exactly 0 there).
//
// r_on = 7.0 A, chosen by numerical analysis (evidencia/originales/
// seleccion_ron_delta.txt), NOT arbitrarily: |E(7.0)| = 7.0e-4 kcal/mol is
// below the historical F3 tolerance (1e-3 kcal/mol) and below the
// magnitude of the pre-fix discontinuity itself; a shorter window would
// amplify the E*dS'/dr gradient term, a longer one would flatten real
// far-tail interactions. The extra derivative term is mandatory
// (dE_switch/dr = S dE0/dr + E0 dS/dr) and is implemented in the eval loop.
// ---------------------------------------------------------------------------
const fl metal_vdw_r_on = 7.0;  // start of the quintic cutoff window (A)

// S(r) on [r_on, r_cut]; 1 for r <= r_on, 0 for r >= r_cut. C1 at both ends.
inline fl metal_vdw_switch(fl r) {
    if (r <= metal_vdw_r_on) return 1.0;
    if (r >= metal_vdw_cutoff) return 0.0;
    const fl t = (r - metal_vdw_r_on) / (metal_vdw_cutoff - metal_vdw_r_on);
    return 1.0 - t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}
// dS/dr (0 outside the window; -1.875/width at its midpoint t=0.5).
inline fl metal_vdw_switch_deriv(fl r) {
    if (r <= metal_vdw_r_on || r >= metal_vdw_cutoff) return 0.0;
    const fl width = metal_vdw_cutoff - metal_vdw_r_on;
    const fl t = (r - metal_vdw_r_on) / width;
    const fl ds_dt = -30.0 * t * t * (1.0 - t) * (1.0 - t);
    return ds_dt / width;
}

fl metal_scoring::eval(const model& m, vecv* forces, donor_subset subset) const {
    if (!m_enabled) return 0;

    // Structural caches (metal/donor indices) depend only on atom topology.
    // They are normally prepared eagerly via prepare(); if a model with the
    // same topology (atom counts) is passed - e.g. a per-thread copy made by
    // parallel_mc - the cache stays valid and read-only (thread-safe). A model
    // with different topology triggers a rebuild (single-threaded paths only).
    if (!m_cache.prepared
        || m_cache.n_grid_atoms != m.grid_atoms.size()
        || m_cache.n_movable != m.num_movable_atoms()) {
        build_cache(m);
    }
    if (m_cache.metal_atoms.empty() || m_cache.donors.empty()) return 0;

    const szv& metal_atoms = m_cache.metal_atoms;
    const szv& metal_ions = m_cache.metal_ions;

    fl e_total = 0;

    VINA_FOR_IN(k, metal_atoms) {
        const atom& m_atom = m.grid_atoms[metal_atoms[k]];
        const site_info& site = m_cache.sites[k];
        const vec& mc = m_atom.coords;

        // donors of the requested subset (ligand donors belong to the bound
        // state only; the FLEX subset is the receptor-side reference used by
        // eval_intra/unbound so that lig_grids = eval(ALL) - eval(FLEX) is
        // exactly the ligand's contribution to the metal-site energy).
        // NOTE: the shell below (cn_cutoff) drives terms (b)/(c) only; the
        // pair potential (a) keeps its historical 8 A cutoff and iterates
        // over ALL subset donors, including distant weak attraction.
        szv subset_donors;    // positions within m_cache.donors
        flv subset_r;         // distances to the metal
        VINA_FOR_IN(d, m_cache.donors) {
            if (subset == FLEX_DONORS && m_cache.donor_is_ligand[d]) continue;
            const sz i = m_cache.donors[d];
            vec diff; diff = m.coords[i] - mc;
            fl r2 = sqr(diff);
            if (r2 >= sqr(site.cn_cutoff)) continue;
            fl r = std::sqrt(r2);
            if (r < epsilon_fl) continue;
            subset_donors.push_back(d);
            subset_r.push_back(r);
        }

        // -------- term (a): metal-specific vdW pair potential --------
        // MOVABLE donors only (8 A cutoff, unchanged from 1.0 semantics): a
        // rigid donor x metal pair is a constant of the receptor and cancels
        // from every energy difference.
        // 1.1.7-a (hallazgo A, §4.1): the cutoff is now a QUINTIC SWITCH
        // (metal_vdw_switch, window [7.0, 8.0] A) instead of the abrupt
        // `continue` at 8 A: E_switch = S(r) E0(r) and
        // dE_switch/dr = S(r) dE0/dr + E0(r) dS/dr - the second term is
        // mandatory and implemented. E and dE/dr are continuous (C1) at
        // r_on and exactly 0 at r_cut; donors beyond 8 A still skip the
        // arithmetic (S == 0 there), preserving the 1.0 spatial reach.
        VINA_FOR_IN(d, m_cache.donors) {
            if (subset == FLEX_DONORS && m_cache.donor_is_ligand[d]) continue;
            const sz i = m_cache.donors[d];
            const vec& pc = m.coords[i];
            vec diff; diff = pc - mc;
            fl r2 = sqr(diff);
            if (r2 >= sqr(metal_vdw_cutoff)) continue; // S == 0 beyond the window: no contribution
            const fl r = std::sqrt(r2);
            if (r < epsilon_fl) continue;
            const fl d0 = donor_target_distance(site, m.atoms[i], m_cache.donor_classes[d]);
            const fl epsij = std::sqrt(m_params->ion(metal_ions[k]).epsii
                                       * donor_epsii(m.atoms[i]));
            const fl e0 = metal_pair_energy(r, d0, epsij);
            const fl s = metal_vdw_switch(r);
            const fl e = s * e0;
            e_total += m_w_vdw * e;
            if (forces) {
                const fl dor = metal_pair_energy_deriv(r, d0, epsij);
                const fl ds = metal_vdw_switch_deriv(r);
                const fl de_dr = s * dor + e0 * ds;  // §4.1: BOTH terms
                (*forces)[i] += (m_w_vdw * de_dr / r) * diff;
            }
        }

        // -------- term (b): coordination-number penalty --------
        // The count runs over the COMPLETE sphere of the site: the rigid
        // receptor donors occupy their sites exactly (hard count, they do not
        // move) and the movable donors of the requested subset enter through
        // the smooth sigmoid (differentiable). The penalty is applied to the
        // SITE total vs the ideal CN, so the ligand binding contribution
        // carried into the final score is E(site with ligand) - E(site
        // without ligand) (see docs/ENERGY_ACCOUNTING.md).
        //
        // D6 fix (1.1.5): with an EXPLICIT per-site ligand CN target the
        // deviation is that of the LIGAND donors ONLY - flexible receptor
        // donors are never counted against a target defined for the ligand
        // donors, and the FLEX reference (site without ligand) scores NO
        // ligand-CN deviation at all. lig_grids = eval(ALL) - eval(FLEX)
        // then attributes exactly the ligand donors-vs-target deviation,
        // once. Pre-1.1.5 the explicit branch used cn_movable (ligand + flex
        // donors) in ALL mode and (flex donors - target) in FLEX mode, so a
        // flexible Asp inside the shell was counted against the ligand target
        // and the FLEX reference penalized the ligand's absence against a
        // ligand-specific target (recognized in docs/LIMITATIONS.md).
        const fl r_mid = metal_cn_shell_r_mid(site.cn_cutoff); // D3 fix (1.1.3): centralized
        const bool explicit_target = (site.ligand_cn_target >= 0);
        const bool skip_cn_term = explicit_target && (subset == FLEX_DONORS);
        if (!skip_cn_term) {
            fl cn_movable = 0;
            VINA_FOR_IN(d, subset_donors) {
                // 1.1.7-b (hallazgo B): compact smooth weight - the count
                // keeps the historical sigmoid in the sphere interior and
                // tapers to EXACTLY 0 at cn_cutoff (w = w' = w'' = 0).
                cn_movable += metal_cn_shell_weight_compact(site.cn_cutoff, subset_r[d]);
            }
            fl cn_rigid = 0;
            VINA_FOR_IN(rd, site.rigid_donors) {
                const rigid_donor_info& info = site.rigid_donors[rd];
                if (!site.include_waters_in_target && info.cls == DONOR_CLASS_WATER_O)
                    continue; // labile waters excluded from the CN target by profile
                cn_rigid += 1.0;
            }
            fl cn_dev;
            if (explicit_target) {
                // explicit per-site override: the profile states the expected
                // LIGAND CN; only ligand donors count against it (D6). Receptor
                // occupancy is reported, not scored.
                fl cn_ligand = 0;
                VINA_FOR_IN(d, subset_donors) {
                    if (!m_cache.donor_is_ligand[subset_donors[d]]) continue;
                    cn_ligand += metal_cn_shell_weight_compact(site.cn_cutoff, subset_r[d]);
                }
                cn_dev = cn_ligand - fl(site.ligand_cn_target);
            } else {
                cn_dev = (cn_rigid + cn_movable) - fl(site.ideal_cn);
            }
            const fl pen_dev = m_cn_strict ? cn_dev : cn_hinge(cn_dev);
            e_total += m_w_cn * sqr(pen_dev);
            if (forces) {
                // d(penalty)/d(cn):
                //   strict : 2 * w * dev
                //   lenient: 2 * w * h(dev) * h'(dev)   (chain rule through the hinge)
                const fl dpen_dcn = m_cn_strict
                    ? 2.0 * m_w_cn * cn_dev
                    : 2.0 * m_w_cn * pen_dev * cn_hinge_derivative(cn_dev);
                VINA_FOR_IN(d, subset_donors) {
                    if (explicit_target && !m_cache.donor_is_ligand[subset_donors[d]])
                        continue; // D6: the deviation depends on ligand donors only
                    const sz i = m_cache.donors[subset_donors[d]];
                    const fl r = subset_r[d];
                    // 1.1.7-b: full derivative of the compact weight
                    // w = s(r) * B(r): w' = s' B + s B'. B' is nonzero only
                    // inside the taper window (cn_cutoff-1, cn_cutoff).
                    const fl s_val = cn_sigmoid(r, r_mid);
                    const fl ds_dr = cn_sigmoid_derivative(r, r_mid, s_val);
                    const fl b_val = cn_shell_bump(site.cn_cutoff, r);
                    const fl db_dr = cn_shell_bump_deriv(site.cn_cutoff, r);
                    const fl dw_dr = ds_dr * b_val + s_val * db_dr;
                    const fl dE_dr = dpen_dcn * dw_dr;
                    vec diff; diff = m.coords[i] - mc;
                    (*forces)[i] += (dE_dr / r) * diff;
                }
            }
        }

        // -------- term (c): coordination geometry bonus --------
        // Angles are evaluated over the COMPLETE donor set of the site:
        // rigid-receptor donor x movable donor (new in 1.1: the ligand donor
        // must sit at a proper angle RELATIVE TO the protein donors, not only
        // relative to the other ligand atoms) and movable x movable pairs.
        // Rigid-rigid angles are constants of the receptor and are excluded
        // from the energy (they cancel from every difference; kept out so the
        // reported components are attribution-clean).
        flv ideal_cos;
        {
            flv ideal_angles;
            metal_geometry_ideal_angles(site.geometry, ideal_angles);
            VINA_FOR_IN(a_i, ideal_angles)
                ideal_cos.push_back(std::cos(ideal_angles[a_i] * pi / 180.0));
        }
        const int n_mov = subset_donors.size();
        const int n_rig = site.rigid_donors.size();
        const int n_pairs = n_mov * (n_mov - 1) / 2 + n_mov * n_rig;
        if (m_w_geom > 0 && n_pairs > 0) {
            // Geometry bonus normalized by the number of ideal angles of the
            // preferred geometry, C(ideal_cn, 2): the bonus measures the
            // FRACTION of the ideal angle set satisfied by the donors of the
            // complete sphere (movable x movable and rigid x movable pairs;
            // rigid-rigid pairs are constants of the receptor). Bounded near
            // geom_bonus_max for a fully coordinated site, scaling down with
            // coordination incompleteness - a raw per-pair SUM would grow
            // without bound with donor count and incentivize stuffing donors
            // into the shell, the exact failure the CN penalty exists to
            // prevent. The normalization constant is a property of the
            // geometry model (not a fitted weight); the pending calibration
            // benchmark must still cover the changed effective scale.
            const int n_ideal_angles = (std::max)(1, site.ideal_cn * (site.ideal_cn - 1) / 2);
            const fl geom_w = m_w_geom * site.geom_bonus_max / fl(n_ideal_angles);
            // movable x movable pairs
            VINA_FOR(s1, n_mov) {
                VINA_RANGE(s2, s1 + 1, n_mov) {
                    const sz i = m_cache.donors[subset_donors[s1]];
                    const sz j = m_cache.donors[subset_donors[s2]];
                    vec u; u = m.coords[i] - mc;
                    vec v; v = m.coords[j] - mc;
                    const fl ru = u.norm();
                    const fl rv = v.norm();
                    if (ru < epsilon_fl || rv < epsilon_fl) continue;
                    const fl cos_theta = (u * v) / (ru * rv);
                    // product-form aggregation of ideal angles: C-infinity,
                    // -> 1 when ANY ideal angle is matched, -> 0 otherwise
                    fl prod = 1.0;
                    VINA_FOR_IN(c_i, ideal_cos) {
                        fl dc = (cos_theta - ideal_cos[c_i]) / metal_ang_sigma;
                        prod *= (1.0 - std::exp(-sqr(dc)));
                    }
                    const fl f = 1.0 - prod;
                    // distance weighting: only coordinated donors count
                    // (1.1.7-b: compact weights, exactly 0 at cn_cutoff)
                    const fl s_i = metal_cn_shell_weight_compact(site.cn_cutoff, subset_r[s1]);
                    const fl s_j = metal_cn_shell_weight_compact(site.cn_cutoff, subset_r[s2]);
                    const fl bonus = geom_w * s_i * s_j * f;
                    e_total -= bonus;
                    if (forces) {
                        // d(bonus)/d(cos_theta):
                        //   f = 1 - prod_k (1 - g_k),  g_k = exp(-((cos-c_k)/sigma)^2)
                        fl df_dcos = 0;
                        VINA_FOR_IN(c_i, ideal_cos) {
                            fl dc = (cos_theta - ideal_cos[c_i]) / metal_ang_sigma;
                            fl g = std::exp(-sqr(dc));
                            fl dg_dcos = -2.0 * dc * g / metal_ang_sigma;
                            fl prod_except = 1.0;
                            VINA_FOR_IN(c_j, ideal_cos) {
                                if (c_j == c_i) continue;
                                fl dc2 = (cos_theta - ideal_cos[c_j]) / metal_ang_sigma;
                                prod_except *= (1.0 - std::exp(-sqr(dc2)));
                            }
                            df_dcos += dg_dcos * prod_except;
                        }
                        // d(cos)/d(u) = v/(ru*rv) - cos * u/ru^2
                        vec dcos_du; dcos_du = (1.0 / (ru * rv)) * v - (cos_theta / (ru * ru)) * u;
                        vec dcos_dv; dcos_dv = (1.0 / (ru * rv)) * u - (cos_theta / (rv * rv)) * v;
                        // chain rule through the compact distance weights:
                        // w = s*B -> w' = s'*B + s*B' (full product rule)
                        const fl si_b  = cn_shell_bump(site.cn_cutoff, subset_r[s1]);
                        const fl sj_b  = cn_shell_bump(site.cn_cutoff, subset_r[s2]);
                        const fl si_s  = cn_sigmoid(subset_r[s1], r_mid);
                        const fl sj_s  = cn_sigmoid(subset_r[s2], r_mid);
                        const fl ds_i_dr = cn_sigmoid_derivative(subset_r[s1], r_mid, si_s) * si_b
                                         + si_s * cn_shell_bump_deriv(site.cn_cutoff, subset_r[s1]);
                        const fl ds_j_dr = cn_sigmoid_derivative(subset_r[s2], r_mid, sj_s) * sj_b
                                         + sj_s * cn_shell_bump_deriv(site.cn_cutoff, subset_r[s2]);
                        vec grad_i; grad_i = -geom_w *
                            ( s_j * f * ds_i_dr / ru * u + s_i * s_j * df_dcos * dcos_du );
                        vec grad_j; grad_j = -geom_w *
                            ( s_i * f * ds_j_dr / rv * v + s_i * s_j * df_dcos * dcos_dv );
                        (*forces)[i] += grad_i;
                        (*forces)[j] += grad_j;
                    }
                }
            }
            // rigid donor x movable donor pairs: the ligand/flex donor must
            // match the preferred geometry RELATIVE TO the protein donors
            // (and to retained waters/cofactors: they are part of the site
            // arrangement even when excluded from the CN target). The rigid
            // partner carries no degree of freedom: the gradient acts on the
            // movable atom only.
            VINA_FOR(s1, n_mov) {
                VINA_FOR(rd, n_rig) {
                    const sz i = m_cache.donors[subset_donors[s1]];
                    const rigid_donor_info& rinfo = site.rigid_donors[rd];
                    vec u; u = m.coords[i] - mc;
                    vec v; v = rinfo.coords - mc;
                    const fl ru = u.norm();
                    const fl rv = v.norm();
                    if (ru < epsilon_fl || rv < epsilon_fl) continue;
                    const fl cos_theta = (u * v) / (ru * rv);
                    fl prod = 1.0;
                    VINA_FOR_IN(c_i, ideal_cos) {
                        fl dc = (cos_theta - ideal_cos[c_i]) / metal_ang_sigma;
                        prod *= (1.0 - std::exp(-sqr(dc)));
                    }
                    const fl f = 1.0 - prod;
                    // (1.1.7-b: compact weight, exactly 0 at cn_cutoff)
                    const fl s_i = metal_cn_shell_weight_compact(site.cn_cutoff, subset_r[s1]);
                    const fl s_j = 1.0; // rigid donors occupy their site fully
                    const fl bonus = geom_w * s_i * s_j * f;
                    e_total -= bonus;
                    if (forces) {
                        fl df_dcos = 0;
                        VINA_FOR_IN(c_i, ideal_cos) {
                            fl dc = (cos_theta - ideal_cos[c_i]) / metal_ang_sigma;
                            fl g = std::exp(-sqr(dc));
                            fl dg_dcos = -2.0 * dc * g / metal_ang_sigma;
                            fl prod_except = 1.0;
                            VINA_FOR_IN(c_j, ideal_cos) {
                                if (c_j == c_i) continue;
                                fl dc2 = (cos_theta - ideal_cos[c_j]) / metal_ang_sigma;
                                prod_except *= (1.0 - std::exp(-sqr(dc2)));
                            }
                            df_dcos += dg_dcos * prod_except;
                        }
                        vec dcos_du; dcos_du = (1.0 / (ru * rv)) * v - (cos_theta / (ru * ru)) * u;
                        // full product-rule derivative of the compact weight
                        const fl si_s = cn_sigmoid(subset_r[s1], r_mid);
                        const fl si_b = cn_shell_bump(site.cn_cutoff, subset_r[s1]);
                        const fl ds_i_dr = cn_sigmoid_derivative(subset_r[s1], r_mid, si_s) * si_b
                                         + si_s * cn_shell_bump_deriv(site.cn_cutoff, subset_r[s1]);
                        vec grad_i; grad_i = -geom_w *
                            ( s_j * f * ds_i_dr / ru * u + s_i * s_j * df_dcos * dcos_du );
                        (*forces)[i] += grad_i;
                    }
                }
            }
        }
    }
    return e_total;
}

void metal_scoring::prepare(const model& m) {
    build_cache(m);
}

void metal_scoring::build_cache(const model& m) const {
    m_cache.prepared = true;
    m_cache.key = (const void*)&m;
    m_cache.n_grid_atoms = m.grid_atoms.size();
    m_cache.n_movable = m.num_movable_atoms();
    m_cache.metal_atoms.clear();
    m_cache.metal_ions.clear();
    m_cache.donors.clear();
    m_cache.donor_is_ligand.clear();
    m_cache.donor_classes.clear();
    m_cache.donor_chem_sources.clear();
    m_cache.ligand_smiles_state.clear();
    m_cache.sites.clear();

    // ------------------------------------------------------------------
    // Vina-Ion-Metal 1.1.4 (defect D5): per-ligand chemistry graphs from the
    // Meeko REMARK SMILES records (recovered by parse_pdbqt into every
    // ligand). Each graph is validated against the PDBQT atoms it maps to:
    // the element of every mapped atom must agree with the SMILES symbol.
    // A missing record (hand-made PDBQT), an unparseable SMILES or an
    // element mismatch disables the graph for that ligand with a warning -
    // the donor chemistry then stays on the safe element-level fallback and
    // can never be silently wrong.
    // ------------------------------------------------------------------
    std::vector<smiles_graph> lig_graphs(m.ligands.size());
    m_cache.ligand_smiles_state.assign(m.ligands.size(), 0);
    for (sz l = 0; l < m.ligands.size(); ++l) {
        if (!m.ligands[l].smiles_mapped) continue; // no records: fallback
        smiles_graph g = parse_smiles_graph(m.ligands[l].smiles);
        if (!g.valid) {
            std::cerr << "Vina-Ion-Metal: WARNING: ligand REMARK SMILES cannot be parsed"
                      << " (" << g.error << "); donor chemistry falls back to"
                      << " element level\n";
            continue;
        }
        bool ok = true;
        for (sz rel = 0; rel < m.ligands[l].smiles_map.size() && ok; ++rel) {
            const int smi_idx = m.ligands[l].smiles_map[rel];
            if (smi_idx <= 0) continue;           // unmapped (usually an H)
            if (static_cast<sz>(smi_idx) > g.size()) { ok = false; break; }
            const sz global = m.ligands[l].begin + rel;
            if (global >= m.atoms.size()) { ok = false; break; }
            if (el_type_symbol(m.atoms[global].el) != g.atoms[smi_idx - 1].symbol)
                { ok = false; break; }
        }
        if (!ok) {
            std::cerr << "Vina-Ion-Metal: WARNING: ligand REMARK SMILES atom mapping"
                      << " disagrees with the PDBQT atom records (element mismatch);"
                      << " donor chemistry falls back to element level\n";
            continue;
        }
        lig_graphs[l] = g;
        m_cache.ligand_smiles_state[l] = 1; // graph active for this ligand
    }

    VINA_FOR(i, m.grid_atoms.size()) {
        const atom& a = m.grid_atoms[i];
        if (a.el != EL_TYPE_Met) continue;
        sz idx = m_params->index_for_ad_type(a.ad);
        if (idx == m_params->size()) continue; // unparametrized metal: standard Vina behavior
        m_cache.metal_atoms.push_back(i);
        m_cache.metal_ions.push_back(idx);

        // ---- resolve the per-site parameters (ion defaults + profile) ----
        const metal_ion& ion = m_params->ion(idx);
        site_info site;
        site.metal_grid_index = i; // grid_atoms index of THIS site's ion (D1 fix)
        site.ion_name = ion.name;
        site.ideal_cn = ion.ideal_cn;
        site.geometry = ion.geometry;
        site.cn_cutoff = ion.cn_cutoff;
        site.geom_bonus_max = ion.geom_bonus_max;
        site.d_N = ion.d_N; site.d_O = ion.d_O; site.d_S = ion.d_S;
        // F6: ion-level per-class targets (Mn2+ table) seeded as the base
        // layer; the site profile, when it matches, overrides class by
        // class. Precedence: profile > ion class > element (d_N/d_O/d_S).
        for (int c = 0; c < 7; ++c) site.d_class[c] = ion.d_class[c];
        // 1.1.7-h: ion-level backbone carbonyl target (MESPEUS 2.19, n=1830)
        site.d_class_backbone_carbonyl = ion.d_class_backbone_carbonyl;
        site.ligand_cn_target = -1;
        site.include_waters_in_target = true;
        site.profile_matched = false;

        // identity of the ion record for profile matching
        std::string rec, aname, resname, resnum; char chain;
        const bool have_ctx = m.atom_context_info(i, true, rec, aname, resname, chain, resnum);
        const metal_site_profile* sp = NULL;
        if (have_ctx) {
            std::string chain_s(1, chain == ' ' ? '\0' : chain);
            if (chain == ' ') chain_s.clear();
            sp = m_params->find_site_profile(ion.element, chain_s, resnum);
        } else {
            sp = m_params->find_site_profile(ion.element, std::string(), std::string());
        }
        if (sp) {
            site.profile_matched = true;
            site.profile_description = sp->description;
            site.profile_source_pdb = sp->source_pdb;
            site.profile_notes = sp->notes;
            if (sp->ideal_cn >= 0)  site.ideal_cn = sp->ideal_cn;
            if (sp->explicit_geometry) site.geometry = sp->geometry;
            if (sp->cn_cutoff > 0)  site.cn_cutoff = sp->cn_cutoff;
            site.include_waters_in_target = sp->include_waters_in_target;
            site.ligand_cn_target = sp->ligand_cn_target;
            // profile values keep precedence per class; unset profile keys
            // (-1) fall back to the ion-level class default (F6).
            site.d_class[0] = (sp->d_carboxylate_O > 0) ? sp->d_carboxylate_O : ion.d_class[0];
            site.d_class[1] = (sp->d_imidazole_N   > 0) ? sp->d_imidazole_N   : ion.d_class[1];
            site.d_class[2] = (sp->d_water_O       > 0) ? sp->d_water_O       : ion.d_class[2];
            site.d_class[3] = (sp->d_phosphate_O   > 0) ? sp->d_phosphate_O   : ion.d_class[3];
            site.d_class[4] = (sp->d_hydroxyl_O    > 0) ? sp->d_hydroxyl_O    : ion.d_class[4];
            site.d_class[5] = (sp->d_carbonyl_O    > 0) ? sp->d_carbonyl_O    : ion.d_class[5];
            site.d_class_backbone_carbonyl =
                (sp->d_carbonyl_backbone_O > 0) ? sp->d_carbonyl_backbone_O
                                                : ion.d_class_backbone_carbonyl;
            site.d_class[6] = (sp->d_thiol_S       > 0) ? sp->d_thiol_S       : ion.d_class[6];
        } else {
            for (int c = 0; c < 7; ++c) site.d_class[c] = ion.d_class[c];
        }

        // ---- rigid receptor donors of the complete coordination sphere ----
        // Protein side chains, retained waters, cofactors (phosphate groups,
        // UDP, ...). Chemical identification from the PDBQT records so that
        // classes such as carboxylate-O (Asp/Glu), imidazole-N (His, even
        // when the XS typing is N_P), water-O and phosphate-O are exact.
        int occupied = 0;
        int geometric = 0;   // typing-independent diagnostic
        int waters = 0;
        int occupied_in_target = 0;
        VINA_FOR(j, m.grid_atoms.size()) {
            if (j == i) continue;
            const atom& donor = m.grid_atoms[j];
            vec diff; diff = donor.coords - a.coords;
            const bool in_shell = sqr(diff) < sqr(site.cn_cutoff);
            if (!in_shell) continue;
            if (donor.el == EL_TYPE_N || donor.el == EL_TYPE_O || donor.el == EL_TYPE_S)
                ++geometric;
            std::string d_rec, d_name, d_res, d_num; char d_chain;
            const bool d_ctx = m.atom_context_info(j, true, d_rec, d_name, d_res, d_chain, d_num);
            const std::string el_str = (donor.el == EL_TYPE_N) ? "N"
                                     : (donor.el == EL_TYPE_O) ? "O"
                                     : (donor.el == EL_TYPE_S) ? "S" : "";
            metal_donor_class cls = d_ctx
                ? classify_metal_donor(el_str, d_res, d_name)
                : classify_metal_donor(el_str, std::string(), std::string());
            const bool is_donor = d_ctx
                ? rigid_atom_is_coordination_donor(donor, d_res, d_name)
                : metal_scoring::is_coordination_donor(donor);
            if (!is_donor) continue;
            ++occupied;
            if (cls == DONOR_CLASS_WATER_O) ++waters;
            if (site.include_waters_in_target || cls != DONOR_CLASS_WATER_O)
                ++occupied_in_target;
            rigid_donor_info info;
            info.grid_index = j;
            info.coords = donor.coords;
            info.cls = cls;
            info.res_name = d_res;
            info.atom_name = d_name;
            info.chain = std::string(1, d_chain);
            info.res_num = d_num;
            site.rigid_donors.push_back(info);
        }
        site.occupied_cn = occupied;
        site.geometric_cn = geometric;
        site.water_donors = waters;
        site.ligand_cn_target_effective =
            (site.ligand_cn_target >= 0) ? site.ligand_cn_target
                                        : (std::max)(0, site.ideal_cn - occupied_in_target);

        // ---- expected-residue validation (profile provenance check) ----
        if (sp) {
            for (std::size_t r = 0; r < sp->expected_residues.size(); ++r) {
                const metal_site_residue& exp = sp->expected_residues[r];
                site_info::residue_validation val;
                val.chain = exp.chain; val.resnum = exp.resnum;
                val.resname = exp.resname; val.role = exp.role;
                val.found = false; val.min_dist = max_fl;
                // nearest heavy atom of the expected residue to the metal
                VINA_FOR(j, m.grid_atoms.size()) {
                    const atom& cand = m.grid_atoms[j];
                    if (cand.is_hydrogen()) continue; // report heavy-atom distances
                    std::string c_rec, c_name, c_res, c_num; char c_chain;
                    if (!m.atom_context_info(j, true, c_rec, c_name, c_res, c_chain, c_num))
                        continue;
                    if (!exp.resname.empty() && c_res != exp.resname) continue;
                    if (!exp.resnum.empty() && c_num != exp.resnum) continue;
                    // 1.1.7-d (hallazgo E, §5.1 de la orden): the chain
                    // comparison short-circuited to `false` for every real
                    // chain id (!c_chain is only true when c_chain == 0), so
                    // an expected residue could be "found" on the WRONG
                    // chain (ASP256 in A expected, ASP256 in B reported).
                    // Fixed: filter when the candidate chain differs from
                    // the expected one; blank candidate chains only match an
                    // empty/blank expectation.
                    if (!exp.chain.empty() && c_chain != ' '
                        && std::string(1, c_chain) != exp.chain) continue;
                    const fl d = std::sqrt(sqr(cand.coords - a.coords));
                    if (d < val.min_dist) val.min_dist = d;
                    val.found = true;
                }
                std::ostringstream os;
                if (!val.found) {
                    os << "NOT FOUND in receptor (verify chain/residue numbering"
                       << ", species, mutations and missing residues)";
                } else {
                    const bool in_shell = val.min_dist < site.cn_cutoff;
                    if (exp.role == "coordinating") {
                        if (in_shell)
                            os << "coordinating donor at " << val.min_dist << " A (within shell)";
                        else
                            os << "expected coordinating but nearest atom at "
                               << val.min_dist << " A (OUTSIDE the "
                               << site.cn_cutoff << " A shell: check structure/profilening)";
                    } else if (exp.role == "catalytic") {
                        // must NOT be counted as a metal donor (its role is
                        // catalytic, not coordinative)
                        bool counted = false;
                        for (std::size_t rd = 0; rd < site.rigid_donors.size(); ++rd) {
                            const rigid_donor_info& ri = site.rigid_donors[rd];
                            if (!exp.resname.empty() && ri.res_name != exp.resname) continue;
                            if (!exp.resnum.empty() && ri.res_num != exp.resnum) continue;
                            if (ri.cls != DONOR_CLASS_WATER_O) { counted = true; break; }
                        }
                        os << "catalytic (non-coordinating by profile); nearest atom at "
                           << val.min_dist << " A; counted as metal donor: "
                           << (counted ? "YES (role conflict: verify the structure)"
                                       : "no");
                    } else {
                        os << exp.role << "; nearest atom at " << val.min_dist << " A";
                    }
                }
                val.status = os.str();
                site.validations.push_back(val);
            }
        }
        m_cache.sites.push_back(site);
    }

    VINA_FOR(i, m.num_movable_atoms()) {
        const atom& a = m.atoms[i];
        // 1.1.7-f (hallazgo F, §6.1 de la orden): admission of MOVABLE donor
        // candidates is decided by CHEMISTRY FIRST, XS second. The 1.1.6
        // filter `is_coordination_donor(a) && a.ad < AD_TYPE_SIZE` admitted
        // only the XS donor/acceptor set (N_A/N_DA/N_D/O_A/O_DA/O_D/S_P);
        // a chemically valid ligand donor typed N_P/O_P (protonated
        // aromatic N, ether/ester/plain-O of hand-made PDBQTs, Meeko 'N'
        // records) was excluded BEFORE the SMILES graph could ever evaluate
        // its environment - exactly the order-of-filters defect the order
        // prohibits ("Un atomo quimicamente valido no debe quedar excluido
        // antes de que pueda evaluarse su entorno molecular").
        //
        // Admission rule (chemistry-first):
        //   (1) active SMILES graph node for this atom whose graph class is
        //       a REAL donor class (not other_*/unknown) -> admitted with
        //       that class, whatever the XS type is;
        //   (2) flexible-side-chain record chemistry (Asp/Glu/His/...);
        //   (3) otherwise the historical XS criterion (donor/acceptor XS
        //       types), with the element+connectivity fallback for the
        //       class. Water-ligand O (XS W) stays out: XS_TYPE_W is not a
        //       donor record (1.2.7 semantics) and the graph validator
        //       rejects it at element level anyway.
        // Exclusion symmetry: an atom admitted BY CHEMISTRY but typed XS
        // donor would double-count if the standard tables also kept it, so
        // owns_pair (below, updated symmetric) hands the pair to the metal
        // potential in every admitted case.
        metal_donor_class cls = DONOR_CLASS_UNKNOWN;
        donor_chem_source chem = DONOR_CHEM_FALLBACK;
        bool chem_admits = false;
        const sz lig = m.find_ligand(i);
        if (lig < m.ligands.size()) {
            if (m_cache.ligand_smiles_state[lig] == 1) {
                const int smi_idx = m.ligands[lig].smiles_map[i - m.ligands[lig].begin];
                if (smi_idx >= 1 && static_cast<sz>(smi_idx) <= lig_graphs[lig].size()) {
                    cls = classify_ligand_donor_graph(lig_graphs[lig],
                                                      static_cast<sz>(smi_idx) - 1);
                    chem = DONOR_CHEM_SMILES_GRAPH;
                    // the graph class is a genuine donor class (not
                    // other_*/unknown) -> chemistry admits the atom
                    chem_admits = (cls != DONOR_CLASS_OTHER_O
                                   && cls != DONOR_CLASS_OTHER_N
                                   && cls != DONOR_CLASS_OTHER_S
                                   && cls != DONOR_CLASS_UNKNOWN);
                }
            }
        } else {
            // flexible side chain: real residue records when available
            std::string rec, aname, resname, resnum; char chain;
            if (m.atom_context_info(i, false, rec, aname, resname, chain, resnum)
                && !resname.empty() && resname != "UNL") {
                cls = classify_metal_donor(el_type_symbol(a.el), resname, aname);
                chem = DONOR_CHEM_FLEX_RECORD;
                // record chemistry is exact for rigid-like residues: any
                // classified N/O/S donor class admits (including thiol_S,
                // carboxylate_O, imidazole_N, ...; unknown/other -> XS decides)
                chem_admits = (cls != DONOR_CLASS_OTHER_O
                               && cls != DONOR_CLASS_OTHER_N
                               && cls != DONOR_CLASS_OTHER_S
                               && cls != DONOR_CLASS_UNKNOWN);
            }
        }
        const bool xs_admits = is_coordination_donor(a) && a.ad < AD_TYPE_SIZE;
        const bool is_nos = (a.el == EL_TYPE_N || a.el == EL_TYPE_O || a.el == EL_TYPE_S);
        if (!(is_nos && (xs_admits || chem_admits))) continue;
        m_cache.donors.push_back(i);
        m_cache.donor_is_ligand.push_back(m.is_atom_in_ligand(i) ? 1 : 0);
        if (chem == DONOR_CHEM_FALLBACK) {
            bool bonded_to_P = false;
            VINA_FOR_IN(b, a.bonds) {
                const atom_index& bi = a.bonds[b].connected_atom_index;
                const atom& other = bi.in_grid ? m.grid_atoms[bi.i] : m.atoms[bi.i];
                if (other.el == EL_TYPE_P) { bonded_to_P = true; break; }
            }
            if (a.el == EL_TYPE_O && bonded_to_P) cls = DONOR_CLASS_PHOSPHATE_O;
            else if (a.el == EL_TYPE_O) cls = DONOR_CLASS_OTHER_O;
            else if (a.el == EL_TYPE_N) cls = DONOR_CLASS_OTHER_N;
            else if (a.el == EL_TYPE_S) cls = DONOR_CLASS_THIOL_S;
        }
        m_cache.donor_classes.push_back(cls);
        m_cache.donor_chem_sources.push_back(static_cast<char>(chem));
    }
}

// ---- 1.1.4 (D5): movable-donor chemistry access (single source of truth; ----
// ---- the interaction profile reports the same classes the engine scores) ----
metal_donor_class metal_scoring::movable_donor_class(const model& m, sz atom_index) const {
    if (!m_enabled) return DONOR_CLASS_UNKNOWN;
    if (!m_cache.prepared
        || m_cache.n_grid_atoms != m.grid_atoms.size()
        || m_cache.n_movable != m.num_movable_atoms())
        build_cache(m);
    VINA_FOR_IN(d, m_cache.donors)
        if (m_cache.donors[d] == atom_index)
            return m_cache.donor_classes[d];
    return DONOR_CLASS_UNKNOWN;
}

donor_chem_source metal_scoring::movable_donor_chem_source(const model& m, sz atom_index) const {
    if (!m_enabled) return DONOR_CHEM_FALLBACK;
    if (!m_cache.prepared
        || m_cache.n_grid_atoms != m.grid_atoms.size()
        || m_cache.n_movable != m.num_movable_atoms())
        build_cache(m);
    VINA_FOR_IN(d, m_cache.donors)
        if (m_cache.donors[d] == atom_index)
            return static_cast<donor_chem_source>(m_cache.donor_chem_sources[d]);
    return DONOR_CHEM_FALLBACK;
}

int metal_scoring::ligand_smiles_status(sz ligand_index) const {
    if (ligand_index >= m_cache.ligand_smiles_state.size()) return 0;
    return m_cache.ligand_smiles_state[ligand_index];
}

// ---------------------------------------------------------------------------
// Vina-Ion-Metal 1.1.5 (defect D7): global coordination-sphere geometry metric
// ---------------------------------------------------------------------------
// The energy term (c) evaluates coordination angles pairwise; this section
// adds the REPORTING metric the profile publishes: the angular RMS deviation
// of the COMPLETE sphere from the ideal geometry, computed after the optimal
// assignment of observed donors to ideal vertex positions under the optimal
// rigid rotation (the ideal template is orientation-free: a perfect but
// arbitrarily rotated sphere must score ~0). Optimization alternates a
// Kabsch-style rotation refinement (Horn's unit-quaternion closed form) with
// a Hungarian re-assignment from deterministic seeds (identity + principal-
// axis alignments), so the value is deterministic and an upper bound of the
// global optimum. No energy is attached to it.

namespace {

struct mat3 { fl a[3][3]; };

mat3 mat3_identity() {
    mat3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) r.a[i][j] = (i == j) ? 1.0 : 0.0;
    return r;
}

vec mat3_apply(const mat3& R, const vec& v) {
    vec out(0, 0, 0);
    for (int i = 0; i < 3; ++i)
        out[i] = R.a[i][0] * v[0] + R.a[i][1] * v[1] + R.a[i][2] * v[2];
    return out;
}

mat3 mat3_mul(const mat3& A, const mat3& B) {
    mat3 r;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            fl s = 0;
            for (int k = 0; k < 3; ++k) s += A.a[i][k] * B.a[k][j];
            r.a[i][j] = s;
        }
    return r;
}

// Ideal vertex DIRECTIONS (unit vectors) of the reference geometries.
void metal_geometry_ideal_vertices(metal_geometry g, std::vector<vec>& out) {
    out.clear();
    fl c[6][3];
    int n = 0;
    switch (g) {
        case METAL_GEOM_TETRAHEDRAL: {
            const fl s = 1.0 / std::sqrt(3.0);
            const fl v[4][3] = {{s, s, s}, {s, -s, -s}, {-s, s, -s}, {-s, -s, s}};
            for (int k = 0; k < 4; ++k) { for (int j = 0; j < 3; ++j) c[n][j] = v[k][j]; ++n; }
            break;
        }
        case METAL_GEOM_OCTAHEDRAL: {
            const fl v[6][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
            for (int k = 0; k < 6; ++k) { for (int j = 0; j < 3; ++j) c[n][j] = v[k][j]; ++n; }
            break;
        }
        case METAL_GEOM_SQUARE_PLANAR: {
            const fl v[4][3] = {{1,0,0},{-1,0,0},{0,1,0},{0,-1,0}};
            for (int k = 0; k < 4; ++k) { for (int j = 0; j < 3; ++j) c[n][j] = v[k][j]; ++n; }
            break;
        }
    }
    for (int k = 0; k < n; ++k)
        out.push_back(vec(c[k][0], c[k][1], c[k][2]));
}

// Symmetric 4x4 Jacobi eigenvalue decomposition (cyclic sweeps,
// deterministic). 'a' is destroyed; the COLUMNS of Q are the eigenvectors,
// 'd' holds the (unsorted) eigenvalues.
void jacobi_eigen4(fl a[4][4], fl Q[4][4], fl d[4]) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) Q[i][j] = (i == j) ? 1.0 : 0.0;
        d[i] = a[i][i];
    }
    for (int sweep = 0; sweep < 64; ++sweep) {
        fl off = 0;
        for (int i = 0; i < 4; ++i)
            for (int j = i + 1; j < 4; ++j) off += std::fabs(a[i][j]);
        if (off < 1e-14) break;
        for (int p = 0; p < 4; ++p) {
            for (int q = p + 1; q < 4; ++q) {
                if (std::fabs(a[p][q]) < 1e-30) continue;
                const fl theta = 0.5 * (a[q][q] - a[p][p]) / a[p][q];
                const fl t = (theta >= 0 ? 1.0 : -1.0)
                            / (std::fabs(theta) + std::sqrt(1.0 + theta * theta));
                const fl c = 1.0 / std::sqrt(1.0 + t * t);
                const fl s = c * t;
                // rotate rows/cols p,q of a
                for (int k = 0; k < 4; ++k) {
                    const fl akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 4; ++k) {
                    const fl apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                a[p][q] = 0.0; a[q][p] = 0.0;
                // update eigenvalue accumulators
                d[p] = a[p][p]; d[q] = a[q][q];
                // accumulate the rotation into Q (columns p,q)
                for (int k = 0; k < 4; ++k) {
                    const fl qkp = Q[k][p], qkq = Q[k][q];
                    Q[k][p] = c * qkp - s * qkq;
                    Q[k][q] = s * qkp + c * qkq;
                }
            }
        }
    }
}

// Optimal rotation mapping the matched ideal directions v_k onto the observed
// directions u_k (Horn's unit-quaternion closed form: the eigenvector of the
// 4x4 symmetric N with the LARGEST eigenvalue is the optimal quaternion).
void optimal_rotation(const std::vector<vec>& v, const std::vector<vec>& u, mat3& R) {
    fl S[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (std::size_t k = 0; k < v.size(); ++k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                S[i][j] += v[k][i] * u[k][j];
    fl N[4][4] = {{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0}};
    N[0][0] = S[0][0] + S[1][1] + S[2][2];
    N[0][1] = N[1][0] = S[1][2] - S[2][1];
    N[0][2] = N[2][0] = S[2][0] - S[0][2];
    N[0][3] = N[3][0] = S[0][1] - S[1][0];
    N[1][1] = S[0][0] - S[1][1] - S[2][2];
    N[1][2] = N[2][1] = S[0][1] + S[1][0];
    N[1][3] = N[3][1] = S[2][0] + S[0][2];
    N[2][2] = -S[0][0] + S[1][1] - S[2][2];
    N[2][3] = N[3][2] = S[1][2] + S[2][1];
    N[3][3] = -S[0][0] - S[1][1] + S[2][2];
    fl Q[4][4], d[4];
    jacobi_eigen4(N, Q, d);
    int best = 0;
    for (int i = 1; i < 4; ++i) if (d[i] > d[best]) best = i;
    const fl w = Q[0][best], x = Q[1][best], y = Q[2][best], z = Q[3][best];
    R.a[0][0] = 1 - 2 * (y*y + z*z); R.a[0][1] = 2 * (x*y - w*z);     R.a[0][2] = 2 * (x*z + w*y);
    R.a[1][0] = 2 * (x*y + w*z);     R.a[1][1] = 1 - 2 * (x*x + z*z); R.a[1][2] = 2 * (y*z - w*x);
    R.a[2][0] = 2 * (x*z - w*y);     R.a[2][1] = 2 * (y*z + w*x);      R.a[2][2] = 1 - 2 * (x*x + y*y);
}

// O(n^3) minimum-cost assignment (shortest augmenting paths), deterministic;
// the cost matrix is square with n <= ~24 here.
void hungarian_min_cost(const std::vector<flv>& a, std::vector<int>& row_col) {
    const int n = (int)a.size();
    row_col.assign(n, -1);
    if (n == 0) return;
    std::vector<fl> u(n + 1, 0), v(n + 1, 0), minv(n + 1, 0);
    std::vector<int> p(n + 1, 0), way(n + 1, 0);
    std::vector<char> used(n + 1, 0);
    for (int i = 1; i <= n; ++i) {
        p[0] = i;
        int j0 = 0;
        for (int j = 0; j <= n; ++j) { minv[j] = max_fl; used[j] = 0; }
        do {
            used[j0] = 1;
            const int i0 = p[j0];
            fl delta = max_fl;
            int j1 = -1;
            for (int j = 1; j <= n; ++j)
                if (!used[j]) {
                    const fl cur = a[i0 - 1][j - 1] - u[i0] - v[j];
                    if (cur < minv[j]) { minv[j] = cur; way[j] = j0; }
                    if (minv[j] < delta) { delta = minv[j]; j1 = j; }
                }
            for (int j = 0; j <= n; ++j) {
                if (used[j]) { u[p[j]] += delta; v[j] -= delta; }
                else minv[j] -= delta;
            }
            j0 = j1;
        } while (j0 >= 1 && p[j0] != 0);
        do {
            const int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0);
    }
    for (int j = 1; j <= n; ++j)
        if (p[j] >= 1 && p[j] <= n) row_col[p[j] - 1] = j - 1;
}

// principal-axes frame of a direction set (eigenvectors of sum u u^T as
// columns, ordered by descending eigenvalue); used to seed the rotation search
void principal_frame(const std::vector<vec>& dirs, mat3& F) {
    fl C[4][4] = {{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0}};
    for (std::size_t k = 0; k < dirs.size(); ++k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                C[i][j] += dirs[k][i] * dirs[k][j];
    C[3][3] = 1.0; // pad to 4x4 to reuse the Jacobi solver
    fl Q[4][4], d[4];
    jacobi_eigen4(C, Q, d);
    int ord[3] = {0, 1, 2};
    for (int i = 0; i < 3; ++i)                 // selection sort by eigenvalue desc
        for (int j = i + 1; j < 3; ++j)
            if (d[ord[j]] > d[ord[i]]) { const int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
    for (int col = 0; col < 3; ++col)
        for (int row = 0; row < 3; ++row)
            F.a[row][col] = Q[row][ord[col]];
}

} // namespace

metal_scoring::sphere_geometry_result
metal_scoring::sphere_geometry_metric(const model& m, sz site_index) const {
    sphere_geometry_result res;
    res.defined = false;
    res.n_donors = 0; res.n_ideal_positions = 0; res.n_matched = 0;
    res.n_vacancies = 0; res.n_extra_donors = 0;
    res.angular_rms_deg = 0; res.max_dev_deg = 0;
    res.note = "";
    if (!m_enabled) { res.note = "metal scoring disabled"; return res; }
    if (!m_cache.prepared
        || m_cache.n_grid_atoms != m.grid_atoms.size()
        || m_cache.n_movable != m.num_movable_atoms())
        build_cache(m);
    if (site_index >= m_cache.sites.size()) {
        res.note = "site index out of range";
        return res;
    }
    const site_info& site = m_cache.sites[site_index];
    if (site.metal_grid_index >= m.grid_atoms.size()) {
        res.note = "site ion not found";
        return res;
    }
    const vec mc = m.grid_atoms[site.metal_grid_index].coords;

    // ---- observed donors of the COMPLETE sphere (rigid hard + movable) ----
    std::vector<vec> dirs;
    std::vector<std::string> labels;
    for (std::size_t d = 0; d < site.rigid_donors.size(); ++d) {
        const rigid_donor_info& rd = site.rigid_donors[d];
        vec u; u = rd.coords - mc;
        const fl rn = u.norm();
        if (rn < epsilon_fl) continue;
        u[0] /= rn; u[1] /= rn; u[2] /= rn;
        dirs.push_back(u);
        labels.push_back(rd.res_name + rd.res_num + ":" + rd.atom_name);
    }
    for (std::size_t d = 0; d < m_cache.donors.size(); ++d) {
        const sz i = m_cache.donors[d];
        vec u; u = m.coords[i] - mc;
        const fl rn = u.norm();
        if (rn < epsilon_fl || rn >= site.cn_cutoff) continue;
        u[0] /= rn; u[1] /= rn; u[2] /= rn;
        dirs.push_back(u);
        std::ostringstream os;
        os << (m_cache.donor_is_ligand[d] ? "lig:" : "flex:") << i;
        labels.push_back(os.str());
    }
    res.n_donors = (int)dirs.size();

    std::vector<vec> V;
    metal_geometry_ideal_vertices(site.geometry, V);
    res.n_ideal_positions = (int)V.size();
    if (dirs.empty()) {
        res.note = "no donors within the coordination shell";
        return res;
    }
    if (V.empty()) {
        res.note = "no ideal vertex set for this geometry";
        return res;
    }

    // ---- deterministic seeds: identity + principal-axis alignments ----
    std::vector<mat3> seeds;
    seeds.push_back(mat3_identity());
    if (dirs.size() >= 2 && V.size() >= 2) {
        mat3 FU, FV;
        principal_frame(dirs, FU);
        principal_frame(V, FV);
        const fl signs[4][3] = {{1,1,1},{-1,1,1},{1,-1,1},{-1,-1,1}};
        for (int s = 0; s < 4; ++s) {
            mat3 D;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) D.a[i][j] = (i == j) ? signs[s][i] : 0.0;
            seeds.push_back(mat3_mul(FU, mat3_mul(D, FV)));
        }
    }
    // note: seeds map ideal->observed approximatively; the alternation below
    // refines rotation and assignment jointly from each seed.

    const std::size_t n = dirs.size();
    const std::size_t nv = V.size();
    const std::size_t np = (std::max)(n, nv);
    fl best_rms = max_fl;
    std::vector<int> best_row_col;
    mat3 best_R = mat3_identity();

    for (std::size_t seed = 0; seed < seeds.size(); ++seed) {
        mat3 R = seeds[seed];
        std::vector<int> row_col;
        for (int it = 0; it < 8; ++it) {
            // cost: squared angular deviation of each observed donor to each
            // (rotated) ideal vertex; padded rows/cols are free (disposal:
            // over-coordinated donors / vacant ideal positions).
            std::vector<flv> cost(np, flv(np, 0));
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < nv; ++j) {
                    const vec w = mat3_apply(R, V[j]);
                    fl dot = 0;
                    for (int c = 0; c < 3; ++c) dot += dirs[i][c] * w[c];
                    dot = (std::max)(-1.0, (std::min)(1.0, (double)dot));
                    const fl ang = std::acos(dot) * 180.0 / pi;
                    cost[i][j] = ang * ang;
                }
            }
            hungarian_min_cost(cost, row_col);
            // matched real-real pairs for the rotation refinement
            std::vector<vec> mv, mu;
            for (std::size_t i = 0; i < n; ++i) {
                const int j = row_col[i];
                if (j < 0 || (std::size_t)j >= nv) continue;
                mv.push_back(V[j]);
                mu.push_back(dirs[i]);
            }
            if (mv.empty()) break;
            mat3 Rn;
            optimal_rotation(mv, mu, Rn);
            // stop when the rotation has converged
            fl delta = 0;
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b)
                    delta += std::fabs(Rn.a[a][b] - R.a[a][b]);
            R = Rn;
            if (delta < 1e-12) break;
        }
        // final assignment/RMS for this seed
        std::vector<flv> cost(np, flv(np, 0));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < nv; ++j) {
                const vec w = mat3_apply(R, V[j]);
                fl dot = 0;
                for (int c = 0; c < 3; ++c) dot += dirs[i][c] * w[c];
                dot = (std::max)(-1.0, (std::min)(1.0, (double)dot));
                const fl ang = std::acos(dot) * 180.0 / pi;
                cost[i][j] = ang * ang;
            }
        }
        std::vector<int> rc;
        hungarian_min_cost(cost, rc);
        fl sum = 0; int cnt = 0; fl mx = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const int j = rc[i];
            if (j < 0 || (std::size_t)j >= nv) continue;
            const vec w = mat3_apply(R, V[j]);
            fl dot = 0;
            for (int c = 0; c < 3; ++c) dot += dirs[i][c] * w[c];
            dot = (std::max)(-1.0, (std::min)(1.0, (double)dot));
            const fl ang = std::acos(dot) * 180.0 / pi;
            sum += ang * ang;
            ++cnt;
            if (ang > mx) mx = ang;
        }
        const fl rms = (cnt > 0) ? std::sqrt(sum / cnt) : max_fl;
        if (rms < best_rms) {
            best_rms = rms;
            best_row_col = rc;
            best_R = R;
        }
    }

    // ---- assemble the result from the best assignment ----
    int matched = 0;
    fl sum = 0, mx = 0;
    res.matched_labels.clear();
    res.matched_dev_deg.clear();
    for (std::size_t i = 0; i < n; ++i) {
        const int j = (best_row_col.empty() ? -1 : best_row_col[i]);
        if (j < 0 || (std::size_t)j >= nv) continue;
        const vec w = mat3_apply(best_R, V[j]);
        fl dot = 0;
        for (int c = 0; c < 3; ++c) dot += dirs[i][c] * w[c];
        dot = (std::max)(-1.0, (std::min)(1.0, (double)dot));
        const fl ang = std::acos(dot) * 180.0 / pi;
        ++matched;
        sum += ang * ang;
        if (ang > mx) mx = ang;
        res.matched_labels.push_back(labels[i]);
        res.matched_dev_deg.push_back(ang);
    }
    res.n_matched = matched;
    res.n_vacancies = (std::max)(0, (int)nv - matched);
    res.n_extra_donors = (std::max)(0, (int)n - matched);
    if (matched >= 2) {
        res.defined = true;
        res.angular_rms_deg = std::sqrt(sum / matched);
        res.max_dev_deg = mx;
        res.note = "optimal assignment of donors to ideal vertices under the "
                   "optimal rigid rotation; structural metric only (no energy)";
    } else {
        res.defined = false;
        res.angular_rms_deg = 0;
        res.max_dev_deg = 0;
        res.note = "insufficient matched donor-ideal pairs (fewer than 2); "
                   "the sphere geometry cannot be characterized";
    }
    return res;
}

// ---- 1.1.5 (F5): per-contact quantities for the interaction taxonomy ----
fl metal_scoring::donor_target_distance_at(const model& m, sz site_index,
                                           const atom& donor,
                                           metal_donor_class cls) const {
    if (!m_enabled) return 0;
    if (!m_cache.prepared
        || m_cache.n_grid_atoms != m.grid_atoms.size()
        || m_cache.n_movable != m.num_movable_atoms())
        build_cache(m);
    if (site_index >= m_cache.sites.size()) return 0;
    return donor_target_distance(m_cache.sites[site_index], donor, cls);
}

fl metal_scoring::ion_epsii_at(sz site_index) const {
    if (!m_enabled) return 0;
    if (site_index >= m_cache.metal_ions.size()) return 0;
    return m_params->ion(m_cache.metal_ions[site_index]).epsii;
}

fl metal_scoring::pair_energy_at(const model& m, sz site_index, const atom& donor,
                                  metal_donor_class cls, fl r) const {
    if (!m_enabled) return 0;
    if (!m_cache.prepared
        || m_cache.n_grid_atoms != m.grid_atoms.size()
        || m_cache.n_movable != m.num_movable_atoms())
        build_cache(m);
    if (site_index >= m_cache.sites.size() || site_index >= m_cache.metal_ions.size())
        return 0;
    const fl d0 = donor_target_distance(m_cache.sites[site_index], donor, cls);
    const fl epsij = std::sqrt(
        m_params->ion(m_cache.metal_ions[site_index]).epsii * donor_epsii(donor));
    return metal_pair_energy(r, d0, epsij);
}

void metal_scoring::report_cn_targets(std::ostream& out) const {
    if (!m_enabled || !m_cache.prepared) return;
    VINA_FOR_IN(k, m_cache.metal_atoms) {
        const site_info& site = m_cache.sites[k];
        out << "Vina-Ion-Metal: " << site.ion_name << " site ";
        if (site.profile_matched) {
            out << "[" << site.profile_description << "] ";
        }
        out << "CN target = ideal " << site.ideal_cn
            << " - receptor-bound " << site.occupied_cn
            << " = " << site.ligand_cn_target_effective << "\n";
        if (site.ligand_cn_target >= 0) {
            // D6 (1.1.5): explicit ligand CN target semantics
            out << "Vina-Ion-Metal:   explicit ligand CN target " << site.ligand_cn_target
                << ": only LIGAND donors count toward it; flexible receptor"
                << " donors neither fill nor deplete a ligand-specific target\n";
        }
        if (site.water_donors > 0) {
            out << "Vina-Ion-Metal:   of the receptor-bound donors, "
                << site.water_donors << " are water oxygen(s); waters "
                << (site.include_waters_in_target ? "count toward" : "do NOT count toward")
                << " the CN target"
                << (site.ligand_cn_target >= 0
                    ? " (explicit ligand CN target overrides occupancy)" : "")
                << "\n";
        }
        if (!site.rigid_donors.empty()) {
            out << "Vina-Ion-Metal:   rigid donors:";
            for (std::size_t d = 0; d < site.rigid_donors.size(); ++d) {
                const rigid_donor_info& rd = site.rigid_donors[d];
                out << " " << rd.res_name << rd.res_num << ":" << rd.atom_name
                    << "(" << metal_donor_class_name(rd.cls) << ")";
            }
            out << "\n";
        }
        VINA_FOR_IN(v, site.validations) {
            const site_info::residue_validation& val = site.validations[v];
            out << "Vina-Ion-Metal:   profile check " << val.resname << val.resnum
                << " chain " << (val.chain.empty() ? "-" : val.chain)
                << " role=" << val.role << ": " << val.status << "\n";
        }
        // Vina-Ion-Metal (audit #10): preparation-quality diagnostics comparing
        // the typed donor count used for scoring with a typing-independent
        // geometric N/O/S count inside the same coordination cutoff.
        const int occupied = site.occupied_cn;
        const int geometric = site.geometric_cn;
        if (occupied == 0 && geometric > 0) {
            out << "Vina-Ion-Metal: WARNING: " << site.ion_name << " has " << geometric
                << " N/O/S receptor atom(s) within " << site.cn_cutoff
                << " A but NONE is typed as a coordination donor.\n"
                << "         The ligand CN target was NOT reduced (ideal " << site.ideal_cn
                << " used); a fully coordinated ligand may be over-penalized.\n"
                << "         Re-prepare the receptor (scripts/prepare_receptor.py) or verify\n"
                << "         atom typing / missing residues near the metal site.\n";
        } else if (geometric > occupied) {
            out << "Vina-Ion-Metal: note: " << site.ion_name << " geometric donor count ("
                << geometric << ") exceeds the typed count (" << occupied
                << ") used for the CN target; non-donor-typed N/O/S atoms were ignored.\n";
        }
    }
}

void metal_scoring::eval_breakdown(const model& m,
                                   fl& e_vdw_all, fl& e_cn_all, fl& e_geom_all,
                                   fl& e_vdw_flex, fl& e_cn_flex, fl& e_geom_flex,
                                   int& n_contacts) const {
    // reports by evaluating with one weight active at a time (no forces);
    // each term is evaluated for BOTH donor subsets so the caller can
    // attribute the ligand contribution exactly: e_ligand = e_all - e_flex.
    e_vdw_all = 0; e_cn_all = 0; e_geom_all = 0;
    e_vdw_flex = 0; e_cn_flex = 0; e_geom_flex = 0;
    n_contacts = 0;
    if (!m_enabled) return;
    metal_scoring vdw_only(m_params, 1.0, 0, 0, m_cn_strict);
    metal_scoring cn_only(m_params, 0, 1.0, 0, m_cn_strict);
    metal_scoring geom_only(m_params, 0, 0, 1.0, m_cn_strict);
    e_vdw_all  = vdw_only.eval(m, NULL, ALL_DONORS);
    e_vdw_flex = vdw_only.eval(m, NULL, FLEX_DONORS);
    e_cn_all   = cn_only.eval(m, NULL, ALL_DONORS);
    e_cn_flex  = cn_only.eval(m, NULL, FLEX_DONORS);
    e_geom_all = geom_only.eval(m, NULL, ALL_DONORS);
    e_geom_flex= geom_only.eval(m, NULL, FLEX_DONORS);
    // count donor-metal contacts within the coordination shells
    VINA_FOR(i, m.grid_atoms.size()) {
        const atom& a = m.grid_atoms[i];
        if (a.el != EL_TYPE_Met) continue;
        sz idx = m_params->index_for_ad_type(a.ad);
        if (idx == m_params->size()) continue;
        const metal_ion& ion = m_params->ion(idx);
        VINA_FOR(j, m.num_movable_atoms()) {
            if (!is_coordination_donor(m.atoms[j])) continue;
            vec diff; diff = m.coords[j] - a.coords;
            if (sqr(diff) < sqr(ion.cn_cutoff)) ++n_contacts;
        }
    }
}
