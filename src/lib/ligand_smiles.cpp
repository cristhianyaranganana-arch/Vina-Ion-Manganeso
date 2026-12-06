/*

  Vina-Ion-Metal - ligand_smiles module (defect D5 fix, 1.1.4)

  Copyright (c) 2026, Vina-Ion-Metal developers
  Based on VinaMetal (Copyright (c) 2024-2026, Christian Yaranga Nana)
  and AutoDock Vina (Copyright (c) 2006-2010, The Scripps Research Institute)
  Licensed under the Apache License, Version 2.0.

*/

#include "ligand_smiles.h"
#include <cctype>
#include <cstdlib>
#include <map>

namespace {

// valid one-letter organic subset symbols (aromatic variants are the same
// letters lowercase)
bool organic_subset(char upper) {
    switch (upper) {
        case 'B': case 'C': case 'N': case 'O':
        case 'P': case 'S': case 'F': case 'I':
            return true;
        default:
            return false;
    }
}

// two-letter halogens of the organic subset written without brackets
bool organic_two_letter(const std::string& sym) {
    return sym == "Cl" || sym == "Br";
}

struct ring_closure {
    sz atom;
    int order;   // bond order set on the FIRST occurrence (0 = unspecified)
    ring_closure() : atom(0), order(0) {}
    ring_closure(sz a, int o) : atom(a), order(o) {}
};

} // namespace

smiles_graph parse_smiles_graph(const std::string& smi) {
    smiles_graph g;
    g.smiles = smi;

    std::map<int, ring_closure> open;  // ring-bond closures awaiting their partner
    std::vector<sz> stack;             // branch stack (atoms to return to)
    bool has_prev = false;
    sz prev = 0;
    int pending_order = 0;            // bond symbol read before the next atom/closure

    sz i = 0;
    const sz n = smi.size();

    // adds a bond, resolving an unspecified order from the aromatic flags
    // (implicit bonds between two aromatic atoms are aromatic)
    // the lambda can only fail (duplicated bond) on malformed input; that is
    // tolerated because duplicate SMILES bonds do not change any donor class.
    while (i < n) {
        const char c = smi[i];
        if (std::isspace(static_cast<unsigned char>(c))) { ++i; continue; }

        if (c == '.') { // disconnected component: the next atom bonds to nothing
            has_prev = false;
            pending_order = 0;
            ++i;
            continue;
        }
        if (c == '(') {
            if (!has_prev) { g.error = "branch without a preceding atom"; return g; }
            stack.push_back(prev);
            ++i;
            continue;
        }
        if (c == ')') {
            if (stack.empty()) { g.error = "unbalanced ')'"; return g; }
            prev = stack.back();
            stack.pop_back();
            has_prev = true;
            ++i;
            continue;
        }
        if (c == '-' || c == '=' || c == '#' || c == ':' || c == '/' || c == '\\' || c == '~') {
            if (pending_order != 0) { g.error = "two bond symbols in a row"; return g; }
            switch (c) {
                case '=': pending_order = 2; break;
                case '#': pending_order = 3; break;
                case ':': pending_order = 4; break; // explicit aromatic
                case '~': pending_order = 4; break; // "any" treated as unspecified/aromatic
                case '/': case '\\': pending_order = 1; break; // stereo single bonds
                default : pending_order = 1; break;
            }
            ++i;
            continue;
        }
        if (std::isdigit(static_cast<unsigned char>(c)) || c == '%') {
            // ring-bond closure: single digit or %nn
            int digit = 0;
            if (c == '%') {
                ++i;
                if (i + 1 >= n || !std::isdigit(static_cast<unsigned char>(smi[i]))
                              || !std::isdigit(static_cast<unsigned char>(smi[i + 1]))) {
                    g.error = "malformed %nn ring closure";
                    return g;
                }
                digit = (smi[i] - '0') * 10 + (smi[i + 1] - '0');
                i += 2;
            } else {
                digit = c - '0';
                ++i;
            }
            if (!has_prev) { g.error = "ring closure without a preceding atom"; return g; }
            std::map<int, ring_closure>::iterator it = open.find(digit);
            if (it != open.end()) {
                // close the ring bond: an explicit order on either occurrence
                // wins; otherwise the implicit aromatic rule applies
                const int order = (pending_order != 0) ? pending_order
                                  : (it->second.order != 0) ? it->second.order : 0;
                const sz a = it->second.atom;
                const sz b = prev;
                int resolved = order;
                if (resolved == 0)
                    resolved = (g.atoms[a].aromatic && g.atoms[b].aromatic) ? 4 : 1;
                g.atoms[a].bonds.push_back(smiles_bond_edge(b, resolved));
                g.atoms[b].bonds.push_back(smiles_bond_edge(a, resolved));
                open.erase(it);
            } else {
                open[digit] = ring_closure(prev, pending_order);
            }
            pending_order = 0;
            continue;
        }

        // ---- an atom: bracket notation or organic subset ----
        std::string symbol;
        bool aromatic = false;
        int charge = 0;
        int hcount = 0;
        if (c == '[') {
            ++i;
            // isotope (skipped)
            while (i < n && std::isdigit(static_cast<unsigned char>(smi[i]))) ++i;
            if (i >= n || !std::isalpha(static_cast<unsigned char>(smi[i]))) {
                g.error = "bracket atom without a symbol";
                return g;
            }
            const char s0 = smi[i];
            if (std::islower(static_cast<unsigned char>(s0))) {
                // aromatic bracket atom: [nH], [n+], [o-] ...
                symbol = std::string(1, static_cast<char>(std::toupper(static_cast<unsigned char>(s0))));
                aromatic = true;
                ++i;
            } else {
                symbol = std::string(1, s0);
                ++i;
                // two-letter elements inside brackets ([Cl-], [Se], [Fe+2] ...)
                if (i < n && std::islower(static_cast<unsigned char>(smi[i]))
                          && symbol.size() == 1) {
                    symbol += smi[i];
                    ++i;
                }
            }
            // stereochemistry markers (@, @@, @TH1...): skipped
            while (i < n && smi[i] == '@') ++i;
            // explicit H count ([nH], [NH3+] ...)
            if (i < n && smi[i] == 'H') {
                ++i;
                hcount = 1;
                if (i < n && std::isdigit(static_cast<unsigned char>(smi[i]))) {
                    hcount = 0;
                    while (i < n && std::isdigit(static_cast<unsigned char>(smi[i]))) {
                        hcount = hcount * 10 + (smi[i] - '0');
                        ++i;
                    }
                }
            }
            // formal charge ([O-], [N+], [Fe+2], [Cl--] ...)
            while (i < n && (smi[i] == '+' || smi[i] == '-')) {
                int sign = (smi[i] == '+') ? 1 : -1;
                ++i;
                int mag = 1;
                if (i < n && std::isdigit(static_cast<unsigned char>(smi[i]))) {
                    mag = 0;
                    while (i < n && std::isdigit(static_cast<unsigned char>(smi[i]))) {
                        mag = mag * 10 + (smi[i] - '0');
                        ++i;
                    }
                }
                charge += sign * mag;
            }
            if (i >= n || smi[i] != ']') {
                g.error = "unterminated bracket atom";
                return g;
            }
            ++i; // consume ']'
        } else {
            // organic subset without brackets
            if (std::islower(static_cast<unsigned char>(c))) {
                // aromatic: b c n o s p
                symbol = std::string(1, static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
                aromatic = true;
                ++i;
                if (!organic_subset(symbol[0])) {
                    g.error = std::string("aromatic symbol '") + c + "' outside the organic subset";
                    return g;
                }
            } else if (organic_subset(c)) {
                symbol = std::string(1, c);
                ++i;
                // Cl / Br
                if (i < n && std::islower(static_cast<unsigned char>(smi[i])) && symbol == "C"
                    && smi[i] == 'l') { symbol += 'l'; ++i; }
                else if (i < n && std::islower(static_cast<unsigned char>(smi[i])) && symbol == "B"
                         && smi[i] == 'r') { symbol += 'r'; ++i; }
                if (symbol.size() == 2 && !organic_two_letter(symbol)) {
                    g.error = "symbol '" + symbol + "' is not in the organic subset";
                    return g;
                }
            } else {
                g.error = std::string("unexpected character '") + c + "'";
                return g;
            }
        }

        // register the atom and connect it to the previous one
        g.atoms.push_back(smiles_atom_node());
        smiles_atom_node& node = g.atoms.back();
        node.symbol = symbol;
        node.aromatic = aromatic;
        node.charge = charge;
        node.hcount = hcount;
        const sz cur = g.atoms.size() - 1;
        if (has_prev) {
            int order = pending_order;
            if (order == 0)
                order = (g.atoms[prev].aromatic && node.aromatic) ? 4 : 1;
            g.atoms[prev].bonds.push_back(smiles_bond_edge(cur, order));
            node.bonds.push_back(smiles_bond_edge(prev, order));
        }
        prev = cur;
        has_prev = true;
        pending_order = 0;
    }

    if (!stack.empty()) { g.error = "unclosed branch"; return g; }
    if (!open.empty())  { g.error = "unclosed ring bond"; return g; }
    if (g.atoms.empty()) { g.error = "no atoms"; return g; }
    g.valid = true;
    return g;
}
