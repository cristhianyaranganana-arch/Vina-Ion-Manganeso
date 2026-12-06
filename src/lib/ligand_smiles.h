/*

  Vina-Ion-Metal - ligand_smiles module (defect D5 fix, 1.1.4)

  Copyright (c) 2026, Vina-Ion-Metal developers
  Based on VinaMetal (Copyright (c) 2024-2026, Christian Yaranga Nana)
  and AutoDock Vina (Copyright (c) 2006-2010, The Scripps Research Institute)
  Licensed under the Apache License, Version 2.0.

  Minimal SMILES parser for the ligand donor chemistry. Meeko writes the
  ligand SMILES and the PDBQT-atom <-> SMILES-atom correspondence into the
  PDBQT file:

      REMARK SMILES CC(=O)[O-]
      REMARK SMILES IDX <smiles_atom_idx_1based> <pdbqt_atom_serial_1based> ...

  (the IDX line carries PAIRS, one pair per heavy atom, wrapped at 79
  characters; parse_pdbqt.cpp recovers both records). This module parses the
  SMILES string into the heavy-atom molecular graph - element, aromaticity,
  bond orders and ring closures - so metal_scoring can classify the ligand
  coordination donors chemically (carboxylate-O, phosphate-O, hydroxyl-O,
  carbonyl-O, imidazole-N, thiol-S, other) instead of by element alone.

  The parser is intentionally a SUBSET of the SMILES grammar (no RDKit
  dependency): organic-subset atoms (B C N O P S F Cl Br I + aromatic
  b c n o s p), bracket atoms ([O-], [nH], [N+], [C@@H] with isotope,
  charge, H-count and stereo markers skipped where they do not affect the
  chemistry), bond symbols - = # : / \, branches, ring-bond closures
  (single digits and %nn) and dot-disconnected components. Aromatic rings
  written in Kekulé form (uppercase, alternating =/-) are NOT recognized as
  aromatic: Meeko/RDKit always writes aromatic rings in the lowercase
  notation, so the imidazole detection relies on the aromatic flags; a
  hand-written Kekulé REMARK simply falls back to the element-level
  classification (safe, documented). Any syntax error makes the whole graph
  invalid and the caller falls back as well - a malformed REMARK can never
  produce a wrong chemical class.

  Atom indices in the graph are 0-based in ORDER OF APPEARANCE in the string;
  Meeko's REMARK SMILES IDX pairs use the 1-based equivalent, so the mapped
  node of PDBQT atom i is (smiles_idx - 1).

*/

#ifndef VINA_LIGAND_SMILES_H
#define VINA_LIGAND_SMILES_H

#include <string>
#include <vector>
#include "common.h"

struct smiles_bond_edge {
    sz other;   // bonded atom (0-based graph index)
    int order;  // 1 single, 2 double, 3 triple, 4 aromatic/unspecified
    smiles_bond_edge(sz other_, int order_) : other(other_), order(order_) {}
};

struct smiles_atom_node {
    std::string symbol;    // element symbol, e.g. "C", "O", "Cl" (canonical case)
    bool aromatic;         // written lowercase / bracket lowercase (c, [nH])
    int charge;            // bracket formal charge ([O-] -> -1)
    int hcount;            // bracket explicit H count ([nH] -> 1)
    std::vector<smiles_bond_edge> bonds;
    smiles_atom_node() : aromatic(false), charge(0), hcount(0) {}
};

struct smiles_graph {
    bool valid;
    std::string error;
    std::string smiles;
    std::vector<smiles_atom_node> atoms;
    smiles_graph() : valid(false) {}
    sz size() const { return atoms.size(); }
};

// Parse the SMILES subset into the heavy-atom graph. On any syntax error the
// returned graph has valid == false and the caller must fall back to the
// element-level donor classification.
smiles_graph parse_smiles_graph(const std::string& smiles);

#endif
