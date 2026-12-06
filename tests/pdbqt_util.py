#!/usr/bin/env python3
"""Helper compartido: construcción de líneas PDBQT con columnas exactas.

El parser de Vina lee coordenadas en columnas 31-38/39-46/47-54 y carga en
71-76 (formato fijo). Este módulo coloca cada campo por posición y verifica
la alineación, evitando los errores de columna que rompieron la primera
versión de los tests generados.
"""
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def pdbqt_atom(serial, name, resname, chain, resseq, x, y, z, occ, temp,
               charge, ad_type):
    """Build one fixed-column PDBQT ATOM record.

    Column ranges READ by parse_pdbqt.cpp (checked_convert_substring):
    coords 31-38/39-46/47-54, atom number 7-11, charge 69-76, AD type 78-79
    (the trailing type field is scanned from the end). All other fields are
    cosmetic.
    """
    line = list(" " * 79)
    def put(start, text):  # 1-based start, left-aligned
        for i, ch in enumerate(text):
            if start - 1 + i < len(line):
                line[start - 1 + i] = ch
    put(1, "ATOM")
    put(7, f"{serial:5d}")
    put(13, f"{name:<4s}"[:4])
    put(18, f"{resname:<3s}")
    put(22, chain)
    put(23, f"{resseq:4d}")
    put(31, f"{x:8.3f}")
    put(39, f"{y:8.3f}")
    put(47, f"{z:8.3f}")
    put(55, f"{occ:6.2f}")
    put(61, f"{temp:6.2f}")
    put(69, f"{charge:+8.3f}")   # columns 69-76
    put(78, f"{ad_type:<2s}")
    out = "".join(line)
    # self-check the fields the parser actually reads
    assert out[30:38].strip() != "", f"coord x empty: {out!r}"
    assert out[68:76].strip() != "", f"charge empty: {out!r}"
    assert len(out) >= 79 and out[77:79].strip() != "", f"ad type empty: {out!r}"
    return out


def ligand_pdbqt(smiles, idx_pairs, atom_lines):
    """Build a ligand PDBQT with Meeko REMARK records.

    idx_pairs: list of (smiles_idx_1based, pdbqt_serial_1based) - the Meeko
    convention read by parse_pdbqt.cpp (smiles index FIRST).
    """
    idx = "REMARK SMILES IDX " + " ".join(f"{s} {p}" for s, p in idx_pairs)
    return (f"REMARK SMILES {smiles}\n{idx}\nROOT\n"
            + "\n".join(atom_lines) + "\nENDROOT\nTORSDOF 0\n")
