# CHECKPOINT — Vina-Ion-Manganeso 1.1.7-i

**Fecha:** 2026-12-06 · **Etapa cerrada:** P0 + P1 del plan maestro V2
**Código:** árbol del repositorio (commit de esta sesión) · **Línea base:** ver
`docs/MANIFIESTO_LINEA_BASE.md` (ZIPs 7d8e3c59… y 904f5512…, árbol 75dc2eff…)

## Qué se hizo (verificado, no declarado)

| Ítem del plan | Estado | Evidencia |
|---|---|---|
| §3.1 imidazol piridínico/pirrólico | **CORREGIDO** | `test_imidazole_ab.py` PASS: piridínico −0.483 `imidazole_N`, pirrólico 0.0 (excluido). Contra el binario sin corregir: ambos −0.483 (FAIL del test) |
| §3.2 piridina | **CORREGIDO** | clase `pyridine_N` (matriz y chemistry_first PASS); antes `other_N` inerte |
| §3.3 S de S=O | **CORREGIDO** | `test_so_chemistry.py`: DMSO_S → `other_S`; antes `thiol_S` |
| §3.4 O de S=O | **CORREGIDO** | `sulfoxide_O` / `sulfone_O` (d_O elemental 2.15 Å, fallback documentado); antes `carbonyl_O` |
| §3.4.1 política sin parametrización | **APLICADA** | pirrólico NA admitido solo a nivel elemental (XS); descomposición energética exacta −0.4175 (clase) + −0.1364 (elemental) = −0.5539 |
| §4 perfil CN = motor | **CORREGIDO** | `test_profile_cn_consistency.py`: 0.00e+00 relativo en 2.15–3.09 Å; antes 4.76× a 3.0 Å |
| §5.1 versión única | **CORREGIDO** | banner `Vina-Ion-Manganeso 1.1.7-dev` en vina y vina_split; VERSION + version.h |
| §5.2 CTest completo + SKIP 77 | **CORREGIDO** | 18 categorías; exit 77 |
| §5.3 dependencias .d | **CORREGIDO** | `-MMD -MP` con recarga |
| §3.5 test carbonyl muerto | **RESCATADO** | integrado a `test_chemistry_first.py` con fixtures válidos (antes tras `main()`, jamás ejecutado, `--ligand /dev/null`) |
| §14.1 excepción documentada | **CUMPLIDA** | los 4 tests nuevos + chemistry_first actualizado FALLAN contra 1.1.7-dev sin corregir (demostrado con el binario audit_vim, banner v1.1.6) |
| Regla §11 Vina 1.2.7 | **INTACTA** | regresión **BYTE_IDENTICAL** real (PASS, no SKIP) |

## Suite final

17/17 PASS · 0 FAIL · 0 SKIP (runner `scripts/run_all_tests.sh`) · regresión
BYTE_IDENTICAL vs binario oficial 1.2.7 (`VINA_REFERENCE_BIN`).

## Limitaciones y decisiones registradas

1. Las clases nuevas (`pyridine_N`, `sulfoxide_O`, `sulfone_O`) NO tienen
   estadística MESPEUS propia: usan respaldo elemental (d_N/d_O Harding),
   etiquetado como fallback. No leen slots `d_class[7]`.
2. El pirrólico `[nH]` con tipo XS aceptor sigue puntuando a nivel elemental
   (política §3.4.1 "XS decide"); su CLASE ya no es `imidazole_N`.
3. Aromaticidad por notación (minúsculas SMILES): anillo Kekulé → fallback
   elemental documentado (limitación preexistente, §7 del plan).
4. Pesos 1.2/0.5/1.0 sin cambios; nada de esto prejuzga la decisión w_vdw.

## Insumos pendientes (sin cambios)

I5–I12 (benchmark F6) siguen ausentes → P2 (recuperación) o F6b
(reconstrucción autorizada §6.4) según dispongan los archivos históricos.

## Próxima acción exacta

P2 del plan maestro V2: intentar recuperar I5–I12; si son irrecuperables,
ejecutar la vía F6b (selección documentada de 13 sistemas Mn²⁺ desde el dump
MESPEUS 2024, PDB oficiales RCSB, preparación con los scripts del repo,
métricas M1–M9 sobre la línea base nueva, sin comparar con 1.1.6 salvo como
referencia informativa).
