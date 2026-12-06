# DICTAMEN DE VERIFICACIÓN INDEPENDIENTE — Vina-Ion-Metal 1.1.7-dev

**Fecha:** 2026-12-06
**Alcance:** verificación empírica directa (compilación, ejecución, lectura de código)
de las afirmaciones de la auditoría residual 1.1.6 y del estado del ZIP
`Vina-Ion-Metal-1.1.7-dev-etapas1-3.zip` (SHA-256
`7d8e3c5962d821dbcd10ddc4555303135a19cd4f868bee938eeefe8eaa039a7c`).
**Método:** compilación independiente con g++ 12 + Boost 1.83 (construida desde fuente
en el entorno de verificación), ejecución de la suite completa, reproducción del test
BYTE_IDENTICAL contra el binario oficial de AutoDock Vina 1.2.7, experimentos A/B con
fixtures moleculares y lectura línea a línea de los archivos afectados.

---

## 1. Veredicto general

| Afirmación de la orden/auditoría | Verificación | Resultado |
|---|---|---|
| 3.1 Imidazol: `n` y `[nH]` producen la misma energía | Experimento A/B con `c1cnc[nH]1` mapeando cada N | **CONFIRMADO** — ambos −0.483 kcal/mol; `is_imidazole_nitrogen()` (metal_scoring.cpp:221) no consulta `hcount` ni `charge` |
| 3.2 Piridina rechazada como donadora | Ejecución con `n1ccccc1` activo | **CONFIRMADO** — cae en `other_N`, sin término metálico; el propio `test_chemistry_first.py` caso 2 codifica este comportamiento como esperado |
| 3.3 Todo S → `thiol_S` | Lectura de `classify_ligand_donor_graph()` (metal_scoring.cpp:299-303) | **CONFIRMADO** — el brazo S no consulta el grafo: retorno incondicional |
| 3.4 O de S=O → `carbonyl_O` | Lectura metal_scoring.cpp:276-282 (`sym == "C" || sym == "S"`) | **CONFIRMADO** — DMSO hereda 2.15 Å del carbonilo amídico |
| §4 Perfil CN ≠ scoring CN | Reimplementación numérica en Python de ambas funciones | **CONFIRMADO** — a 3.0 Å (cutoff 3.1): 0.001773 vs 0.000372 = **4.76×**; interaction_profile.cpp:321,353 usa la sigmoide histórica |
| 5.1 Tres versiones incoherentes | Lectura main.cpp:72,99 + CMakeLists:3,85,89 + build_sandbox.sh:31,34 | **CONFIRMADO** — banner `v1.1.6`, docs `1.1.7-dev`, citación `v1.0.0` |
| 5.2 CTest incompleto (7/13) | Lectura CMakeLists.txt | **CONFIRMADO** — sin registrar: multi_site, donor_chemistry, taxonomy, f6_class_targets, chain_filter, chemistry_first |
| `test_carbonyl_classes()` nunca se ejecuta | Lectura tests/test_chemistry_first.py:131 | **CONFIRMADO** — definida tras `main()`; además usa `--ligand /dev/null` |
| SKIP contado como PASS | Lectura run_all_tests.sh (bloque 12) | **REFUTADO** — el runner ya distingue SKIP/PASS correctamente; el defecto residual es solo CTest |
| Core dump dentro del ZIP | Inventario | **CONFIRMADO** — `core` de 692 MB incluido en el paquete |
| Suite 13/13 PASS + BYTE_IDENTICAL | Compilación y ejecución independiente | **REPRODUCIDO** — 12 PASS + 1 SKIP legítimo (sin referencia en aquel entorno) + BYTE_IDENTICAL reproducido con el binario oficial 1.2.7 |
| I5–I12 ausentes | WORKLOG + MANIFIESTO_INSUMOS.json | **CONFIRMADO** — cierre de ETAPA 4/5 BLOCKED; la única fuente de esos archivos son sesiones anteriores |

**Conclusión:** la orden maestra es técnica y factualmente sólida; sus afirmaciones
empíricas se sostienen. Las seis lagunas identificadas (plan B para insumos, excepción
de la regla de parada, ambigüedad S=O, desenlace M2, desviación de protocolo,
específicos sin verificar) quedan incorporadas al `PLAN_MAESTRO_V2.md` como parches
§6.4, §14.1, §3.4.1, §9.1, §8.0 y §6.5 respectivamente.

## 2. Detalle de los defectos confirmados (evidencia)

### D-3.1 — Imidazol sin diferenciar (crítico, químico)
`is_imidazole_nitrogen()` valida anillo aromático 5-membered 2N+3C pero ignora
`hcount`/`charge` del nodo. El parser (`ligand_smiles.cpp`) ya expone `hcount`
([nH] → 1), `charge` y `aromatic`: la corrección no requiere tocar el parser.
Fixtures A/B: mismo anillo `c1cnc[nH]1`, mapeo individual de cada N → misma energía.
Tests que codifican el defecto y deben actualizarse (excepción §14.1 del plan):
`test_chemistry_first.py` caso 1 (`[nH]` esperado donador) y
`test_donor_chemistry.py` bloque imidazol ("both ring nitrogens are imidazole_N").

### D-3.2 — Piridina excluida (crítico, químico)
`classify_ligand_donor_graph()` solo reconoce imidazol en el brazo N; la piridina
(N aromático de anillo 6) cae en `other_N`. Corrección: clase `pyridine_N`
(anillo aromático de 6 con el N sin H, carga neutra). Target: respaldo elemental
d_N = 2.20 Å (Harding), documentado como fallback — sin estadística MESPEUS propia
no se inventa distancia.

### D-3.3 — Azufre indiferenciado (alto, químico)
El brazo S retorna `thiol_S` incondicionalmente (metal_scoring.cpp:299-303).
Corrección: inspección del grafo — S con doble enlace a O (sulfóxido/sulfona/
sulfonamida) → `other_S` (no donador por vía química); S-H/S⁻/tioéter → `thiol_S`
(clase energética única MESPEUS 2.35 Å, n = 358+; identidad química reportada aparte).

### D-3.4 — O S=O con target de carbonilo amídico (alto, químico)
Metal_scoring.cpp:276-282 agrupa C=O y S=O bajo `carbonyl_O`. Corrección: clases
`sulfoxide_O` (un O=S) y `sulfone_O` (dos O=S) con respaldo elemental d_O = 2.15 Å
(Harding), etiquetado como fallback — nunca el 2.15 Å "del carbonilo" como sustituto
estadístico.

### D-4 — Perfil CN divergente del motor (alto, informes)
El motor usa `metal_cn_shell_weight_compact()` (1.1.7-b, hallazgo B) pero
`interaction_profile.cpp:321` (smooth_weight) y `:353` (movable_smooth) siguen con la
sigmoide histórica. Ratio medido 4.76× a 3.0 Å. Corrección: sustituir ambas llamadas
por la compacta — una sola definición de la magnitud.

### D-5.1 — Versión triplicada (medio, infraestructura)
`VERSION="v1.1.6"` en build_sandbox.sh:31,34 y CMakeLists:85,89; `project(... VERSION
1.1.6)`; banner de citación `v1.0.0`; docs `1.1.7-dev`. Corrección: archivo `VERSION`
único, header generado, todos los banners desde la misma fuente.

### D-5.2 — CTest 7/13 (medio, infraestructura)
Registrados: metal_gradient, energy_accounting, cn_detection, final_score_metal,
metal_profile, unparametrized_metal, regression_no_metal. Faltan: multi_site_profile,
donor_chemistry, taxonomy_geometry, f6_class_targets, chain_filter, chemistry_first,
carbonyl (nuevo).

### D-5.3 — Dependencias de compilación sin .d (medio, infraestructura)
build_sandbox.sh recompila solo si el .cpp es más nuevo que el .o (`-nt`), no por
headers: cambio de estructura → objetos ABI obsoletos (el WORKLOG ya registró un
incidente de este tipo en 1.1.7). Corrección: `-MMD -MP` + inclusión de `.d`.

### D-5.4 — Empaquetado (bajo)
`core` (692 MB) dentro del ZIP; `__pycache__` en tests. Este repositorio nace limpio.

## 3. Línea base verificada

- ZIP original: `7d8e3c5962d821dbcd10ddc4555303135a19cd4f868bee938eeefe8eaa039a7c`
- Hash del árbol de código (sin core/objetos, 184 archivos):
  `75dc2eff2694ba706120878b6f1e90ac815afa690538209b30ba5c31717404be`
- Binario de referencia AutoDock Vina 1.2.7: ver `MANIFIESTO_LINEA_BASE.md`
- Entorno de compilación verificado: g++ 12.x, C++17, Boost 1.83.0 (headers del
  sistema + bibliotecas construidas en el entorno), `-O2`.

## 4. Qué se ejecuta en esta sesión y qué queda para fases posteriores

**Ejecutado ahora (P0/P1 del plan):** correcciones D-3.1…D-5.3, tests nuevos
(imidazole_ab, matriz química de elementos, S=O, consistencia perfil-CN, carbonilos
energéticos), suite completa + BYTE_IDENTICAL, versión unificada, CTest completo,
gobernanza del repositorio.

**No ejecutable ahora (BLOCKED, §6.3 del plan):** benchmark F6 completo y
recalibración P5 — requieren los insumos I5–I12 (campaign.json, metrics3.json,
m8_full.json, PDB de los 13 sistemas, MN.csv…) que no existen en este entorno.
Aplicar la vía F6b (§6.4) exige descarga y curaduría de MESPEUS 2024 + RCSB, un
trabajo de campaña propia que no cabe en esta sesión sin inventar datos. Estado
declarado: **BLOCKED** con identificación exacta de archivos, etapas dependientes y
experimentos afectados (P4 métricas M1–M9 comparables, P5 recalibración, P6 F7).
Ningún resultado de esta sesión se presenta como validación estructural.

---

## 14. Apéndice de ejecución (2026-12-06, misma sesión) — P0/P1 aplicados y verificados

Sobre la base de este dictamen se ejecutaron las correcciones del
`PLAN_MAESTRO_V2.md`. Cada corrección se verificó con la prueba empírica
correspondiente Y con la demostración anti-regresión §14.1 (el test nuevo
FALLA contra el binario 1.1.7-dev sin corregir — `audit_vim/build_sandbox/vina`,
banner v1.1.6 — y PASA contra el corregido):

| Defecto | Corrección (archivo) | Evidencia contra el binario sin corregir | Evidencia contra el corregido |
|---|---|---|---|
| 3.1 imidazol | `aromatic_n_has_free_lone_pair()` (metal_scoring.cpp) | pirrólico [nH] donaba −0.483 como imidazole_N (identidad de clases A=B) | piridínico −0.483 `imidazole_N`; pirrólico excluido de la vía química (0.0); clases difieren |
| 3.2 piridina | `is_pyridine_nitrogen()` + clase `pyridine_N` | N de piridina ausente del perfil (other_N inerte) | `pyridine_N` admitida con energía no nula |
| 3.3 azufre | `sulfur_has_so_bond()` | S de DMSO clasificado `thiol_S` | S de DMSO clasificado `other_S` |
| 3.4 O de S=O | `sulfur_so_bond_count()` + `sulfoxide_O`/`sulfone_O` | O de DMSO y de sulfona clasificados `carbonyl_O` | `sulfoxide_O` (1 S=O) / `sulfone_O` (2 S=O), target d_O elemental |
| §4 perfil CN | `metal_cn_shell_weight_compact()` en interaction_profile.cpp (líneas 321/353) | a 3.0 Å el perfil reportaba la sigmoide histórica (0.001773 vs 0.000372 del motor) | 0.00e+00 de diferencia relativa en el barrido 2.15–3.09 Å; movable_smooth = suma compacta |
| 5.1 versión triple | `VERSION` + `version.h.in` + banners | banner v1.1.6 ≠ docs 1.1.7-dev ≠ cita v1.0.0 | `Vina-Ion-Manganeso 1.1.7-dev` en vina, vina_split y cita (fuente única) |
| 5.2 CTest | CMakeLists.txt (18 categorías, SKIP_RETURN_CODE 77) | 7 categorías registradas de 15 | 18 categorías; SKIP jamás colisiona con PASS |
| test carbonyl muerto | rescatado e integrado a `test_chemistry_first.py` | nunca se ejecutaba (tras `main()`, `--ligand /dev/null`) | ejecuta con fixtures válidos; carbonyl_O y carbonyl_backbone_O verificados |

**Suite final (g++ 14.2.0, Boost 1.83, Linux x86_64):** 17/17 PASS, 0 FAIL,
0 SKIP + regresión **BYTE_IDENTICAL** contra el binario oficial
(`reference/vina_1.2.7`, SHA-256 f31f774f…). La promesa §11 (comportamiento
Vina 1.2.7 intacto) se mantiene tras los cambios.

**Energética del caso mixto (política §3.4.1 verificada numéricamente):** en
el fixture imidazol real (c1c[nH]cn1), la energía total −0.553885 kcal/mol se
descompone exactamente en −0.417490 (N piridínico, clase imidazole_N,
d_imidazole_N=1.90 del perfil) + −0.136396 (N pirrólico, other_N, admitido
por XS NA a nivel elemental d_N=2.20). Ningún término inventado; la clase
química y el target de distancia son lo que la química decide.

El estado BLOCKED de P2–P6 (insumos I5–I12) permanece sin cambios: esta
sesión corrigió química, matemática de reporte e infraestructura; la
validación estructural (F6/F6b, M1–M9, F7) sigue pendiente de insumos y no se
declara.
