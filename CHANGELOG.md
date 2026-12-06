# Changelog

## Vina-Ion-Manganeso 1.1.7-i (2026-12-06)

Rama de desarrollo del plan maestro V2 (`docs/PLAN_MAESTRO_V2.md`).
Cambios verificados empíricamente; cada corrección P0 se demostró FALLANDO
contra el binario 1.1.7-dev sin corregir (§14.1).

### P0 §3.1 — imidazol: N piridínico ≠ N pirrólico

`is_imidazole_nitrogen()` respondía solo la pregunta del anillo; la del
donador quedaba sin hacer: `n` (par libre) y `[nH]` (par en el sexteto
aromático) producían la misma energía (−0.483 kcal/mol verificados en el
mismo anillo `c1cnc[nH]1`). Ahora `aromatic_n_has_free_lone_pair()` exige
`hcount == 0 && charge == 0`: el piridínico conserva `imidazole_N`; el
pirrólico cae a `other_N` (no admitido por la vía química; si su tipo XS
es aceptor puede entrar a nivel elemental — política §3.4.1). `[n-]`,
`[nH+]` y piridinio quedan igualmente excluidos de la vía química.

### P0 §3.2 — piridina reconocida

N aromático de anillo de 6 (1–3 N, resto C, todos aromáticos, par libre):
nueva clase `pyridine_N` (antes `other_N`, sin interacción). Distancia:
respaldo elemental `d_N` = 2.20 Å (Harding), documentado como fallback —
sin estadística MESPEUS propia no se inventa una distancia.

### P0 §3.3 — azufre: S de S=O nunca es thiol_S

El brazo S devolvía `thiol_S` incondicionalmente. Ahora `sulfur_has_so_bond()`
separa: tiol/tiolato/tioéter (sin S=O) mantienen `thiol_S` (la única
estadística S de MESPEUS, 2.35 Å n=358+); el S de sulfóxido/sulfona es
`other_S` (donador excepcional sin estadística propia; solo XS puede
admitirlo).

### P0 §3.4 — oxígenos S=O: sulfoxide_O / sulfone_O

Los O doblemente enlazados a S heredaban `carbonyl_O` — la estadística del
carbonilo amídico lateral de MESPEUS (2.15 Å, n=1242), una población química
distinta. Ahora: un S=O → `sulfoxide_O`; dos → `sulfone_O`. Ambos usan el
respaldo elemental `d_O` (Harding) etiquetado como tal; NO leen los slots
`d_class[7]` (un perfil calibrado para las clases antiguas no debe
re-destinarlos silenciosamente).

### P0 §4 — perfil y motor comparten una sola verdad CN

`interaction_profile.cpp` reportaba la sigmoide histórica mientras el motor
usa la compacta (sigmoide × taper quíntico): a 3.0 Å de un corte 3.1 Å el
perfil decía 0.001773 y el motor 0.000372 (4.76×). Ahora ambas llamadas
usan `metal_cn_shell_weight_compact()`; verificado a ≤ 1e-9 relativo en el
barrido 2.15–3.10 Å (`test_profile_cn_consistency.py`).

### P1 §5.1 — versión única 1.1.7-dev

Archivo `VERSION` + `version.h` generado (CMake: `version.h.in`; g++:
`scripts/build_sandbox.sh` lo emite). Antes: banner `v1.1.6`, docs
`1.1.7-dev`, cita `v1.0.0`. Nombre de producto actualizado a
Vina-Ion-Manganeso en banners de arranque, `--version` y citación.

### P1 §5.2 — inventario CTest completo + SKIP ≠ PASS

CTest registraba 7 de 15 categorías. Ahora las 18 (incluidos los 4 tests
nuevos). El SKIP de la regresión pasa de exit 0 a **exit 77**
(`SKIP_RETURN_CODE`): un SKIP jamás colisiona con PASS.

### P1 §5.3 — dependencias de encabezados en el build g++

`-MMD -MP` + recarga de los `.d`: tocar `metal_scoring.h` recompila todos
los objetos dependientes (cierra el agujero ABI del WORKLOG 1.1.7).

### §14.1 — tests que codificaban el defecto (excepción documentada)

- `test_chemistry_first.py`: casos 1/2 tenían la química invertida (el
  fixture "imidazol" usaba el N pirrólico esperando energía no nula; la
  piridina se esperaba inerte). Reescritos con casos A/B correctos.
  `test_carbonyl_classes()` (definida tras `main()`, jamás ejecutada, con
  `--ligand /dev/null`) rescatada e integrada con fixtures válidos.
- `test_donor_chemistry.py`: el bloque imidazol exigía que AMBOS N
  donaran con `imidazole_N`. Ahora: exactamente UNO (el piridínico) con la
  clase; el pirrólico `other_N` (si su XS admite, entra a nivel elemental).
- Tests nuevos: `test_imidazole_ab.py` (A/B §3.1), `test_so_chemistry.py`
  (§3.3–3.4), `test_profile_cn_consistency.py` (§4), 
  `test_donor_element_matrix.py` (matriz §7, 13 grupos con controles
  positivos/negativos). Los cuatro FALLAN contra 1.1.7-dev sin corregir —
  la corrección está probada, no el fixture.

### Limpieza

El core dump de 692 MB del ZIP original queda fuera del repositorio;
`scripts/pdbqt_util.py` centraliza la construcción de líneas PDBQT de
columna fija para los tests generados.

### Verificación (2026-12-06, g++ 14.2.0, Boost 1.83)

- Suite completa: **17/17 PASS, 0 FAIL, 0 SKIP** (18 categorías con los
  dos ejecutables C++).
- Regresión convencional: **BYTE_IDENTICAL** contra el binario oficial
  AutoDock Vina 1.2.7 (PASS real con `VINA_REFERENCE_BIN`).

## Vina-Ion-Metal 1.1.6 (2026-11-28)

### F6 (part 1): ion-level per-class target distances for Mn2+ and the oxidation-state notice

- **Class-level target distances become a property of the ion table
  (Mn2+ only).** Until 1.1.5 the per-donor-class distances existed only
  as `--metal_profile` site overrides; everything else fell to the
  Harding element means (d_N 2.20 / d_O 2.15 / d_S 2.45). The new
  `metal_ion::d_class[7]` is populated for Mn2+ with the class target
  table recovered from the public MESPEUS 2024 database dump (Lin et al.,
  NAR 52:D483; target = observed distance - reported difference,
  reproducible with `scripts/f6_mn_stats.py`): carboxylate_O 2.15
  (n=32 034 contacts), imidazole_N 2.21 (13 635), water_O 2.19
  (16 863), phosphate_O 2.15 (~2 000), hydroxyl_O 2.17 (497),
  carbonyl_O 2.15 (1 242), thiol_S 2.35 (358+). Provenance line:
  Harding, Acta Cryst. D62 (2006) 678-682 (target-distance revisions),
  whose tables are applied by MESPEUS; the primary IUCr papers were not
  retrievable in open form from this environment (Cloudflare) —
  documented limitation. Corroborated by CheckMyMetal's CSD table
  (Zheng et al. 2017: long modes Mn-OC 2.19 / Mn-OH2 2.19 / Mn-N 2.29
  = Mn2+) and the <= 1.25 A observed means (water 2.230 n=699,
  carboxylate 2.161 n=471, imidazole 2.213 n=307). No value was
  invented for the other ions: they stay at element level.
- **Precedence chain unchanged, one more layer:** site profile >
  ion-level class > element means. `build_cache` seeds `site.d_class`
  from the ion table (profile values win per class); `--metal_params`
  exposes the seven d_* keys as per-ion overrides.
- **Energetic effect:** rigid donors are not pair donors, so the change
  moves pair energy only for movable donors whose class target differs
  from the element mean (Mn2+: water +0.04, imidazole +0.01, hydroxyl
  +0.02, thiol -0.10 A). The 4FIY crystal pose is bit-identical
  (-0.44133479313446611; ligand donors are phosphate_O at 2.15 == the
  element value); affinity -7.414 / metal -0.441 unchanged.
- **Oxidation-state notice (spec 8.5):** `check_receptor_metals()` prints
  an explicit NOTE for every receptor with Mn — a PDB 'MN' record does
  not encode the oxidation state; the built-in Mn2+ parametrization
  (+2 assumed) is in use. `--metal_oxidation Mn=2` makes the assumption
  explicit (silences the NOTE); a declared state without an entry
  (Mn=3) warns and keeps the built-in Mn2+. Other ions unchanged
  (multi-entry Fe already warned since audit #7).
- **Tests:** new `tests/test_f6_class_targets.py` + fixtures generator
  `tests/gen_f6_fixture.py` (real Meeko output): 34 checks — class
  targets reported by the taxonomy evidence (2.17/2.21/2.35/2.15 A),
  coordination_favored at the class distance, profile precedence
  (d_hydroxyl_O 2.30 beats 2.17), --metal_params override (2.40),
  rigid-water pair inertness (pair vdW bit-identical with/without a
  coordinating HOH; the total shift is fully explained by the
  geometry/CN sphere terms by design), oxidation NOTE semantics
  (default/Mn=2/Mn=3), F2 identity in every run. Inverse validation:
  pre-F6 code (seeding disabled + notice removed) fails the class-target
  and notice checks; restored, all pass. Suite **11/11** (new category
  f6_class_targets) + regression **BYTE_IDENTICAL** vs AutoDock Vina
  1.2.7.
- **Docs:** docs/ENERGY_ACCOUNTING.md section 12; docs/LIMITATIONS.md #1
  (benchmark evaluation of the weights) and #5 (Mn2+ class defaults);
  docs/F6_CALIBRACION.md (full audit, benchmark and criteria).

### F6 (part 2): calibration benchmark executed (weights NOT adopted)

- **Benchmark (docs/F6_CALIBRACION.md sections 2-4):** 13 systems
  (>= 10 required) selected by mining the MESPEUS 2024 dump and verified
  locally against the RCSB entries: 6GX2 (GT + UDP), 8K07 (glycosylase +
  citrate), 6F4Q (JMJD5 + N-oxalylglycine), 5VKB (EFE + 2-oxoglutarate),
  1S5N (xylose isomerase + xylitol), 1NKI/1LQP (FosA + phosphonoformate
  / fosfomycin), 7EUN (human arginase I + ABH boronate, typed B->C
  because Vina lacks a B atom type), 3A7J (MST3 kinase + ADP), 8A7J
  (isoprenoid synthase + zoledronate, trinuclear), 5EL9 (IGPD2 +
  triazole-phosphonate), 4GMU (PEPCK + GTP), 4FIY (GlfT2 + UDP,
  project continuity at 3.1 A resolution).
- **Campaign:** 91 redockings (seed 42, exhaustiveness 8, baseline +
  6 single-factor weight perturbations) + 26 site profiles + 260 rigid-
  displacement controls. Metrics M1-M8 pre-registered before any run
  (docs/F6_CALIBRACION.md section 4); symmetry-aware RMSD (RDKit
  GetBestRMS), position-based contact recall/precision (immune to the
  atom-name permutations that symmetric ligands undergo).
- **Results:** M1 12/12 (0.19-1.95 A); M3 0.072 A; M5 12/12 (site[0]
  reading — corrected by the F6 review, see below); M7 78%; M8 12/12
  (crystal E_metal below the clash-free displaced mean everywhere); M2
  1.862 A (> 0.50 required) NOT met by any of the 7 weight
  configurations; M4 recall 0.715 (< 0.80) NOT met by the DEFAULT
  triplet — **but met by w_vdw 1.44 (0.868/0.944), as the same entry
  already stated two bullets below; the blanket "NOT met by any of the 7"
  wording that also appeared here was wrong and is corrected by the F6
  review (docs/F6_CALIBRACION.md section 8.1).** w_vdw 1.44 meets M4
  and improves M1 (0.900) — documented as the evidence-backed candidate;
  NOT adopted (M2 unmet; stability around the new center unmeasured at
  that time). **The default triplet (1.2/0.5/1.0) is kept and remains
  declared heuristic**; the finer w_vdw grid (1.3-1.6), the M2 threshold
  review and the re-centered stability study were the documented pending
  work of F6 (all executed by the review below).
- **F6 is NOT declared complete** (criteria M2 and M4-recall unmet);
  the parameter-refinement half (class table + notice) is complete and
  verified. Evidence: download/evidencias_f6/ (campaign.json,
  metrics.json, metrics2.json, per-system profiles, suite log,
  verificacion_F6_final.log); scripts checked into scripts/f6_*.py.

### F6 (part 3): review corrections — the seven user-requested items (no engine changes; scripts + docs only)

- **M4 statement corrected (user item 1).** The blanket claim "M4 recall
  not met by ANY of the 7 configurations" contradicted the campaign's own
  table: w_vdw 1.44 PASSES M4 (recall 0.868 / precision 0.944 >= 0.80).
  M4 is a per-configuration criterion; it fails for the default triplet
  (0.715) and passes at 1.44. Corrected in docs/F6_CALIBRACION.md
  (sections 7.1/7.3/8.1), PLANS.md, WORKLOG.md and here.
- **M2 protocol amendment fully documented and evaluated BOTH ways (user
  item 2).** Original pre-registered metric (donor-subset RMSD <= 1.0 A on
  every M1-passing pose) was implemented in f6_metrics2.py as the median
  |d_pose - d_crystal| to the nearest Mn with a 0.50 A threshold.
  Justification (symmetry permutations of symmetric ligands; frame
  invariance) is now written down, and the original metric was computed
  too (in-place, automorphism-minimized): FAILS as well (worst 16.18 A
  over 94 poses; top-1 only 2/12 <= 1.0 A), so the M2 failure is robust
  to the metric variant. New finding: RDKit GetBestRMS performs rigid
  superposition, so the pre-registered M1 measures superposability, not
  in-place pose recovery (in-place top-1 <= 2.0 A holds for 4/12 vs
  12/12 aligned; e.g. 5EL9: aligned 1.095 vs in-place 9.90 A). Documented
  as a limitation of M1/meanRMSD numbers; F7 protocol should add
  in-place RMSD. scripts/f6_metrics3.py.
- **M6 implemented and reported (user item 3).** 127 evaluated poses
  (13 crystal + 114 docked models of the base runs): 0 ligand donors
  beyond 4 A classified as direct coordination (level 2/3); all 134
  no_ligand_contact sites consistent (4FIY chain B included). PASS.
  scripts/f6_profiles.py + f6_metrics3.py.
- **Fine w_vdw grid 1.30-1.60 + re-centered stability (user item 4).**
  19 configurations x 13 systems = 247 dockings (seed 42, exh. 8).
  Recall >= 0.80 at 1.30 (0.812), 1.44 (0.868), 1.55/1.60 (0.840);
  between 1.35-1.50 single-pose flips drop it below 0.80 — a noisy
  plateau, not a monotone trend. Re-centered single-factor stability
  around 1.44/0.5/1.0: 57/72 (79%) >= 70% PASS; no aggregated metric
  degrades around the candidate. scripts/f6_run_finegrid.py.
- **M5 corrected to the ligand-associated metal site (user item 5).**
  The old metric read site[0] (first metal record) — wrong site for
  multi-Mn receptors (3A7J, 4GMU, 5EL9, 7EUN, 8A7J have their ligand
  site at indices 1/1/1/4/2). With crystal-site selection (most ligand
  shell donors; tie-break shortest distance) tracked to top-1 by Mn
  position: 11/12 within +-1 (only 5EL9 fails, 2->0), still PASS.
- **M8 completed to the pre-registered 100 displacements (user item 6).**
  scripts/f6_m8_full.py replays the original Random(42) stream so each
  system's first 20 values ARE the original controls (reproduced
  bit-exactly in 13/13 systems) plus 80 new ones. 12/12 systems pass
  (crystal E_metal below the clash-free displaced mean; n clash-free
  55-92/100).
- **Docs aligned with the actually-executed benchmark; 2AEB -> 7EUN
  documented (user item 7).** The F6_CALIBRACION table now lists 7EUN
  (same human arginase I + ABH chemotype, 1.28 A) with the reproducible
  justification for dropping 2AEB: its deposited ABH has an over-bonded
  amino N (3 explicit H, valence 4) that fails CCD template assignment
  (AtomValenceException), while 7EUN's ABH prepares cleanly
  (scripts/f6_2aeb_analysis.py, evidencias_f6/f6_2aeb_analysis.log).
  Reproducibility gap found and fixed: the original B->C retyping of the
  7EUN boron was not in the versioned scripts; it is now a printed step
  of scripts/f6_prepare_systems.py.
- **Whole-evidence reproducibility (sandbox /tmp recycle).** Systems
  re-generated from public sources (PDBs + official CCD descriptors via
  data.rcsb.org GraphQL): manifest IDENTICAL; the 91 original dockings
  re-run: 91/91 top-1 bit-identical; crystal profiles re-executed with
  matching output. Clean rebuild (v1.1.6), suite 11/11, regression
  BYTE_IDENTICAL vs Vina 1.2.7, 4FIY bit-identical (-7.414 / -0.441 /
  energies node -0.44133479313446611). Evidence:
  evidencias_f6/{metrics3.json, campaign2.json, m8_full.json,
  f6_revision_metrics.log, f6_reproduccion.log}.
- **Weights unchanged by decision.** Default triplet 1.2/0.5/1.0 kept per
  the user's instruction; w_vdw 1.44 now has the complete pre-registered
  adoption evidence chain (M1 improves, M4 met, M3/M5 weight-invariant,
  re-centered stability 79%) but its formal adoption remains the user's
  pending decision. F6 remains OPEN.

## Vina-Ion-Metal 1.1.5.1 (2026-11-28)

### Hotfix (F5 closing): residue-level second-sphere attribution

- **Second-sphere residues could belong to a residue that already
  coordinates the ion.** The `second_sphere_residues` block of
  `interaction_profile.cpp` filtered rigid N/O/S atoms by ATOM
  distance alone (outside the coordination shell, within the 6 A
  neighborhood), so the remaining atoms of a FIRST-sphere residue were
  misattributed: in the 4FIY profile, ASP256 OD1 (3.49 A) appeared as
  second sphere while OD2 coordinates the Mn at 1.89 A (monodentate),
  the backbone N of ASP258 (5.32 A) appeared as second sphere while
  OD1/OD2 chelate the ion (bidentate), and HIS396 ND1 (4.21 A) appeared
  as second sphere while NE2 coordinates at 2.49 A — the same defect at
  both metal sites (chains A and B; global count 11 entries, 6 of them
  wrong). Chemically, a residue that donates a first-sphere ligand is a
  first-sphere residue: its other N/O/S atoms shape the coordination
  sphere from INSIDE it, they are not part of the second-sphere
  environment.
- **Fix (reporting path only):** before building the per-site list, the
  profile collects the residues with at least one first-sphere donor —
  every `site.rigid_donors` entry (rigid donors inside `cn_cutoff`) and
  every flexible side-chain coordination donor inside the shell (the
  ligand is not a receptor residue and is skipped) — keyed by
  resname+resnum+chain (blank chains normalized to '-', the same residue
  identity the profile itself reports). Second-sphere candidate atoms
  whose residue key is in that set are excluded BEFORE the per-residue
  deduplication and the 12-residue cap, so they do not consume slots.
  The JSON note of each entry now documents the exclusion by
  construction. NO potential, energy, gradient or weight is touched
  (the block is a post-hoc report; the scoring path never runs through
  it): 4FIY affinity −7.414 kcal/mol and metal contribution −0.441 are
  BIT-IDENTICAL to 1.1.5 (energies node
  −0.44133479313446611, delta 0.0; F2 identity Σ weighted == total ==
  pose holds exactly).
- **4FIY after the fix:** second sphere = ARG171 (NH2), ASP257 (OD1),
  MET397 (O) at site A and ARG171 (NH2), ASP257 (OD1) at site B —
  residues without any first-sphere donor; the coordinating ASP256/
  ASP258/HIS396 remain only in the first-sphere donor list; global
  second-sphere count 11 → 5; site/pose classifications unchanged
  (direct_coordination level 3, site B no_ligand_contact).
- **Tests:** new versioned fixture `tax_receptor_dentate.pdbqt`
  (`tests/gen_taxonomy_fixture.py`): monodentate Asp (OD2 2.15 A
  coordinating, OD1 3.30 A with O–O 2.2 A), bidentate Asp (OD1+OD2 at
  2.20 A with bite 2.77 A, backbone O at 4.3 A), monodentate His (NE2
  2.49 A, ND1 4.20 A with ring N–N 2.3 A) and a genuine second-sphere
  Met (SD 5.0 A). 10 new assertions in `tests/test_taxonomy_geometry.py`
  (43 → 53): exact first-sphere composition, bidentate/monodentate
  donors inside the shell, second sphere contains ONLY the genuine Met,
  residue-level invariant (no residue is both first and second sphere),
  level-5 label preserved, site level 6 with the carbon-only ligand,
  global count. Inverse validation: pre-fix binary v1.1.5 fails at the
  new check (second sphere ['ASP256','ASP258','HIS396','MET340']);
  reverting the fix via git stash fails identically; restoring it
  passes. Suite 10/10 + regression BYTE_IDENTICAL vs AutoDock Vina
  1.2.7. Levels 1–7 and every pre-existing test unchanged.
- **Docs:** docs/LIMITATIONS.md #17 extended with the residue-level
  attribution rule; WORKLOG entry for the closing correction of F5.

## Vina-Ion-Metal 1.1.5 (2026-11-28)

### Fix: interaction taxonomy, global sphere-geometry metric and CN policy semantics (defects D6 + D7)

- **D6 — flexible receptor donors were counted against an explicit ligand CN
  target.** In `metal_scoring::eval` term (b), the branch for sites whose
  profile sets `ligand_cn_target >= 0` measured the deviation as
  `cn_movable − target`, where `cn_movable` sums the smooth shell weight of
  EVERY movable donor of the shell — ligand AND flexible side-chain donors.
  In the ALL evaluation a flexible Asp inside the shell filled/depleted a
  target defined for the ligand donors, and in the FLEX reference the
  ligand-specific target was applied with NO ligand present, so the
  attributed ligand term was a difference of squares instead of the ligand's
  own deviation (defect D6 of the F0 audit; documented in
  docs/LIMITATIONS.md since 1.1.0). **Fix:** with an explicit target the
  scored deviation is `Σ_ligand sigmoid(r) − ligand_cn_target` (ligand
  donors only; the gradient follows the same donors) and the FLEX reference
  scores no ligand-CN deviation at all, so `lig_grids = eval(ALL) −
  eval(FLEX)` attributes exactly the ligand donors-vs-target deviation,
  once: `E_ligand(CN) = w_cn · penalty(Σ_ligand sigmoid(r) − target)`.
  Verified to 1e-9 against the closed form and proven INDEPENDENT of the
  flexible donors (identical CN term with and without `--flex` on a fixture
  with a flexible Asp inside the shell, `tests/test_taxonomy_geometry.py`;
  pre-1.1.5 it differed, −0.563 vs +0.437). The automatic-target path
  (site-total semantics) is unchanged. No bundled profile sets
  `ligand_cn_target ≥ 0`, so default energies are unchanged. The policy
  semantics are now documented (docs/ENERGY_ACCOUNTING.md section 11) and
  tested: LENIENT (default) penalizes over-coordination only —
  under-coordination / no coordination stays unpenalized so a
  non-coordinating binding pose remains a reachable outcome; STRICT
  (`--metal_cn_strict`, opt-in) penalizes any deviation. Both modes are
  checked against their closed forms; the profile reports the active mode
  and the explicit-target sites in the new `metal_cn_policy` node, and
  `report_cn_targets` prints one line per explicit-target site.
- **D7 — no global metric of the coordination-sphere geometry.** The energy's
  geometry term (c) and the profile only evaluated ANGLES PAIRWISE; nothing
  characterized the deviation of the WHOLE sphere from the ideal geometry.
  **Fix (reporting-only, no energy change):**
  `metal_scoring::sphere_geometry_metric` computes the angular RMS
  deviation of the complete sphere (rigid + movable donors within
  `cn_cutoff`) from the ideal geometry after the OPTIMAL assignment of
  observed donors to ideal vertex positions under the OPTIMAL rigid rotation
  (alternating Kabsch/Horn unit-quaternion rotation refinement and
  Hungarian re-assignment, from deterministic seeds: identity plus
  principal-axis alignments). The ideal template is orientation-free (a
  perfect sphere rigidly rotated scores ~0; measured 0.005 deg on a rotated
  octahedron vs 0.000 on the axis-aligned one), under-coordination reports
  vacancies (4 for two opposite donors of an octahedral site),
  over-coordination reports extra donors (1 for a 7-donor shell) and a
  perturbed sphere responds (RMS 32.45 deg / max 51.8 deg when one donor
  sits 25 deg off its vertex). Exposed in the interaction profile as the
  per-site `sphere_geometry` node (matched pairs with deviations, counts,
  method note); no energy is attached to it and the score does not change
  (4FIY crystal pose identical to 1.1.4: −7.414 kcal/mol, metal −0.441).
- **Seven-level interaction taxonomy in the profile (interaction_profile.cpp).**
  Per LIGAND coordination donor within the exploration radius (the pair
  cutoff, 8 A) of each site's ion, the profile now reports a classification
  with separated evidence dimensions (geometric: in-shell, distance vs the
  class target, orientation vs the ideal angles; chemical: class +
  recognition + source; energetic: the UNWEIGHTED AD4 12-6 pair value the
  engine evaluates) and an uncertainty grade with explicit reasons:
  level 1 proximity_contact (near the metal, proximity alone proves
  nothing), level 2 coordination_plausible (distance window met, some
  criterion unmet), level 3 coordination_favored (geometry + chemistry +
  energy agree), level 7 ambiguous (severe overlap contradicting the class
  target distance), level 4 water_mediated (rigid coordinating water +
  ligand heavy atom within 3.5 A: GEOMETRIC evidence only, no bridge energy
  invented), level 5 second_sphere (rigid N/O/S atoms beyond the shell but
  within 6 A, reported per residue with class and distance), level 6
  no_metal_interaction (ligand bound near the site without coordination
  evidence). Sites and the POSE get a classification
  (`pose_metal_classification`: direct_coordination / ambiguous /
  water_mediated / proximity_only / no_metal_interaction / no_ligand_contact,
  with per-site levels and interaction counts) — the four binding
  situations of the project remain representable and no contact outside the
  coordination shell is ever classified as direct coordination. Thresholds
  are documented reporting heuristics (docs/LIMITATIONS.md #17).
- **Tests:** new `tests/test_taxonomy_geometry.py` (43 assertions: levels
  1/2/3/7 with evidence fields, water bridge, second sphere, pose level 6,
  D7 rotation invariance + sensitivity + vacancies/extras, D6 lenient/strict
  closed forms + explicit target independent of flexible donors) on fixtures
  generated by the versioned `tests/gen_taxonomy_fixture.py`. Inverse
  validation: with the D6 branch restored to the pre-1.1.5 form the test
  fails on the explicit-target assertions; with the metric disabled it fails
  on the first D7 assertion; with the taxonomy forced to level 1 it fails on
  the first classification assertion. Suite now 10/10 + regression
  BYTE_IDENTICAL vs AutoDock Vina 1.2.7.
- **4FIY (crystal pose, score_only):** affinity −7.414 kcal/mol and metal
  contribution −0.441 IDENTICAL to 1.1.4 (F5 changes no default-path
  energy). The profile now classifies the pose as direct_coordination (level
  3): UDP O1A (2.89 A) and O1B (2.79 A) are coordination_favored — the
  crystal coordination is recovered — while the remaining ligand donors are
  proximity contacts; site A's sphere (4 protein donors + both UDP
  oxygens) shows angular RMS 25.7 deg from the ideal octahedron (bidentate
  Asp258 + bite angles), a structural observation, and site B (chain B,
  62 A away) correctly reports no_ligand_contact. Documentation:
  docs/ENERGY_ACCOUNTING.md section 11, docs/LIMITATIONS.md #17-#18.

## Vina-Ion-Metal 1.1.4 (2026-11-28)

### Fix: chemical classification of ligand donors via the Meeko SMILES graph (defect D5)

- **Ligand coordination donors were classified by element + bond connectivity
  only.** Meeko ligand PDBQT records carry generic atom names ("UNL", "O",
  "P"), so `build_cache` mapped every ligand O donor to `other_O` (except
  O-bonded-to-P = phosphate_O) and every ligand N to `other_N`: the
  per-donor-class target distances of a `--metal_profile`
  (`d_carboxylate_O`, `d_hydroxyl_O`, `d_imidazole_N`, ...) reached only the
  RIGID receptor donors — a ligand acetate/phosphate/imidazole donor was
  scored with the element-level distance no matter what the profile said
  (defect D5, recognized in docs/LIMITATIONS.md #9).
- **Fix:** `parse_pdbqt` recovers the `REMARK SMILES` + `REMARK SMILES IDX`
  records Meeko writes (pairs of 1-based SMILES atom index and PDBQT atom
  serial, wrapped at 79 characters; resolved to each ligand's atoms through
  its context lines). New dependency-free SMILES subset parser
  `src/lib/ligand_smiles.{h,cpp}` (organic subset, bracket atoms, bond
  orders, branches, ring closures, dot components; any syntax error
  invalidates the graph). `build_cache` classifies each ligand donor from the
  molecular graph: carboxylate_O (both COO oxygens; esters/anhydrides
  excluded by the terminal-O condition), phosphate_O (O bonded to P),
  hydroxyl_O (terminal single-bonded O on C/N), carbonyl_O (=O on C or S),
  imidazole_N (aromatic 5-ring of exactly 2N+3C), thiol_S (all S, matching
  the residue-side convention), other. The SMILES<->PDBQT mapping is
  validated per mapped atom (element agreement); a missing record, an
  unparseable SMILES or a mismatch disables the graph for that ligand with a
  stderr warning and the chemistry falls back to the element level — the
  classification can never be silently wrong. Flexible side chains classify
  through their own PDBQT residue records (flexible Asp OD1/OD2 =
  carboxylate_O), the same chemistry the rigid side of the same residue has.
- **Per-class target distances now reach the ligand donors:** with the graph
  active, `donor_target_distance` resolves the class override of the site
  profile for ligand donors exactly as it already did for rigid donors (the
  potential is unchanged; only the position of its minimum follows the
  class). Verified to < 1e-9 kcal/mol against an independent reimplementation
  of the AD4 12-6 pair potential in `tests/test_donor_chemistry.py` (with
  `d_class` when the profile sets it, with the element default otherwise;
  the difference enters the affinity exactly once). Without `REMARK SMILES`
  records (hand-made PDBQTs) the behavior is the pre-1.1.4 element-level
  fallback — reported per donor in the interaction profile through the new
  `donor_class_source` field (`smiles_graph` / `flex_record` /
  `fallback_element`) and the root `ligand_chemistry` node (SMILES,
  records_found, graph active or fallback). The movable-donor classes of the
  interaction profile are now the ENGINE's cached classification (single
  source of truth; the profile previously re-implemented the fallback and
  could disagree with the scored classes).
- **Tests:** new `tests/test_donor_chemistry.py` (30+ assertions: record
  recovery, mapping consistency, classes, class-distance energies, fallback
  with and without records, corrupted-mapping degradation with warning,
  flexible-Asp record classification) + real-Meeko fixtures generated by the
  versioned `tests/gen_donor_chemistry_fixture.py` (requires rdkit+meeko to
  REGENERATE; the engine has no Meeko/Python dependency). Inverse validation:
  with the graph classification disabled the test fails on the first D5
  assertion ("SMILES graph active for the donor classification"); restored it
  passes. Suite now 9/9 + regression BYTE_IDENTICAL vs AutoDock Vina 1.2.7.
- **4FIY crystal pose unchanged** (−7.414 kcal/mol, metal −0.441, identical
  to 1.1.3): the hand-made UDP ligand has no REMARK SMILES (element fallback;
  its O1A/O1B classify phosphate_O through the O-bonded-to-P connectivity,
  as before), the GlfT2 profile sets no class distances, and the default
  behavior without profiles is untouched. Documentation: new section 10 of
  `docs/ENERGY_ACCOUNTING.md`, updated LIMITATIONS.md #9.

## Vina-Ion-Metal 1.1.3 (2026-11-28)

### Fix: continuity of the coordination shell and energy/gradient consistency (defects D3 + D4)

- **D3 — energy jump when a donor crossed the coordination-shell boundary.**
  The movable donors of the CN penalty and the geometry bonus are
  sigmoid-weighted, but the shell membership ends with a hard boundary at
  `cn_cutoff`: the weight the sigmoid still carried at the boundary became
  an energy jump when a donor crossed in/out (midpoint
  `cutoff − 1.5·sigma` → boundary weight ~0.18 → measured jumps of
  ~1e-2..1e-1 kcal/mol; recognized in LIMITATIONS.md #6). **Fix:** the
  midpoint moves to `cutoff − 7·sigma` (boundary weight ~9.1e-4); the
  sigmoid form (C-infinity) and its derivative form are unchanged, only
  `r_mid`. The constants are now centralized in `metal_cn_shell_r_mid` /
  `metal_cn_shell_weight` (metal_scoring) and the interaction profile uses
  the same functions — the duplicated magic constants
  (0.15 / 1.5·sigma) in `interaction_profile.cpp` are gone. Measured
  crossing discontinuity in the default LENIENT mode: 5.1e-4 kcal/mol
  (< 1e-3 acceptance criterion; inverse-validated: with the old midpoint the
  same fixture jumps 2.64e-2 and the new check fails).
- **D4 — derivative inconsistent with the capped pair potential.**
  `metal_pair_energy` caps the 12-6 metal-donor potential at 1e5
  (AD4-style), but `metal_pair_energy_deriv` ignored the cap: for extreme
  overlaps (r ≲ 0.8 A) the energy was flat at the cap while the analytic
  derivative kept growing as (12·epsij/r)·(d0/r)^12 — at r = 0.6 A the
  analytic derivative was ~−1.7e7 against a flat energy, corrupting the
  BFGS forces. **Fix:** the derivative is the derivative of the CAPPED
  potential — exactly 0 in the capped regime (AD4 lookup-table
  convention); the C0 kink at the cap crossing is the one the AD4 tables
  carry (documented). Verified by direct central differences at
  r = 0.6/0.85/2.05 A (rel.err 0 / 8.3e-11 / 0) and through the full model
  path (inverse-validated: the pre-fix derivative fails the check).
- **Tests:** `tests/metal_gradient_test.cpp` extended with checks 9–12
  (boundary continuity, gradient consistency on both sides of the boundary,
  direct pair-potential FD including the capped regime, capped regime through
  the full model path with FD step 1e-3 — the 1e5 cap constant dominates the
  FD roundoff at smaller steps). The over-coordination fixture moved its
  donors from 2.05 to 1.70 A: with the tighter shell sigmoid, donors at
  2.05 A count ~0.34 each (5 × 0.34 < 4) and no longer activate the lenient
  hinge; at 1.70 A each counts ~0.84 (5 × 0.84 > 4), restoring the
  over-coordination coverage. `metal_pair_energy`/`_deriv` exposed in
  metal_scoring.h for the direct verification.
- **Energy-scale change (documented, expected):** donors at typical
  coordination distances now count less in the smooth CN/geometry weights
  (Mn–O at 2.15 A: s ~ 0.34 vs ~0.99 before), so the CN/geometry terms
  shrink (4FIY crystal pose: geometry −0.062 → −0.001; metal contribution
  −0.503 → −0.441; affinity −7.476 → −7.414 kcal/mol). The pair vdW term is
  unchanged (independent of the sigmoid). The weights (1.2/0.5/1.0) remain
  provisional heuristics and the F6 calibration benchmark must cover the
  changed scale; strict-mode residual boundary jump (≤ ~3e-3 kcal/mol,
  opt-in) documented in LIMITATIONS.md #6.
- Suite 8/8 PASS + regression BYTE_IDENTICAL vs AutoDock Vina 1.2.7 (no
  parametrized metals → the metal path is inactive). Documentation: new
  section 9 of `docs/ENERGY_ACCOUNTING.md`, updated LIMITATIONS.md #6.

## Vina-Ion-Metal 1.1.2 (2026-11-28)

### Fix: coherencia ponderado/sin ponderar en los informes (defecto D2)

- **Los componentes metálicos impresos no sumaban la energía incluida.**
  `show_score` y el nodo `energies` del perfil reportaban los términos con
  peso unitario (sin ponderar), mientras la energía incluida en la afinidad
  usa los pesos activos (1.2/0.5/1.0 por defecto); `vina_remarks` imprimía el
  total correcto acompañado de componentes sin ponderar cuya suma discrepaba.
  Demostrado en 4FIY (pose cristal UDP): impreso −0.429 vs incluido −0.503.
- **Corrección:** los tres reportes (`show_score`, `REMARK VIM METAL` del
  pose —con nueva línea `REMARK VIM METAL WEIGHTS`— y nodo `energies` del
  perfil JSON) imprimen ahora (a) componentes ponderados cuya suma ==
  contribución incluida exactamente (linealidad de `eval` en los pesos),
  (b) valores sin ponderar como sub-nodo/línea informativa (cantidades de
  pura geometría, invariantes ante cambios de pesos), (c) los pesos activos.
  Contrato documentado en `metal_scoring.h::eval_breakdown` (devuelve
  términos sin ponderar; el llamador aplica los pesos) y nueva sección 8 de
  `docs/ENERGY_ACCOUNTING.md`.
- `tests/test_final_score_metal.py` extendido con comprobaciones (5)–(8):
  suma ponderada == cabecera/total en las tres capas; la línea de pesos
  sigue a la CLI; invariantes sin ponderar ante cambios de pesos; coherencia
  con `metal_ligand_contribution`. Validación inversa: con el código pre-D2
  las comprobaciones FALLAN; con el corregido, 15/15 ok. Cambio de solo
  reporte: suite 8/8 PASS + regresión byte-identical vs Vina 1.2.7.
- Cadena de versión materializada: `VERSION` en `scripts/build_sandbox.sh`
  y `CMakeLists.txt` pasa a "v1.1.2" (corrección de un descuido heredado:
  el banner seguía en v1.1.0). La comparación de la regresión usa los
  PDBQT de salida, no los banners, por lo que sigue byte-identical.
- Re-verificación completa (sesión F2-bis, ver WORKLOG.md): recompilación
  limpia + suite 8/8 + BYTE_IDENTICAL + test 15/15 + validación inversa +
  4FIY pose cristal (cabecera −0.503 == Σ ponderados == incluido; afinidad
  −7.476 sin cambio; JSON exacto a 1e-17) re-ejecutadas con el binario
  v1.1.2 final.

## Vina-Ion-Metal 1.1.1 (2026-11-28)

### Fix: atribución de coordenadas metálicas multi-sitio (defecto D1)

- **`write_interaction_profile` reportaba las coordenadas del PRIMER ion
  metálico parametrizado para todos los sitios.** Con dos o más iones
  parametrizados en el receptor, el perfil de los sitios 2..n quedaba
  corrupto: posiciones repetidas y distancias de donadores calculadas contra
  el centro equivocado (demostrado en PDB 4FIY: dos Mn, cadenas A y B — el
  sitio 2 reportaba distancias de 62–64 Å en lugar de 2–3 Å).
- **Corrección:** `site_info` incorpora `metal_grid_index`, rellenado por
  sitio en `metal_scoring::build_cache`; el perfil usa el registro PDBQT del
  ion de CADA sitio. Cambio de solo-reporte: no se toca ninguna ruta de
  puntuación (la regresión vs Vina 1.2.7 sigue byte-identical y la afinidad
  de los casos de prueba es idéntica, p. ej. −7.476 kcal/mol en 4FIY
  pose-cristal antes y después de la corrección).
- Nueva prueba de regresión `tests/test_multi_site_profile.py` (fixture de
  dos Mn a 40 Å: coordenadas por sitio exactas contra los registros PDBQT
  de entrada, donadores por cadena correctos, donador de ligando solo en su
  sitio). Verificación inversa: la prueba FALLA con el código pre-corrección
  y PASA con el corregido. Suite completa: 8/8.

## Vina-Ion-Metal 1.1.0 (2026-11-27)

Scientific re-engineering pass focused on the final-score energy accounting,
the completeness of the coordination sphere and chemical donor identification.
Based on AutoDock Vina 1.2.7; the conventional Vina scoring is untouched.

### Critical fix (P0): metal energy cancelled out of the final score

- **`cache::eval_intra()` / `non_cache::eval_intra()` evaluated the FULL metal
  term (all movable donors), the same term as `eval()`.** Since
  `Vina::score()` computes `lig_grids = all_grids - flex_grids`, the
  ligand-metal coordination energy cancelled out of the inter term, and the
  same full term leaked into the unbound reference via
  `model::eval_intramolecular`, cancelling again: the reported "Estimated
  Free Energy of Binding" contained exactly zero metal coordination energy
  even though the search used it (empirically demonstrated on the GlfT2
  example; full derivation in `docs/ENERGY_ACCOUNTING.md`).
- **Fix:** `metal_scoring::eval()` now takes a donor subset
  (`ALL_DONORS` / `FLEX_DONORS`). `eval()` / `eval_deriv()` keep the
  bound-state site energy (search + optimization, with gradients);
  `eval_intra()` evaluates the receptor-side reference (site WITHOUT the
  ligand). `lig_grids` then carries exactly `metal(ALL) - metal(FLEX)`, the
  change of the metal-site energy upon ligand binding - thermodynamically
  meaningful, present in the final score exactly once, inside the
  Ligand-Receptor component. No phantom "Flex - Receptor" energy for
  receptors without flexible residues. New regression test
  `tests/energy_accounting_test.cpp` pins the identities (A)/(B)/(C).

### Complete coordination sphere

- The CN penalty and the geometry term now include the RIGID receptor donors
  of the sphere (protein side chains, waters, cofactors such as the
  UDP/UDP-Gal phosphate oxygens): rigid donors count exactly (hard count -
  they cannot move) and enter the angles at full weight; rigid x movable
  angle pairs (new) constrain the ligand donor geometry relative to the
  protein donors, not only relative to the other ligand atoms. Rigid-rigid
  pairs and rigid donor x metal pair energies are receptor constants and are
  excluded from the reported components by construction.
- The geometry bonus is normalized by the number of ideal angles of the
  preferred geometry, `C(ideal_cn, 2)`: it measures the fraction of the ideal
  angle set satisfied, stays bounded near `geom_bonus_max` per site and does
  not reward stuffing donors against the CN penalty. Effective scale differs
  from 1.0 (documented; recalibration pending).

### Chemical donor identification (residue chemistry, not XS only)

- Every donor is classified from its PDBQT record (element + residue name +
  atom name): carboxylate-O (Asp/Glu OD/OE), imidazole-N (His ND1/NE2),
  water-O (HOH/WAT), phosphate-O (OP/O*P and cofactor residues), hydroxyl-O
  (Ser/Thr/Tyr), carbonyl-O (backbone/amide), thiol-S (Cys/Met). Ligand-side
  atoms (Meeko "UNL" records) are classified through bond connectivity
  (O bonded to P = phosphate).
- Rigid His ND1/NE2 coordinate even when the XS typing is N_P (unprotonated
  imidazole) - the exact gap the 1.0 XS-only donor set missed (e.g. 1s63
  His362 NE2). Amine N, indole N and other non-coordinating N remain excluded.
- The rigid receptor context (residue names/numbers/chains of grid atoms) is
  preserved by the parser (`model::rigid_context`), enabling the identity
  reports above and the residue-level validation of site profiles.

### Per-site metal profiles (--metal_profile) and reference profiles

- New `metal_site_profile` JSON (loaded per site, matched by element +
  optional chain/residue number): ideal_cn / geometry / cn_cutoff /
  water-policy / explicit ligand CN target / per-donor-class distance
  overrides, plus expected-residue lists with roles (coordinating / catalytic
  / near) and provenance. The engine validates every expected residue against
  the actual receptor records at load time and reports found/not-found,
  distances and role conflicts (a catalytic residue counted as a donor is
  flagged). Reference profiles for **GlfT2** (PDB 4FIY numbering: Asp256/
  Asp258/His396 coordinating, Asp372 catalytic non-coordinating) and human
  **B4GalT1** (His343/Asp248/Asp250 coordinating, Met340 near-site with the
  mutant-numbering warning) ship under `data/metal_profiles/` with explicit
  re-mapping instructions.

### Interaction profile module (--write_profile)

- Post-docking analysis exported as JSON + CSV: score components, metal-site
  coordination analysis over the complete sphere (donors with chemistry,
  distances, coordination angles with rigid/movable labels, smooth and
  integer CN, occupancy, profile validation), conventional contacts with
  pair energies actually computed by the engine (family attribution),
  catalytic-residue proximity, and explicit `not_calculated` markers (e.g.
  electrostatics). Geometric identifications are always separated from
  energies the engine actually computes. `REMARK VIM METAL` lines carry the
  per-pose ligand metal contribution in the output PDBQT.

### Receptor preparation intelligence

- `scripts/prepare_receptor.py`: smart water policy `--waters
  coordinating|all|none` (default: retain only waters inside a parametrized
  metal's coordination sphere) and heteroatom policy `--het auto|keep|remove`
  (default auto: retain residues near a parametrized metal or listed in
  `--keep-residues`, e.g. UDP/UDP-Gal; drop the rest), with every decision
  printed and fed into the coordination pre-flight report. The legacy
  `--keep-waters` / `--remove-het` remain as aliases.

### Tests

- New: `tests/energy_accounting_test.cpp` (final-score identities),
  `tests/test_final_score_metal.py` (binary-level: the affinity with metals
  ON must differ from OFF and the metal component must be reported),
  `tests/test_metal_profile.py` (profile load/match/validation + profile
  export). Extended: `tests/metal_gradient_test.cpp` now covers short (1.5 A)
  and long (4.5 A) distances, over-coordination (5 donors around CN-4 Zn),
  the complete rigid sphere (rigid x movable angle gradients) and the
  square-planar geometry branch. `tests/test_cn_detection.py` updated for the
  chemically complete donor counts (1s63: 4 donors incl. the His N_P fix) and
  the new report format. All 9 gradient checks and all identity checks pass.

## Vina-Ion-Metal 1.0.0 (2026-10-21)

Corrected and completed successor of VinaMetal 1.0.0. Incorporates the fixes
for the 16 problems of the October 2026 technical audit plus additional
defects found during this revision. Based on AutoDock Vina 1.2.7.

### Critical fixes (P1)

- **Grid over-exclusion bug (audit #1).** `cache.cpp` excluded from the
  donor-type affinity maps every atom whose element mapped to the generic
  metal element (`EL_TYPE_Met`) — not only the parametrized ions. Receptors
  containing unparametrized metals (Na⁺, K⁺, Co, Cd, Hg, …) silently lost the
  standard Vina interaction between that metal and every ligand donor,
  breaking the byte-identical promise. Now only parametrized ions are excluded
  (`metal_scoring::is_metal_ion`); unparametrized metals keep the exact stock
  Vina 1.2.7 map treatment. New regression test
  `tests/test_unparametrized_metal.py` guards this behavior in CTest.
- **Scoring weights (audit #9).** The placeholder defaults (1.0, 1.0, 1.0)
  are replaced by provisional literature-informed heuristics: vdw 1.2,
  cn 0.5, geom 1.0 (rationale in `docs/USAGE.md`). A runtime notice is printed
  whenever coordination scoring is active. The full calibration benchmark
  remains pending and is documented in `LIMITATIONS.md` (unchanged
  recommendation: calibrate before virtual screening).

### Usability fixes (P2)

- **Dead option `--metal_cn_strict` implemented (audit #2).** The CN penalty
  now has two regimes: *lenient* (default) penalizes only over-coordination
  through a C-infinity softplus hinge — an incomplete ligand shell is not
  punished — and *strict* (`--metal_cn_strict`) penalizes any deviation from
  the target with the pure quadratic. Gradients implemented and covered by a
  new strict-mode gradient check. NOTE: VinaMetal 1.0.0 always behaved as
  strict (the flag was dead), so re-docking results may shift.
- **Cu²⁺/Ni²⁺ preparation path (audit #5).** `scripts/prepare_receptor.py` is
  now a self-contained pipeline that types parametrized ions directly into the
  PDBQT — including Cu/Ni, which Meeko cannot emit. Meeko (when installed)
  handles the protein part; the typed metal records are appended.
- **Receptor preparation robustness (audit #11).** The new pipeline resolves
  alternate locations, checks chain integrity (numbering gaps, missing
  backbone atoms), handles multi-model files, removes waters/HETATM on
  request, disambiguates metal records (CA ion vs alpha carbon) by residue
  identity, and prints a coordination pre-flight report. A dependency-free
  `--backend simple` converter (united-atom amino-acid templates) is included
  for the vina/vinardo scoring functions.
- **Occupancy detection hardened (audit #10).** Besides the typed donor count
  used for the CN target, a typing-independent geometric count of N/O/S atoms
  inside the coordination cutoff is computed; divergences are reported as
  preparation-quality diagnostics (both by the runtime
  `report_cn_targets()` and by the preparation script).
- **`--metal_oxidation` strict validation (audit #6).** Non-numeric values
  (`Fe=abc`) are hard errors instead of silently selecting the +2 entry;
  unknown elements and out-of-range states are rejected.
- **Oxidation-state fallback warning (audit #7).** When a declared state has
  no parametrized entry (e.g. `Fe=4`), a warning listing the valid states is
  printed at receptor load time.

### Project polish (P3)

- **Branding (audit #4).** Version string, issue-tracker URL and citation
  banner are Vina-Ion-Metal (`Vina-Ion-Metal v1.0.0 (based on AutoDock Vina
  1.2.7)`); log prefixes updated accordingly.
- **Dead variable `dE_dcos` removed (audit #3).**
- **Orphan `data/AD4Zn.dat` removed (audit #8).** It was a mislabeled copy of
  `AD4.1_bound.dat`, not the real AD4Zn parameter set; TODOs now point to the
  upstream AutoDock repository.
- **Portable binaries (audit #12).** `Boost_USE_STATIC_LIBS` is ON by default
  for source builds, with a graceful fallback (warning + dynamic linking)
  when static libraries are unavailable.
- **Regression test in CTest (audit #13).** `test_regression_no_metal.sh` is
  registered in CTest, locates the reference Vina 1.2.7 binary through
  `VINA_REFERENCE_BIN` (or skips with an explanatory message when absent),
  and the CI downloads the official reference binary so the byte-identical
  check runs on every push.
- **CI workflow fixed and hardened (audit #14 + extra finding).** The
  VinaMetal workflow contained a corrupted trigger (`branches: ain]`) that
  silently disabled CI on push/PR — fixed to `branches: [main]`. The Linux
  x86-64 scope is kept (intentional for v1.0); artifacts renamed to
  Vina-Ion-Metal.
- **AutoDock4Zn citation corrected (audit #17, extra finding).** The README
  cited *J. Chem. Inf. Model.* **2014**, 54, 1931–1941; the correct article is
  54(8), 2371–2379 (DOI 10.1021/ci500209e), with authors
  Santos-Martins, Forli, Ramos & Olson.
- **Recommended protocol documented (audits #15/#16).** `docs/USAGE.md` now
  spells out the multi-seed (≥3 seeds, exhaustiveness ≥16) and
  symmetry-aware-RMSD (RDKit `GetBestRMS`) protocol, plus PAINS counter-screen
  guidance for metal-chelating chemotypes.

### Documentation

- Bilingual README (English + `README.es.md`), updated `docs/USAGE.md`,
  `docs/LIMITATIONS.md`, `NOTICE` (attribution chain), `CITATION.cff`,
  `.zenodo.json` and packaging metadata for the Vina-Ion-Metal identity.

### Compatibility

- Receptors and ligands prepared for VinaMetal 1.0.0 work unchanged.
- Scoring without parametrized metals remains byte-identical to AutoDock
  Vina 1.2.7 (`--local_only` regression, CI-enforced).
- Scoring **with** parametrized metals changes with respect to VinaMetal
  1.0.0 (lenient CN default + heuristic weights + slightly stronger vdW
  term); re-run your experiments when comparing versions.

---

## VinaMetal 1.0.0 (2026-10-19)

Initial release. Fork of AutoDock Vina 1.2.7 with native metal coordination
scoring (AD4 12-6 metal pair potential, CN penalty, bounded geometry bonus,
analytic gradients) and automatic receptor occupancy detection. See
https://github.com/cristhianyaranganana-arch/VinaMetal and the October 2026
technical audit for the 16 issues corrected in Vina-Ion-Metal 1.0.0.
