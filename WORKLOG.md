# WORKLOG.md — Registro de trabajo (Vina-ion Mn)

## 2026-11-27 (sesión F0: auditoría técnica, sin cambios de código)

**Objetivo de la sesión:** auditoría focalizada de Vina-Ion-Metal 1.1.0
(especificación §11) antes de la migración a Vina-ion Mn. Verificación
independiente del defecto crítico reportado (cancelación de la energía metálica
en `Vina::score()`) y de los problemas heredados. NINGUNA modificación de
código en esta sesión (regla: diagnóstico primero, aprobación después).

### Archivos leídos (rutas relativas a la raíz del proyecto)

- `src/lib/vina.cpp` (score/show_score/global_search/optimize/vina_remarks/
  write_interaction_profile/metal_ligand_contribution, líneas 725–1294),
  `src/lib/cache.cpp` (eval/eval_intra/eval_deriv/populate),
  `src/lib/non_cache.cpp` (eval/eval_intra/eval_deriv),
  `src/lib/model.cpp` (evali/evalo/eval_inter/eval_deriv/eval_intramolecular,
  líneas 820–930), `src/lib/metal_scoring.cpp` (completo),
  `src/lib/metal_scoring.h` (completo), `src/lib/metal_parameters.cpp`
  (completo), `src/lib/potentials.h` (completo), `src/lib/
  interaction_profile.cpp` (completo), `src/main/main.cpp` (opciones metal),
  `data/metal_profiles/glft2.json`, `data/metal_profiles/b4galt1.json`,
  `docs/ENERGY_ACCOUNTING.md`, `docs/LIMITATIONS.md`, `CHANGELOG.md`
  (v1.1.0), `tests/energy_accounting_test.cpp`,
  `tests/test_regression_no_metal.sh`, `scripts/prepare_receptor.py`
  (política de aguas/HETATM), `scripts/run_all_tests.sh`,
  `scripts/build_sandbox.sh`.

### Verificación matemática del defecto crítico (P0 de v1.1.0)

Trazado completo de la contabilidad en `Vina::score(intramolecular_energy)`:

```
all_grids  = eval(m)            = G      + Metal(ALL)      [G: términos convencionales lig+flex vs receptor rígido]
flex_grids = eval_intra(m)      = G_flex + Metal(FLEX)     [FLEX = donadores flex, sin ligando]
lig_grids  = all_grids − flex_grids = (G − G_flex) + [Metal(ALL) − Metal(FLEX)]
inter      = lig_grids + inter_pairs
intra      = flex_grids + intra_pairs + lig_intra
unbound    = eval_intramolecular = lig_intra + G_flex + other_pairs + Metal(FLEX)   [via ig.eval_intra]
total      = inter + intra − unbound + torsion
           → metal incluido = Metal(ALL) − Metal(FLEX)   (exactamente una vez, en "Ligand - Receptor")
```

- Término (a) pares: aditivo por donador → la resta es exacta.
- Término (b) CN: `Metal(FLEX)` evalúa el sitio SIN ligando (cuenta rígidos
  exactos + flex sigmoidal) → la resta es ΔE de coordinación del ligando.
- Término (c) geometría: `Metal(FLEX)` evalúa ángulos flex×flex y
  flex×rígidos, sin ligando → la resta son exactamente los ángulos que
  involucran al ligando.
- `eval_intra` (cache.cpp:139 y non_cache.cpp:253) usa el subconjunto
  `FLEX_DONORS` → CONFIRMADO: el defecto de cancelación descrito por el
  usuario está CORREGIDO en 1.1.0, y el hueco de la referencia no-ligada está
  cubierto (Metal(FLEX) entra en intra y en unbound y se cancela).

### Estado de los 8 problemas heredados de la auditoría de 1.0

1. Coordenadas de centros metálicos en informes multi-sitio → **SIGUE
   PRESENTE (D1)**, demostrado con receptor 4FIY (Mn cadenas A y B): el perfil
   JSON del sitio 2 repite la posición del sitio 1 y reporta distancias de
   62–64 Å (`download/evidencias/perfil_interacciones_4FIY_redock.json`).
2. Componentes sin ponderar vs ponderados → **SIGUE PRESENTE en nueva forma
   (D2)**: `metal_breakdown` evalúa por término con peso 1.0; `show_score` y
   `vina_remarks` imprimen la suma SIN ponderar como "incluida"; la energía
   realmente incluida usa 1.2/0.5/1.0. Demostrado: −0.429 impreso vs −0.502
   incluido (pose cristal UDP/4FIY, Δ = 0.073 kcal/mol).
3. Contactos cercanos al metal clasificados como coordinación → PARCIAL: el
   CSV etiqueta `metal_coordination` a cualquier par donador-metal dentro del
   radio de escaneo (5 Å) sin distinción de niveles (falta taxonomía §7E).
4. Puentes de H por tipos atómicos sin geometría → PARCIAL (familia por tipos
   XS, etiquetado honesto como "family attribution", sin validación angular).
5. Geometría 3D global → PARCIAL: esfera completa y ángulos rígido×móvil en
   1.1, pero sigue siendo criterio por pares; sin métrica de desviación global
   (D7).
6. Parametrización Mn²⁺ → CORREGIDO a nivel ion (AD4.1_bound.dat línea 107 +
   Harding 2001: d_N 2.20 / d_O 2.15 / d_S 2.45, CN 6 octaédrico, corte 3.1);
   los PESOS (1.2/0.5/1.0) siguen siendo heurísticos (declarado).
7. Tratamiento de tipos de donadores → CORREGIDO para el receptor rígido
   (química por registro; His ND1/NE2 aunque N_P); los donadores del LIGANDO
   siguen gruesos (D5, LIMITATIONS #9).
8. Comportamiento sin interacción metálica → VERIFICADO: modo LENIENT por
   defecto no penaliza la no-coordinación; contribución ~0 con ligando lejano
   (−0.011 kcal/mol en el ejemplo GlfT2); el modo `--metal_cn_strict` SÍ
   penaliza (opt-in, documentado — revisar política en F5).

Prueba de regresión sin metal: presente y registrada en CTest; con el binario
de referencia 1.2.7 se EJECUTA de verdad → BYTE_IDENTICAL.

### Defectos nuevos verificados esta sesión (no en la lista heredada)

- D3: discontinuidad al cruzar `cn_cutoff` (sigmoide 0.18 justo en el corte;
  reconocido en LIMITATIONS #6).
- D4: derivada del potencial de par sin el límite (`min(e,1e5)` solo en la
  energía) → energía/gradiente inconsistentes para r ≲ 0.8 Å.
- D6 (caso borde): con `ligand_cn_target` explícito, los donadores FLEX
  cuentan contra el objetivo del ligando en `cn_dev`.
- Multiplicación de constantes: `metal_cn_sigma`/r_mid duplicados en
  `interaction_profile.cpp` (valores mágicos 0.15/1.5 fuera de metal_scoring).

### Compilación y pruebas (reales, ejecutadas esta sesión)

- `rm -rf build_sandbox/obj vina vina_split && bash scripts/build_sandbox.sh`
  → **BUILD OK** (22 objetos + main + split, sin errores).
- `bash scripts/run_all_tests.sh` → **7/7 PASS**:
  energy_accounting_test, metal_gradient_test, final_score_metal,
  unparametrized_metal, cn_detection, metal_profile, regression_no_metal.
- Descarga del binario oficial **AutoDock Vina 1.2.7** (forlilab/
  AutoDock-Vina, asset vina_1.2.7_linux_x86_64) → persistido en
  `work/reference_bins/vina_1.2.7`.
- `bash tests/test_regression_no_metal.sh build_sandbox/vina <ref>` →
  **RESULT: BYTE_IDENTICAL** (Energía −13.170 en ambos).
- Demostración binaria de inclusión metálica (score_only sobre pose cristal
  UDP en 4FIY): afinidad −7.476; "Metal coordination" impreso −0.429 mientras
  el valor incluido (ponderado) es −0.502 → evidencia de D2.

### Entregables de la sesión

- `AGENTS.md` (nuevo), `PLANS.md` (nuevo), `WORKLOG.md` (este archivo) en la
  raíz del proyecto.
- Informe de diagnóstico + plan de migración:
  `download/DIAGNOSTICO_Vina-ion-Mn_F0.pdf` (11 páginas: portada, índice y
  10 secciones; QA del PDF aprobado, fuentes embebidas, sin páginas en
  blanco).
- Sin cambios de código (fase de auditoría; implementación bloqueada hasta
  aprobación — especificación §11).

### Problemas pendientes

- Aprobación del usuario para iniciar F1 (ver PLANS.md).
- Todos los defectos D1–D7 documentados arriba (orden de ataque: F1→F7).

---

## 2026-11-28 (sesión F1: corrección D1, atribución multi-sitio)

**Objetivo:** ejecutar F1 de PLANS.md — corregir el defecto D1 (el perfil de
interacciones asigna a todos los sitios las coordenadas del primer ion
parametrizado). Aprobación del usuario: "Continua".

### Cambios de código (mínimos; SOLO reporte, ninguna ruta de puntuación)

1. `src/lib/metal_scoring.h` — `site_info` incorpora `sz metal_grid_index`
   (índice en `model.grid_atoms` del ion de ese sitio).
2. `src/lib/metal_scoring.cpp` (`build_cache`) — rellena
   `site.metal_grid_index = i` al construir cada sitio (la caché ya iteraba
   por ion correcto; solo faltaba exponer el índice).
3. `src/lib/interaction_profile.cpp` (`write_interaction_profile`) — elimina
   el bucle "primer ion encontrado" (líneas 166–173 de la v1.1.0) y usa
   `m_model.grid_atoms[site.metal_grid_index]` por sitio.

### Pruebas reales ejecutadas

- **Compilación limpia desde cero** (rm -rf obj + build_sandbox.sh) → BUILD OK.
- **Validación inversa:** revertida la corrección temporalmente → la nueva
  prueba FALLA en las firmas D1 (coordenadas del sitio B, posiciones no
  distintas); restaurada → PASA. La prueba detecta el defecto.
- **Suite completa 8/8 PASS** (nueva `multi_site_profile` registrada en
  `run_all_tests.sh` como test 7): energy_accounting, metal_gradient,
  final_score_metal, unparametrized_metal, cn_detection, metal_profile,
  multi_site_profile, regression_no_metal → **BYTE_IDENTICAL** vs el binario
  oficial Vina 1.2.7.
- **Caso real 4FIY (dos Mn, cadenas A/B), score_only con pose cristal UDP:**
  - Afinidad −7.476 kcal/mol, idéntica a la registrada en F0 (la corrección
    no altera ninguna energía).
  - Sitio 1 (A): posición (142.138, 37.032, 51.248) = registro PDBQT exacto;
    donadores ASP256/ASP258/HIS396 a 1.89–2.90 Å; O1A/O1B del ligando a
    2.89/2.79 Å.
  - Sitio 2 (B): posición (81.166, 38.686, 33.009) = registro PDBQT exacto
    (antes: posición del sitio 1); donadores ASP256/ASP258/HIS396 (cadena B)
    a 2.24–2.74 Å (**antes 62–64 Å**); sin donadores móviles (antes: O1B del
    ligando espurio).
  - Evidencias: `download/evidencias/perfil_4FIY_posF1.json` (correcto) vs
    `perfil_interacciones_4FIY_redock.json` (F0, defecto demostrado).
- **Nueva fixture automatizada** `tests/data/multi_site_*.pdbqt`
  (generador versionado `tests/gen_multi_site_fixture.py`): dos Mn²⁺ a 40 Å,
  cadenas A/B, esferas distintas (Asp20 bidentado + His21 / Asp120 + His121),
  ligando rígido con un único O donador a 2.6 Å del sitio A.

### Prueba nueva: `tests/test_multi_site_profile.py`

Aserciones (todas PASAN): 2 sitios; cada posición coincide EXACTAMENTE
(<1e-6) con el registro MN correspondiente del PDBQT de entrada (comparación
independiente del orden); posiciones por pares distintas; donadores rígidos
de cada sitio en su cadena y a <3.0 Å; donador de ligando solo en el sitio A
(2.6 Å); sitio B sin donadores móviles; iones Mn2+.

### Estado de la fase

F1 COMPLETADA. Quedan D2 (contabilidad ponderada/no ponderada) → F2, D3/D4
(continuidad y consistencia energía/gradiente) → F3, D5 (química de donadores
del ligando) → F4, taxonomía 7 niveles + D7 → F5, calibración → F6, validación
A–G → F7.

---

## 2026-11-28 (sesión F2: corrección D2, coherencia ponderado/sin ponderar)

**Objetivo:** ejecutar F2 de PLANS.md — corregir el defecto D2: los
componentes metálicos reportados no suman la energía incluida (impreso
−0.429 sin ponderar vs incluido −0.503 ponderado en 4FIY). Aprobación del
usuario: "CONTINUA F2".

### Cambios de código (mínimos; SOLO reporte, ninguna ruta de puntuación)

1. `src/lib/vina.cpp` (`show_score`): la cabecera "Metal coordination" ahora
   imprime la suma PONDERADA (== incluida); línea de componentes ponderados
   (suma == cabecera); línea informativa sin ponderar; línea de pesos activos.
2. `src/lib/vina.cpp` (`vina_remarks`): `REMARK VIM METAL` imprime los
   componentes PONDERADOS (suma == e_metal) + nueva línea
   `REMARK VIM METAL WEIGHTS` con los pesos activos.
3. `src/lib/interaction_profile.cpp` (nodo `energies`): términos ponderados
   cuya suma == total == `metal_ligand_contribution()` (coherente con el nodo
   pose); sub-nodo `unweighted` informativo; bloque `weights`.
4. `src/lib/metal_scoring.h`: contrato de `eval_breakdown` documentado
   (devuelve términos SIN ponderar; el llamador aplica los pesos activos
   para la contribución incluida).
5. `docs/ENERGY_ACCOUNTING.md`: nueva sección 8 (ponderado vs sin ponderar).

### Pruebas reales ejecutadas

- **Compilación limpia desde cero** (rm -rf obj + build_sandbox.sh) → BUILD OK.
- **Caso 4FIY (pose cristal UDP, score_only):** cabecera "Metal
  coordination" −0.503 == suma de componentes ponderados
  (−0.441+0.000−0.062) == incluido (antes: −0.429 impreso ≠ incluido);
  sin ponderar informativo −0.367/0.000/−0.062; pesos 1.200/0.500/1.000.
  Afinidad −7.476 SIN CAMBIO (corrección de solo reporte).
  Evidencia: `download/evidencias/perfil_4FIY_posF2.json` (nodo energies:
  suma ponderada == total a 1e-17; total == pose.metal_ligand_contribution).
- **REMARK VIM METAL (docking corto 4FIY, seed 42):** componentes ponderados
  suman exactamente el total (−0.368+0.000−0.117 == −0.485);
  `REMARK VIM METAL WEIGHTS: vdw 1.200 cn 0.500 geom 1.000`.
- **Test extendido `tests/test_final_score_metal.py`** — comprobaciones nuevas
  (5)–(8), 15/15 ok:
  (5) suma ponderada == cabecera; pesos por defecto 1.2/0.5/1.0;
  (6) con `--weight_metal_*` 2.0/0.25/0.75: pesos reportados siguen la CLI,
  ponderado == peso × sin ponderar, sin ponderar INVARIANTES (drift 0.0e+00),
  suma ponderada == cabecera;
  (7) REMARK: componentes ponderados suman el total; WEIGHTS == defecto;
  (8) JSON: términos ponderados suman el total (1e-9), total ==
  pose.metal_ligand_contribution (1e-9), sub-nodo unweighted autoconsistente,
  bloque weights correcto.
- **Validación inversa:** revertido el bloque show_score al comportamiento
  pre-D2 (impresión sin ponderar) → el test FALLA en (5)/(6)
  ("incomplete metal report block" / cabecera sin ponderar); restaurado →
  PASS. La prueba detecta el defecto.
- **Suite completa 8/8 PASS** + regresión **BYTE_IDENTICAL** vs binario
  oficial Vina 1.2.7.

### Estado de la fase

F2 COMPLETADA. Quedan D3/D4 (continuidad y consistencia energía/gradiente)
→ F3, D5 (química de donadores del ligando) → F4, taxonomía 7 niveles + D7
→ F5, calibración → F6, validación A–G → F7.

---

## 2026-11-28 (sesión F2-bis: re-verificación completa y materialización v1.1.2)

**Objetivo:** re-ejecutar desde cero TODOS los criterios de aceptación de F2
(instrucción del usuario: no declarar la fase completada hasta ejecutar y
documentar satisfactoriamente cada criterio) y materializar la versión
correspondiente. Ningún cambio en la lógica de reporte (el código F2 de la
sesión anterior se verificó tal cual); solo se materializó la versión.

### Verificación de la divergencia D2 en el código (leída y confirmada)

- `eval()` aplica los pesos activos por término (`m_w_vdw * e`, `m_w_cn`,
  `m_w_geom`): la energía incluida en `lig_grids = all_grids - flex_grids`
  es `metal(ALL) - metal(FLEX)` CON pesos.
- `eval_breakdown()` evalúa cada término con peso unitario (sin ponderar),
  para AMBOS subconjuntos: `e_ligand(t) = e_t(ALL) - e_t(FLEX)`.
- Como `eval` es LINEAL en los tres pesos (los términos no se acoplan), la
  identidad `Σ_t w_t·(e_t(ALL) − e_t(FLEX)) == eval_w(ALL) − eval_w(FLEX)
  == contribución incluida` es EXACTA (verificada numéricamente a 1e-17).
- Las copias temporales de `eval_breakdown` comparten `m_params` (puntero)
  → los perfiles de sitio (`--metal_profile`) se conservan; sin pérdida.

### Criterios de aceptación re-ejecutados (todos con el código final)

1. **Recompilación limpia desde cero** (rm -rf obj + binarios + tests)
   → BUILD OK.
2. **Suite completa 8/8 PASS** + regresión **BYTE_IDENTICAL** vs binario
   oficial Vina 1.2.7 (`VINA_REFERENCE_BIN=work/reference_bins/vina_1.2.7`).
3. **Test de aceptación F2** (`tests/test_final_score_metal.py`): 15/15 ok
   (comprobaciones (1)–(8), incluidas (5)–(8) de D2: suma ponderada ==
   cabecera/total en las tres capas; pesos siguen la CLI; sin ponderar
   invariantes ante cambios de pesos, drift 0.0e+00).
4. **Validación inversa re-ejecutada:** show_score revertido temporalmente
   al comportamiento pre-D2 (cabecera sin ponderar) → el test FALLA en (6)
   "weighted != weight x unweighted" (cabecera −0.617 ≠ incluido −0.700);
   restaurado + recompilación limpia → PASS. El test detecta el defecto.
5. **4FIY pose cristal** (score_only, box 24 Å centro 142.5/32.2/48.5):
   cabecera "Metal coordination" **−0.503 == Σ ponderados (−0.441+0.000−0.062)
   == incluido** (antes: −0.429 impreso ≠ incluido); sin ponderar informativo
   −0.367/0.000/−0.062; pesos 1.200/0.500/1.000; afinidad **−7.476 SIN
   CAMBIO**. JSON: Σ ponderados == total == pose.metal_ligand_contribution
   = −0.50283137042624348 (exacto, delta 0).
6. **REMARK (docking corto 4FIY, seed 42, exhaustiveness 2):**
   `REMARK VIM METAL: −0.486  pair_vdw −0.387  cn 0.000  geom −0.098` (Σ ==
   total en los valores subyacentes; −0.001 en la suma impresa es redondeo
   de 3 decimales por valor, cubierto por la tolerancia 0.0021 del test) +
   `REMARK VIM METAL WEIGHTS: vdw 1.200 cn 0.500 geom 1.000`. La sesión
   anterior registró −0.368/0.000/−0.117 == −0.485 con su propio box: la
   pose depende del box; el invariante Σ ponderados == total se cumple en
   todos los casos (probado con boxes 20/22/24).
7. **Evidencia del defecto pre-F2 conservada** (formato antiguo, session F0):
   `docking_GlfT2_poses_con_REMARK_METAL.pdbqt` aún muestra el síntoma D2:
   componentes sin ponderar −0.467+0.000−0.123 = −0.590 ≠ total incluido
   −0.683 en el mismo REMARK.

### Cambio de materialización de versión (solo cadena VERSION)

- `scripts/build_sandbox.sh` y `CMakeLists.txt`: VERSION "v1.1.0" →
  **"v1.1.2"** (el banner del binario ahora dice
  `Vina-Ion-Metal v1.1.2 (based on AutoDock Vina 1.2.7)`). Corrección de
  un descuido heredado: ni 1.1.1 ni 1.1.2 habían subido la cadena pese a
  estar en CHANGELOG. La regresión byte-identical no se afecta (compara
  los PDBQT de salida, no los banners). Reconstrucción limpia + suite
  8/8 + BYTE_IDENTICAL re-ejecutadas TRAS el bump.

### Limitaciones restantes (documentadas, fuera del alcance de F2)

- El nodo `energies` del perfil se adjunta bajo CADA sitio con los valores
  GLOBALES del ligando (no por sitio): estructura pre-existente de 1.1.0
  (verificada idéntica en las evidencias F0/F1/F2); la atribución por sitio
  individual sería un cambio separado (candidato a tratar en F5/perfil v2).
  El campo `attribution` del nodo declara la semántica global.
- Los valores impresos (cabecera, componentes, REMARK) usan 3 decimales:
  la suma de los valores IMPRESOS puede desviar hasta ~0.002 del total
  impreso (redondeo); los valores subyacentes suman exacto. Tolerancia
  del test: 0.0021.
- Los pesos (1.2/0.5/1.0) siguen siendo heurísticos provisionales (F6).

### Entregables de la sesión

- Binario v1.1.2 reconstruido y verificado; log consolidado:
  `download/evidencias/verificacion_F2_final.log` (los 6 criterios);
  `download/evidencias/perfil_4FIY_posF2.{json,csv}` regenerados con el
  binario final; `download/evidencias/prueba_final_score_metal_F2.log`.
- `download/Vina-Ion-Metal-1.1.2-fuentes-F2-ponderado.zip` regenerado con
  las fuentes actuales (incluye el bump de versión y esta entrada).

### Estado de la fase

F2 COMPLETADA y RE-VERIFICADA (todos los criterios ejecutados y
documentados). Quedan D3/D4 → F3, D5 → F4, taxonomía 7 niveles + D7 → F5,
calibración → F6, validación A–G → F7.

---

## 2026-11-28 (sesión F3: corrección D3 + D4, continuidad y consistencia energía/gradiente)

**Objetivo:** ejecutar F3 de PLANS.md — eliminar la discontinuidad
energética al cruzar el corte de la esfera de coordinación (D3) y hacer la
derivada del potencial de par coherente con la energía limitada (D4).
Aprobación del usuario: "CONTINUA CON FASE 3".

### Diagnóstico (leído y confirmado en el código antes de tocar nada)

- **D3:** `eval()` recolecta los donadores móviles con el corte duro
  `r2 >= sqr(site.cn_cutoff)` y los pondera con la sigmoide
  `cn_sigmoid(r, r_mid)` con `r_mid = cutoff − 1.5σ` (σ=0.15): al cruzar el
  corte, el donador entra/sale del conjunto con peso s(corte) ≈ 0.182 →
  salto energético (CN: Δw·|dev|·s; geom: geom_w·s·Σs_j·f). Limitations #6
  lo reconocía como "kink 1.0 pre-existente".
- **D4:** `metal_pair_energy` devuelve `min(e, 1e5)` pero
  `metal_pair_energy_deriv` no aplica el límite → en r ≲ 0.8 Å la energía es
  plana en el tope mientras la derivada crece como (12·epsij/r)·(d0/r)^12.
- **Duplicación:** `interaction_profile.cpp` recodificaba las constantes
  (0.15 / 1.5σ) en dos bloques (smooth_weight y coordination_number).

### Cambios de código (mínimos; ver CHANGELOG 1.1.3)

1. `src/lib/metal_scoring.cpp`: nueva constante `metal_cn_edge_sigmas = 7.0`
   y funciones centralizadas `metal_cn_shell_r_mid(cn_cutoff)` /
   `metal_cn_shell_weight(cutoff, r)`; `eval()` usa
   `r_mid = metal_cn_shell_r_mid(site.cn_cutoff)`. σ (0.15) y las formas de
   la sigmoide y su derivada NO cambian (solo r_mid, como exige el plan).
   `metal_pair_energy_deriv` ahora devuelve 0 en el régimen limitado
   (e >= cap): derivada del potencial limitado, convención de tabla AD4.
2. `src/lib/metal_scoring.h`: declara `metal_pair_energy/_deriv` (verificación
   directa D4) y las funciones centralizadas del shell (contrato D3
   documentado).
3. `src/lib/interaction_profile.cpp`: los dos bloques con constantes mágicas
   usan ahora `metal_cn_shell_weight` (perfil == motor).
4. `tests/metal_gradient_test.cpp`: comprobaciones nuevas 9–12 + fixture de
   sobrecoordinación movida a 1.70 Å (documentado: con el sigmoide más
   estrecho los donadores a 2.05 Å cuentan ~0.34 y el hinge dejaba de
   activarse) + paso FD parametrizable (1e-3 para el chequeo del régimen
   limitado: el tope 1e5 domina el redondeo a pasos menores).
5. Cadena de versión materializada a v1.1.3 (build_sandbox.sh +
   CMakeLists.txt).

### Elección del margen verificada numéricamente (no asumida de la fórmula)

- Margen 7σ ⇒ s(cn_cutoff) = 9.11e-4 ≤ ~1e-3 (especificación de F3).
- Salto medido en el fixture de aceptación (Mn octaédrico + donador a
  3.099/3.101 Å, pesos por defecto 1.2/0.5/1.0): **5.1e-4 kcal/mol** <
  1e-3 ✓. Con el margen del plan a 6σ (s=2.5e-3) el salto sería ~2.8e-3 —
  se descartó por violar el criterio de aceptación medido.
- Inversa (margen 1.5σ, código pre-F3): s(3.1)=0.182, salto medido
  **2.64e-2 kcal/mol** → el chequeo FALLA ✓ (el test detecta D3).

### Pruebas reales ejecutadas

- **Recompilación limpia desde cero** (rm -rf obj + binarios) → BUILD OK;
  banner `Vina-Ion-Metal v1.1.3`.
- **Suite completa 8/8 PASS** + regresión **BYTE_IDENTICAL** vs binario
  oficial Vina 1.2.7.
- **metal_gradient_test (12 chequeos):** 1, 1b, 2–8 existentes PASS (los
  gradientes son invariantes en forma a r_mid); 9) continuidad del corte
  PASS (5.1e-4); 10) consistencia de gradiente a ambos lados del corte
  (3.099/3.101 Å) PASS; 11) D4 directo: r=0.6 (E=1e5 tope, derivada 0 ==
  FD 0, rel.err 0 EXACTO), r=0.85 (derivada −180412.0 vs FD −180411.9918,
  rel.err 8.3e-11), r=2.05=d0 (0 == 0) PASS; 12) D4 integración por la
  ruta completa del modelo (0.6 Å, paso FD 1e-3) PASS.
- **Validación inversa D3:** margen revertido a 1.5σ → el chequeo 9 FALLA
  (salto 2.64e-2); además el chequeo 12 falla marginalmente por ruido de FD
  (señal ~9e-8 bajo el margen antiguo por la saturación de la sigmoide —
  incidental, documentado); restaurado → PASS.
- **Validación inversa D4:** derivada revertida a la forma sin límite →
  r=0.6: analítica −1.68e7 vs FD 0 → rel.err 1 → chequeos 11 y 12 FALLAN;
  restaurado → PASS.
- **Caso real 4FIY (pose cristal UDP, score_only):** afinidad
  **−7.476 → −7.414 kcal/mol**; metal −0.503 → **−0.441** (vdW par
  INVARIANTE −0.4407: no depende de la sigmoide; geom −0.062 → −0.001;
  CN ~0 en ambos). **Cambio de escala esperado y documentado** (los donadores
  del ligando a 2.79/2.89 Å ahora cuentan 0.007/0.004 en vez de 0.63/0.50):
  recalibración pendiente de F6. Coherencia F2 PRESERVADA exactamente:
  Σ ponderados == total == pose.metal_ligand_contribution == −0.44133479313446611
  (delta < 1e-12); el nodo `coordination_number.movable_smooth` del perfil
  usa ya la función centralizada (0.0110, consistente con el motor).
  Evidencia: `download/evidencias/perfil_4FIY_posF3.{json,csv}`.

### Limitaciones restantes (documentadas)

- El modo STRICT (opt-in) conserva un salto residual en el corte ∝
  2·w_cn·|dev|·s(cutoff) (≤ ~3e-3 kcal/mol para |dev| grande): política
  opcional, no es la ruta por defecto (LIMITATIONS #6).
- La escala de los términos CN/geom cambia con el sigmoide más estrecho
  (s(d0) ≈ 0.34 para Mn–O a 2.15 Å): F6 debe recalibrar pesos y
  `geom_bonus_max`.
- El kink C0 en el cruce del tope del potencial de par (e == cap) es la
  convención de tabla AD4, documentada.

### Entregables de la sesión

- `download/Vina-Ion-Metal-1.1.3-fuentes-F3-continuidad.zip`;
  evidencias `download/evidencias/perfil_4FIY_posF3.{json,csv}` y
  `download/evidencias/verificacion_F3_final.log`.
- CHANGELOG 1.1.3, nueva sección 9 de docs/ENERGY_ACCOUNTING.md,
  LIMITATIONS #6 actualizado.

### Estado de la fase

F3 COMPLETADA. Quedan D5 (química de donadores del ligando) → F4,
taxonomía 7 niveles + D7 → F5, calibración (incluida la re-escala CN/geom
introducida aquí) → F6, validación A–G → F7.

---

## 2026-11-28 (sesión F4: corrección D5, química de donadores del ligando)

**Objetivo:** ejecutar F4 de PLANS.md — corregir el defecto D5: los donadores
del LIGANDO se clasifican solo por elemento/conectividad, de modo que las
distancias de clase del perfil solo alcanzan a los donadores rígidos.
Aprobación del usuario: "CONTINUA FASE 4".

### Diagnóstico (leído y confirmado en el código antes de tocar nada)

- `build_cache` (metal_scoring.cpp, bloque de donadores móviles) clasificaba
  TODO donador móvil como: O unido a P → phosphate_O; O → other_O; N →
  other_N; S → thiol_S. Un acetato del ligando recibía d_O en lugar de
  d_carboxylate_O aunque el perfil lo fijara. Los donadores FLEX sufrían lo
  mismo (una Asp flexible → other_O, cuando la rígida es carboxylate_O).
- `interaction_profile.cpp` duplicaba esa lógica de fallback (líneas
  ~242–255) y podía discrepar de lo que el motor puntuaba (mismo antipatrón
  de duplicación que F3 encontró en la sigmoide del shell).
- Los registros de Meeko: `REMARK SMILES <smiles>` + `REMARK SMILES IDX
  <smi_idx_1based> <pdbqt_serial_1based> ...` (pares, envueltos a 79
  caracteres) + `REMARK H PARENT`. Formato decodificado contra Meeko 0.8.0
  REAL (instalado en el sandbox y ejecutado para generar las fixtures).

### Cambios de código (ver CHANGELOG 1.1.4)

1. **NUEVO módulo `src/lib/ligand_smiles.{h,cpp}`** (sin dependencias): parser
   de subconjunto SMILES → grafo pesado con órdenes de enlace (átomos orgánicos
   + aromáticos, bracket [nH]/[O-]/[C@@H], -,=,#,:,/,\, ramas, cierres de
   anillo (dígitos y %nn), componentes con '.'). Cualquier error de sintaxis
   invalida el grafo completo (nunca una clase química equivocada).
2. `src/lib/model.h`: el struct `ligand` incorpora `smiles`, `smiles_map`
   (índice por átomo del ligando → índice SMILES 1-based, -1 si no mapeado) y
   `smiles_mapped` (copiados enteros por `model::append` — multi-ligando OK).
3. `src/lib/parse_pdbqt.cpp`: `extract_ligand_smiles(c, L, n_atoms)` llamado
   al final de `postprocess_ligand`: recupera REMARK SMILES + IDX, resuelve
   los pares (serial→índice de átomo) a través del contexto del ligando,
   valida consistencia (pares duplicados/irresolubles → warning + fallback).
   NOTA: `ligand.begin/end` se fijan DESPUÉS (`model::initialize`→`set_range`),
   por eso el conteo de átomos se pasa explícito (fallo intermedio detectado y
   corregido durante la sesión: la captura no llegaba al modelo).
4. `src/lib/metal_scoring.{h,cpp}`: `classify_ligand_donor_graph` (química
   pura del grafo: P→phosphate; COO terminal→carboxylate (ambos O; ésteres y
   anhídridos excluidos por la condición de grado 1); =O sobre C/S→carbonyl;
   O terminal sobre C/N→hydroxyl; "O" aislado→water; N aromático en anillo
   de 5 con exactamente 2N+3C→imidazole; todo S→thiol_S) + validación por
   átomo (el elemento PDBQT debe coincidir con el símbolo SMILES; si no,
   warning + el grafo del ligando queda inactivo → fallback por elemento).
   Los donadores FLEX se clasifican por sus registros PDBQT reales
   (classify_metal_donor; Asp flexible OD1/OD2 = carboxylate_O). Fallback por
   elemento/conectividad conservado intacto. Cache: `donor_chem_sources` +
   `ligand_smiles_state`. Accesores públicos
   `movable_donor_class`/`movable_donor_chem_source`/`ligand_smiles_status`.
5. `src/lib/interaction_profile.cpp`: la clase de los donadores móviles sale
   del MOTOR (única fuente de verdad; eliminada la duplicación del fallback);
   nuevo campo `donor_class_source` por donador y nodo raíz `ligand_chemistry`
   (smiles, records_found, graph_active).
6. `donor_target_distance` SIN cambios (el mecanismo d_class ya existía):
   con la clasificación correcta, las distancias de clase alcanzan también a
   los donadores del ligando. El potencial de par no cambia.
7. Cadena de versión materializada a **v1.1.4** (build_sandbox.sh +
   CMakeLists.txt; ligand_smiles.cpp añadido a ambas builds).

### Pruebas reales ejecutadas (todas con el binario v1.1.4 final)

- **Compilación limpia desde cero** → BUILD OK; banner v1.1.4.
- **Nueva prueba `tests/test_donor_chemistry.py`** (30 aserciones, PASS) con
  fixtures generadas con **Meeko 0.8.0 real** (`tests/gen_donor_chemistry_fixture.py`
  versionado): acetato/fenol/fosfato de fenilo/imidazol con el donador a 2.0 Å
  de un Mn2+ del receptor fixture + variantes sin REMARK (fallback) + Asp
  flexible + perfil con d_clase ≠ d_O:
  (1) recuperación de los REMARK (nodo ligand_chemistry);
  (2) mapeo consistente (clases por átomo correctas; grafo activo);
  (3) clasificación del grafo: ambos O del COO = carboxylate_O, fenol =
  hydroxyl_O, los O del fosfato = phosphate_O, ambos N del imidazol =
  imidazole_N (el [nH] va tipado como N donante);
  (4) la energía de par usa la distancia de clase: reimplementación
  independiente del potencial 12-6 AD4 en el test, coincidencia < 1e-9
  (con perfil: d_clase; sin perfil: d_O; Δ entra en la afinidad una sola vez);
  (5) fallback sin REMARK: other_O por elemento, las d_clase NO afectan la
  energía (igualdad exacta con/sin perfil);
  (6) mapeo CORROMPIDO (serial de un C apuntando a un O del SMILES): warning
  en stderr + degradación al fallback (nunca una clase errónea);
  (7) Asp flexible: carboxylate_O con fuente flex_record y residuo ASP.
- **Validación inversa:** `ligand_smiles_state = 0` (grafo deshabilitado,
  comportamiento pre-D5) → el test FALLA en la primera aserción D5 ("SMILES
  graph active for the donor classification"); restaurado → PASS.
- **Suite completa 9/9 PASS** (donor_chemistry registrada como test 8) +
  regresión **BYTE_IDENTICAL** vs binario oficial Vina 1.2.7.
- **Caso real 4FIY (pose cristal UDP, score_only):** afinidad **−7.414 y
  metal −0.441, IDÉNTICAS a v1.1.3** (el UDP artesanal no lleva REMARK SMILES
  → fallback; O1A/O1B = phosphate_O por conectividad O-P como siempre; el
  perfil GlfT2 no fija distancias de clase). Coherencia F2 preservada
  (Σ ponderados == total == pose.metal_ligand_contribution, delta 0).
  Evidencias: `download/evidencias/perfil_4FIY_posF4.{json,csv}`.
- **Log consolidado:** `download/evidencias/verificacion_F4_final.log`
  (6 secciones: build, suite 9/9+BYTE_IDENTICAL, test completo, tabla de
  energías vs fórmula independiente con deltas ~1e-16, validación inversa,
  4FIY).

### Limitaciones restantes (documentadas, LIMITATIONS #9 actualizado)

- REMARK en forma Kekulé (aromáticos en mayúsculas) no reconocido como
  aromático → fallback (Meeko/RDKit siempre escribe minúsculas).
- N piridina-like en anillo de 6 → other_N; triazoles (3N) → other_N.
- Todo S comparte thiol_S (incluye tioéter tipo Met; convención del lado
  de residuos, d_S elemental igualmente).
- Las clases alimentan distancias d_class e informes; el potencial de par en
  sí no cambia. Ligando UDP de 4FIY artesanal sigue en el fallback hasta que
  se prepare con Meeko (F6/F7 pueden hacerlo).

### Entregables de la sesión

- `download/Vina-Ion-Metal-1.1.4-fuentes-F4-quimica-donadores.zip` (fuentes
  completas con el bump de versión y esta entrada);
  evidencias `perfil_4FIY_posF4.{json,csv}`,
  `verificacion_F4_final.log`, `prueba_donor_chemistry_F4.log`.
- CHANGELOG 1.1.4, nueva sección 10 de docs/ENERGY_ACCOUNTING.md,
  LIMITATIONS #9 actualizado.

### Estado de la fase

F4 COMPLETADA. Quedan taxonomía 7 niveles + D7 → F5, calibración → F6,
validación A–G → F7.

---

## 2026-11-28 (sesión F5: taxonomía de interacciones, métrica global D7 y política CN — D6 + D7)

**Objetivo:** ejecutar F5 de PLANS.md — corregir el defecto D6 (política de
coordinación y objetivo CN explícito del ligando) e introducir la métrica
global de geometría (D7) y la taxonomía de 7 niveles. Aprobación del
usuario: "CONTINUA FASE 5".

### Estado de partida verificado (antes de tocar nada)

- Entregables 1.1.3/1.1.4 presentes (`download/`), WORKLOG registra F3 y F4
  COMPLETADAS (suite 9/9 + BYTE_IDENTICAL). El sandbox había reciclado
  `build_sandbox/obj`: recompilación limpia v1.1.4 → BUILD OK; suite base
  9/9 PASS + BYTE_IDENTICAL antes de cualquier cambio.

### Diagnóstico (leído y confirmado en el código antes de tocar nada)

- **D6:** `metal_scoring::eval` término (b): con `site.ligand_cn_target >= 0`
  la desviación era `cn_movable − target`, donde cn_movable suma la sigmoide
  de TODOS los donadores móviles del shell (ligando + flexibles). En ALL, una
  Asp flexible dentro del shell contaba contra un objetivo definido para el
  ligando; en FLEX el objetivo del ligando se aplicaba SIN ligando (E_flex =
  penalty(cn_flex − target)), y E_lig era una diferencia de cuadrados, no la
  desviación del ligando. Además la semántica LENIENT/STRICT solo existía en
  el help del CLI (sin sección de docs ni prueba que la respaldara).
- **D7:** solo ángulos por pares (término (c) y nodo coordination_angles);
  nada caracterizaba la desviación de la esfera COMPLETA frente a la
  geometría ideal.
- **Taxonomía:** el perfil no distinguía proximidad/plausible/favorecida, no
  detectaba puentes de agua, no informaba segunda esfera, ni clasificaba la
  pose sin interacción metálica; sin campos classification/uncertainty/
  evidence.
- Perfiles del repo: NINGUNO fija `ligand_cn_target ≥ 0` (glft2 sin la
  clave; b4galt1 la fija a −1) → la corrección no altera ningún caso
  empaquetado.

### Cambios de código (ver CHANGELOG 1.1.5)

1. **`metal_scoring.cpp` término (b) — fix D6:** con objetivo explícito la
   desviación puntuada es SOLO la de los donadores del LIGANDO; la referencia
   FLEX omite el término por completo (skip_cn_term); el gradiente se restringe
   a los donadores del ligando en esa rama. Ruta automática (objetivo por
   ocupación del sitio) INTACTA.
2. **`metal_scoring.{h,cpp}` — métrica D7 (solo reporte):**
   `sphere_geometry_metric` + ideal vertices por geometría + Húngaro O(n³) +
   Jacobi 4×4 simétrico + Kabsch cuaterniónico (Horn) + semillas deterministas
   (identidad + ejes principales ×4) con alternación ≤ 8 rondas. Constante
   `metal_vdw_cutoff` movida a la cabecera (radio de exploración compartido
   motor/perfil).
3. **`metal_scoring.{h,cpp}` — accesores públicos para la taxonomía:**
   `cn_strict()`, `donor_target_distance_at`, `ion_epsii_at`,
   `pair_energy_at` (las MISMAS funciones que la energía; única fuente de
   verdad). `report_cn_targets`: línea adicional por sitio con objetivo
   explícito.
4. **`interaction_profile.cpp` — taxonomía de 7 niveles:** nodos por sitio
   `sphere_geometry` (D7), `ligand_metal_interactions` (niveles 1/2/3/7 con
   evidence geom/quím/energ + uncertainty con motivos), `water_bridges`
   (nivel 4, evidencia geométrica solamente), `second_sphere_residues`
   (nivel 5, deduplicado por residuo, ≤12), clasificación de sitio
   (classification/level/basis/uncertainty) y de raíz `pose_metal_classification`
   + `metal_cn_policy` (modo + semánticas + sitios con objetivo explícito).
   Jerarquía: favorecida(3) > plausible(2) > ambigua(7) > agua(4) >
   proximidad(1) > sin interacción(6). Umbral de distancia asimétrico
   [d0−0.5, d0+1.0] Å; orientación vs ángulos ideales con tolerancia 30°;
   radio de exploración 8 Å; puente de agua 3.5 Å; segunda esfera 6 Å —
   heurísticas de reporte documentadas (LIMITATIONS #17-#18).
5. Cadena de versión materializada a **v1.1.5** (build_sandbox.sh +
   CMakeLists.txt).

### Pruebas reales ejecutadas (todas con el binario v1.1.5 final)

- **Compilación limpia desde cero** → BUILD OK; banner v1.1.5.
- **Nueva prueba `tests/test_taxonomy_geometry.py`** (43 aserciones, PASS)
  sobre fixtures de `tests/gen_taxonomy_fixture.py` (versionado): niveles
  1/2/3/7 (carboxilato 2.15 Å → favorecida incertidumbre baja con evidencias
  geom/quím/energ completas; éter sin REMARK → plausible moderada; S a 1.5 Å
  → ambigua), puente de agua (sitio y pose water_mediated nivel 4), segunda
  esfera (MET340), pose sin interacción metálica (nivel 6), D7 (octaedro
  perfecto RMS 0.000; rotado 0.005° — invariancia rotacional; perturbado
  32.45°/máx 51.8°; sub-coordinada 2 emparejados/4 vacantes; sobre-coordinada
  6+1 extra), D6 (LENIENT no penaliza infracoordinación 1.34e-9 == forma
  cerrada; STRICT −3.955837333 == (s−6)²−36; objetivo explícito ==
  (sigmoid(2.15)−1)² = 0.436598979 EXACTO e IDÉNTICO con y sin --flex).
- **Validación inversa ×3:** (a) defecto D6 restaurado → la prueba falla
  ("explicit target (strict, no flex): cn = ... −0.563401021"); (b) métrica
  D7 deshabilitada → falla ("perfect octahedron: 6 donors matched..."); (c)
  taxonomía forzada a nivel 1 → falla ("one coordination_favored contact").
  Restaurado → PASS.
- **Suite completa 10/10 PASS** (taxonomy_geometry registrada como test 9,
  regresión pasa a ser la 10) + **BYTE_IDENTICAL** vs binario oficial
  Vina 1.2.7.
- **Caso real 4FIY (pose cristal UDP, score_only):** afinidad **−7.414 y
  metal −0.441, IDÉNTICAS a v1.1.4** (F5 no cambia ninguna energía de la
  ruta por defecto; glft2 no fija objetivo explícito y no hay flex). El
  perfil clasifica la pose **direct_coordination (nivel 3)**: O1A (2.889 Å)
  y O1B (2.788 Å) del UDP → **coordination_favored** (recupera la
  coordinación cristalográfica); el resto de donadores del ligando →
  proximidad; esfera del sitio A (4 donadores de proteína + 2 O del UDP):
  RMS angular 25.7° frente al octaedro ideal (Asp258 bidentado + ángulos de
  mordida — observación estructural honesta); sitio B (cadena B) →
  no_ligand_contact. `metal_cn_policy`: lenient, sin objetivos explícitos.
  Coherencia F2 preservada (Σ ponderados == total == contribución del
  ligando). Evidencias: `download/evidencias/perfil_4FIY_posF5.{json,csv}`.

### Limitaciones restantes (documentadas, LIMITATIONS #17-#18 nuevas)

- Umbrales de la taxonomía = heurísticas de reporte (ventana asimétrica,
  30°, 3.5 Å, 6 Å); incertidumbre ordinal, no probabilística.
- Métrica D7: cota superior local del óptimo global para esferas muy
  distorsionadas; un donador sin posición ideal puede inflar el RMS;
  <2 pares emparejados → indefinida; aguas cuentan como donadores de la
  esfera aunque el perfil las excluya del objetivo CN.
- La energía del término geométrico sigue siendo por pares (la métrica es
  solo reporte, por diseño del plan §7.4).

### Entregables de la sesión

- `download/Vina-Ion-Metal-1.1.5-fuentes-F5-taxonomia-geometria.zip` (fuentes
  completas con el bump de versión y esta entrada); evidencias
  `perfil_4FIY_posF5.{json,csv}`, `verificacion_F5_final.log`.
- CHANGELOG 1.1.5, sección 11 de docs/ENERGY_ACCOUNTING.md (política CN),
  LIMITATIONS #17-#18.

### Estado de la fase

F5 COMPLETADA. Quedan calibración de parámetros/pesos → F6 (con distancias
de clase de Harding por donador y aviso del estado de oxidación +2), y
validación integral A–G + campañas de redocking → F7.

Nota de empaquetado: al generar el zip 1.1.5 se detectó y corrigió una
inconsistencia residual del bump de F4 (`vina_split` seguía en v1.1.4 en
CMakeLists.txt); ambos objetivos compilan ahora como v1.1.5 (el binario
vina_split del sandbox ya llevaba v1.1.5 desde esta sesión).

---

## 2026-11-28 (corrección de cierre de F5: segunda esfera por residuo — hotfix 1.1.5.1)

**Objetivo:** corrección de CIERRE de F5 (no una fase nueva) tras la
revisión independiente del JSON 4FIY: el algoritmo de
`interaction_profile.cpp` podía clasificar como `second_sphere` un átomo
de un residuo que ya coordina al Mn²⁺ por otro átomo. Sin alterar
potenciales, energías, gradientes ni funcionalidades aprobadas.

### Defecto (confirmado en el JSON 4FIY v1.1.5 y en el código)

- Sitio A: ASP256 OD2 coordina a 1.891 Å y OD1 (3.486 Å) aparecía en
  segunda esfera (monodentado); ASP258 OD1/OD2 coordinan (bidentado) y el
  N del backbone (5.317 Å) aparecía en segunda esfera; HIS396 NE2 coordina
  a 2.490 Å y ND1 (4.210 Å) aparecía en segunda esfera. El mismo defecto
  en el sitio B (cadena B): 11 entradas globales, 6 incorrectas.
- Causa: el bloque `second_sphere_residues` filtraba por ÁTOMO
  (distancia ∈ (cn_cutoff, 6 Å], elemento N/O/S) sin comprobar si el
  residuo del átomo ya aporta un donador de primera esfera
  (`site.rigid_donors` / donadores flexibles dentro de `cn_cutoff`).

### Cambio de código (ver CHANGELOG 1.1.5.1)

1. `interaction_profile.cpp`: conjunto `first_sphere_res` con los
   residuos que tienen ≥1 donador de primera esfera en el sitio (donadores
   rígidos + cadenas laterales flexibles dentro del shell; el ligando no
   es residuo del receptor), clave resname+resnum+chain (cadenas en
   blanco → '-'). Las entradas de segunda esfera de esos residuos se
   excluyen ANTES del deduplicado y del tope de 12; la nota del nodo
   documenta la exclusión por construcción. Ruta de reporte solamente.
2. Bump de versión a **v1.1.5.1** (build_sandbox.sh + CMakeLists.txt,
   vina y vina_split).

### Pruebas reales ejecutadas (todas con el binario final v1.1.5.1)

- **Estado de partida** verificado antes de tocar nada: recompilación
  limpia v1.1.5 → BUILD OK; suite 10/10 + BYTE_IDENTICAL.
- **Prueba nueva escrita primero** (`tax_receptor_dentate.pdbqt`:
  Asp monodentado OD2 2.15 Å / OD1 3.30 Å; Asp bidentado OD1+OD2 2.20 Å +
  O backbone 4.3 Å; His NE2 2.49 Å / ND1 4.20 Å; Met SD 5.0 Å genuino) +
  10 aserciones nuevas (43 → 53): primera esfera exacta, monodentado/
  bidentado, segunda esfera SOLO Met340, invariante a nivel de residuo,
  nivel 5 y nivel 6 intactos, recuento global. **Falla en v1.1.5**:
  segunda esfera ['ASP256','ASP258','HIS396','MET340'] (espejo exacto
  del defecto 4FIY).
- **Validación inversa:** fix revertido (git stash) + recompilación →
  falla en la misma aserción; restaurado + recompilación → pasa.
- **Recompilación limpia desde cero** v1.1.5.1 → BUILD OK (banner
  v1.1.5.1). **Suite completa 10/10 PASS + BYTE_IDENTICAL** vs Vina
  1.2.7. Niveles 1–7 y todas las pruebas existentes intactas.
- **4FIY (pose cristal UDP, score_only):** afinidad **−7.414 y metal
  −0.441 BIT-IDÉNTICOS a v1.1.5** (energies node
  −0.44133479313446611, delta 0.0; coherencia F2 Σ ponderados == total
  == pose, delta 0). Segunda esfera ahora químicamente coherente: sitio A
  → ARG171/NH2 3.424, ASP257/OD1 4.794, MET397/O 5.928; sitio B →
  ARG171/NH2 3.683, ASP257/OD1 4.707 (residuos sin donador de primera
  esfera; los coordinantes ASP256/ASP258/HIS396 quedan solo en primera
  esfera; recuento global 11 → 5). Clasificaciones sin cambio (pose
  direct_coordination nivel 3; sitio B no_ligand_contact). Evidencias:
  `download/evidencias/perfil_4FIY_posF5fix.{json,csv}`,
  `verificacion_F5fix_final.log`.
- **Docs:** CHANGELOG 1.1.5.1, docs/LIMITATIONS.md #17 ampliado con la
  regla de atribución por residuo.

### Estado

Cierre de F5 completado (hotfix de reporte). Queda F6 (calibración) y
F7 (validación A–G + redocking), sin cambios de plan.

---

## 2026-11-28 (sesión F6: refinamiento de la parametrización de Mn²⁺ y calibración — en progreso)

**Objetivo:** ejecutar F6 de PLANS.md según el mensaje de apertura del
usuario: leer documentación persistente, auditar la parametrización de
Mn²⁺ y su procedencia bibliográfica, diseñar el benchmark (≥10
metaloproteínas con ligando coordinante), definir los criterios
cuantitativos de calibración ANTES de ajustar parámetros, y después
implementar con pruebas de aceptación, recompilación limpia, suite
completa y regresión BYTE_IDENTICAL.

### 1. Documentación leída antes de tocar nada

AGENTS.md, PLANS.md, WORKLOG.md (F0–F5 + hotfix 1.1.5.1), CHANGELOG,
docs/LIMITATIONS.md (17 items), docs/ENERGY_ACCOUNTING.md (11 secciones),
docs/USAGE.md. Estado de partida confirmado: v1.1.5.1, suite 10/10 +
BYTE_IDENTICAL, 4FIY −7.414/−0.441.

### 2. Auditoría de procedencia (verificada, no de memoria)

- **AD4.1_bound.dat** descargado del repositorio oficial
  ccsb-scripps/AutoDock4: la línea 107 coincide byte a byte con los
  valores portados (Rii 1.30, epsii 0.875, vol 2.14, solpar −0.00110).
- **Harding 2001/2006:** resúmenes verificados vía NCBI eutils (PMID
  11223517 y 16699196); el artículo de D62 678–682 es "Small revisions
  to predicted distances around metal sites in proteins". Los textos
  completos están tras Cloudflare en IUCr — limitación documentada.
- **MESPEUS 2024** (Lin et al., NAR 52:D483, PMC10767821): volcado
  público completo descargado (metal_sites.tar.gz, 29 MB) → 85 997
  contactos Mn–donador con distancia, diferencia frente a objetivo,
  resolución y donador por residuo/átomo. **Tabla de objetivos por clase
  recuperada del propio volcado** (objetivo = distancia − diferencia,
  reproducible con scripts/f6_mn_stats.py): carboxilato_O 2.15 (n=32 034),
  agua 2.19 (16 863), imidazol_N 2.21 (13 635), carbonilo principal
  2.19, carbonilo lateral 2.15, hidroxil_O 2.17 (497), S 2.35.
  Corroboración: CheckMyMetal 2017 (PMC5349434, tabla 3 CSD: modos
  largos de Mn = Mn²⁺) y medias observadas ≤1.25 Å (agua 2.230 n=699,
  carboxilato 2.161 n=471, imidazol 2.213 n=307).
- Clasificación de cada parámetro actual: AD4 (porte de force-field),
  CN/geometría/distancias elementales (Harding, estadística
  cristalográfica), cn_cutoff (heurística informada), geom_bonus_max y
  pesos (heurísticos declarados), Cu/Ni (placeholders). Documento:
  **docs/F6_CALIBRACION.md** (escrito antes de tocar código, con
  auditoría, benchmark y criterios M1–M9).

### 3. Cambios de código (v1.1.6)

1. `metal_parameters.{h,cpp}`: campo `d_class[7]` en la tabla de iones,
   poblado SOLO para Mn²⁺ con la tabla por clase anterior; claves
   d_carboxylate_O…d_thiol_S legibles en `--metal_params`.
2. `metal_scoring.cpp` (`build_cache`): siembra `site.d_class` desde la
   tabla del ion con precedencia perfil-de-sitio > clase-del-ion >
   elemento. `donor_target_distance` sin cambios (misma resolución).
3. `vina.cpp` (`check_receptor_metals`): aviso NOTE explícito de la
   asunción +2 para Mn (registro PDB 'MN' no codifica estado de
   oxidación); `--metal_oxidation Mn=2` lo silencia; `Mn=3` avisa y
   mantiene Mn²⁺ (semántica de `--metal_oxidation` conservada).
4. Versión materializada a **v1.1.6** (build_sandbox.sh + CMakeLists).

### 4. Pruebas reales ejecutadas (binario final v1.1.6)

- Nueva `tests/test_f6_class_targets.py` + generador
  `tests/gen_f6_fixture.py` (Meeko real): **34 verificaciones PASS**
  (objetivos por clase en la evidencia de la taxonomía: 2.17/2.21/2.35/2.15;
  coordination_favored a la distancia de clase; precedencia perfil 2.30 >
  clase 2.17; override --metal_params 2.40; inercia de par vdW del agua
  rígida bit-idéntica — el desplazamiento total se explica por los
  términos CN/geom por diseño; semántica del aviso NOTE/Mn=2/Mn=3;
  identidad F2 en cada corrida).
- **Validación inversa:** siembra de clases desactivada + aviso
  neutralizado → recompilación → la prueba FALLA en "reported target
  2.150000 == ion-level class value 2.17" (comportamiento pre-F6);
  restaurado → 34/34 PASS.
- **Recompilación limpia desde cero** → BUILD OK (banner v1.1.6);
  **suite 11/11 PASS** (nueva categoría f6_class_targets) +
  **BYTE_IDENTICAL** vs Vina 1.2.7 (log: evidencias_f6/verificacion_F6_final.log).
- **4FIY (pose cristal):** afinidad **−7.414** y metal **−0.441**
  BIT-IDÉNTICOS a 1.1.5.1 (los donadores del ligando UDP son fosfato_O a
  2.15 = valor elemental; energies node −0.44133479313446611).

### 5. Benchmark y campaña de calibración (criterios pre-registrados)

- 13 sistemas (≥10) minados del volcado MESPEUS y verificados contra el
  PDB real; preparación: prepare_receptor (backend simple, aguas
  coordinantes) + ligando cristal con órdenes de enlace del SMILES CCD
  oficial (RDKit AssignBondOrdersFromTemplate) + Meeko real. 7EUN
  sustituye a 2AEB (N sobre-enlazado); boro de ABH tipado B→C (Vina sin
  tipo B, documentado).
- **91 acoplamientos** (semilla 42, exh. 8, base + 6 perturbaciones
  unifactoriales de pesos) + 26 perfiles + 260 desplazamientos. Métricas
  M1–M8 calculadas (f6_run_campaign.py/f6_metrics.py/f6_metrics2.py,
  versionados en scripts/): RMSD con simetría (GetBestRMS), contactos
  por POSICIONES (inmune a permutaciones de nombres en ligandos
  simétricos), M8 con filtro de choques estéricos.
- **Resultados:** M1 12/12 (0.19–1.95 Å), M3 mediana 0.072 Å, M5 12/12,
  M7 78 %, M8 12/12; **M2 1.862 Å (>0.50) NO cumplido en ninguna de las 7
  configuraciones; M4-recall 0.715 (<0.80) NO cumplido por el triplete
  base** — precisión 0.97 (no fabrica coordinación). [Corrección de la
  revisión posterior: la redacción original decía que el recall de M4 "no se
  cumplía en ninguna de las 7 configuraciones", lo cual era FALSO y
  contradecía la propia tabla de §7.2: **vdw_hi 1.44 SÍ cumple M4
  (0.868/0.944)**; véase WORKLOG de la sesión de revisión y
  F6_CALIBRACION §8.1.] w_vdw 1.44 cumple M4 (0.868/0.944) y mejora M1
  (0.900) — candidato documentado, NO adoptado (M2 sin cumplir;
  estabilidad alrededor de 1.44 no medida).
- **Decisión:** el triplete por defecto 1.2/0.5/1.0 se MANTIENE y sigue
  declarado heurístico; pendientes de la fase: rejilla fina w_vdw
  1.3–1.6, revisión del umbral M2 y estabilidad re-centrada. **F6 NO se
  declara completada** (M2/M4-recall incumplidos), tal como exige el
  mensaje de apertura.

### 6. Documentación actualizada

docs/F6_CALIBRACION.md (auditoría + benchmark + criterios + resultados,
secciones 1–7), docs/ENERGY_ACCOUNTING.md §12, docs/LIMITATIONS.md #1 y
#5, CHANGELOG 1.1.6, esta entrada. Evidencias en
download/evidencias_f6/ (campaign.json, metrics.json, metrics2.json,
perfiles por sistema, verificacion_F6_final.log). Scripts versionados
en scripts/f6_*.py.

### Estado de la fase

**F6 EN PROGRESO**: parametrización por clase + aviso de oxidación
COMPLETOS y verificados; benchmark ejecutado y criterios evaluados;
calibración de pesos PENDIENTE de decisión (datos entregados al
usuario). F7 sin cambios de plan.

---

## 2026-11-28 (sesión de REVISIÓN de F6: los siete puntos del usuario — código del motor sin cambios)

**Objetivo:** el usuario no autorizó el cierre de F6 (la parametrización por
clase y las pruebas de software están completas; la calibración científica
permanece abierta) y pidió siete correcciones antes de F7: (1) contradicción
del informe M4, (2) revisión de la métrica M2, (3) evaluación de M6,
(4) rejilla fina de w_vdw 1.3–1.6 con estabilidad re-centrada, (5) M5 en el
sitio metálico realmente asociado al ligando, (6) justificación de 20 vs 100
desplazamientos de M8 o compleción de los restantes, (7) alinear los cuatro
documentos con el benchmark realmente ejecutado y documentar la sustitución
2AEB→7EUN. Regla del usuario: no modificar pesos arbitrariamente; mantener el
triplete actual hasta evidencia reproducible; no declarar F6 completada.

### Estado de partida verificado (leído antes de tocar nada)

WORKLOG/CHANGELOG/PLANS/AGENTS/docs (F6_CALIBRACION, LIMITATIONS,
ENERGY_ACCOUNTING) + evidencia completa en download/evidencias_f6. El sandbox
había reciclado /tmp: sistemas, corridas y controles tuvieron que
REGENERARSE desde fuentes públicas (véase abajo). Versión v1.1.6, binario
presente.

### Ejecución real (todas las cifras de esta entrada vienen de corridas
### reales de esta sesión; logs citados)

1. **Reconstrucción del entorno y reproducibilidad total.** rdkit 2026.09.2 +
   meeko 0.8.0 + gemmi 0.7.5 reinstalados; PDBs re-descargados de
   files.rcsb.org; descriptores CCD oficiales vía data.rcsb.org GraphQL
   (pdbx_chem_comp_descriptor; scripts/f6_fetch_ligsmiles.py). Manifiesto
   regenerado IDÉNTICO al guardado. 7EUN: el ligando regenerado portaba tipo
   "B" (Meeko) — el re-tipeo B→C de la campaña original NO estaba versionado:
   gap de reproducibilidad detectado; ahora es paso impreso de
   scripts/f6_prepare_systems.py; con él, 7EUN top-1 se reproduce EXACTO
   (1.084). Las 91 corridas originales re-ejecutadas: **91/91 top-1
   bit-idénticos**. Log: evidencias_f6/f6_reproduccion.log.
2. **Punto 1 (M4).** Corregido en F6_CALIBRACION §7.1/§7.3/§8.1, CHANGELOG
   (part 2 enmendada + part 3), PLANS y aquí: vdw_hi 1.44 CUMPLE M4
   (0.868/0.944 ≥ 0.80); la base NO (0.715); "ninguna de las 7 cumplía el
   recall" era falso y contradecía la propia tabla 7.2.
3. **Punto 2 (M2).** f6_metrics3.py computa AMBAS métricas: la original
   pre-registrada (RMSD del subconjunto de donadores, in-place, minimizada
   sobre el grupo de automorfismos) y la implementada (mediana |Δd| al Mn
   más cercano; reproducida 1.862 Å/29 donadores). Original: NO CUMPLE
   (peor 16.18 Å en 94 poses; top-1 solo 2/12 ≤ 1.0 Å). Hallazgo nuevo y
   documentado: **GetBestRMS superpone (traslación +10 Å → RMSD 0.0)**, de
   modo que M1 pre-registrada mide superponibilidad, no recuperación
   in-place (in-place ≤ 2.0 Å solo 4/12; 5EL9: 1.095 alineado vs 9.90
   in-place). El fallo de M2 es robusto a la métrica; la enmienda del
   protocolo queda formalmente documentada (F6_CALIBRACION §8.2) incl. el
   umbral 0.50 Å no pre-registrado.
4. **Punto 3 (M6).** f6_profiles.py genera los perfiles de TODAS las poses
   evaluadas (cristal + los 9/8/7 modos del acoplamiento base = 127 poses).
   Resultado **CUMPLE**: 0 donadores a >4 Å clasificados nivel 2/3; 134
   sitios no_ligand_contact consistentes (4FIY cadena B incluida, en sus 10
   poses). Nota de taxonomía: no_ligand_contact = nivel 0 en el JSON
   ("nivel 6" de la redacción original = no_metal_interaction).
5. **Punto 4 (rejilla fina + estabilidad re-centrada).** f6_run_finegrid.py:
   19 configs × 13 sistemas = 247 acoplamientos (7 originales re-ejecutadas +
   1.30/1.35/1.40/1.50/1.55/1.60 + 6 perturbaciones re-centradas en
   1.44/0.5/1.0). Recall ≥ 0.80 en 1.30 (0.812), 1.44 (0.868), 1.55/1.60
   (0.840); 1.35–1.50 caen <0.80 por volteo de poses individuales (meseta
   ruidosa, no tendencia monótona). M7 re-centrada: **57/72 (79 %) CUMPLE**
   (original re-ejecutada 56/72 = 78 %, idéntica a la registrada). Ninguna
   métrica agregada M1/M4/M5 degrada alrededor de 1.44.
6. **Punto 5 (M5).** Corregida: sitio del ligando seleccionado en el perfil
   cristal (más donadores en shell; desempate por distancia) y seguido
   hasta top-1 emparejando la posición del Mn. Antes se usaba metal_sites[0]
   — sitio equivocado en 3A7J/4GMU/5EL9/7EUN/8A7J (índices 1/1/1/4/2).
   Resultado: **11/12 CUMPLE** (único fallo 5EL9, 2→0). M3 al sitio del
   ligando: 0.08 Å/23 donadores (la 0.072/19 original era del sitio[0]).
7. **Punto 6 (M8).** Compleción en vez de justificación: f6_m8_full.py
   reproduce el flujo Random(42) original (los primeros 20 valores de cada
   sistema SON los originales — reproducidos bit a bit en 13/13) y añade 80
   desplazamientos. **12/12 CUMPLEN** con los 100 pre-registrados.
8. **Punto 7 (documentación).** F6_CALIBRACION: tabla §2 con 7EUN (fila 8) +
   enmienda de composición con justificación reproducible del 2AEB→7EUN (N
   amino sobre-enlazado, valencia 4, AtomValenceException con el SMILES CCD
   oficial; 7EUN mismo quimiotipo ABH y misma arginasa I humana, 1.28 Å;
   scripts/f6_2aeb_analysis.py + evidencias_f6/f6_2aeb_analysis.log);
   sección 8 completa con los resultados de esta revisión. PLANS/CHANGELOG/
   WORKLOG actualizados en consecuencia. Cambios de software: SOLO scripts
   de análisis versionados (f6_fetch_ligsmiles.py, f6_run_finegrid.py,
   f6_profiles.py, f6_m8_full.py, f6_metrics3.py, f6_2aeb_analysis.py;
   f6_prepare_systems.py con el paso B→C versionado); el motor NO se tocó.

### Verificación de rigor (final, con el binario recompilado)

Recompilación limpia desde cero → BUILD OK (banner v1.1.6). **Suite 11/11
PASS** + **regresión BYTE_IDENTICAL** vs Vina 1.2.7
(VINA_REFERENCE_BIN=work/reference_bins/vina_1.2.7). **4FIY bit-idéntico**:
−7.414 / −0.441 / nodo energies −0.44133479313446611 (idéntico a
1.1.5/1.1.5.1/1.1.6). Contabilidad F2 intacta en cada corrida del
benchmark (la suite lo verifica por construcción).

### Decisión de pesos (documentada, sin cambio de código)

El triplete 1.2/0.5/1.0 SE MANTIENE (instrucción del usuario). w_vdw 1.44
dispone ahora de la cadena de evidencia COMPLETA de la regla pre-registrada
(M1 1.036→0.900; M4 0.868/0.944; M3/M5 invariantes a pesos; M7 re-centrada
79 %; meseta 1.3–1.6 sin degradación agregada) — la adopción formal queda
pendiente de decisión del usuario. M2 sigue incumplida bajo ambas métricas.

### Estado de la fase

**F6 SIGUE ABIERTA** (no se declara completada). Los siete puntos de la
revisión están resueltos, ejecutados y documentados con evidencia
reproducible en download/evidencias_f6/ (metrics3.json, campaign2.json,
m8_full.json, f6_revision_metrics.log, f6_reproduccion.log,
f6_2aeb_analysis.log). Tras la aprobación del usuario (y su decisión sobre
w_vdw), F7 (escenarios A–G + GlfT2/B4GalT1; añadir RMSD in-place al
protocolo por el hallazgo del convenio GetBestRMS).

## Sesión 2026-12-06 — VINA-ION-MANGANESO 1.1.7-i (P0/P1 del plan maestro V2)

- Verificación independiente completada (dictamen: docs/DICTAMEN_VERIFICACION.md):
  defectos 3.1–3.4, §4, 5.1–5.3 confirmados empíricamente; suite 13/13 y
  BYTE_IDENTICAL reproducidos.
- Parches aplicados (orden del plan maestro V2):
  - §3.1 `aromatic_n_has_free_lone_pair()` — imidazol piridínico/pirrólico
    diferenciados (hcount/charge); [n-], [nH+], piridinio excluidos de la
    vía química.
  - §3.2 `is_pyridine_nitrogen()` + clase `pyridine_N` (d_N elemental,
    fallback documentado).
  - §3.3 `sulfur_has_so_bond()` — S de S=O → other_S.
  - §3.4 `sulfur_so_bond_count()` — O de S=O → sulfoxide_O (1 S=O) /
    sulfone_O (2 S=O); target d_O elemental; sin slots d_class.
  - §4 interaction_profile.cpp → `metal_cn_shell_weight_compact()` en
    smooth_weight y movable_smooth (antes 4.76× de discrepancia a 3.0 Å).
  - §5.1 VERSION + version.h generado; banners y cita unificados 1.1.7-dev
    (producto renombrado Vina-Ion-Manganeso).
  - §5.2 CTest 18 categorías; SKIP = exit 77.
  - §5.3 -MMD -MP + recarga de .d en build_sandbox.sh.
- Tests §14.1: chemistry_first reescrito (química 1/2 invertida corregida;
  test_carbonyl_classes rescatado), donor_chemistry imidazol corregido
  (exactamente UN N piridínico imidazole_N), 4 tests nuevos. Demostración
  anti-regresión: los 4 + chemistry_first FALLAN contra el binario
  1.1.7-dev sin corregir (audit_vim/build_sandbox/vina, banner v1.1.6) y
  PASAN contra el corregido.
- Suite final: 17/17 PASS + 0 SKIP, regresión BYTE_IDENTICAL real vs
  Vina 1.2.7 oficial (VINA_REFERENCE_BIN).
- Entorno verificado: g++ 14.2.0, Boost 1.83 dinámico, Linux x86_64
  (registro A.1.4 sin cambios).

```text
ETAPA: P0+P1 (plan maestro V2)        FECHA: 2026-12-06
TESTS: PASS 17 / FAIL 0 / SKIP 0 (runner) + 2 C++ PASS + BYTE_IDENTICAL
CAMBIOS: 1.1.7-i (química donadores, perfil CN, versión, CTest, .d)
HALLAZGOS: 3.1-3.4 CORREGIDOS | 4 CORREGIDO | 5.1-5.3 CORREGIDOS
BLOQUEOS: I5-I12 permanecen (benchmark F6/F6b, ETAPA P2-P4 del plan V2)
SIGUIENTE: P2 recuperación de insumos o F6b (§6.4); benchmark re-ejecutado
```
