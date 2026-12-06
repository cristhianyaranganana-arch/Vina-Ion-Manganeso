# PLANS.md — Plan técnico de migración Vina-Ion-Metal 1.1.0 → Vina-ion Mn

Estado: **F0 (auditoría), F1 (D1 multi-sitio), F2 (D2 coherencia
ponderado/sin ponderar), F3 (D3+D4 continuidad y consistencia
energía/gradiente), F4 (D5 química de donadores del ligando vía grafo
SMILES de Meeko) y F5 (D6 política CN/objetivo explícito + D7 métrica
global de geometría + taxonomía de 7 niveles) completadas — pendiente de
aprobación del usuario para iniciar F6.** Regla del proyecto: no implementar
una fase sin presentar antes el diagnóstico y la propuesta (especificación
§11). Este documento es esa propuesta.

Cada fase: un problema, análisis, implementación, pruebas obligatorias
(recompilación limpia + suite + regresión byte-identical + pruebas nuevas de
la fase), y entrada en WORKLOG.md antes de pasar a la siguiente.

---

## F0 — Auditoría técnica focalizada (COMPLETADA, sin cambios de código)

Ver `WORKLOG.md` y el informe `DIAGNOSTICO_Vina-ion-Mn_F0.pdf`. Resumen:

- **Confirmado corregido (P0 de la v1.1):** la cancelación de la energía
  metálica en la afinidad final. Identidad verificada por lectura de código,
  prueba de unidad (`energy_accounting_test`) y demostración binaria: la
  contribución metálica del ligando, `metal(ALL) − metal(FLEX)`, entra
  exactamente una vez en "Ligand - Receptor".
- **Defectos restantes verificados (ordenados por prioridad):**
  1. **D1 (alto):** `interaction_profile.cpp` atribuye a TODOS los sitios la
     coordenada del PRIMER ion metálico; demostrado con el receptor 4FIY con
     2 Mn (cadenas A y B): el sitio 2 se informa con las coordenadas del sitio
     1 y distancias de 62–64 Å. Corrompe el perfil multi-sitio.
  2. **D2 (medio-alto):** los informes mezclan componentes sin ponderar y
     ponderados: `metal_breakdown` evalúa cada término con peso 1.0, pero la
     energía incluida en la afinidad usa los pesos reales (1.2/0.5/1.0).
     Demostrado: impreso −0.429 vs incluido −0.502 kcal/mol (Δ 0.073).
     Viola el requisito de que la suma de componentes coincida con el total.
  3. **D3 (medio):** discontinuidad energética al cruzar el corte del shell
     (cn_cutoff): la sigmoide vale ~0.18 justo en el corte (r_mid = corte −
     1.5σ); el donador entra/sale del shell con salto de hasta ~0.1–0.5
     kcal/mol. Reconocido en LIMITATIONS.md #6; viola la regla de continuidad.
  4. **D4 (bajo-medio):** el potencial de par metálico limita la energía
     (`min(e, 1e5)`) pero la derivada analítica no aplica el límite →
     energía/gradiente inconsistentes para r ≲ 0.8 Å.
  5. **D5 (medio, química):** los donadores del LIGANDO se clasifican solo por
     elemento/conectividad (other_O/N, thiol_S, phosphate_O si unido a P);
     sin distinción carboxilato/hidroxilo/carbonilo → distancias de clase solo
     para donadores rígidos. LIMITATIONS.md #9.
  6. **D6 (política):** `--metal_cn_strict` penaliza la infra-coordinación
     (viola "no penalizar la ausencia" si se activa; el modo por defecto
     LENIENT cumple). Semántica adicional: con `ligand_cn_target` explícito,
     los donadores FLEX cuentan contra el objetivo del ligando (caso borde).
  7. **D7 (estructural):** la geometría es un criterio por pares de ángulos;
     falta una métrica de desviación global respecto de la geometría ideal.
- **Entorno verificado:** compilación limpia desde cero OK; suite 7/7 PASS;
  regresión sin metal **ejecutada de verdad** con el binario oficial Vina 1.2.7
  (descargado de forlilab/AutoDock-Vina v1.2.7): **BYTE_IDENTICAL**.

---

## F1 — Corregir la atribución de coordenadas multi-sitio (D1) — COMPLETADA 2026-11-28

**Problema:** el perfil de interacciones asigna mal el centro metálico cuando
hay más de un ion parametrizado (ya presente en 4FIY: Mn en cadenas A y B).

**Implementación real (ver WORKLOG.md 2026-11-28):**
- `site_info.metal_grid_index` añadido en `metal_scoring.h` y rellenado por
  sitio en `build_cache`.
- `write_interaction_profile` usa el registro PDBQT del ion de cada sitio.

**Resultados de las pruebas de aceptación (todas ejecutadas):**
- Nueva fixture DOS Mn a 40 Å (`tests/data/multi_site_*.pdbqt`) + prueba
  `tests/test_multi_site_profile.py`: 15 aserciones PASS; verificación
  inversa documentada (FALLA con código pre-corrección).
- Caso real 4FIY re-ejecutado: sitio 2 (cadena B) vuelve a distancias
  2.24–2.74 Å (antes 62–64 Å); posiciones = registros PDBQT exactos;
  afinidad idéntica (−7.476, la corrección no altera puntuaciones).
- Suite completa 8/8 PASS + regresión **BYTE_IDENTICAL**.

**Archivos/funciones (originalmente previstos):**
- `src/lib/metal_scoring.h`: añadir a `site_info` el campo
  `sz metal_grid_index` (índice en `model.grid_atoms`) y/o `vec coords` del ion.
- `src/lib/metal_scoring.cpp` (`build_cache`): rellenar el campo por sitio.
- `src/lib/interaction_profile.cpp` (`write_interaction_profile`): usar
  `site.metal_grid_index` para obtener las coordenadas de CADA sitio; eliminar
  el bucle "primer ion encontrado" (líneas ~166–173).

**Riesgos (verificados):** bajo (cambia solo el informe). Dependencias: ninguna.

## F2 — Contabilidad ponderada/sin ponderar en los informes (D2) — COMPLETADA 2026-11-28

**Problema:** los componentes metálicos reportados no suman el total incluido.

**Implementación real (ver WORKLOG.md 2026-11-28, sesiones F2 y F2-bis):**
- `show_score`, `vina_remarks` (con nueva línea REMARK VIM METAL WEIGHTS) y
  el nodo `energies` del perfil JSON imprimen componentes PONDERADOS cuya
  suma == contribución incluida exactamente (linealidad de eval en los
  pesos), valores sin ponderar como informativo, y los pesos activos.
- Contrato de `eval_breakdown` documentado (términos sin ponderar); nueva
  sección 8 de docs/ENERGY_ACCOUNTING.md.
- Cadena de versión materializada a v1.1.2 (`build_sandbox.sh` +
  `CMakeLists.txt`), corrección de un descuido heredado (el banner seguía
  en v1.1.0).

**Resultados de las pruebas de aceptación (todas ejecutadas; re-ejecutadas
de nuevo desde cero en la sesión F2-bis con el binario v1.1.2 final):**
- 4FIY pose cristal: cabecera −0.503 == Σ ponderados == incluido (antes
  impreso −0.429 ≠ incluido); afinidad −7.476 SIN CAMBIO; JSON exacto a
  1e-17 (Σ ponderados == total == pose.metal_ligand_contribution).
- `tests/test_final_score_metal.py` extendido (5)–(8): 15/15 ok, con
  pesos personalizados vía CLI, invariantes sin ponderar (drift 0.0e+00),
  coherencia JSON.
- Validación inversa: el test FALLA con el código pre-D2.
- Suite 8/8 PASS + regresión BYTE_IDENTICAL.

Limitación restante documentada: el nodo `energies` del perfil lleva los
valores GLOBALES del ligando bajo cada sitio (estructura pre-existente de
1.1.0, no introducida por F2); la atribución por sitio individual queda
como candidato para F5/perfil v2.

**Especificación original de la fase:**

**Archivos/funciones:**
- `src/lib/metal_scoring.h/.cpp` (`eval_breakdown`): devolver por término y por
  subconjunto (ALL/FLEX) los valores SIN ponderar; añadir los pesos activos al
  interfaz o que el llamador aplique los pesos.
- `src/lib/vina.cpp` (`show_score`, `vina_remarks`, `metal_ligand_contribution`):
  reportar (a) componentes ponderados cuya suma == contribución incluida,
  (b) componentes sin ponderar como columna informativa, (c) los pesos usados.
- `src/lib/interaction_profile.cpp` (nodo `energies`): los tres términos
  ponderados + total = `metal_ligand_contribution()` (coherencia con el nodo de
  pose); añadir bloque `weights`.

**Pruebas de aceptación:**
- Extender `tests/test_final_score_metal.py`: afirmar
  `Σ ponderados == REMARK VIM METAL total` y `Σ sin ponderar !=` (o ==) según
  pesos configurados; con `--weight_metal_vdw 1.2` verificar el caso expuesto
  (−0.429 impreso vs −0.502 incluido desaparece: ambos coherentemente
  reportados).
- Suite completa + regresión byte-identical.

**Riesgos:** bajo-medio (toca solo reporte; no debe alterar puntuación — la
regresión lo garantiza).

## F3 — Continuidad y consistencia energía/gradiente (D3 + D4) — COMPLETADA 2026-11-28

**Problema:** (a) salto energético al cruzar `cn_cutoff`; (b) derivada no
respeta el límite del potencial de par.

**Implementación real (ver WORKLOG.md 2026-11-28, sesión F3):**
- **D3:** margen del sigmoide centralizado `metal_cn_edge_sigmas = 7.0` →
  `metal_cn_shell_r_mid(cutoff)` / `metal_cn_shell_weight(cutoff, r)`
  (metal_scoring.h/.cpp); σ (0.15) y las formas de la sigmoide y su
  derivada NO cambian (solo r_mid, como exige la fase).
  `interaction_profile.cpp` usa las mismas funciones: las constantes
  duplicadas (0.15/1.5σ) quedan eliminadas.
- **D4:** `metal_pair_energy_deriv` devuelve 0 en el régimen limitado
  (derivada del potencial limitado, convención de tabla AD4); funciones
  expuestas en metal_scoring.h para verificación directa.
- **Margen verificado numéricamente** (no asumido): 7σ ⇒ s(corte)=9.11e-4 ≤
  ~1e-3; salto medido 5.1e-4 kcal/mol < 1e-3. El ejemplo 6σ del borrador
  (s=2.5e-3) se descartó por medir ~2.8e-3 — violaría el criterio.
- Cadena de versión materializada a v1.1.3.

**Resultados de las pruebas de aceptación (todas ejecutadas):**
- Recompilación limpia desde cero → BUILD OK; suite **8/8 PASS** + regresión
  **BYTE_IDENTICAL** vs Vina 1.2.7.
- `metal_gradient_test` ampliado a 12 chequeos: continuidad del corte
  (5.1e-4), gradiente por FD a ambos lados del corte, D4 directo
  (r=0.6: derivada 0 == FD 0 exacto; r=0.85: rel.err 8.3e-11; r=d0: 0),
  D4 por la ruta completa del modelo (paso FD 1e-3, documentado: el tope
  1e5 domina el redondeo).
- **Validación inversa D3:** margen 1.5σ → salto 2.64e-2 → FALLA.
  **Validación inversa D4:** derivada sin límite → analítica −1.68e7 vs FD
  0 en r=0.6 → FALLA. Restaurado → todo PASS.
- **4FIY pose cristal:** afinidad −7.476 → −7.414 (cambio de escala
  documentado: geom −0.062 → −0.001; vdW de par INVARIANTE −0.4407;
  CN ~0); coherencia F2 preservada exacta (Σ ponderados == total ==
  pose.metal_ligand_contribution, delta < 1e-12).
- Fixture de sobrecoordinación movida a 1.70 Å (los donadores a 2.05 Å
  cuentan ~0.34 con el sigmoide más estrecho y el hinge dejaba de
  activarse) — cobertura del gradiente del hinge restaurada.

**Riesgos materializados y documentados:** cambio de escala CN/geom
(s(d0)≈0.34 para Mn–O 2.15 Å): CHANGELOG 1.1.3 + LIMITATIONS #6; salto
residual en modo STRICT (opt-in, ≤ ~3e-3): LIMITATIONS #6; F6 debe
calibrar con la nueva escala.
**Dependencias:** F3 antes de F6 — cumplido.

**Especificación original de la fase:**

**Archivos/funciones:**
- `src/lib/metal_scoring.cpp`:
  - sigmoide de CN: situar `r_mid` para que `s(cn_cutoff) ≤ ~1e-3`
    (p. ej. `r_mid = cn_cutoff − 6σ` con σ=0.15) y renormalizar si procede;
    mantener C∞; actualizar la derivada (forma invariante, solo cambia r_mid);
    actualizar `interaction_profile.cpp` donde se duplica la constante
    (líneas ~224, 259: eliminar la duplicación exponiendo `r_mid`/σ desde
    `metal_scoring`).
  - `metal_pair_energy_deriv`: devolver 0 en el régimen limitado (coherente
    con `min(e, cap)`), o suavizar el límite; elegir la convención de AD4
    (tabla derivada del potencial limitado).
- `tests/metal_gradient_test.cpp`: fixture que cruce el corte del shell
  (donor pasando por cn_cutoff ± δ) verificando continuidad (ΔE < tolerancia)
  y consistencia energía/gradiente en el régimen del límite (r ≈ 0.6 Å).

**Pruebas de aceptación:** suite 7/7; gradiente por diferencias finitas en los
nuevos fixtures; discontinuidad medida < 1e-3 kcal/mol en el corte.
**Riesgos:** medio — cambia valores de energía metálica (CN/geom recalibrará
escala: documentar en CHANGELOG; los pesos siguen siendo heurísticos).
**Dependencias:** ninguno de los informes depende de la forma exacta (D3
interactúa con la escala del término geom — ejecutar F3 antes de cualquier
calibración F6).

## F4 — Química de donadores del ligando vía grafo molecular (D5) — COMPLETADA 2026-11-28

**Problema:** los donadores del ligando no reciben clases químicas ni
distancias de clase (solo elemento).

**Implementación real (ver WORKLOG.md 2026-11-28, sesión F4, y CHANGELOG
1.1.4):**
- **Nuevo módulo `src/lib/ligand_smiles.{h,cpp}`:** parser de subconjunto
  SMILES (átomos orgánicos/aromáticos, brackets, órdenes de enlace, ramas,
  cierres de anillo, componentes) → grafo pesado; error de sintaxis = grafo
  inválido → fallback (nunca una clase errónea).
- **`parse_pdbqt.cpp`:** captura de `REMARK SMILES` + `REMARK SMILES IDX`
  (pares smi_idx/serial de Meeko, 1-based, envueltos a 79 caracteres;
  resueltos al ligando vía su contexto) en los campos nuevos del struct
  `ligand` (model.h: smiles / smiles_map / smiles_mapped).
- **`metal_scoring.cpp` (`build_cache`):** clasificación por grafo
  (carboxylate/phosphate/hydroxyl/carbonyl/imidazole/thiol/other) con
  validación de mapeo por átomo (elemento PDBQT == símbolo SMILES; si no,
  warning + fallback), récord de residuo para los donadores FLEX y fallback
  por elemento/conectividad conservado. d_class[] del perfil llega ahora a
  los donadores del ligando (donor_target_distance sin cambios).
- **`interaction_profile.cpp`:** clases del MOTOR para los donadores móviles
  (única fuente de verdad) + `donor_class_source` + nodo `ligand_chemistry`.

**Resultados de las pruebas de aceptación (todas ejecutadas con el binario
v1.1.4 final):**
- `tests/test_donor_chemistry.py` (30 aserciones, PASS) con fixtures
  generadas con Meeko 0.8.0 REAL: recuperación de registros, mapeo,
  clases, energía de par vs fórmula 12-6 reimplementada (< 1e-9) con y sin
  d_clase, fallback sin REMARK, mapeo corrupto (warning + degradación
  segura), Asp flexible por récord.
- Validación inversa: grafo deshabilitado → el test FALLA; restaurado → PASS.
- Suite completa **9/9 PASS** + regresión **BYTE_IDENTICAL** vs Vina 1.2.7.
- **4FIY pose cristal: −7.414 / metal −0.441, IDÉNTICAS a v1.1.3** (ligando
  artesanal sin REMARK → fallback; coherencia F2 delta 0).

**Riesgos materializados y documentados:** Kekulé → fallback; pyridina-N →
other_N; todo S = thiol_S; el ligando 4FIY sin Meeko sigue en fallback
(hasta F6/F7 si se re-prepara). LIMITATIONS #9 actualizado.

**Especificación original de la fase:**

**Archivos/funciones:**
- `src/lib/parse_pdbqt.cpp/.h`: capturar `REMARK SMILES` + `REMARK SMILES IDX`
  del PDBQT de Meeko y construir el grafo molecular del ligando (RDKit no
  disponible: implementar un subconjunto — asignación de clases por patrones
  sobre el grafo pesado + órdenes de enlace del SMILES).
- `src/lib/metal_scoring.cpp` (`build_cache`): clasificar donadores del ligando
  en carboxylate_O / phosphate_O / hydroxyl_O / carbonyl_O / imidazole_N /
  thiol_S / other usando el grafo; mantener el fallback actual por elemento.
- Distancias de clase del sitio (`d_class[]`) pasan a aplicarse también a los
  donadores del ligando (hoy solo rígidos).

**Pruebas de aceptación:** fixtures con ligando carboxilato vs hidroxilo vs
fosfato con `--metal_profile` que fije `d_carboxylate_O` distinto de `d_O`;
afirmar que la energía de par usa la distancia de clase correcta (valor del
mínimo desplazado); fallback intacto sin REMARK SMILES.
**Riesgos:** medio (parser + clasificación); regresión byte-identical obligatoria
(sin metales parametrizados nada cambia).

## F5 — Taxonomía de clasificación de interacciones + métrica global de geometría + política CN (D6 + D7) — COMPLETADA 2026-11-28

**Problema:** (i) la rama de objetivo CN explícito del ligando contaba los
donadores FLEXIBLES del receptor contra un objetivo definido para el ligando
y penalizaba la referencia FLEX contra ese objetivo con el ligando ausente
(defecto D6); (ii) no existía métrica global de la geometría de la esfera
(defecto D7, solo ángulos por pares); (iii) no existía la clasificación
discreta de 7 niveles exigida.

**Implementación real (ver WORKLOG.md 2026-11-28, sesión F5, y CHANGELOG
1.1.5):**
- **D6 (`metal_scoring.cpp` término b):** con `ligand_cn_target >= 0` la
  desviación puntuada es SOLO la de los donadores del ligando
  (`Σ_ligand sigmoid(r) − target`; gradiente idéntico) y la referencia FLEX
  no puntuá desviación alguna del objetivo del ligando
  (`E_ligand(CN) = w_cn·penalty(Σ_ligand sigmoid − target)` exactamente una
  vez). Ruta automática intacta. Semántica LENIENT/STRICT documentada
  (ENERGY_ACCOUNTING §11) y respaldada por pruebas contra la forma cerrada;
  nodo `metal_cn_policy` + línea de consola por sitio con objetivo explícito.
- **D7 (`metal_scoring::sphere_geometry_metric`, solo reporte, sin
  energía):** RMS angular de la esfera completa (rígidos + móviles dentro de
  cn_cutoff) frente a la geometría ideal tras el emparejamiento
  donadores→posiciones ideales bajo la rotación rígida óptima (Kabsch
  cuaterniónico + Húngaro alternados, semillas deterministas: identidad +
  ejes principales). Invariancia rotacional verificada (octaedro rotado
  0.005°), sensibilidad a perturbación (32.45°), vacantes y extras
  informados; nodo `sphere_geometry` por sitio con pares emparejados y
  desviaciones.
- **Taxonomía (interaction_profile.cpp):** nodo `ligand_metal_interactions`
  por donador del ligando dentro del radio de exploración (8 Å) con
  `classification` (niveles 1/2/3/7), `uncertainty` (baja/media/alta con
  motivos) y `evidence` separada en dimensiones geométrica (esfera,
  distancia vs objetivo de clase, orientación vs ángulos ideales), química
  (clase + reconocimiento + fuente) y energética (par 12-6 sin ponderar);
  `water_bridges` (nivel 4, evidencia GEOMÉTRICA solamente, sin energía de
  puente inventada), `second_sphere_residues` (nivel 5, N/O/S rígidos en
  (cn_cutoff, 6 Å], deduplicados por residuo), clasificación de SITIO y de
  POSE (`pose_metal_classification`: direct_coordination / ambiguous /
  water_mediated / proximity_only / no_metal_interaction / no_ligand_contact
  con niveles y conteos). Ningún contacto fuera del corte de coordinación se
  clasifica como coordinación directa; las cuatro situaciones de unión
  siguen siendo representables. Umbrales documentados como heurísticas de
  reporte (LIMITATIONS #17-#18).

**Pruebas:** `tests/test_taxonomy_geometry.py` (43 aserciones) sobre fixtures
de `tests/gen_taxonomy_fixture.py`: niveles 1/2/3/7 con evidencias, puente
de agua, segunda esfera, pose nivel 6, invariancia/sensibilidad/vacantes de
la métrica D7, formas cerradas LENIENT/STRICT e independencia del objetivo
explícito frente a donadores flexibles. Validación inversa ×3 (D6 restaurado
→ falla; métrica deshabilitada → falla; taxonomía forzada a nivel 1 →
falla). Suite 10/10 + BYTE_IDENTICAL. 4FIY: −7.414 / metal −0.441
IDÉNTICOS a 1.1.4; pose clasificada direct_coordination con O1A/O1B
coordinación_favored (2.89/2.79 Å, recupera el cristal) y RMS de esfera
25.7°.

**Riesgos consumados:** ninguno en la ruta energética por defecto (ningún
perfil del repo fija ligand_cn_target ≥ 0; 4FIY invariante). **Dependencias:
F1/F4 cumplidas.**

## F6 — Refinamiento de parámetros Mn²⁺ y calibración — EN PROGRESO (1.1.6; revisión de cierre pendiente del usuario)

**Completado y verificado (2026-11-28):** auditoría de procedencia (AD4.1_bound.dat
byte a byte vs ccsb-scripps/AutoDock4; Harding 2001/2006 verificados por
resumen; tabla por clase recuperada del volcado público MESPEUS 2024,
reproducible con scripts/f6_mn_stats.py); distancias objetivo por clase a
nivel de ion para Mn²⁺ (carboxilato 2.15, imidazol 2.21, agua 2.19, fosfato
2.15, hidroxilo 2.17, carbonilo 2.15, S 2.35) con precedencia perfil >
clase-del-ion > elemento; aviso explícito del estado de oxidación +2 para Mn;
prueba tests/test_f6_class_targets.py (34 verificaciones) + suite 11/11 +
BYTE_IDENTICAL; 4FIY bit-idéntico. Documento: docs/F6_CALIBRACION.md.

**Benchmark ejecutado (13 sistemas; 2AEB sustituido por 7EUN con justificación
reproducible — N sobre-enlazado en el depósito de 2AEB, §2/8 del documento):**
M1 12/12 (convenio GetBestRMS = superponibilidad; in-place solo 4/12 —
limitación documentada en la revisión), M3 0.072/0.08 Å, M5 (sitio del ligando)
11/12, M6 0/0 en 127 poses, M7 78 % (re-centrada en 1.44: 79 %), M8 12/12 con
los 100 desplazamientos pre-registrados; **M2 NO CUMPLE bajo ninguna de sus dos
operacionalizaciones (original in-place peor 16.18 Å; implementada mediana
1.862 Å > 0.50)**; M4-recall 0.715 en la base (NO CUMPLE) pero **0.868/0.944
en w_vdw 1.44 (SÍ CUMPLE)** — la afirmación anterior "ninguna configuración
cumplía el recall de M4" era errónea y está corregida en los cuatro documentos.

**Revisión de cierre (segunda sesión, 2026-11-28):** los 7 puntos del usuario
resueltos: (1) contradicción M4 corregida; (2) enmienda M2 documentada y
evaluada en ambas variantes + hallazgo del convenio de marco de M1;
(3) M6 implementada (127 poses, PASS); (4) rejilla fina w_vdw 1.30–1.60 +
estabilidad re-centrada en 1.44 (19 configs × 13 sistemas = 247 acoplamientos;
meseta ruidosa [1.3–1.6], ninguna métrica agregada degrada); (5) M5 corregida
al sitio del ligando (11/12); (6) M8 completada a 100 desplazamientos (20
originales reproducidos bit a bit + 80 nuevos); (7) documentos alineados con
el benchmark realmente ejecutado + sustitución 2AEB→7EUN documentada. Evidencia
regenerada y reproducida bit a bit (91/91 corridas, manifiesto idéntico,
M8 13/13) tras el reciclado del sandbox; recompilación limpia + suite 11/11 +
BYTE_IDENTICAL + 4FIY bit-idéntico re-verificados.

**Decisión de pesos:** el triplete por defecto 1.2/0.5/1.0 SE MANTIENE (el
usuario exige mantenerlo hasta evidencia reproducible completa); el candidato
w_vdw 1.44 cuenta ahora con la cadena completa de evidencia de la regla
pre-registrada (M1 mejora 1.036→0.900; M4 0.868/0.944; M3/M5 invariantes;
M7 re-centrada 79 %) — su adopción formal queda como decisión pendiente del
usuario, junto con la limitación honesta de que M2 sigue incumplida bajo
ambas métricas.

**Pendiente para cerrar F6 (decisión del usuario):** adoptar o no w_vdw 1.44
como defecto; tras eso, escenarios A–G y campañas GlfT2/B4GalT1 (F7; añadir
RMSD in-place al protocolo F7, hallazgo de la revisión). No presentar
afinidades como datos experimentales.

## F7 — Campaña de validación §9.3 (escenarios A–G) y GlfT2/B4GalT1

- Fixtures automatizadas A–G: coordinación respaldada, donadores mal
  orientados, sin donadores, mediada por agua, segunda esfera, desplazamiento
  de agua, sobrecoordinación improbable.
- Re-docking GlfT2 4FIY (UDP) y B4GalT1 (UDP-Gal): RMSD, perfil de
  interacciones, coherencia de componentes.
- Criterio de éxito del proyecto: identificar correctamente CUÁNDO hay y cuándo
  NO hay coordinación, no maximizar el número de coordinaciones.
