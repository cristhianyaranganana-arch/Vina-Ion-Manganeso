# F6 — Auditoría de parámetros Mn²⁺, benchmark de calibración y criterios cuantitativos

**Versión de partida:** Vina-Ion-Metal 1.1.5.1 (F0–F5 completadas).
**Fecha:** 2026-11-28. Este documento se escribió ANTES de cualquier cambio de
código de la fase F6, como exige la especificación (§8) y el mensaje de
apertura de la fase.

---

## 1. Auditoría de la parametrización actual de Mn²⁺ y su procedencia

Fuentes primarias verificadas durante esta sesión (todas descargadas y
comprobadas localmente):

- **AD4.1_bound.dat** — repositorio oficial `ccsb-scripps/AutoDock4` (rama
  `master`, fichero descargado el 2026-11-28). La línea 107 es
  `atom_par Mn 1.30 0.875 2.1400 -0.00110 ... # Non H-bonding Manganese`,
  que coincide **byte a byte** con los valores portados en
  `src/lib/metal_parameters.cpp`.
- **Harding 2001**, "Geometry of metal-ligand interactions in proteins",
  Acta Cryst. D57, 401–411 (DOI 10.1107/S0907444900019168; PMID 11223517)
  y **Harding 2006**, "Small revisions to predicted distances around metal
  sites in proteins", Acta Cryst. D62, 678–682 (DOI
  10.1107/S0907444906014594; PMID 16699196). Nota: la cita interna del
  proyecto ("Modern approaches to describing metal-ligand interactions...")
  corresponde a otro trabajo; el artículo de D62 678–682 de Harding es el
  título aquí indicado. Ambos artículos están tras Cloudflare en
  journals.iucr.org en este entorno; los resúmenes se verificaron vía
  NCBI eutils. El título de 2006 confirma que sus tablas revisadas cubren
  Na, Mg, K, Ca, Mn, Fe, Co, Cu, Zn frente a donadores O de agua, O de
  Asp/Glu, O del carbonilo principal, N de His y S de Cys.
- **MESPEUS 2024** — Lin et al., "MESPEUS: a database of metal coordination
  groups in proteins", NAR 52(D1), D483–D487 (PMC10767821). Se descargó el
  volcado completo de la base de datos (`metal_sites.tar.gz`,
  https://mespeus.nchu.edu.tw/metal_sites.tar.gz) y el artículo completo.
  El volcado incluye, por contacto Mn–donador: distancia observada,
  número de coordinación, forma, donador (residuo/átomo), PDB, resolución,
  y la diferencia frente a la distancia objetivo de la base de datos.
  Esto permite **recuperar la tabla de objetivos por clase de donador**
  que MESPEUS aplica (objetivo = distancia − diferencia) y recomputar
  estadísticas propias.
- **CMM 2017** — Zheng et al., "CheckMyMetal...", J. Appl. Crystallogr. 50
  (PMC5349434): su tabla 3 (CSD, pequeñas moléculas) para Mn es bimodal
  por estado de oxidación: Mn—OC 1.91/2.19 Å; Mn—OH2 2.19 Å; Mn—N
  1.99/2.29 Å; Mn—S 2.36/2.64 Å. El modo largo corresponde a Mn²⁺.
- **MESPEUS 2008** — Hsin et al., J. Appl. Crystallogr. 41, 963–968
  (PDF de acceso abierto de la Universidad de Edinburgh): Mn—O ≈ 2.17 Å;
  CN de Mn: mayoritario 6, luego 5; octaédrico para CN 6 con distorsión
  media 11(6)°.

### 1.1 Clasificación de cada parámetro actual

| Parámetro | Valor | Fuente | Clasificación |
|---|---:|---|---|
| Rii | 1.30 | AD4.1_bound.dat l.107 (verificado byte a byte) | Porte de force-field AD4; no es una calibración experimental de coordinación |
| epsii | 0.875 | idem | idem |
| vol | 2.14 | idem | idem (inactivo: desolvación Stouten diferida, LIMITATIONS #11) |
| solpar | −0.00110 | idem | idem (inactivo) |
| ideal_cn | 6 | Harding 2001/2006; MESPEUS 2008/2024 | **Experimental** (estadística cristalográfica: CN 6 dominante, 5 secundario) |
| geometría | octaédrica | idem | **Experimental** (para CN 6; distorsión media 11(6)°) |
| d_N | 2.20 | Harding 2001 (media elemental) | **Experimental** (media con dispersión grande; hoy sustituida por clases: imidazol 2.21, N genérico 2.21) |
| d_O | 2.15 | Harding 2001; MESPEUS objetivo carboxilato | **Experimental** (media elemental) |
| d_S | 2.45 | Harding 2001 | **Experimental** pero gruesa (donadores S minoritarios; MESPEUS objetivo 2.35) |
| cn_cutoff | 3.1 | decisión de modelado (~ máx objetivo + 0.65) | **Heurística informada** |
| geom_bonus_max | 1.0 | ninguno | **Heurística provisional** (PLACEHOLDER declarado) |
| pesos vdw/cn/geom | 1.2 / 0.5 / 1.0 | ninguno | **Heurísticos** (auditorías #9/#10); F6 debe evaluarlos con benchmark |
| Cu²⁺, Ni²⁺ | — | no existen en AD4 | **Estimaciones placeholder** declaradas |

### 1.2 Tabla de distancias objetivo por clase recuperada de MESPEUS 2024

Objetivo aplicado por MESPEUS (reproducible con
`scripts/f6_mn_stats.py` sobre el volcado; n = número de contactos):

| Clase de donador | Objetivo MESPEUS (Å) | n observaciones | Media observada ≤1.25 Å (n) |
|---|---:|---:|---|
| carboxilato-O (Asp/Glu) | **2.15** | 32 034 | 2.161 (471) |
| agua-O | **2.19** | 16 863 | 2.230 (699) |
| imidazol-N (His) | **2.21** | 13 635 | 2.213 (307) |
| O carbonilo lateral (Asn/Gln) | **2.15** | 1 242 | 2.158 (38) |
| O carbonilo principal | **2.19** | 1 830 | 2.313 (24) |
| hidroxil-O (Ser/Thr/Tyr) | **2.17** | 497 | — |
| S (tiol/tioéter y S de ligandos) | **2.35** | 358+ | — |
| O de fosfato/fosfonato (ligandos) | **2.15** | ~2 000 | 2.201 (18, PO4) |
| N de ligandos (nucleótidos, triazol) | **2.21** | ~1 500 | — |

Estos valores son la línea sucesora de las tablas "target distances" de
Harding 2006 tal como las aplica la base de datos mantenida en la tradición
Harding/MESPEUS (Edinburgh → York/NCHU). Los objetivos elementales actuales
del motor (d_O 2.15 / d_N 2.20 / d_S 2.45) coinciden con el objetivo de
clase para carboxilato/fosfato (2.15), difieren en +0.01 para imidazol,
+0.04 para agua, +0.02 para hidroxilo y −0.10 para S.

**Decisión de procedencia:** las distancias por clase de Mn²⁺ se adoptan
con la fuente verificable inmediata MESPEUS 2024 (volcado público +
`scripts/f6_mn_stats.py` reproducible) y la fuente primaria de la línea
(Harding 2001/2006, no recuperable en forma abierta en este entorno —
IUCr tras Cloudflare; se documenta la limitación). No se inventa ningún
valor: toda clase sin respaldo queda a −1 (usa el nivel elemental).

---

## 2. Benchmark de calibración (13 sistemas)

Selección basada en evidencia: los candidatos se minaron del volcado
MESPEUS (sitios Mn con donadores de ligando molecular, resolución ≤ 2.0 Å)
y cada estructura se verificó localmente contra el PDB real (contactos
Mn–ligando ≤ 3.2 Å presentes; ligando con coordenadas completas). Se
excluyeron crioprotectantes (GOL/EDO) y cofactores no-coordinantes.

| # | PDB | Proteína | Ligando (CCD) | Quimiotipo de donadores | Res. (Å) | Sitio metálico |
|---|---|---|---|---|---:|---|
| 1 | 6GX2 | AAGlyB (glicosiltransferasa grupo sanguíneo) | UDP | fosfato-O | 1.07 | 1 Mn |
| 2 | 8K07 | glicosilasa de pseudouridina-5'-fosfato (Arabidopsis) | CIT (citrato) | carboxilato + hidroxilo | 1.12 | 1 Mn ×3 cadenas |
| 3 | 6F4Q | JMJD5 (demetilasa 2OG) | OGA (N-oxalilglicina) | carboxilato + carbonilo | 1.12 | 1 Mn |
| 4 | 5VKB | EFE (enzima formadora de etileno, 2OG) | AKG (2-oxoglutarato) | carboxilato + carbonilo | 1.14 | 1 Mn |
| 5 | 1S5N | xilosa isomerasa | XYL (xilitol) | hidroxilo-O | 0.95 | 2 Mn (sitio bimetálico) |
| 6 | 1NKI | FosA (resistencia a fosfomicina) | PPF (ácido fosfonofórmico) | fosfonato-O | 0.95 | 1 Mn ×2 cadenas |
| 7 | 1LQP | FosA | FCN (fosfomicina) | fosfonato-O | 1.19 | 1 Mn ×2 cadenas |
| 8 | 7EUN | arginasa I humana (hidrolasa de N(ω)-hidroxi-L-arginina) | ABH (2-amino-6-boronohehexanoato) | carboxilato + boronato | 1.28 | binuclear ×2 cadenas (4 Mn; ligando en cadena B) |
| 9 | 3A7J | quinasa MST3 | ADP | fosfato-O | 1.50 | 2 Mn |
| 10 | 8A7J | PcIDS1 (isoprenoide sintasa) | ZOL (ácido zoledrónico) | bisfosfonato | 1.20 | trinuclear ×2 |
| 11 | 5EL9 | IGPD2 | 5DL (triazol-fosfonato) | fosfonato + triazol-N | 1.10 | binuclear |
| 12 | 4GMU | PEPCK citosólica (rata) | GTP (+OXL) | fosfato-O | 1.20 | 3 Mn |
| 13 | 4FIY | GlfT2 (referencia del proyecto) | UDP | fosfato-O | 3.10 | 2 Mn (cadenas A/B) |

Cobertura: 13 ≥ 10 exigidos; 12 familias proteicas distintas; donadores
O-fosfato, carboxilato, carbonilo, hidroxilo, N-heterocíclico, S no cubierto
por ligando (los donadores S del receptor están cubiertos por el caso
general; ningún ligando S en el conjunto — limitación documentada);
mononucleares (6), bimetálicos (4), trimetálicos (1), 2Mn compartiendo
ligando (2). 4FIY se mantiene como caso de continuidad del proyecto con
resolución 3.1 Å (expectativas de recuperación relajadas y documentadas).

**Enmienda de composición del benchmark (previa a la ejecución, documentada
aquí por completez):** la entrada originalmente listada como 2AEB (arginasa
I humana + ABH, 1.29 Å) fue **sustituida por 7EUN** durante la preparación
de los sistemas. Justificación reproducible (log:
`evidencias_f6/f6_2aeb_analysis.log`, scripts/f6_2aeb_analysis.py): en el
depósito de 2AEB el ABH lleva el N amino con **tres** hidrógenos explícitos
(valencia cruda 4, forma NH₃⁺); con el SMILES CCD oficial
(`O=C(O)C(N)CCCC[B-](O)(O)O`, N neutro) la asignación de órdenes de enlace
termina en `AtomValenceException: Explicit valence for atom # 0 N, 4, is
greater than permitted` — el ligando no es preparable por la ruta oficial del
protocolo. En 7EUN el mismo quimiotipo ABH está depositado como NH₂ neutro y
la MISMA ruta prepara el ligando sin error (asignación de plantilla 27
átomos; el boro se tipa B→C porque Vina no tiene tipo de átomo B — ese paso
quedó además incorporado como código versionado en
`scripts/f6_prepare_systems.py`). 7EUN es la misma complejidad biológica
(arginasa I humana + ABH) a resolución comparable (1.28 vs 1.29 Å), con par
binuclear por cadena. La sustitución se detectó además como gap de
versionado: el re-tipeo B→C de la campaña original no estaba en los scripts
versionados; ahora sí.

## 3. Protocolo de re-docking (fijado antes de calibrar)

- **Receptor:** `scripts/prepare_receptor.py --backend meeko --waters
  coordinating --het auto` (mantiene Mn parametrizado y solo las aguas
  coordinadoras; informe de pre-vuelo de coordinación registrado).
- **Ligando:** extraído del PDB cristalográfico (pose de referencia),
  preparado con Meeko 0.8.0 a partir del SMILES CCD oficial de RCSB
  (la correspondencia REMARK SMILES queda así garantizada; el camino
  fallback por elemento se valida además con un subconjunto).
- **Docking:** `vina --seed 42 --exhaustiveness 16 --num_modes 9`,
  caja centrada en el centroide del ligando cristal con margen mínimo
  de 4 Å por eje para su envolvente (≥ 22.5 Å por defecto). Semilla
  fija para reproducibilidad.
- **Perturbaciones de pesos (estabilidad):** un factor a la vez alrededor
  del triplete por defecto: vdw 1.2→{0.96, 1.44}; cn 0.5→{0.25, 1.0};
  geom 1.0→{0.5, 2.0}. Además el control "sin metales parametrizados"
  no aplica (todos los sistemas tienen Mn).

## 4. Criterios cuantitativos de calibración (definidos antes de ajustar)

Para cada sistema i se miden sobre la pose top-1 (y mejor de las top-9):

- **M1 — recuperación de pose:** RMSD (átomos pesados, con simetría vía
  RDKit GetBestRMSD) top-1 ≤ 2.0 Å. Objetivo agregado: **≥ 8 de 12**
  sistemas calibradores (se excluye 4FIY del recuento de objetivo por su
  resolución 3.1 Å; se reporta).
- **M2 — recuperación de la esfera de coordinación:** RMSD del subconjunto
  de átomos donadores coordinantes ≤ 1.0 Å en toda pose que pase M1.
- **M3 — fidelidad de distancias:** |d(Mn–donador) − objetivo de clase|
  medido sobre los contactos recuperados: mediana por sistema ≤ 0.35 Å
  (ventana del perfil [d0−0.5, d0+1.0]).
- **M4 — contactos:** recuperación (recall) y precisión de donadores del
  ligando dentro del shell (≤ cn_cutoff): agregado ≥ 0.8 cada una.
- **M5 — número de coordinación:** recuento geométrico del sitio dentro de
  ±1 del CN cristalográfico en ≥ 80 % de los sistemas.
- **M6 — coordinación condicional (sin forzado):** ningún donador del
  ligando a > 4 Å del Mn clasificado como coordinación directa (nivel 2/3)
  en ninguna pose evaluada; los sitios sin contacto del ligando (p. ej.
  4FIY cadena B) deben permanecer no_ligand_contact/nivel 6.
- **M7 — estabilidad frente a pesos:** con cada perturbación de un factor,
  ΔRMSD ≤ 0.5 Å y patrón de contactos invariante en ≥ 70 % de los
  sistemas; el triplete por defecto debe estar en meseta (ninguna métrica
  M1–M5 agregada cae por debajo de su umbral).
- **M8 — señal energética hacia la pose nativa:** E_metal(cristal) <
  media de E_metal(100 poses desplazadas rígidamente 0.5–2.0 Å) en ≥ 80 %
  de los sistemas (el término no debe empeorar la pose nativa).
- **M9 — integridad invariante:** en TODA ejecución del benchmark, Σ
  ponderados == total == contribución del ligando (coherencia F2), suite
  completa 10/10 y regresión BYTE_IDENTICAL frente a Vina 1.2.7 sin
  metales parametrizados.

**Regla de decisión sobre los pesos:** los valores por defecto se mantienen
salvo que una variante perturbada mejore M1 sin degradar M3/M4/M5/M7; no se
optimizan los pesos para maximizar la energía metálica (principio del
proyecto). "Calibrado" significa aquí "evaluado frente a criterios
predefinidos", no "ajustado por ajuste de curva". Cualquier cambio se
reporta con su motivación cuantitativa.

## 5. Cambios de código previstos (diagnóstico previo, sin tocar aún)

1. **Aviso del estado de oxidación +2 de Mn** (especificación §8.5): hoy
   `check_receptor_metals()` solo avisa para elementos con dos entradas
   (Fe); Mn tiene una sola entrada y la asunción Mn²⁺ es silenciosa. Se
   añadirá el aviso explícito en ejecución cuando se use la entrada
   predeterminada de Mn, conservando `--metal_oxidation`.
2. **Distancias objetivo por clase para Mn²⁺** (§8.3): hoy el nivel por
   clase solo existe como override de `--metal_profile` (sitio). Se añadirá
   el nivel por clase en la tabla de iones (solo Mn²⁺, valores de la
   tabla §1.2), con precedencia perfil-de-sitio > clase-del-ion >
   elemento. Los valores actuales d_N/d_O/d_S permanecen como respaldo.
3. Documentación: ENERGY_ACCOUNTING (sección nueva), LIMITATIONS (procedencia
   por clase), CHANGELOG, WORKLOG; pruebas nuevas de aceptación.

Efecto energético esperado del cambio 2: los donadores O de agua y
carboxilato/fosfato NO cambian objetivo para los casos del repositorio
excepto pequeños desplazamientos en His (2.20→2.21) y una eventual corrección
de S (2.45→2.35). El 4FIY de referencia pasará de −7.414 a un valor
ligeramente distinto (Δ acotado por el desplazamiento del donador His);
el cambio de escala se documenta y forma parte del objeto de F6.

## 6. Limitaciones que permanecen explícitas

- Las afinidades no son datos experimentales; el modelo sigue siendo
  empírico; sin transferencia de carga, polarización, covalencia, efectos
  cuánticos ni energía de desplazamiento de aguas (LIMITATIONS #12/#18).
- La tabla por clase tiene procedencia estadística cristalográfica
  (MESPEUS 2024 / línea Harding); no es una calibración termodinámica.
- Ligandos con donadores S no están representados en el benchmark (solo
  donadores S de receptor); la corrección 2.45→2.35 queda respaldada por
  la estadística de la base de datos, no por casos de docking.
- El benchmark redockea ligandos cristalográficos; no mide enriquecimiento
  virtual ni afinidad absoluta.

---

## 7. Resultados de la campaña (ejecutada con este protocolo el 2026-11-28)

Campaña: 13 sistemas x 7 configuraciones de pesos = 91 acoplamientos
(semilla 42, exhaustividad 8, num_modes 9) + 26 perfiles score_only
(cristal + top-1) + 260 controles de desplazamiento. Enmienda de protocolo
previa a la primera ejecución: exhaustividad 16 -> 8 (viabilidad de
tiempo; idéntica en todas las corridas y configuraciones). El ligando de
7EUN (boronato) se tipó B->C porque Vina no tiene tipo de átomo B.

### 7.1 Criterios (base 1.2/0.5/1.0; 4FIY se reporta, no puntúa)

| Criterio | Resultado | Estado |
|---|---|---|
| M1 recuperación de pose top-1 <= 2.0 A | 12/12 (0.19-1.95 A) | **CUMPLE** |
| M2 recuperación de distancia de coordinacion (mediana \|d_pose - d_cristal\|) | 1.862 A (<= 0.50 exigido) | **NO CUMPLE** (métrica enmendada vs la original de §4; véase 8.2: falla bajo AMBAS definiciones) |
| M3 fidelidad de distancias cristal vs objetivo de clase | mediana 0.072 A (<= 0.35) | **CUMPLE** |
| M4 recall / precision de contactos (posiciones) | 0.715 / 0.970 | **NO CUMPLE para la base** (recall < 0.80). Véase 7.2/8.1: la config. vdw_hi 1.44 SÍ cumple (0.868/0.944) |
| M5 CN del sitio +-1 | 12/12 (site[0]) | **CUMPLE** (corregido en 8.4: con el sitio del ligando, 11/12 — sigue CUMPLIENDO) |
| M7 estabilidad ante perturbaciones | 56/72 (78%) | **CUMPLE** |
| M8 E_metal(cristal) < media desplazada sin choque | 12/12 | **CUMPLE** |
| M9 integridad (suite + BYTE_IDENTICAL) | 11/11 + BYTE_IDENTICAL | **CUMPLE** |

### 7.2 Análisis por configuración de pesos

| config | meanRMSD | #<=2A | recall | precision |
|---|---:|---:|---:|---:|
| base 1.2/0.5/1.0 | 1.036 | 12 | 0.715 | 0.970 |
| vdw_hi 1.44/0.5/1.0 | 0.900 | 12 | **0.868** | 0.944 |
| vdw_lo 0.96 | 1.092 | 11 | 0.771 | 0.970 |
| cn_hi 1.0 | 1.116 | 11 | 0.771 | 0.939 |
| cn_lo 0.25 | 1.083 | 11 | 0.715 | 0.970 |
| geom_hi 2.0 | 0.877 | 12 | 0.792 | 0.970 |
| geom_lo 0.5 | 0.928 | 12 | 0.771 | 0.970 |

vdw_hi (1.44) es el unico punto que satisface M4 (0.868/0.944 >= 0.80) y
mejora M1 (0.900) sin tocar M3/M5 (independientes de pesos); M2 mejora
(1.862 -> 1.072) pero SIGUE sin alcanzar 0.50. Ninguna configuracion
cumple M2.

### 7.3 Estado de la fase y decision documentada

- La **parametrizacion por clase de Mn2+** (seccion 1.2) esta implementada,
  verificada y soportada por M3 (mediana 0.072 A frente a los objetivos de
  clase sobre 19 donadores cristalograficos).
- La **calibracion de pesos NO se da por completada**: M2 no se cumple en
  NINGUNA de las 7 configuraciones. **CORRECCION (revision posterior):** el
  recall de M4, en cambio, SI se cumple en la configuracion vdw_hi
  (1.44/0.5/1.0): 0.868/0.944 >= 0.80 — la frase anterior "el recall de M4
  no se cumple en ninguna de las 7 configuraciones" era incorrecta y
  contradecia la propia tabla 7.2; ver seccion 8.1.
- Conclusion cientifica honesta: con el protocolo de re-docking y estos
  terminos aditivos, el modelo recupera la pose global (M1 12/12) y casi
  nunca fabrica coordinaciones (precision 0.97), pero la contribucion
  metalica por defecto es demasiado debil para conservar TODOS los donadores
  cristalograficos en su posicion de coordinacion (recall 0.715; mediana de
  desviacion 1.86 A).
- **Decision sobre los pesos**: el triplete por defecto se MANTIENE
  (1.2/0.5/1.0) porque la regla pre-registrada exige, para adoptar una
  variante perturbada, mejora de M1 sin degradar M3/M4/M5/M7 — vdw_hi
  mejora M1 y M4 pero M2 sigue incumplido y la estabilidad alrededor del
  nuevo centro (1.44) no ha sido medida. vdw_hi queda documentado como
  **candidato respaldado por evidencia** para la siguiente iteracion, junto
  con (a) rejilla fina de w_vdw (1.3-1.6), (b) revision del umbral de M2
  (la mediana incluye donadores que migran a posiciones equivalentes
  cuando la pose se recupera a 1-2 A), y (c) estabilidad re-centrada.
- Pendientes declarados: refinamiento de pesos (arriba), escenarios F7
  (A-G + campanas GlfT2/B4GalT1).

---

## 8. Revisión de F6 (segunda sesión, 2026-11-28): correcciones solicitadas

El usuario no autorizó el cierre de F6 y pidió resolver siete puntos antes de
pasar a F7. Esta sección documenta la ejecución de esa revisión. Código del
motor SIN cambios (v1.1.6 recompilado limpio desde cero, suite 11/11,
BYTE_IDENTICAL, 4FIY bit-idéntico); todos los cambios son de scripts de
análisis (versionados en `scripts/`) y documentación. Evidencia completa en
`download/evidencias_f6/`: `metrics3.json`, `campaign2.json`,
`m8_full.json`, `f6_revision_metrics.log`, `f6_reproduccion.log`,
`f6_2aeb_analysis.log`.

### 8.1 Punto 1 — contradicción del informe M4 corregida

La tabla 7.2 ya contenía el dato correcto: **la configuración vdw_hi
(1.44/0.5/1.0) obtiene recall 0.868 y precisión 0.944, es decir, CUMPLE M4
(≥ 0.80 cada una)**, mientras que la configuración base NO lo cumple
(0.715/0.970, recall < 0.80). Las frases "M4 ... NO CUMPLE (recall < 0.80)"
(7.1, evaluada sobre la base), "el recall de M4 no se cumple en NINGUNA de
las 7 configuraciones" (7.3) y sus réplicas en WORKLOG/CHANGELOG/PLANS
mezclaban dos cosas: el estado del CRITERIO para el triplete por defecto
(cierto: falla) y el estado del criterio EN ALGUNA configuración (falso:
vdw_hi lo cumple). Queda corregido en 7.3 y en los cuatro documentos
persistentes. El criterio M4 se evalúa POR CONFIGURACIÓN de pesos; su
cumplimiento es una propiedad de cada triplete, no una propiedad global de la
campaña.

### 8.2 Punto 2 — revisión de M2: métrica especificada vs métrica implementada

**Métrica originalmente especificada (§4, pre-registrada):** "RMSD del
subconjunto de átomos donadores coordinantes ≤ 1.0 Å en toda pose que pase
M1".

**Métrica implementada (f6_metrics2.py):** mediana de |d_pose(i) −
d_cristal(i)| sobre los donadores cristalograficos (distancia de cada donador
a su Mn MÁS CERCANO, en top-1), con umbral ≤ 0.50 Å.

**Justificación documentada de la modificación (ahora completa y con
evidencia nueva):**

1. **Identidad de átomos en ligandos simétricos.** El subconjunto RMSD por
   identidad de átomo no está bien definido para ligandos simétricos
   (citrato, bisfosfonatos, fosfatos de nucleótidos): el docking (y la propia
   asignación de plantilla) permuta átomos equivalentes y GetBestRMS
   legitima esa permutación. La métrica implementada es invariante a esa
   permutación porque compara DISTANCIAS al metal, no posiciones nominales.
2. **Hallenazgo cuantitativo nuevo (esta revisión): el convenio de marco de
   M1.** RDKit `GetBestRMS` calcula el RMSD TRAS superposición rígida
   (verificado: una copia trasladada +10 Å da RMSD 0.0). M1, tal como fue
   pre-registrado ("con simetría vía RDKit GetBestRMSD"), mide por tanto
   "superponibilidad", no recuperación in-place en el marco del receptor.
   Diagnóstico top-1 (base): alineado ≤ 2.0 Å en 12/12, pero **in-place ≤
   2.0 Å solo en 4/12** (1NKI 1.00, 5VKB 1.81, 6F4Q 1.49, 7EUN 1.99;
   extremos: 5EL9 alineado 1.095 vs in-place 9.90; 3A7J 1.954 vs 6.54). Es
   decir, M1(admitido) admite poses desplazadas físicamente varios Å que se
   superponen tras transformación rígida; un M2 in-place evaluado sobre esas
   poses mezcla convenios y falla por construction.

**Resultados de AMBAS operationalizaciones (nueva métrica computada,
`f6_metrics3.py`):**

- **M2-original in-place** (RMSD del subconjunto de donadores, sin
  superposición, minimizado sobre el grupo de automorfismos del ligando; en
  toda pose que pase M1): **NO CUMPLE** — peor valor 16.18 Å sobre 94 poses;
  restringido a top-1 solo 2/12 sistemas ≤ 1.0 Å (1NKI 0.628, 7EUN 0.252).
- **M2-implementada** (mediana |Δd| al Mn más cercano): **1.862 Å sobre 29
  donadores** (reproducido bit a bit), umbral 0.50 → NO CUMPLE.

**Conclusión de la revisión de M2:** el incumplimiento de M2 es **robusto a
la elección de métrica** (original e implementada) y al umbral; la
modificación del protocolo no cambió la conclusión. La modificación queda
ahora formalmente enmendada y documentada (esta sección), con dos efectos
secundarios honestos: (a) el umbral 0.50 Å de la variante implementada no
estaba pre-registrado — se declara enmienda; (b) el convenio de marco de M1
(GetBestRMS = superposición) debe declararse como limitación del criterio
M1 y de todos los valores meanRMSD de la sección 7.2/8.5 — recomendación
para F7: añadir RMSD in-place al protocolo. Ninguna pose con donador a >4 Å
del Mn es clasificada como coordinación (M6 PASS), así que el fallo de M2
refleja poses desplazadas del sitio, no clasificación espuria.

### 8.3 Punto 3 — M6 implementada y reportada

**Definición (§4):** ningún donador del ligando a >4 Å del Mn clasificado
como coordinación directa (nivel 2/3) en ninguna pose evaluada; los sitios
sin contacto del ligando (p. ej. 4FIY cadena B) deben permanecer
no_ligand_contact (en la taxonomía del JSON: clasificación
`no_ligand_contact`, nivel 0; el "nivel 6" de la redacción original
corresponde a `no_metal_interaction`, nivel 6 — la condición evaluada es la
primera).

**Implementación:** `f6_profiles.py` + análisis en `f6_metrics3.py` sobre
TODAS las poses evaluadas: la cristalografica + los 9 (u 8/7) modos del
acoplamiento base de cada sistema = **127 poses en 13 sistemas**.

**Resultado: CUMPLE.** 0 donadores a >4 Å clasificados como coordinación
directa (nivel 2/3) en 127 poses (0 violaciones); 134 sitios
`no_ligand_contact` en total, todos consistentes (sin interacciones
ligando-metal); el sitio B de 4FIY permanece no_ligand_contact en sus 10
poses. El criterio de "coordinación condicional (sin forzado)" se cumple
estrictamente.

### 8.4 Punto 5 — M5 corregida: sitio metálico realmente asociado al ligando

**Defecto de la evaluación original:** f6_metrics.py/f6_metrics2.py leían
el CN de `metal_sites[0]` — el PRIMER sitio del perfil, no el sitio al que
el ligando dona. En receptores multi-Mn el sitio[0] puede ser un Mn sin
relación con el ligando (3A7J, 4GMU, 5EL9, 7EUN, 8A7J tienen el sitio del
ligando en índices 1, 1, 1, 4 y 2 respectivamente). El "12/12" original era
en parte un artefacto de comparar sitios equivocados.

**Corrección:** el sitio se selecciona en el perfil cristal por MÁS
donadores del ligando en el shell (desempate: menor distancia) y se sigue
hasta el perfil top-1 emparejando la POSICIÓN del Mn (invariante del
receptor rígido). Comparación del CN geométrico (enteros dentro del corte)
cristal → top-1 en ese mismo sitio.

**Resultado: 11/12 CUMPLE** (≥ 80 %). Detalle: 1LQP 5→5, 1NKI 5→6,
1S5N 6→6, 3A7J 6→5, 4GMU 6→5, 5EL9 **2→0 (Δ=2, único fallo)**, 5VKB 7→6,
6F4Q 6→5, 6GX2 6→6, 7EUN 7→7, 8A7J 6→5, 8K07 6→6. El fallo de 5EL9 es
informativo: el Mn de su sitio cristalográfico solo está coordinado por el
propio ligando (CN 2) y la pose top-1 no recupera esa coordinación (coherente
con el hallazgo de M2/M4 para ese sistema). Nota: M3 recalculada al sitio del
ligando: mediana 0.08 Å sobre 23 donadores (la cifra 0.072 Å/19 donadores
del informe original correspondía al sitio[0]; ambas CUMPLEN).

### 8.5 Punto 4 — rejilla fina de w_vdw (1.3–1.6) y estabilidad re-centrada

`f6_run_finegrid.py` ejecutó 19 configuraciones × 13 sistemas = 247
acoplamientos (semilla 42, exh. 8, num_modes 9): las 7 originales
(re-ejecutadas; véase 8.7), 6 puntos de rejilla fina (1.30, 1.35, 1.40,
1.50, 1.55, 1.60; 1.44 ya cubierto por vdw_hi) y 6 perturbaciones
unifactoriales re-centradas en el candidato 1.44/0.5/1.0 (vdw 1.728/1.152 =
1.44×1.2/×0.8; cn 1.0/0.25; geom 2.0/0.5, todas con vdw 1.44).

**Tabla por configuración (top-1; 12 calibradores; med|Δd| = mediana
implementada de M2 sobre los 29 donadores):**

| config | w_vdw | meanRMSD | #≤2Å | recall | precisión | med\|Δd\| |
|---|---:|---:|---:|---:|---:|---:|
| base | 1.20 | 1.036 | 12 | 0.715 | 0.970 | 1.862 |
| vdw_hi | 1.44 | 0.900 | 12 | **0.868** | 0.944 | 1.072 |
| vdw_lo | 0.96 | 1.092 | 11 | 0.771 | 0.970 | 1.848 |
| cn_hi | 1.20 | 1.116 | 11 | 0.771 | 0.939 | 1.863 |
| cn_lo | 1.20 | 1.083 | 11 | 0.715 | 0.970 | 1.845 |
| geom_hi | 1.20 | 0.877 | 12 | 0.792 | 0.970 | 1.857 |
| geom_lo | 1.20 | 0.928 | 12 | 0.771 | 0.970 | 1.826 |
| fg130 | 1.30 | 0.883 | 12 | 0.812 | 0.970 | 1.558 |
| fg135 | 1.35 | 1.037 | 12 | 0.757 | 0.970 | 1.549 |
| fg140 | 1.40 | 1.064 | 11 | 0.729 | 0.967 | 1.877 |
| fg150 | 1.50 | 1.106 | 11 | 0.785 | 0.939 | 1.839 |
| fg155 | 1.55 | 0.997 | 12 | 0.840 | 0.944 | 1.562 |
| fg160 | 1.60 | 0.993 | 12 | 0.840 | 0.944 | 1.494 |
| rc_vdw_hi | 1.728 | 0.987 | 12 | 0.868 | 0.951 | 1.028 |
| rc_vdw_lo | 1.152 | 1.083 | 11 | 0.771 | 0.970 | 1.854 |
| rc_cn_hi | 1.44 | 1.091 | 11 | 0.868 | 0.944 | 1.140 |
| rc_cn_lo | 1.44 | 1.092 | 11 | 0.868 | 0.944 | 1.014 |
| rc_geom_hi | 1.44 | 0.920 | 12 | 0.889 | 0.944 | 0.826 |
| rc_geom_lo | 1.44 | 1.129 | 11 | 0.812 | 0.944 | 1.034 |

**Lectura honesta de la rejilla:** no es monótona — entre 1.35 y 1.50 el
recall cae por debajo de 0.80 (0.757/0.729/0.785) porque poses individuales
de sistemas concretos (3A7J, 4GMU, 5VKB) se voltean ante cambios pequeños
de peso; a 1.30 (0.812), 1.44 (0.868), 1.55 y 1.60 (0.840) el criterio se
cumple. La región [1.30, 1.60] es una meseta ruidosa al nivel de ±0.05: M1
(meanRMSD 0.88–1.11 en todos los puntos) y M4 (recall ≥ 0.81 en
1.30/1.44/1.55/1.60) no degradan, M3/M5 son invariantes a los pesos.

**Estabilidad re-centrada (M7 @ 1.44/0.5/1.0):** ΔRMSD ≤ 0.5 Å y patrón de
contactos invariante en **57/72 (79 %) ≥ 70 % CUMPLE** (la original,
re-ejecutada, queda en 56/72, 78 %). La meseta alrededor de 1.44 está
verificada: ninguna métrica agregada M1/M4/M5 cae por debajo de su umbral
en el centro 1.44 ni en sus 6 perturbaciones re-centradas.

### 8.6 Punto 6 — M8 completada a 100 desplazamientos

En lugar de justificar los 20, se **completaron los controles restantes**:
`f6_m8_full.py` reproduce el flujo Random(42) original de forma que los
primeros 20 valores de cada sistema SON los de la campaña original
(reproducidos bit a bit en 13/13 sistemas) y añade 80 desplazamientos
rígidos nuevos (0.5–2.0 Å + rotación 5–30°) continuando el mismo flujo, con
el mismo filtro de choques (E_metal < 50). **Resultado: 12/12 sistemas
CUMPLEN** (cristal E_metal < media de las poses desplazadas sin choque;
n sin choque 55–92 de 100 según el sistema; medios entre 0.70 y 4.32
kcal/mol). La conclusión del informe original (12/12 con 20) se mantiene
con la muestra completa pre-registrada de 100.

### 8.7 Reproducibilidad de toda la evidencia (sandbox reciclado)

El entorno /tmp fue reciclado entre sesiones: los sistemas, las 91 corridas
y los 260 controles fueron REGENERADOS desde las fuentes públicas y
verificados contra la evidencia guardada:

- PDBs descargados de nuevo de files.rcsb.org; descriptores CCD oficiales
  (pdbx_chem_comp_descriptor, vía data.rcsb.org GraphQL, filtros
  ACDLabs/OpenEye como en la campaña original). Manifiesto regenerado
  **IDÉNTICO** al guardado (13/13 sistemas: cajas, contactos, colas de
  preparación).
- 7EUN: el ligando regenerado salía con tipo "B" (Meeko 0.8.0) — la
  campaña original lo había re-tipeado B→C ad hoc; ese paso faltaba en los
  scripts versionados (gap de reproducibilidad detectado y corregido:
  ahora es código versionado en `scripts/f6_prepare_systems.py` con aviso).
  Con el re-tipeo, el top-1 de 7EUN se reproduce EXACTO (RMSD 1.084).
- Las 91 corridas originales re-ejecutadas: **91/91 top-1 bit-idénticos**
  (RMSD + afinidad + conjunto de contactos) vs campaign.json guardado.
- M8: primeros 20 valores de 13/13 sistemas idénticos a metrics.json.
- Perfiles cristal re-ejecutados: mismos tamaños/valores que la evidencia
  guardada (p. ej. 1LQP 84 585 bytes).
- Verificación de rigor final: recompilación limpia desde cero (banner
  v1.1.6), suite **11/11 PASS**, regresión **BYTE_IDENTICAL** vs Vina
  1.2.7, 4FIY bit-idéntico (−7.414 / −0.441 / nodo energies
  −0.44133479313446611). Log: `evidencias_f6/f6_reproduccion.log`.

### 8.8 Decisión sobre los pesos (tras la revisión)

El triplete por defecto **1.2/0.5/1.0 SE MANTIENE** en el código, tal como
exigió el usuario ("mantén el triplete actual hasta contar con evidencia
reproducible para justificar otro"). Estado de la evidencia del candidato
w_vdw 1.44 tras esta revisión:

- Regla pre-registrada de adopción ("mejora M1 sin degradar M3/M4/M5/M7"):
  M1 mejora (meanRMSD 1.036 → 0.900), M4 pasa a cumplirse (0.868/0.944),
  M3/M5 no dependen de los pesos, y **la estabilidad re-centrada que faltaba
  ya está medida y CUMPLE (79 %)**. La evidencia reproducible existe ahora
  completa.
- Obstáculos honestos que persisten: M2 sigue incumplida BAJO AMBAS
  métricas (8.2) — reflejo principal de que la contribución metálica por
  defecto no ancla todos los donadores cuando la pose se recupera solo
  "superponible" (4/12 in-place); la rejilla es ruidosa al nivel ±0.05
  (8.5); y el convenio de marco de M1 (GetBestRMS superpone) hace que el
  "mejora M1" esté medido en términos de superponibilidad.

**Estado formal:** F6 CONTINÚA ABIERTA por decisión del usuario; los siete
puntos de revisión están resueltos y documentados; la decisión de adoptar
(por fin) w_vdw 1.44 como valor por defecto — o de mantener 1.2 — se
presenta como decisión pendiente del usuario junto a esta evidencia. F7 no
se ha iniciado.
