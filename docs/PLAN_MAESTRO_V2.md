# PLAN MAESTRO — VINA-ION-MANGANESO V2

**Proyecto:** Vina-Ion-Manganeso V2
**Código base:** Vina-Ion-Metal 1.1.7-dev (etapas 1–3 cerradas)
**Motor original:** AutoDock Vina 1.2.7 (referencia inmutable, test BYTE_IDENTICAL)
**Ion objetivo:** Manganeso divalente (Mn²⁺)
**Documento:** orden maestra de desarrollo, corrección, calibración y validación científica.
Este plan incorpora la orden original del proyecto **más los seis parches del dictamen de
verificación independiente** (ver §0 y las secciones marcadas `[PARCHE n]`).

---

# 0. ORIGEN Y DIFERENCIAS RESPECTO DE LA ORDEN ANTERIOR

Este plan parte de la orden maestra del proyecto y la corrige en seis puntos que la
verificación independiente del código 1.1.7-dev identificó como lagunas. Cada parche se
marca `[PARCHE n]` en la sección correspondiente. Resumen:

| # | Laguna de la orden anterior | Parche | Sección |
|---|---|---|---|
| 1 | Sin plan B si los insumos I5–I12 nunca llegan → V2 inalcanzable | Vía de reconstrucción autorizada **F6b** desde fuentes públicas (MESPEUS 2024, RCSB) | §6.4 |
| 2 | La regla de parada (§14) obligaría a revertir la corrección P0 porque rompe tests que codifican el defecto | Excepción documentada de actualización de fixtures defectuosos | §14.1 |
| 3 | §3.4 ambiguo: "donador sin parametrización" no es una decisión ejecutable | Política energética cerrada para S=O, [n-], imidazolio | §3.4.1 |
| 4 | M2 ≤ 0.50 Å exigido sin política de fallo → bloqueo eterno silencioso | Árbol diagnóstico y desenlace honesto (liberación con limitación caracterizada) | §9.1 |
| 5 | Campaña de ~2.000 dockings ejecutable por sesiones → atajo previsible: reducir protocolo silenciosamente | Regla de desviación de protocolo declarada | §8.0 |
| 6 | Específicos sin verificar (PDB 4FIY, cifras históricas de metrics3.json, población del estadístico S) | Verificación previa obligatoria de cada específico | §10.2, §6.5 |

**Regla de honestidad que gobierna todo el plan:** ningún prompt puede garantizar M2 ≤ 0.50 Å;
eso lo decide la física del modelo. Lo que este plan garantiza es que el resultado sea
*o* V2 validada, *o* un BLOCKED/diagnóstico honesto y accionable. Ese es el estándar de
cierre y no se negocia.

---

# 1. MISIÓN Y OBJETIVO FINAL

Continuar el desarrollo de Vina-Ion-Metal 1.1.7-dev hasta obtener:

**VINA-ION-MANGANESO V2**

Una herramienta reproducible, matemáticamente consistente, químicamente fundamentada y
estructuralmente validada para estudiar interacciones de coordinación entre Mn²⁺ y
moléculas ligantes mediante docking molecular: reconocimiento de centros metálicos,
identificación química de donadores, diferenciación de coordinación auténtica frente a
contactos de proximidad, evaluación de distancias, ocupación y geometría de la esfera,
incorporación a la función de puntuación, coherencia energética durante el docking y la
optimización, recuperación de poses cristalográficas, y conservación íntegra del
comportamiento convencional de AutoDock Vina 1.2.7 cuando no existan interacciones
metálicas parametrizadas.

No se declara V2 terminado hasta demostrar estas capacidades con pruebas automatizadas y
resultados estructurales reproducibles.

---

# 2. CONSERVACIÓN DE LA ARQUITECTURA Y TRABAJO ANTERIOR

La versión 1.1.7-dev contiene correcciones matemáticas y químicas de etapas anteriores
(F1–F5.1) que deben preservarse: identificación individual de centros (`metal_grid_index`),
contabilidad energética ponderada/sin ponderar, transición radial quíntica, shell compacto
C², softplus estable de `metal_pair_cap`, derivadas analíticas coherentes, parser SMILES
sin RDKit, correspondencia SMILES↔PDBQT, clasificación por grafo molecular, taxonomía de
siete niveles, `sphere_geometry_metric`, política LENIENT/STRICT y corrección de segunda
esfera.

Cualquier modificación que afecte estos componentes debe justificar su necesidad y superar
las pruebas de regresión correspondientes. No se reinician implementaciones, no se
eliminan funcionalidades, no se simplifican pruebas.

## 2.1. Línea base inmutable

Ya ejecutado al crear este repositorio (ver `MANIFIESTO_LINEA_BASE.md`):

1. ZIP 1.1.7-dev original conservado: SHA-256 `7d8e3c5962d821dbcd10ddc4555303135a19cd4f868bee938eeefe8eaa039a7c`.
2. Manifiesto de los 184 archivos del árbol original.
3. Hash del árbol de código (excluye `core` y objetos): `75dc2eff2694ba706120878b6f1e90ac815afa690538209b30ba5c31717404be`.
4. Resultados de la suite original conservados (13/13 PASS + BYTE_IDENTICAL).
5. Este repositorio es la rama de desarrollo separada; la línea base no se sobrescribe.

---

# 3. ETAPA PRIORITARIA P0 — CORRECCIÓN DEL RECONOCIMIENTO QUÍMICO

El reconocimiento químico es la función fundamental. Un modelo energético matemáticamente
correcto no tiene validez si selecciona un átomo que no es un donador químicamente
apropiado.

Archivos principales: `src/lib/metal_scoring.cpp`, `src/lib/ligand_smiles.cpp/.h`,
`src/lib/parse_pdbqt.cpp/.h`, `src/lib/metal_parameters.cpp`, `src/lib/interaction_profile.cpp`.

## 3.1. Diferenciar los nitrógenos del imidazol

**Defecto verificado (auditoría + verificación independiente):** `is_imidazole_nitrogen()`
admite por igual el N piridínico `n` y el pirrólico `[nH]` del imidazol; ambos producen
la misma contribución (−0.483 kcal/mol en el fixture). Incorrecto: en imidazol neutro el
pirrólico usa su par en la aromaticidad; el piridínico conserva el par disponible.

Corregir `is_imidazole_nitrogen()` usando la información que el parser ya proporciona:
`hcount`, carga formal, aromaticidad, conectividad, tipo y índice molecular.

Comportamiento esperado:

| Nitrógeno | Tratamiento esperado |
|---|---|
| Imidazol piridínico neutro `n` | Potencial donador |
| Imidazol pirrólico `[nH]` neutro | NO donador directo |
| `[n-]` | NO admitido por defecto hasta evidencia (representación/valencia anómalas) |
| `[nH+]` / piridinio | NO admitido como donador directo |
| Imidazolio (ambos N protonados) | Excluido: evaluar estado de protonación antes de admitir |

No implementar una regla simplista basada únicamente en el número de N del anillo:
comprobar aromaticidad, hidrogenación, carga formal y valencia.

**Prueba A/B obligatoria.** Con el mismo anillo `c1cnc[nH]1`, mapear individualmente los
dos nitrógenos al átomo del ligando PDBQT y demostrar: (1) el piridínico es reconocido
candidato donador; (2) el pirrólico neutro no es reconocido como donador directo;
(3) sus clasificaciones difieren; (4) la contribución energética corresponde al átomo
correcto; (5) coincide con el control químico esperado.

## 3.2. Recuperar el reconocimiento de la piridina

**Defecto verificado:** la vía química clasifica hoy el N de piridina (`n1ccccc1`) como
`other_N` (no donador). Incorrecto: la piridina coordena a través de su par disponible.

Incorporar clasificación específica `pyridine_N`: N aromático, anillo de seis miembros,
estado de protonación compatible (excluye piridinio), carga formal adecuada, conectividad
correcta.

### Parametrización provisional

Sin estadística MESPEUS específica para esta clase, usar el parámetro genérico de
nitrógeno `d_N = 2.20 Å` (Harding), **identificando expresamente que es un respaldo
elemental, no una estadística específica de piridina**. No inventar una distancia nueva.
La clase `pyridine_N` comparte por tanto el slot de distancia de `imidazole_N` en el
modelo actual (ambas usan d_N elemental cuando no hay override); la distinción es de
**identidad química reportada**, no de target energético.

## 3.3. Corregir la clasificación de los átomos de azufre

**Defecto verificado:** cualquier S cae hoy en `thiol_S`, incluido el S de un sulfóxido
(DMSO), cuyos enlaces reales son S=O + S-C. Separar dos operaciones: (A) capacidad química
de participar como donador; (B) clase energética asignable según parametrización disponible.

Clasificación de S según su entorno real en el grafo:

- **Tioles/tiolatos** (S-H, S⁻) y **tioéteres** (S-C-C, p. ej. Met): clase energética
  común `thiol_S` — MESPEUS 2024 aporta UNA estadística de S para Mn²⁺ (2.35 Å, n = 358+);
  no inventar distancias separadas. La identidad química real (cisteína, metionina, …)
  se documenta por separado.
- **S de sulfóxido/sulfona/sulfonamida** (S con doble enlace a O): NO hereda
  automáticamente `thiol_S`. El S de S=O es un donador débil/excepcional; sin respaldo
  estadístico propio, queda como `other_S` (no admitido por la vía química; la admisión
  puede llegar solo por XS si el tipo lo respalda).
- Otros grupos sulfurados: fallback `other_S`.

`[PARCHE 3 — ver §3.4.1]` La decisión S=O queda cerrada en la política energética única.

## 3.4. Corregir la clasificación de oxígenos S=O

**Defecto verificado:** los O doblemente enlazados a S (sulfóxidos, sulfonas,
sulfonamidas) heredan hoy `carbonyl_O` (2.15 Å, estadística del carbonilo amídico).
Incorrecto: no es la misma población estadística.

Crear clasificación diferenciada `sulfoxide_O` (O=S con un O) y `sulfone_O` (O=S(O) con
dos O). Son sitios potencialmente donadores, pero la disponibilidad de una clasificación
no implica distancia calibrada.

### Pruebas obligatorias

DMSO, sulfona, sulfonamida, dimetil sulfuro, cisteína, metionina: demostrar que ningún
O S=O recibe `carbonyl_O` y ningún S de S=O recibe `thiol_S` automáticamente.

## 3.4.1. [PARCHE 3] Política energética cerrada para casos sin parametrización específica

La orden anterior ofrecía dos salidas ambiguas para los O de S=O ("respaldo elemental
cuando proceda" o "donador sin parametrización"). **Política única y ejecutable:**

| Caso | Clase | Target de distancia | Admisión como donador |
|---|---|---|---|
| O de sulfóxido (un O=S) | `sulfoxide_O` | `d_O` elemental = 2.15 Å (Harding), **fallback documentado** | Sí, vía química |
| O de sulfona/sulfonamida (dos O=S) | `sulfone_O` | `d_O` elemental = 2.15 Å (Harding), **fallback documentado** | Sí, vía química |
| S de sulfóxido/sulfona | `other_S` | ninguno (fuera de la clase thiol_S) | No por vía química; solo XS si el tipo lo respalda |
| N piridínico de imidazol | `imidazole_N` | 2.21 Å (MESPEUS n = 13 635) | Sí |
| N de piridina | `pyridine_N` | `d_N` elemental = 2.20 Å (Harding), fallback documentado | Sí |
| `[nH]` pirrólico | `other_N` | ninguno | No directo |
| `[n-]` | `other_N` | ninguno | No por defecto, hasta evidencia |
| `[nH+]` / piridinio / imidazolio | `other_N` | ninguno | No |

Justificación: el respaldo elemental de Harding (d_O = 2.15 Å para Mn²⁺–O) es la mejor
estimación disponible para un O donador real cuya subclase carece de estadística MESPEUS
propia; aplicarlo es preferible a dejar al donador sin término (lo subestimaría frente a
un O amídico) y es científicamente honesto si se etiqueta como fallback. El JSON de perfil
reporta la clase real (`sulfoxide_O`/`sulfone_O`), de modo que la incertidumbre queda
explícita en los informes. Prohibido usar la distancia 2.15 Å **del carbonilo amídico
como sustituto** — la coincidencia numérica con d_O elemental es casual y debe quedar
documentada como tal.

## 3.5. Validación de la subdivisión de carbonilos

Conservar `carbonyl_O`: 2.15 Å (MESPEUS amida lateral, n = 1242) y
`carbonyl_backbone_O`: 2.19 Å (n = 1830).

`test_carbonyl_classes()` existe pero está ubicada después de `main()` y nunca se
ejecuta. Corregir su ubicación, reemplazar cualquier `--ligand /dev/null` por fixtures
moleculares válidas, y hacer que la prueba demuestre la selección energética real de las
distancias objetivo (identificación, distancia, energía, gradiente, mínimo del potencial
y diferenciación entre ambas clases), no solo etiquetas en el JSON.

---

# 4. ETAPA P0 — CORREGIR LA DISCREPANCIA ENTRE EL SCORE Y EL PERFIL JSON

**Defecto verificado numéricamente:** el scoring usa `metal_cn_shell_weight_compact()`
(sigmoide × taper quíntico C²) mientras `interaction_profile.cpp` sigue usando
`metal_cn_shell_weight()` (sigmoide histórica). Para un donador a 3.0 Å (cutoff 3.1 Å):
perfil 0.001773 vs scoring 0.000372 — diferencia ≈ 4.76×. El perfil no describe la
magnitud que el motor calcula.

**Corrección obligatoria:** sustituir las llamadas antiguas en `smooth_weight` y
`coordination_number.movable_smooth` (interaction_profile.cpp:321 y :353) por la misma
función compacta que usa el motor. Centralizada en `metal_scoring.h` (ya lo está); el
perfil debe consumirla — no mantener dos definiciones de la misma magnitud.

**Prueba obligatoria:** donadores a 2.15, 2.70, 2.90, 3.00, 3.05, 3.10 Å y más allá del
corte; para cada distancia, coincidencia entre el valor de scoring y el del JSON dentro
de la tolerancia de precisión. **[PARCHE — tolerancia definida]**: coincidencia de
función `≤ 1e-9` relativo (misma función, mismo valor) y valores reportados en JSON
redondeados a `≤ 1e-6`.

---

# 5. ETAPA P1 — INFRAESTRUCTURA, COMPILACIÓN Y DISTRIBUCIÓN

## 5.1. Unificar la versión del programa

**Defecto verificado:** tres identificadores incoherentes — `v1.1.6` en el banner del
ejecutable (main.cpp, CMakeLists y build_sandbox.sh), `1.1.7-dev` en los documentos de
estado, `v1.0.0` en el banner de citación. Implementar una única fuente de verdad:

- Archivo `VERSION` (fuente única): `1.1.7-dev`.
- CMake lee `VERSION`, usa núcleo numérico `1.1.7` en `project(VERSION …)` y define
  `VINA_VERSION_FULL` con el sufijo `-dev` (nunca pasar un sufijo no numérico a
  `project(VERSION …)`).
- Header generado `src/lib/version.h` consumido por main.cpp y split.cpp.
- Todos los banners (arranque, citación, `--version`) consumen la misma fuente.
- Banner objetivo: `Vina-Ion-Manganeso 1.1.7-dev (based on AutoDock Vina 1.2.7)`.
  El nombre comercial V2 se reserva a la liberación final (§15).

## 5.2. Integrar las pruebas en CTest

CTest registra hoy 7 de las categorías existentes. Registrar las 14: energy_accounting,
metal_gradient, final_score_metal, unparametrized_metal, cn_detection, metal_profile,
multi_site_profile, donor_chemistry, taxonomy_geometry, f6_class_targets,
regression_no_metal, chain_filter, chemistry_first, carbonyl_classes **y los nuevos tests
químicos** (donor_element_matrix, profile_cn_consistency, imidazole_ab, so_chemistry).
Inventario único verificable, sin duplicación.

### Tratamiento de SKIP

La ausencia de la referencia Vina 1.2.7 debe generar SKIP explícito:
`set_tests_properties(regression_no_metal PROPERTIES SKIP_RETURN_CODE …)` o mecanismo
equivalente que el test ya implementa (exit 0 con mensaje `^SKIP` que el runner cuenta
como SKIP). Un script que no ejecutó la prueba nunca devuelve código cero contado como
PASS.

## 5.3. Dependencias de compilación

`scripts/build_sandbox.sh` debe usar `-MMD -MP` e incorporar los archivos `.d`, de modo
que tocar `site_info`, `metal_scoring.h` u otro encabezado recompile todos los objetos
dependientes (el WORKLOG 1.1.7 registra un fallo ABI por objetos obsoletos). Unificar el
estándar C++ (C++17 en CMake, scripts y CI) manteniendo compatibilidad con la base.

**[PARCHE — anclaje del entorno]** §12.5 exige reproducibilidad: el manifiesto de la
línea base y el workflow de CI registran versión del compilador y de Boost (1.83);
`docs/INSTALL.md` documenta la compilación verificada con g++ y Boost 1.83.

## 5.4. Limpieza del empaquetado

El árbol de este repositorio ya nace limpio: sin `core` (692 MB de volcado de memoria que
contenía el ZIP anterior), sin objetos obsoletos, sin binarios de depuración, sin rutas
absolutas locales en la configuración por defecto (los scripts aceptan `BOOST_LIB` como
variable). Conservar código, fixtures, documentación, manifiestos, logs de validación,
configuraciones y evidencias. El ZIP final debe poder reconstruirse desde cero.

---

# 6. ETAPA P2 — RECUPERACIÓN DE INSUMOS Y REPRODUCIBILIDAD F6

No iniciar la recalibración mientras falten los recursos fundamentales. El manifiesto
original identifica I5–I12 como pendientes: campaign.json, metrics3.json, m8_full.json,
logs originales, manifiesto de los trece sistemas, PDB originales, ligandos SDF/MOL,
descriptores SMILES, correspondencias SMILES/PDBQT, datos MESPEUS 2024, MN.csv,
referencias Harding, configuraciones de campaña y `scripts/f6_fetch_ligsmiles.py`
(mencionado en registros, ausente del ZIP).

## 6.1–6.2. Recuperación y trazabilidad

Para cada recurso: nombre, ID, procedencia, URL oficial, fecha de adquisición, versión,
hash SHA-256, licencia y función dentro del experimento. Estructuras de fuentes
verificables (RCSB PDB y CCD oficial); MESPEUS con versión exacta. No reemplazar
silenciosamente datos históricos por versiones actualizadas.

## 6.3. Si falta un recurso

1. Declarar `BLOCKED`. 2. Identificar el archivo exacto. 3. Indicar la etapa que depende
de él. 4. Explicar qué experimento no puede ejecutarse. 5. No generar resultados
ficticios. 6. No sustituir los datos originales por aproximaciones presentadas como
equivalentes.

## 6.4. [PARCHE 1] Vía de reconstrucción autorizada — F6b

La orden anterior hacía a V2 inalcanzable por diseño si I5–I12 no llegan (la única fuente
de esos archivos son las sesiones anteriores del proyecto). **Se autoriza explícitamente:**

> Si un insumo original es irrecuperable, se reconstruye el benchmark desde fuentes
> públicas (MESPEUS 2024 — Lin et al., Nucleic Acids Research 52:D483 —, RCSB PDB),
> registrando versión, fecha, URL y SHA-256 de cada recurso. El resultado se denomina
> **F6b (línea base nueva)** y sus métricas **no se comparan** con los valores históricos
> de 1.1.6 salvo como referencia informativa. La reconstrucción se documenta como tal,
> nunca como recuperación. El manifiesto distingue insumos *recuperados* (hash original)
> de insumos *reconstruidos* (hash nuevo, procedencia pública).

Protocolo de reconstrucción: selección documentada de 13 sistemas Mn²⁺ con ligando
cristalográfico desde el volcado MESPEUS 2024 (MN.csv), descarga de PDB oficiales,
preparación de receptores/ligandos con los scripts del repositorio, SMILES regenerados
con Meeko, correspondencias atómicas verificadas. F6b sustituye a F6 **solo** para la
evaluación de V2; la comparación histórica queda como referencia.

## 6.5. [PARCHE 6] Verificación previa de específicos

Antes de construir sobre ellos: (a) **PDB 4FIY (GlfT2)** — confirmar especie, cadena,
constructo y que el ligando UDP esté en pose cristalográfica original, contra RCSB;
(b) **cifras históricas** (M2 = 1.862 Å, M4 = 0.715/0.970, VDW 1.44 = 0.868/0.944) —
provienen de metrics3.json (insumo I6, faltante): hasta su recuperación/reconstrucción se
tratan como *referencia documental, no verificada*; (c) **estadístico S de MESPEUS**
(2.35 Å, n = 358+) — al disponer de MN.csv, comprobar qué población lo sostiene
(tiolato de Cys vs tioéter de Met vs mezcla) y documentar la incertidumbre de aplicarlo a
la subclase que no domine la muestra.

---

# 7. ETAPA P3 — VALIDACIÓN QUÍMICA Y GEOMÉTRICA DEL MOTOR

Antes de recalibrar energías, confirmar que el motor identifica correctamente a los
donadores. Matriz de validación química (positivo/negativo por grupo): imidazol
(piridínico sí / pirrólico no), piridina (N aromático neutro sí / piridinio no),
carboxilato, fosfato, hidroxilo, carbonilo (amidas sí / sulfóxido no), azufre (donador
validado sí / S no donador no), sulfóxido (O=S como O donador / S NO hereda thiol_S),
sulfona (O=S / NO recibe carbonyl_O). Cada resultado con justificación química.

**Limitación conocida a registrar:** la aromaticidad se detecta por notación (minúsculas
del SMILES); un anillo escrito en forma Kekulé no activa la vía del grafo y cae al
fallback elemental documentado.

## Geometría

Conservar `sphere_geometry_metric()` como métrica diagnóstica. El término angular por
pares comparte objetivos 90°/180° para octaédrica y cuadrado-planar; el número de
coordinación las diferencia dentro del modelo actual — **no afirmar** que la función
angular por pares distingue ambas geometrías independientemente. Evaluar si conviene una
representación energética global de geometrías ideales; no incorporar bonificación
geométrica nueva sin formulación, gradientes, diferencias finitas, validación contra
estructuras y benchmark comparativo. La decisión se basa en resultados.

---

# 8. ETAPA P4 — REPETICIÓN DEL BENCHMARK (F6 o F6b)

Determina si las modificaciones de 1.1.7-dev mejoran realmente el comportamiento
estructural. Los resultados de 1.1.6 no se atribuyen automáticamente a 1.1.7-dev: han
cambiado potenciales, transiciones, admisión de donadores y clasificación de carbonilos.

## 8.0. [PARCHE 5] Regla de desviación de protocolo

> La campaña se ejecuta íntegra aunque requiera múltiples sesiones (~2.000 dockings:
> 91 + 247 rejilla fina × 13 sistemas, 100 desplazamientos/sistema para M8,
> perturbaciones de M7). Cualquier reducción de exhaustividad, réplicas o sistemas se
> declara como desviación de protocolo en el checkpoint, nunca se aplica
> silenciosamente. Un F6/F6b parcial ejecutado con protocolo reducido no es F6/F6b.

## 8.1. Campaña de referencia

Los trece sistemas históricos si F6; la selección reconstruida si F6b. Reproducir el
protocolo base de 91 dockings y la rejilla fina de 247; conservar los 100 controles de
desplazamiento por sistema para M8. Registrar semilla, exhaustiveness, configuración,
versión y parámetros de cada ejecución.

## 8.2. Métricas obligatorias M1–M9

- **M1 Recuperación de pose:** RMSD con superposición e in-place, correspondencia
  atómica, recuperación de conformación y de posición en el receptor. No confundir pose
  superponible con pose correctamente ubicada.
- **M2 Recuperación de la esfera de coordinación (criterio crítico):** desviación de la
  esfera; referencia histórica 1.862 Å (no verificada — §6.5) frente al límite 0.50 Å.
  Investigar identidad de donadores, distancias, geometría, ocupación, correspondencia
  entre centros y optimización. Asignación donadores referencia↔predichos mediante
  correspondencia químicamente válida: ningún O/N/S cercano se contabiliza
  automáticamente. **El criterio histórico de 0.50 Å se conserva y no se cambia después
  de observar los resultados.**
- **M3 Fidelidad de distancias:** por clase química (carboxilatos, fosfatos, hidroxilos,
  carbonilos, N, S, agua): mediana, dispersión y valores individuales.
- **M4 Precisión y recall de contactos:** base histórico recall 0.715 / precisión 0.970;
  candidato VDW 1.44: 0.868/0.944 (referencia documental). Umbral de recall 0.80.
  Repetir con donadores correctamente identificados; reportar F1 y por complejo. No
  aceptar incremento de recall que provenga de aceptar falsos donadores.
- **M5 Número de coordinación:** por sistema; investigar 5EL9 (CN cristalográfico 2,
  predicho 0). No forzar coordinación sin respaldo estructural.
- **M6 Coordinación condicional:** cero coordinaciones directas falsas a distancias
  incompatibles; controles sin interacción metálica.
- **M7 Estabilidad de pesos:** comparar directamente coordenadas de poses con pesos
  perturbados vs referencia en el marco del receptor (no solo RMSD alineados); evaluar
  estabilidad de pose, donadores, geometría, CN, ranking y contribución energética.
  Perturbaciones definidas antes de ejecutar.
- **M8 Señal energética:** 100 desplazamientos por sistema con receptor, ligando,
  parámetros, conformación interna y marco constantes. Reportar cada resultado.
- **M9 Integridad y regresión:** suite completa + regresión convencional. Ninguna prueba
  SKIP cuenta como PASS.

## 8.3. Separación entre calibración y validación

No ajustar parámetros con los mismos complejos utilizados para afirmar que el modelo
funciona. Validación agrupada por complejo; leave-one-out cuando el tamaño lo permita;
conjunto independiente para evaluación final cuando sea posible. No cambiar umbrales
históricos para favorecer resultados.

---

# 9. ETAPA P5 — RECALIBRACIÓN DEL MODELO Mn²⁺

No modificar pesos hasta cerrar química, matemáticas y evaluación. Configuraciones a
evaluar: original (VDW 1.2 / CN 0.5 / GEOM 1.0) y candidata (VDW 1.44 / CN 0.5 / GEOM 1.0).
No adoptar automáticamente VDW 1.44. La nueva calibración debe demostrar: mejor
recuperación estructural, mejor recuperación de donadores, menor desviación de
distancias, ausencia de contactos falsos, estabilidad frente a perturbaciones y
generalización a complejos no usados para calibrar.

Evaluar si el problema M2 se debe a la magnitud de VDW o a clasificación química,
geometría, función de coordinación u optimización. **No incrementar la atracción metálica
para compensar un reconocimiento químico defectuoso**; el modelo funciona por equilibrio
entre términos. Si ninguna configuración cumple los criterios, el estado F6/F6b queda
abierto.

## 9.1. [PARCHE 4] Política de desenlace para M2

> Si tras P3–P5 el M2 no alcanza 0.50 Å, se ejecuta el árbol diagnóstico (clasificación →
> muestreo → optimización → modelo de distancia) y se documenta. **V2 podrá liberarse con
> la desviación alcanzada como limitación explícita** si todas las demás métricas cumplen
> y el diagnóstico identifica la causa como estructural al modelo (no corregible sin
> rediseño del potencial), nunca como error pendiente. No se publica como "validada" una
> esfera de coordinación incumplida sin esa caracterización; tampoco se bloquea
> indefinidamente la liberación sin diagnóstico.

---

# 10. ETAPA P6 — VALIDACIÓN INTEGRAL F7

Tras la calibración, desarrollar F7.

## 10.1. Siete escenarios estructurales A–G

A. Coordinación respaldada. B. Donadores cercanos con orientación incorrecta.
C. Ausencia de donadores. D. Coordinación mediada por agua. E. Interacción de segunda
esfera. F. Desplazamiento de agua coordinada. G. Sobrecoordinación improbable.

Cada escenario con estructura de referencia, receptor, ligando, centro metálico,
donadores, estado químico, distancias, geometría, CN, clasificación esperada y resultados
energéticos cuando correspondan. El sistema reconoce lo respaldado y se abstiene de
afirmar coordinación con evidencia insuficiente. No presentar como energía calculada la
energía de sustitución de una molécula de agua sin un término físico específico.

## 10.2. Validación GlfT2 — PDB 4FIY

**[PARCHE 6]** Antes de construir sobre este ID: verificar contra RCSB especie, cadena,
constructo, y que el ligando UDP esté en la pose cristalográfica original (la orden
anterior ya advierte no confundir el ligando del ejemplo del repositorio con la pose
original; el propio 4FIY requiere el mismo escrutinio). Con la pose verificada: dos
centros Mn²⁺, coordinación de residuos, donadores del ligando, distancias, geometría,
ocupación, clasificación, contribución energética, redocking, RMSD in-place y perfil JSON.

## 10.3. Validación B4GalT1

UDP-Gal con la estructura cristalográfica correctamente identificada: especie, cadena,
constructo, mutaciones, numeración de residuos, ligando, centro metálico, donadores
directos y segunda esfera. No reutilizar automáticamente un perfil con numeración de otra
estructura o constructo.

## 10.4. Generalización científica

No declarar validación universal por superar GlfT2 y B4GalT1. Establecer qué geometrías,
donadores y entornos están respaldados por los sistemas disponibles; documentar
limitaciones restantes.

---

# 11. CONSERVACIÓN DE AUTODOCK VINA 1.2.7 ORIGINAL

Condición permanente: binario y fuentes oficiales de AutoDock Vina 1.2.7 como referencia,
identificados por SHA-256; test BYTE_IDENTICAL conservado (receptor sin metales, metal no
parametrizado, modo metálico desactivado, score_only, docking convencional, semillas
deterministas, opciones de ejecución). Ninguna modificación sacrifica la compatibilidad
original. En este repositorio: `reference/vina_1.2.7` (SHA-256 registrado en el manifiesto
de línea base) y la regresión ejecutada como PASS real, no SKIP.

---

# 12. CRITERIOS PARA DECLARAR TERMINADO VINA-ION-MANGANESO V2

Se aprueba por evidencia, no por cantidad de código, pruebas o declaraciones.

## 12.1. Software
Compilación limpia y reproducible; versión unificada; CTest completo (14+ categorías);
dependencias documentadas; sin objetos ABI obsoletos; sin archivos temporales; sin SKIP
contados como PASS; suite completa aprobada; regresión auténtica frente a Vina 1.2.7.

## 12.2. Matemáticos
Continuidad de potenciales en los dominios; coherencia energía/derivadas; diferencias
finitas; contabilidad energética completa; ausencia de doble contabilización; comportamiento
correcto polimetálico.

## 12.3. Químicos
Diferenciación N pirrólico/piridínico; reconocimiento de piridina compatible; distinción
tiol/tioéter/otros sulfurados con el S de S=O fuera de thiol_S; O S=O con clase propia;
diferenciación de carbonilos laterales/principales; ausencia de clasificación automática
por elemento; fallback seguro ante estructuras no reconocidas.

## 12.4. Validación
Criterios preestablecidos conservados: M2 ≤ 0.50 Å (o desenlace §9.1), M4 recall ≥ 0.80,
M6 cero violaciones, M1 ambos RMSD según protocolo, M3/M5/M7/M8/M9 documentados y
reproducibles. F7 con escenarios A–G y las dos campañas de referencia. Umbrales originales
inalterados tras conocer resultados.

## 12.5. Reproducibilidad
Reconstrucción completa: preparación de receptores/ligandos, identificación de donadores,
configuración, parametrización, resultados, métricas, informes, comparaciones, hashes de
insumos y ejecutables **y entorno de compilación (g++, Boost 1.83; §5.3)**. Un tercero
reproduce los resultados con el paquete y los recursos descritos.

---

# 13. ESTADOS OBLIGATORIOS DE CONTROL

PASS (ejecutado y aprobado) · FAIL (ejecutado y fallido) · SKIP (no ejecutado por
condición identificada) · BLOCKED (falta recurso/dependencia) · NO CONFIRMADO (evidencia
insuficiente) · IMPLEMENTADO (código presente, validación pendiente) · VALIDADO (pruebas
técnicas y científicas satisfactorias).

Nunca un SKIP como PASS. Nunca una etapa completa por compilar. Nunca atribuir resultados
de una versión anterior a la modificada.

---

# 14. PUNTOS DE CONTROL Y CONTINUIDAD ENTRE SESIONES

Cada etapa termina con registro persistente: `WORKLOG.md`, `ESTADO.json`, `CHECKPOINT.md`,
`MANIFIESTO_INSUMOS.json`, `CHANGELOG.md`. Cada checkpoint: etapa actual y cerrada, hash
del código, archivos modificados, pruebas ejecutadas con PASS/FAIL/SKIP/BLOCKED,
resultados cuantitativos, limitaciones, insumos pendientes y próxima acción exacta. Una
sesión nueva lee estos archivos antes de continuar; el estado no se reconstruye desde
recuerdos.

## Regla de parada

Si una modificación provoca que una prueba anteriormente aprobada falle: detener la
etapa, identificar la causa, revertir o corregir, reejecutar las pruebas afectadas y la
suite completa, registrar el incidente. **Nunca debilitar o eliminar un test para
recuperar un PASS.**

## 14.1. [PARCHE 2] Excepción documentada: fixtures que codifican el defecto

> Las pruebas que codifican el comportamiento químico defectuoso identificado en P0 deben
> actualizarse a las expectativas corregidas. Casos concretos verificados en el árbol:
> `test_chemistry_first.py` caso 1 (mapea `[nH]1ccnc1` al átomo 1 y espera energía no
> nula) y caso 2 (espera que la piridina NO interactúe); `test_donor_chemistry.py` bloque
> imidazol ("both ring nitrogens are imidazole_N donors"). Actualizar el fixture es
> corregir el test, no debilitarlo: el diff y su justificación química se registran en el
> checkpoint, y el test actualizado debe fallar contra el código sin corregir (prueba de
> la corrección, no del fixture).

---

# 15. LIBERACIÓN FINAL — VINA-ION-MANGANESO V2

Denominación final: **VINA-ION-MANGANESO V2**, versión comercial del motor especializado
basado en AutoDock Vina 1.2.7.

**Software:** código fuente completo, ejecutable, configuración Mn²⁺, perfiles de
interacción, scripts de instalación y ejecución, suite automatizada, requisitos de
hardware y software.

**Documentación científica:** manual técnico y de uso, formulación matemática, funciones
energéticas, derivadas, parámetros y procedencia de distancias, clasificación química,
geometrías admitidas, limitaciones científicas.

**Validación:** benchmark F6/F6b final, métricas M1–M9, escenarios A–G, GlfT2, B4GalT1,
evidencias de regresión BYTE_IDENTICAL, logs, datos estructurales, manifiestos SHA-256.

**Empaquetado:** sin core dumps, objetos obsoletos, ejecutables temporales, rutas
absolutas locales, datos sin procedencia ni resultados sin configuración identificable;
con todo lo necesario para reconstruir el entorno y reproducir las pruebas.

---

# 16. INSTRUCCIÓN FINAL

No otro prototipo que compila y genera resultados: una herramienta científica utilizable.
Primero la identificación química correcta de los donadores; después el perfil informando
exactamente lo que el motor calcula; después el benchmark re-ejecutado, la recuperación
real de la esfera Mn²⁺ y la validación integral.

No cambiar pesos para compensar errores de química. No aceptar interacciones falsas para
aumentar el recall. No inventar distancias ni parámetros. No declarar validación
científica a partir de pruebas unitarias. No reiniciar fases anteriores. No eliminar
funcionalidades aprobadas. No modificar criterios de evaluación después de conocer los
resultados. No considerar terminado un componente sin evidencia reproducible.

**La meta final es VINA-ION-MANGANESO V2: motor de docking molecular especializado en
Mn²⁺, con reconocimiento químico correcto, puntuación metálica matemáticamente
consistente, geometría evaluable, parámetros fundamentados, recuperación estructural
validada y compatibilidad demostrada con AutoDock Vina 1.2.7.**

**La versión V2 se declara lista únicamente cuando el código, la química, las matemáticas
y la validación estructural demuestren conjuntamente que se ha alcanzado el objetivo — o
cuando el diagnóstico documentado identifique con precisión qué falta y por qué
(parches §6.4, §9.1, §14.1).**
