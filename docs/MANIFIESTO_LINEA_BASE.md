# MANIFIESTO DE LÍNEA BASE INMUTABLE — Vina-Ion-Manganeso

**Fecha de congelamiento:** 2026-12-06
**Propósito:** este repositorio (Vina-Ion-Manganeso) es la rama de desarrollo
corregida. La línea base 1.1.7-dev original queda identificada inmutablemente
aquí; cualquier referencia a "comportamiento original" se contrasta contra
estos hashes.

## Insumos originales (no se modifican)

| Archivo | SHA-256 | Contenido |
|---|---|---|
| `Vina-Ion-Metal-1.1.7-dev-etapas1-3.zip` | `7d8e3c5962d821dbcd10ddc4555303135a19cd4f868bee938eeefe8eaa039a7c` | Código 1.1.7-dev etapas 1–3 (184 archivos + core dump de 692 MB, excluido de este repo) |
| `DATOS-VIAN ION MANGANESO.zip` | `904f55122bc97f0fa72c2e8424b8a996b2749f094e30945ca9ba6268b538c00f` | Registros de gobernanza de la sesión 2026-11-29: WORKLOG, ESTADO, manifiestos, evidencias de hallazgos A–E, logs de suite |

## Hash del árbol de código original

`75dc2eff2694ba706120878b6f1e90ac815afa690538209b30ba5c31717404be`
(SHA-256 del manifiesto SHA-256 de los 184 archivos, excluyendo `core`,
objetos de compilación y `__pycache__`)

## Binario de referencia

| Archivo | SHA-256 | Función |
|---|---|---|
| `reference/vina_1.2.7` | `f31f774f723bba7bbe6e9d1c47577020eea9a8da16424284c043d22593570644` | AutoDock Vina 1.2.7 oficial (ccsb-scripps, release v1.2.7 `vina_1.2.7_linux_x86_64`); excluido de git (`.gitignore`), el CI lo descarga de la fuente oficial; la regresión BYTE_IDENTICAL se ejecutó como PASS real con este binario |

El binario queda en la carpeta de trabajo local para reproducción inmediata,
pero NO entra al repositorio git (binario de 4 MB que no es fuente; su hash
queda registrado aquí y el CI lo re-descarga desde el release oficial).

## Resultados de la línea base (sesión 2026-11-29, reproducidos 2026-12-06)

- Suite dev: 13/13 PASS (12 + 1 SKIP legítimo en el entorno original sin
  referencia; en este entorno: 17/17 PASS + regresión BYTE_IDENTICAL real).
- Compilación verificada con g++ 14.2.0 y Boost 1.83 (enlazado dinámico,
  adaptación de entorno A.1.4).
- Defectos confirmados por la verificación independiente: ver
  `docs/DICTAMEN_VERIFICACION.md` (3.1 imidazol, 3.2 piridina, 3.3 azufre,
  3.4 O de S=O, 4 perfil/motor CN, 5.1 versión, 5.2 CTest, test carbonyl
  muerto, core dump en el paquete).

## Qué cambió respecto de la línea base

Exclusivamente lo autorizado por el `docs/PLAN_MAESTRO_V2.md`:

1. **§3.1–3.4 (P0):** química de donadores — N pirrólico/piridínico del
   imidazol diferenciados; clase `pyridine_N`; S de S=O → `other_S` (nunca
   `thiol_S`); clases `sulfoxide_O`/`sulfone_O` (nunca `carbonyl_O`).
2. **§4 (P0):** el perfil JSON usa `metal_cn_shell_weight_compact` (la
   misma función del motor; antes sigmoide histórica: discrepancia 4.76×).
3. **§5.1 (P1):** versión única `1.1.7-dev` (archivo `VERSION` +
   `version.h` generado; antes v1.1.6/1.1.7-dev/v1.0.0 incoherentes).
4. **§5.2 (P1):** CTest con las 18 categorías + SKIP = exit 77.
5. **§5.3 (P1):** dependencias de encabezados `-MMD -MP` en el build g++.
6. **§14.1:** tests que codificaban el defecto actualizados con
   justificación química; `test_carbonyl_classes` rescatado e integrado;
   4 tests nuevos (todos demostrados FAIL contra el binario sin corregir).

Nada más. La regresión BYTE_IDENTICAL con Vina 1.2.7 se mantiene.
