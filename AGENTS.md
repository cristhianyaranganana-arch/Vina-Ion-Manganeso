# AGENTS.md — Instrucciones permanentes para el agente (Vina-ion Mn)

Proyecto: especialización de Vina-Ion-Metal en Mn²⁺ (Vina-ion Manganeso), sobre la
base Vina-Ion-Metal 1.1.0 (motor AutoDock Vina 1.2.7). Este archivo resume las
reglas de trabajo obligatorias derivadas de la especificación del proyecto.
Antes de continuar una tarea, consultar: `PLANS.md` (fases y estado) y
`WORKLOG.md` (qué se ha hecho, resultados y problemas pendientes).

## Principios innegociables

1. **Extender AutoDock Vina, no reemplazarlo.** El motor de búsqueda, la
   optimización (BFGS), la gestión de conformaciones, los formatos PDBQT y la
   función convencional Vina/Vinardo se conservan. La contribución metálica es
   aditiva y condicional: `E_total = E_Vina + E_Mn`, nunca una sustitución del
   motor. Sin metales parametrizados el resultado debe ser idéntico al de Vina
   original (regresión byte-identical contra v1.2.7, binario de referencia en
   `work/reference_bins/vina_1.2.7`).
2. **Coordinación condicional.** Ninguna pose debe ser obligada a coordinar
   Mn²⁺; ninguna pose válida debe ser penalizada por no coordinar. Los cuatro
   escenarios (coordinación directa, mediada por agua, segunda esfera, unión sin
   interacción metálica) deben poder representarse sin sesgo artificial.
3. **Sin doble contabilidad.** Todo par donador-metal parametrizado se evalúa
   una sola vez (potencial específico que reemplaza al convencional, excluido
   de los mapas). La energía metálica del ligando entra exactamente una vez en
   la afinidad final: `metal(ALL) - metal(FLEX)` dentro de `lig_grids`
   (ver `docs/ENERGY_ACCOUNTING.md` y `tests/energy_accounting_test.cpp`).
4. **Honestidad científica.** No inventar parámetros sin procedencia
   documentada (regla de portado: AD4.1_bound.dat + Harding 2001/2006). No
   presentar como calculada una energía que solo se infirió geométricamente. No
   afirmar exactitud química por superar pruebas matemáticas. No declarar
   superioridad sobre Vina/AD4/AD4Zn sin validación comparativa reproducible.
5. **No fabricar resultados.** Toda afirmación "PASS/FAIL" debe venir de una
   ejecución real registrada en `WORKLOG.md` con su log. Compilar ≠ funcionar.

## Disciplina de fases

- Una fase = un problema técnico concreto: análisis de código relacionado,
  fundamentación, implementación, pruebas, resultado verificable, documentación.
- No reescribir el programa; no tocar módulos no relacionados con la fase; no
  acumular cambios independientes en una misma fase.
- Cada fase termina con: recompilación limpia desde cero
  (`scripts/build_sandbox.sh`), suite completa (`scripts/run_all_tests.sh`,
  con `VINA_REFERENCE_BIN` apuntando al binario 1.2.7 oficial) y entrada en
  `WORKLOG.md`.
- La prueba de regresión sin metal (byte-identical) es obligatoria en toda fase
  que toque `cache.cpp`, `non_cache.cpp`, `model.cpp`, `vina.cpp`,
  `metal_scoring.cpp` o `precalculate.h`.

## Reglas de método químico (resumen operativo)

- Distancias objetivo Mn–donor por elemento y clase química (perfil por sitio);
  nunca una distancia única universal; nunca cortes abruptos con discontinuidad
  energética (las funciones deben ser continuas y diferenciables).
- Número de coordinación según el sitio (perfil por estructura); no imponer
  octaédrica universal; el modo LENIENT (por defecto) penaliza solo
  sobrecoordinación.
- Geometría evaluada sobre la esfera completa (donor rígido × donor móvil);
  la métrica global de desviación es trabajo pendiente del plan (ver PLANS.md).
- Donadores identificados por química del registro PDBQT (residuo/átomo/enlace),
  no solo por tipos XS. Los donadores del ligando vía grafo molecular
  (REMARK SMILES de Meeko) — fase pendiente.
- Aguas coordinadas: donadores rígidos válidos; el desplazamiento energético de
  aguas NO está modelado y debe declararse como limitación, no como resultado.
- Mn del PDB no demuestra Mn²⁺: el estado de oxidación se declara
  (`--metal_oxidation`); documentar la asunción +2 por defecto.
- GlfT2 (4FIY): Asp256/Asp258/His396 coordinan; Asp372 es catalítica y NUNCA
  se le asigna rol metálico. B4GalT1 (numeración humana): His343/Asp248/Asp250;
  Met340 próxima sin coordinar; re-mapear numeración por estructura real.

## Entorno de compilación

- Compilación directa: `bash scripts/build_sandbox.sh` (g++ 17, boost estático
  en `work/boost_local`). CTest/CMakeList alternativo en `CMakeLists.txt`.
- Binario: `build_sandbox/vina` (+ `vina_split`). Referencia Vina 1.2.7:
  `/home/z/my-project/work/reference_bins/vina_1.2.7`
  (usar `VINA_REFERENCE_BIN=...` para activar la regresión byte-identical).
