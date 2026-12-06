# CÓMO SUBIR ESTE REPOSITORIO A GITHUB

**Estado actual:** repositorio git independiente, inicializado y con commits
estructurados, listo para empujar. El nombre del producto es
**Vina-Ion-Manganeso** (versión 1.1.7-i, plan maestro V2).

---

## Opción A — GitHub CLI (recomendada; `gh` ya configurado)

```bash
cd Vina-Ion-Manganeso

# 1. Crear el repositorio remoto (público) y empujar en un solo paso
gh repo create Vina-Ion-Manganeso --public \
   --description "AutoDock Vina fork with native Mn2+ coordination scoring — V2 development line" \
   --source . --push

# 2. Verificar
gh repo view --web
```

Si prefieres un repositorio privado: cambia `--public` por `--private`.

## Opción B — Manual (web + git)

1. Crea un repositorio vacío en GitHub llamado `Vina-Ion-Manganeso`
   (sin README, sin .gitignore, sin licencia — todo ya está aquí).
2. Desde esta carpeta:

```bash
git remote add origin git@github.com:TU_USUARIO/Vina-Ion-Manganeso.git
git push -u origin main
```

(o `https://github.com/TU_USUARIO/Vina-Ion-Manganeso.git`)

---

## Qué pasará automáticamente al subir

El workflow `.github/workflows/build.yml` se dispara en cada push/PR a
`main`:

1. Lee la versión del archivo `VERSION` (fuente única).
2. Instala Boost y compila con CMake (Release, Boost estático).
3. **Descarga el AutoDock Vina 1.2.7 oficial** (ccsb-scripps) y ejecuta la
   suite completa de 18 categorías con `VINA_REFERENCE_BIN` — la regresión
   BYTE_IDENTICAL corre como PASS real en CI, no como SKIP.
4. Empaqueta los binarios Linux-x64 como artefacto.

## Antes del primer release (cuando el plan V2 lo autorice)

- Etiqueta: `git tag v2.0.0 && git push origin v2.0.0` — el workflow crea
  el release automáticamente con los binarios.
- El nombre "V2" queda reservado para la liberación validada (§15 del plan);
  el estado actual es la línea de desarrollo 1.1.7-i.

## Verificación local previa (opcional, ya ejecutada en esta sesión)

```bash
bash scripts/build_sandbox.sh          # build directo g++ (BOOST_LIB=... si aplica)
VINA_REFERENCE_BIN=/ruta/a/vina_1.2.7 \
  bash scripts/run_all_tests.sh        # 17/17 PASS esperado + BYTE_IDENTICAL
```

## Notas de gobernanza

- `docs/PLAN_MAESTRO_V2.md` — la orden maestra con los 6 parches del
  dictamen; gobierna qué puede y qué no puede cambiarse.
- `docs/DICTAMEN_VERIFICACION.md` — verificación independiente de los
  defectos (todos confirmados empíricamente antes de corregir).
- `docs/MANIFIESTO_LINEA_BASE.md` — hashes SHA-256 de los insumos
  originales; la línea base es inmutable.
- `ESTADO.json`, `CHECKPOINT.md`, `WORKLOG.md`, `MANIFIESTO_INSUMOS.json` —
  continuidad entre sesiones (§14 del plan).
- El binario de referencia `vina_1.2.7` (SHA-256
  `f31f774f723bba7bbe6e9d1c47577020eea9a8da16424284c043d22593570644`)
  está excluido de git (`.gitignore`); el CI lo descarga de la fuente
  oficial y el hash queda registrado en el manifiesto.
