# Herramientas de desarrollo

No forman parte del pipeline científico; sirven para mantener la interfaz, las
traducciones, el layout y el paquete publicable. El contrato de datos y salidas
que comprueban varias de estas herramientas está en
[`docs/DATA_LAYOUT.md`](../docs/DATA_LAYOUT.md).

| herramienta | para qué |
|---|---|
| `extract_ui_strings.py` | extrae las cadenas visibles de la GUI a `webapp/locales/_source.json`; se ejecuta después de añadir textos |
| `build_demo_data.py` | regenera `webapp/demo/` desde `webapp/samples/demo.fna` (genes y operones ilustrativos) |
| `gui_smoke.py` | prueba con Playwright que la app carga en ES/EN/ZH, que la demo dibuja genes y que el clic abre la ficha |
| `make_release_repo.sh` | construye un repositorio limpio (sin datos, modelos ni historial) listo para publicar |
| `audit_script_paths.py` | comprueba que todas las rutas `scripts/...` citadas existan |
| `audit_data_layout.py` | comprueba el contrato de [`docs/DATA_LAYOUT.md`](../docs/DATA_LAYOUT.md): carpetas de `out/`, manifiestos, escrituras a `data_root` y secciones `## Salidas`; la deuda conocida se versiona en [`docs/DATA_LAYOUT_BASELINE.json`](../docs/DATA_LAYOUT_BASELINE.json) (`--check` para CI, `--json`, `--write-baseline`) |
| `webapp/doctor.py` | diagnóstico de instalación para terceros: Python/venv, paquetes, binarios del sistema, datos, paneles y scripts, con el comando de arreglo de cada carencia; `python -m webapp.doctor` (`--brief`, `--json`, `--strict`, `--quiet`); lo usa `install.sh --check` |
| `modules/docgen.py` | genera el bloque de contrato de cada `modules/<id>/README.md` (entradas, salidas, créditos, benchmark y GUI) entre marcadores `auto:contract`; `--write` / `--check` |
| `modules/sync_credits.py` | genera [`docs/CREDITS_MODULES.md`](../docs/CREDITS_MODULES.md) y `.json` desde los decoradores `@credit` y `provenance/sources.tsv`; `--write` / `--check` |
| `modules/generate_registry.py` | genera [`docs/MODULE_REGISTRY.md`](../docs/MODULE_REGISTRY.md) y `.json` con el contrato derivado de los módulos y el DAG; `--write` / `--check` |
| `modules/audit_contract.py` | audita el contrato de módulos: `deliverable`/`consumes`/`produces`, artefactos registrados y deuda declarada; `--check` |
| `reorg_dry_run.py` | simula la reorganización de carpetas: colisiones y referencias a reescribir |
| `reorg_apply.py` | aplica el manifiesto con `--confirm` (mueve, renombra y reescribe); sin el flag solo simula |

## Flujo al añadir un texto nuevo

```bash
# 1. escribe el texto en español en webapp/
python tools/extract_ui_strings.py
# 2. completa las claves nuevas en webapp/locales/en.json y zh.json
python -m pytest tests/test_i18n.py -q
```

## Flujo antes de publicar

```bash
python -m pytest tests -q
cd scripts/ghost && PYTHONPATH=. python -m unittest discover -s tests
python tools/build_demo_data.py
python tools/make_release_repo.sh dist/DNA_TOKEN_BAC_v1.0 --force
```

El script de release verifica que no haya archivos >50 MB y deja un commit en la
rama `v1.0`.

---

_Última modificación: 2026-11-25._
- `tools/catalog/build_id_table.py` — genera `data/catalog/genome_ids.tsv`
  (tabla id→organismo del catálogo) y comprueba que esté al día (`--check`).
- `tools/gui/a11y_audit.py` — auditoría estática de accesibilidad de la GUI
  (`--check` falla si hay imágenes sin alt, SVG sin nombre accesible o botones
  solo de emoji). Ver `docs/ACCESSIBILITY.md`.
- `tools/perf/browser_bench.py` — mide la carga del navegador en frío y por
  rerun (caché de TSV del navegador); útil para detectar regresiones.
