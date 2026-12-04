# Modos de ejecución (`modes`)

**Versión:** 2026-11-29. Ver también [`MODULE_SCOPES.md`](MODULE_SCOPES.md).

## Modos

| Modo | Qué hace | Requiere |
|---|---|---|
| `catalog` | lee tablas precalculadas | catálogo |
| `species` | calcula o recupera el resultado de la especie activa | genoma/proteoma |
| `comparative` | cruza con árbol/ortología | especie + referencia filogenética |
| `benchmark` | evalúa un modelo | referencia/etiquetas |

## Regla de implementación

- `modes` declara **solo lo implementado**.
- Un modo planificado no se declara hasta tener `run_fn`/`status_fn`.
- Si un módulo tiene `scope="catalog_species"` y `modes=("catalog",)`, la GUI
  debe decir “modo especie pendiente”.
- No hay fallback silencioso de `species` a `catalog`.
- El estado se consulta por modo: `Module.status(data_root, mode)`.

## Estado actual

- 43 módulos con `modes=("species",)`.
- 8 módulos con `modes=("catalog",)`.
- 5 módulos con `modes=("catalog","species")`:
  `metabolic_edges`, `pocket_metals`, `pocket_allostery`, `transport_edges`, `target_map`.
- 1 módulo con `modes=("benchmark",)`.
- 0 módulos con `modes=("comparative",)`.

## Cache-first

Los modos `species` de `pocket_metals`, `pocket_allostery`, `target_map` y
`complexes` reutilizan el catálogo si el genoma ya está calculado.

- `pocket_metals`: cache-first; si falta, LMetalSite de novo **opt-in**
  (`allow_denovo=False` por defecto, límite `max_proteins`).
- `target_map`: cache-first; si falta, pipeline de targets aislado por genoma
  **opt-in** (`allow_denovo=False` por defecto).
- `pocket_allostery`: cache-first; si falta, PASSer/AlloPred de novo opt-in
  (`allow_denovo=False` por defecto).
- `complexes`: cache-first; si falta, bloquea.

No hay fallback silencioso ni recálculo de P2Rank/PASSer/targets sin pedirlo.

## Sigma y árbol de la vida

`sigma` y `sigma_general` son especies. El modo `comparative` queda como
extensión futura: requiere árbol/ortología y no se declara disponible.

## Tests

- `tests/test_module_scopes.py`
- `tests/test_module_modes.py`
- `tests/test_species_modes.py`

---

_Última modificación: 2026-11-29._
