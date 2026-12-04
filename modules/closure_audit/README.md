# `closure_audit`: auditoría de cierre

> **Última modificación:** 2026-11-30
> **Tipo:** módulo de auditoría · **Orden:** 60 · **Categoría:** regulación

No suma scores. Comprueba que cada arista requerida de `cycle_edges.tsv`
exista, tenga fuente, signo y claim, sin conflicto.

Estados:

```text
closed_documented
closed_independent
not_closed
incomplete
```

`closed_documented` usa curación/documentación.
`closed_independent` exige que las aristas no dependan solo de la fuente
documentada; no exige experimento.

## Límites

- No crea evidencia.
- Un cierre auditado no demuestra regulación in vivo.
- El benchmark es `partial/no_gold`.

## Herramientas y bases de datos

`regulatory_cycles`, `cycle_edges.tsv`; ver [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `partial` / `no_gold`. Auditoría de aristas; no mide regulación in vivo.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `closure_audit` |
| `name` | Auditoría de cierre de lazos |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `closure_audit` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `cycles` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `cycle_edges` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `closure_audit` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `closure_audit`.
- **Carpeta de ejecución**: `out/closure_audit/<genoma>/` (o `out/closure_audit/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `closure_audit` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | cycles+edge provenance | cierre auditado | K-12 AraC documented; Bsub LexA documented | `modules/closure_audit/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `strict_sign`, `strict_missing`.
- Botón de ejecución: «Auditar cierres»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
