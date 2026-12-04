# Evidencia de brechas (`gap_evidence`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 22 · **Categoría:** metabolismo
> **Fuente de verdad:** `scripts/evidence/run_all.sh`.

## Qué hace

Ejecuta la cadena DIAMOND+HMMER de evidencia de brechas.

Es un **productor** del DAG; el algoritmo vive en el script existente.

## Salida

```text
data/metabolism/evidence/gap_evidence.tsv
```

## Límite

Es un lote global de 500 brechas; no es una consulta por FASTA sin adaptar la selección.

## Herramientas y bases de datos

DIAMOND, HMMER/Pfam, UniProt/Swiss-Prot; ver CREDITOS.

## Cómo se ejecuta

```bash
python -m modules --selftest gap_evidence
bash scripts/evidence/run_all.sh
```

## Benchmark

Estado `partial`/`no_gold`: depende del recurso externo. No se reporta F1
universal.

## Créditos

Ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `gap_evidence` |
| `name` | Evidencia de brechas |
| `version` | `1.0.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `gap_evidence` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gaps` | `data/metabolism/gap_interpretation.tsv` | Brechas metabólicas interpretadas del proyecto (tabla agregada). |
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `pfam_panel` | `data/db/pfam/panel_focus.hmm` | Panel HMMER/Pfam de dominios de interés. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gap_evidence` | `data/metabolism/evidence/gap_evidence.tsv` | Evidencia DIAMOND+HMMER por brecha. |

- **Principal** (`deliverable`): `gap_evidence`.
- **Carpeta de ejecución**: `out/gap_evidence/<genoma>/` (o `out/gap_evidence/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 500 brechas del lote | estado homolog+dominio | 143 homolog_present+domain_present; sin F1 global | `docs/BREACH_CLOSURE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `timeout`.
- Botón de ejecución: «Ejecutar productor»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
