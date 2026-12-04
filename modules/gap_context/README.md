# gap_context

> **Última modificación:** 2026-11-28

Cruza las brechas de `data/metabolism/gap_target_gene.tsv` con:

- gen diana asignado por DIAMOND/RBH;
- operón (`regulation/<genoma>/operon_genes.tsv`);
- complejo candidato (`complexes/<genoma>.complexes.tsv`).

## Salida

```text
gap_context/<genoma>_gap_context.json
gap_context/<genoma>_gap_context.tsv
```

## Límite

El operón y el complejo son contexto. No demuestran que la reacción ocurra ni
que el gen diana sea la enzima de la brecha. La mayoría de brechas no tiene gen
diana mapeable; `context_status=no_target` no significa que no exista la ruta.

## Herramientas y bases de datos

Usa UniProt/Swiss-Prot y DIAMOND (ver [`CREDITOS.md`](../../CREDITOS.md)).
No usa una fuente nueva: reutiliza el proteoma del proyecto y las tablas de
operones/complejos.

## Benchmark

Estado `no_gold`: no hay verdad de referencia de gen diana para los 309 genomas.
Se reporta cobertura, no F1:

```text
8.655 brechas · 131 genes diana mapeados · 317 con operón · 0 con complejo
```

Gen diana: [`docs/GAP_TARGET_GENE.md`](../../docs/GAP_TARGET_GENE.md).
Detalle: [`docs/GAP_OPERON_COMPLEX_CONTEXT.md`](../../docs/GAP_OPERON_COMPLEX_CONTEXT.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `gap_context` |
| `name` | Contexto de brechas |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `gap_context_table` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gap_target` | `data/metabolism/gap_target_gene.tsv` | Gen diana por brecha (DIAMOND/RBH). |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `complexes` | `data/complexes/{genome}.complexes.tsv` | Candidatos a complejo por genoma. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gap_context_table` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `gap_context_table`.
- **Carpeta de ejecución**: `out/gap_context/<genoma>/` (o `out/gap_context/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `gap_context_table` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DIAMOND** (`SRC:diamond`) — anotación, homología y reacciones (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Rhea** (`SRC:rhea`) — anotación, homología y reacciones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación, homología y reacciones (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | 309 genomas con brecha; 131 genes diana mapeados | cobertura de gen diana/operón/complejo | 317/8.655 con operón; 0 complejo; sin F1 | `docs/GAP_OPERON_COMPLEX_CONTEXT.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `min_confidence`, `only_with_target`.
- Botón de ejecución: «Cruzar brechas con contexto»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
