# Gen diana por brecha (`gap_target`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 45 · **Categoría:** metabolismo
> **Fuente de verdad:** `scripts/metabolism/53_gap_target_gene.py`.

## Qué hace

Ejecuta el script existente de DIAMOND + reciprocal best hit y publica:

```text
out/gap_target/<genoma>_gap_target.tsv
```

El script recorre las brechas del proyecto; el módulo filtra el genoma
solicitado y no reimplementa el algoritmo.

## Entradas

| Entrada | Ruta |
|---|---|
| Brechas | `data/metabolism/gap_interpretation.tsv` |
| Evidencia | `data/metabolism/evidence/gap_evidence_all.tsv` |
| Proteoma | `data/annotation_ab_initio/<genoma>/proteins.faa` |
| Swiss-Prot | `data/db/uniprot_sprot.fasta` |

## Salida

```text
out/gap_target/<genoma>_gap_target.tsv
```

## Límite

Homología/RBH no prueba actividad ni dirección. `target_gene` vacío no
significa que no exista la enzima; puede faltar el homólogo en Swiss-Prot.

## Herramientas y bases de datos

DIAMOND y UniProt/Swiss-Prot. Ver [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

Estado `no_gold`: no hay verdad de gen diana para los 309 genomas. Se reporta
cobertura.

## Herramientas

DIAMOND y UniProt/Swiss-Prot. Ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `gap_target` |
| `name` | Gen diana por brecha |
| `version` | `1.0.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `gap_target` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gaps` | `data/metabolism/gap_interpretation.tsv` | Brechas metabólicas interpretadas del proyecto (tabla agregada). |
| `gap_evidence` | `data/metabolism/evidence/gap_evidence.tsv` | Evidencia DIAMOND+HMMER por brecha. |
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gap_target` | `data/metabolism/gap_target_gene.tsv` | Gen diana por brecha (DIAMOND/RBH). |

- **Principal** (`deliverable`): `gap_target`.
- **Carpeta de ejecución**: `out/gap_target/<genoma>/` (o `out/gap_target/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | 8.655 brechas; 131 genes diana | cobertura gen diana/operón | 131 mapeados; sin F1 | `docs/GAP_TARGET_GENE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `threads`, `timeout`.
- Botón de ejecución: «Asignar gen diana»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
