# Evidencia de brechas (`evidence`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 21 · **Categoría:** metabolismo
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/evidence/`.

## Qué hace

Resume la evidencia por **brecha metabólica**: homología con enzimas
productoras (DIAMOND) y dominio Pfam esperado (hmmscan). Clasifica cada fila
como `homolog_present+domain_present`, `homolog_weak+...`, `no_homolog+...` o
`not_checked`, y deja el soporte en genomas y el mejor hit.

No cierra la brecha: la etiqueta es evidencia, no una reacción confirmada.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Evidencia | `data/metabolism/evidence/gap_evidence.tsv` | 500 brechas por lote |
| Resumen | `data/metabolism/evidence/summary.json` | conteos y hash |
| Reacciones | Rhea / EC | familia y support |

## Salidas

```text
out/evidence/gap_evidence_summary.json
out/evidence/gap_evidence_selected.tsv
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **DIAMOND** | homología all-hits | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **HMMER** | hmmscan del panel Pfam | BSD-3-Clause | [Eddy 2011](https://doi.org/10.1371/journal.pcbi.1002195) |
| **Pfam / InterPro** | dominios esperados | CC0 / términos EBI | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **UniProt / Swiss-Prot** | productores | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **NCBI Taxonomy** | eucariota/procariota | datos públicos | [NCBI](https://www.ncbi.nlm.nih.gov/) |
| **Rhea** | reacción de la brecha | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Evidencia de brechas
python -m modules --selftest evidence
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `min_support` | `0` | soporte mínimo en genomas |
| `only_confirmed` | `false` | solo `homolog_present+domain_present` |
| `top` | `20` | filas en el resumen |

## Límites

- Homología + dominio no prueban actividad ni dirección de la reacción.
- `not_checked` es dato faltante, no ausencia.
- La base de productores se limita a UniProt/Swiss-Prot.
- Los umbrales (`pident`, `qcov`, `evalue`) son declarados, no universales.
- No reemplaza la validación experimental ni la medición de flujo.

## Benchmark

**Estado:** `partial` · **Dataset:** 500 brechas del lote · **Métrica:** estado homología+dominio · **Valor:** 143 homolog_present+domain_present.

Fuente: [`docs/BREACH_CLOSURE.md`](../../docs/BREACH_CLOSURE.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Componente evidencia](../../scripts/evidence/README.md)
- [Evidencia contextual](../../docs/CONTEXTUAL_EVIDENCE.md)
- [Brechas y cierres](../../docs/BREACH_CLOSURE.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `evidence` |
| `name` | Evidencia de brechas |
| `version` | `1.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `evidence_summary` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gap_evidence` | `data/metabolism/evidence/gap_evidence.tsv` | Evidencia DIAMOND+HMMER por brecha. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `evidence_summary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `evidence_summary`.
- **Carpeta de ejecución**: `out/evidence/<genoma>/` (o `out/evidence/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `evidence_summary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DIAMOND** (`SRC:diamond`) — homología de brechas (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **HMMER** (`SRC:hmmer`) — dominios (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — proteomas de referencia (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **Rhea** (`SRC:rhea`) — reacciones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — proteomas de referencia (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 500 brechas del lote | estado homología+dominio | 143 homolog_present+domain_present | `docs/BREACH_CLOSURE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `min_support`, `only_confirmed`, `top`.
- Botón de ejecución: «Resumir evidencia»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
