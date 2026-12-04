# Red metabólica y brechas (`metabolism`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 20 · **Categoría:** metabolismo
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/metabolism.py`.

## Qué hace

Toma las proteínas de un genoma y reconstruye una red de reacciones:
anota homólogos contra Swiss-Prot con DIAMOND, los mapea a reacciones Rhea y
busca qué pasos de la red no tienen enzima (brechas). Para cada brecha intenta
distinguir si es un problema de anotación, de transporte/importación o de una
enzima realmente ausente.

No demuestra que una ruta funcione: propone una red con evidencia y marca lo
que falta. La prueba sigue siendo bioquímica o genética.

## Entradas

| Entrada | Obligatoria | Formato |
|---|---|---|
| Proteínas del genoma | sí | salida de `annotation` (`proteins`) o FASTA de proteínas |
| `data/metabolism/rhea2uniprot_sprot.tsv` | sí | Rhea ↔ UniProt/Swiss-Prot |
| `data/metabolism/rhea_reactions.pkl` | sí | reacciones, sustratos, productos, transporte |
| `data/db/swissprot.dmnd` | sí | DIAMOND DB de Swiss-Prot |
| `data/db/pfam/panel_focus.hmm` | no | panel HMM de familias |
| `data/db/transport.dmnd` | no | transportadores derivados de Rhea/UniProt |
| `data/db/producer_family.dmnd` | no | productores de reacciones Rhea |

## Salidas

`out/metabolism/network.json`:

```text
reactions      reacciones con enzima asignada
gaps           brechas priorizadas
gap_producers  homólogos del productor de la reacción
support        en cuántos genomas de referencia aparece una enzima
transport      si la brecha se explica por importación
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **DIAMOND** | búsqueda de homólogos | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **Swiss-Prot / UniProt** | proteínas curadas de referencia | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **Rhea** | reacciones y transporte | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **Pfam / HMMER** | panel de familias (opcional) | CC0 / BSD-3-Clause | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **CheBI** | identificadores de metabolitos | CC BY 4.0 | [CheBI](https://www.ebi.ac.uk/chebi/) |

El proyecto **no redistribuye** KEGG, MetaCyc ni BRENDA. Si se usan catálogos
KEGG para etiquetas, se citan en [`CREDITOS.md`](../../CREDITOS.md).

## Cómo se ejecuta

```bash
python -m modules --selftest metabolism
```

La autoprueba solo comprueba el import; los datos se validan en `status()`.
La GUI reutiliza la red precalculada si el genoma ya está en el proyecto
(`reference_gcf`).

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `threads` | `4` | paralelismo de DIAMOND |
| `reference_gcf` | vacío | reutiliza la red de un genoma del proyecto |
| `use_panel` | `true` | confirma familias con Pfam además de DIAMOND |
| `use_transport` | `true` | distingue brecha de transporte/importación |
| `use_producer` | `true` | busca el productor de la reacción en homólogos |

## Límites

- Rhea está incompleto y no cubre todo el metabolismo secundario.
- El mapeo UniProt→Rhea depende de que Swiss-Prot tenga la enzima; una enzima
  nueva o de linaje raro puede quedar como brecha.
- Transporte se infiere por homología, no por localización experimental.
- La presencia de una enzima no implica flujo: faltan cinéticas, regulación y
  termodinámica. El proyecto lo declara como hipótesis.
- No se usa `cobra` ni FBA en este módulo.

## Benchmark

**Estado:** `partial` · **Dataset:** Rhea + esencialidad curada · **Métrica:** completitud de ruta y brechas · **Valor:** sin gold completo por especie.

Fuente: [`docs/PATHWAY_STATE_MODEL.md`](../../docs/PATHWAY_STATE_MODEL.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Lógica del pipeline](../../docs/PIPELINE_LOGIC.md)
- [Estado de rutas y brechas](../../docs/PATHWAY_STATE_MODEL.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `metabolism` |
| `name` | Red metabólica y brechas |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `proteins` — proteínas ya traducidas (`[{"id", "aa"}]`). |
| `deliverable` | `metabolism_network` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `swissprot_db` | `data/db/swissprot.dmnd` | Base DIAMOND de UniProt/Swiss-Prot. |
| `rhea_panel` | `data/metabolism/rhea2uniprot_sprot.tsv` | Panel Rhea↔UniProt para metabolismo. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `gaps` | `data/metabolism/gap_interpretation.tsv` | Brechas metabólicas interpretadas del proyecto (tabla agregada). |
| `metabolism_network` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `metabolism_network`.
- **Carpeta de ejecución**: `out/metabolism/<genoma>/` (o `out/metabolism/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `metabolism_network` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **ChEBI** (`SRC:chebi`) — reacciones y metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **DIAMOND** (`SRC:diamond`) — homología y anotación funcional (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **HMMER** (`SRC:hmmer`) — dominios Pfam (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios Pfam (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **Rhea** (`SRC:rhea`) — reacciones y metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — homología y anotación funcional (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)
- **GapMind** (`SRC:gapmind`) (registro de procedencia) · [https://github.com/morgannprice/PaperBLAST](https://github.com/morgannprice/PaperBLAST)
- **gapseq** (`SRC:gapseq`) (registro de procedencia) · [https://github.com/jotech/gapseq](https://github.com/jotech/gapseq)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | Rhea + esencialidad curada | completitud de ruta y brechas | sin gold completo por especie | `docs/PATHWAY_STATE_MODEL.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `threads`, `reference_gcf`, `use_panel`, `use_transport`, `use_producer`.
- Botón de ejecución: «Ejecutar módulo»; `input_kind=proteins`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
