# Inferencia de transporte (`transport_inference`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 82 · **Categoría:** metabolismo
> **Alcance:** `catalog_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Propone **candidatos** de importe/exporte de metabolitos para un genoma usando
evidencia suave y explícita. No demuestra transporte, no mide importe y no
sustituye una revisión:

```text
data/regulation/<genoma>/genes.tsv                  producto, gen, EC, acc
data/regulation/<genoma>/operon_genes.tsv           contexto de operón
data/annotations_ab_initio/<genoma>/functional.tsv  DIAMOND (opcional)
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
                                                    producto/consume por gen
out/effector_consensus/<genoma>/tf_effector_edges.tsv
                                                    metabolito/condición
out/regulatory_network/<genoma>/edges.tsv           TF → operón (opcional)
data/metabolism/tsv/chebiId_name.tsv                nombres de metabolito
        │
        ▼
out/transport_inference/<genoma>/transport_inference.tsv
out/transport_inference/<genoma>/summary.json
```

**No se usa `transport_curated.tsv`.** La inferencia es generalizable: parte de
la anotación del genoma, del consumo observado en las aristas metabólicas y del
contexto de operón; no de una lista curada de transportadores.

## Reglas de no invención

- Sin transportador detectado **no se inventa** un transportador: si hay un
  metabolito candidato, se publica una fila `not_checked` sin `gene` ni
  `protein_id`.
- Sin metabolito candidato **no se inventa** un metabolito: no se emite una
  fila con `metabolite` vacío; el transportador se cuenta en
  `n_transporters_without_metabolite`.
- `claim_level` es siempre `soft_inference`. Nunca se publica
  `transport_reviewed` ni `import` demostrado.
- Si hay señal de importe y de exporte a la vez, `direction=unknown` y
  `status=transport_candidate`: no se elige una dirección contradictoria.

## Detección de transportadores

Se busca en `product`, `gene_name`, `fam`, la descripción de
`functional.tsv` y la anotación del gen:

| Señal | Ejemplos | `transporter_family` |
|---|---|---|
| `ABC` / ATP-binding cassette | `ABC transporter`, `ATP-binding cassette` | `abc` |
| `MFS` / major facilitator | `MFS transporter` | `mfs` |
| `symporter` | `Na+/solute symporter` | `symporter` |
| `antiporter` | `arsenite antiporter` | `antiporter` |
| `channel` / `porin` | `aquaporin channel` | `channel` |
| EC 7.x | `EC 7.2.2.1` | `ec7` |
| `efflux` / `pump` / `exporter` | `multidrug efflux pump` | `efflux` |
| `permease` | `lactose permease` | `permease` |
| `transport` genérico | `transport protein` | `transporter` |

La familia es una etiqueta de la evidencia textual, no una clasificación
filogenética. Una proteína con EC 7.x se considera transportadora aunque su
producto no repita la palabra «transport».

## Asignación de metabolito candidato

Un transportador recibe candidatos por estas vías, que se pueden combinar:

1. **Nombre en el producto del transportador**: se buscan nombres de
   `chebiId_name.tsv`, de las aristas metabólicas y del consenso de efectores
   dentro del texto. Se ignoran metabolitos de moneda/ubicuos (`ATP`, `H+`,
   `H2O`, `NAD+`, `CoA`, etc.).
2. **Operón**: nombres de metabolito en el producto de otros genes del mismo
   operón.
3. **Enzima que consume**: filas `role=consume` de `reaction_metabolite.tsv`
   para genes del operón. El gen consumidor y su EC/Rhea quedan en
   `evidence`.
4. **Efectores**: metabolitos del consenso de efectores para los TF que
   regulan el operón (`edges.tsv`) o que pertenecen a él. Las condiciones no
   químicas y los efectores proteicos se descartan.
5. **Producto de una enzima del operón** (solo para bombas de exporte o
   metabolitos tóxicos): permite proponer la exportación del producto de una
   ruta.

Un metabolito se identifica por nombre normalizado (sin estereoquímica
explícita cuando corresponde); el nombre publicado es el de la fuente. Es una
coincidencia suave: dos compuestos homónimos pueden confundirse.

## Dirección

| Dirección | Condición |
|---|---|
| `import_candidate` | hay transportador y (una enzima del operón consume el metabolito **o** no se observa biosíntesis y el metabolito aparece como sustrato en el genoma) |
| `export_candidate` | hay transportador y (el transportador se anota como bomba de exporte/detoxificación **o** el metabolito se anota como tóxico/exportable) |
| `unknown` | no hay señal suficiente, o las señales de importe y exporte se contradicen |

La ausencia de biosíntesis solo se evalúa si existe
`reaction_metabolite.tsv`: es ausencia de producto observado en el genoma, no
una prueba de auxotrofía. Si la tabla no existe, no se suma ese componente y
`direction` suele quedar `unknown` salvo exporte.

## Score suave

El score suma cinco evidencias y se acota a `[0, 1]`. No es una probabilidad ni
un valor calibrado.

| Componente | Peso | Cuándo suma |
|---|---:|---|
| `transportador` | 0.30 | se detectó un transportador |
| `metabolito_en_producto_operon` | 0.25 | el metabolito aparece en el producto/operón (texto) o es producto de una enzima del operón |
| `enzima_catabolica_consume` | 0.25 | una enzima del operón consume el metabolito |
| `sin_ruta_biosintetica` | 0.10 | no aparece como producto en `reaction_metabolite.tsv` |
| `contexto_operon` | 0.10 | el candidato se apoya en un co-miembro del operón o en un TF que lo regula |

El score de una fila sin transportador nunca incluye `transportador`; por eso
los `not_checked` quedan por debajo de 0.70. El detalle exacto se escribe en
`evidence` como `components=clave:peso,...`.

## Salida

`transport_inference.tsv` tiene exactamente estas columnas:

```text
genome, gene, protein_id, metabolite, direction, transporter_family,
score, reasons, source, evidence, claim_level, status
```

| Columna | Contenido |
|---|---|
| `gene` | nombre del gen transportador; vacío en `not_checked` sin transportador |
| `protein_id` | `gene_id` de `genes.tsv` (identificador de proteína); vacío si no hay transportador |
| `direction` | `import_candidate`, `export_candidate` o `unknown` |
| `transporter_family` | `abc`, `mfs`, `symporter`, `antiporter`, `channel`, `ec7`, `efflux`, `permease` o `transporter` |
| `score` | suma de componentes, 0–1, tres decimales |
| `reasons` | tokens separados por `;`: `transportador_detectado`, `enzima_catabolica_consume`, `sin_ruta_biosintetica_observada`, `contexto_operon`, `sin_transportador`, etc. |
| `source` | tablas usadas, relativas a `data/` u `out/` |
| `evidence` | `transporter=`, `family=`, `score=`, `components=`, `operon=`, `consumed_by=`, `rhea=`, `ec=`, `effector_tf=`, `claim=soft_inference` |
| `claim_level` | siempre `soft_inference` |
| `status` | `transport_candidate`, `import_candidate`, `export_candidate` o `not_checked` |

Estados:

| `status` | Significado |
|---|---|
| `import_candidate` | hay transportador y señal de importe |
| `export_candidate` | hay transportador y señal de exporte |
| `transport_candidate` | hay transportador y metabolito, pero la dirección no se decide |
| `not_checked` | hay metabolito candidato pero no transportador; **no** es evidencia negativa |

Un consumidor debe tratar estas filas como **cola de revisión**, no como
importe/exporte demostrado. `soft_inference` ≠ `transport_reviewed`.

`summary.json` declara disponibilidad de entradas, conteos por estado,
dirección y familia, candidatos sin transportador, truncamientos, pesos del
score, reglas, límites y un bloque `benchmark` con `status=partial` y
`gold=no_gold`.

## API

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("transport_inference")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
result = mod.run(ctx, "ecoli_k12")
print(result.ok, result.outputs["tsv"], result.metrics)
```

Funciones reutilizables:

```python
from modules.transport_inference.module import (
    DEFAULTS, OUTPUT_COLUMNS, SCORE_WEIGHTS, build_rows, detect_transporter,
    load_genes, resolve_inputs, score_candidate,
)
```

- `status_fn(data_root)` exige al menos un `genes.tsv`; las demás entradas se
  informan como disponibles/opcionales.
- `selftest_fn()` usa tablas temporales mínimas, sin red.
- `mode_status_fn` solo acepta `species`.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `include_not_checked` | `true` | bool | publicar candidatos sin transportador |
| `max_not_checked` | `200` | 0–100.000 | cota de `not_checked` huérfanos; `0` = ninguno |
| `max_rows` | `0` | 0–1.000.000 | cota total de filas; `0` = todas |

Los truncamientos se declaran en `summary.json` y en `warnings`.

## Cómo se ejecuta

```bash
python -m modules --describe transport_inference
python -m modules --selftest transport_inference
```

Desde la GUI: **Módulos → Inferencia de transporte → Inferir transporte de
metabolitos**. Solo lee tablas; no ejecuta DIAMOND, TMHMM, SignalP ni descarga
bases. Si falta `genes.tsv`, falla de forma explícita. Si faltan las tablas
opcionales, publica lo que pueda y lo declara.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **ChEBI** | nombres de metabolito (`chebiId_name.tsv`) | CC BY 4.0 · [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **Rhea** | identificadores de reacción en `reaction_metabolite.tsv` | CC BY 4.0 · [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **UniProt / Swiss-Prot** | accesiones y descripciones de `functional.tsv` | CC BY 4.0 · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **NCBI RefSeq / GenBank** | genes, productos y proteínas del genoma | dominio público (NCBI) |
| **DIAMOND** | anotación funcional ab initio ya calculada; el módulo la consume, no la ejecuta | BSD · [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **Pyrodigal** | origen de `genes.tsv`; no se invoca aquí | GPLv3 · ver [`CREDITOS.md`](../../CREDITOS.md) |

El módulo no redistribuye bases comerciales. Los créditos completos están en
[`CREDITOS.md`](../../CREDITOS.md) y las condiciones de uso en
[`DATA_NOTICE.md`](../../DATA_NOTICE.md). No se usa red.

## Benchmark

**Estado:** `partial` · **Dataset:** genomas con `genes.tsv` y, cuando existen,
`reaction_metabolite.tsv` y `tf_effector_edges.tsv` · **Métrica:** candidatos
con evidencia suave / candidatos revisables · **Gold:** `no_gold`.

No existe un gold universal transporte→gen por genoma. La métrica mide
cobertura y trazabilidad de la evidencia declarada, no importe medido ni
actividad. No se reporta F1 ni accuracy.

## Límites

- La detección por palabras clave puede sobreanotar proteínas de membrana que
  no transportan el metabolito propuesto.
- La coincidencia por nombre puede confundir estereoisómeros, sales o
  compuestos homónimos.
- `reaction_metabolite.tsv` puede estar incompleta; la ausencia de
  biosíntesis es un falso negativo potencial.
- El contexto de operón es co-localización, no co-expresión.
- El consumo observado se usa como proxy de catabolismo; no se distingue
  catabolismo de anabolismo.
- El consenso de efectores puede venir de homología o de un TF que no regula
  ese operón.
- El score no es probabilidad; se satura en 1.0 y no está calibrado.
- No se usa flux, expresión, proteómica, estructura ni localización.
- No se afirma importe demostrado: para eso existe la capa de transporte
  revisada, no este módulo.
- El artefacto `transport_inference` no está registrado en
  `modules/artifacts.py`; el módulo declara su producción, pero la integración
  en el DAG es deuda separada.

## Documentación relacionada

- [Contrato y método detallado](../../docs/TRANSPORT_INFERENCE.md)
- [Aristas de transporte revisadas](../transport_edges/README.md)
- [Aristas metabólicas](../metabolic_edges/README.md)
- [Ciclos regulatorios](../regulatory_cycles/README.md)
- [Alcance de módulos](../../docs/MODULE_SCOPES.md)
- [Modos de ejecución](../../docs/MODULE_MODES.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `transport_inference` |
| `name` | Inferencia de transporte |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `transport_inference` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `functional_annotation` | `data/annotations_ab_initio/{genome}/functional.tsv` | Función por gen (DIAMOND/Swiss-Prot) de la anotación. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `regulatory_network` | `out/regulatory_network/<genoma>/edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `chebi_names` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `transport_inference` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `transport_inference`.
- **Carpeta de ejecución**: `out/transport_inference/<genoma>/` (o `out/transport_inference/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `transport_inference` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **ChEBI** (`SRC:chebi`) — metabolitos y reacciones (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **DIAMOND** (`SRC:diamond`) — anotación y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — anotación y homología (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **pyrodigal** (`SRC:pyrodigal`) — anotación y homología (decorador `@credit`) · [https://github.com/althonos/pyrodigal](https://github.com/althonos/pyrodigal)
- **Rhea** (`SRC:rhea`) — metabolitos y reacciones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación y homología (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | transportadores+consumo | import/export soft | K-12 697 import_candidate; no reviewed | `docs/TRANSPORT_INFERENCE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `include_not_checked`, `max_not_checked`, `max_rows`.
- Botón de ejecución: «Inferir transporte de metabolitos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
