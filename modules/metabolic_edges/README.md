# Aristas metabólicas (`metabolic_edges`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 23 · **Categoría:** metabolismo
> **Alcance:** `catalog_species` · **Modos:** `catalog`, `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Publica, para un genoma, las aristas **reacción → metabolito** derivadas de
Rhea para que un consumidor (por ejemplo `regulatory_cycles`) las reutilice
**sin volver a leer ni recalcular** las tablas Rhea:

```text
data/metabolism/tsv/rhea_participants.tsv   reacción → sustratos/productos
data/metabolism/tsv/rhea_equations.tsv      ecuación por dirección
data/metabolism/tsv/rhea2ec.tsv             Rhea ↔ EC
data/metabolism/tsv/rhea2uniprot_sprot.tsv  Rhea ↔ accesión UniProt
data/metabolism/tsv/chebiId_name.tsv        ChEBI → nombre (opcional)
data/regulation/<genoma>/genes.tsv          EC / accesión de todos los genes
        │
        ▼
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
out/metabolic_edges/<genoma>/summary.json
```

No usa `operon_genes.tsv` ni el regulón: indexa **todos** los genes del genoma.
Tampoco usa una reacción “parecida”: si una EC o una accesión no tiene Rhea, no
emite fila.

## Reglas

- **Solo productos** generan `reaction → metabolite` (`role=product`,
  `status=edge`).
- Los **sustratos** se publican como `role=consume`, `status=consume`. Sirven
  para demostrar que una reacción consume un efector, nunca para afirmar que lo
  produce.
- Una reacción con `TRANSPORT=true` no se publica como biosíntesis: sus
  productos quedan `status=transport_reaction`. El importe corresponde a
  [`transport_edges`](../transport_edges/README.md).
- Se elige **una sola dirección** por reacción maestra:
  `UN > LR > RL > BI`. Las variantes descartadas no generan filas.
- `reaction_id` es el **master Rhea** (`RHEA:<id>`). `rhea_id` repite ese
  identificador y `ec` conserva la EC que enlazó el gen.
- No se inventa una reacción a partir de una EC aislada.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Participantes | `data/metabolism/tsv/rhea_participants.tsv` | sí | rol (`substrates`/`products`), ChEBI, `TRANSPORT`, dirección |
| Ecuaciones | `data/metabolism/tsv/rhea_equations.tsv` | no | ecuación en `evidence`; no cambia la dirección |
| Mapa EC | `data/metabolism/tsv/rhea2ec.tsv` | una de dos | EC del gen → Rhea master |
| Mapa UniProt | `data/metabolism/tsv/rhea2uniprot_sprot.tsv` | una de dos | accesión del gen → Rhea master |
| Nombres ChEBI | `data/metabolism/tsv/chebiId_name.tsv` | no | nombre de metabolito; si falta, se usa `CHEBI:<id>` |
| Genes | `data/regulation/<genoma>/genes.tsv` | sí | `gene_id`, `gene_name`, `ec`, `acc` de todos los genes |

Las rutas `data/metabolism/rhea2ec.tsv` y
`data/metabolism/rhea2uniprot_sprot.tsv` se aceptan como respaldo si no están
en `data/metabolism/tsv/`.

## Salida

`reaction_metabolite.tsv` tiene exactamente estas columnas:

```text
genome, gene, protein_id, ec, rhea_id, reaction_id, direction,
metabolite, role, source, evidence, status
```

- `gene`: `gene_name` (o `locus_tag`, o `gene_id`).
- `protein_id`: `gene_id` de `genes.tsv`.
- `ec`: EC que enlazó el gen; si solo hubo accesión, las EC del master.
- `rhea_id` / `reaction_id`: `RHEA:<master>`.
- `direction`: `UN`, `LR`, `RL` o `BI`.
- `role`: `product` o `consume`.
- `status`: `edge`, `consume` o `transport_reaction`.
- `source`: tablas de procedencia, separadas por `;`.
- `evidence`: Rhea master, rol, dirección, `TRANSPORT`, ChEBI, ecuación, EC,
  accesión y gen.

Un consumidor que quiera solo aristas debe quedarse con:

```text
role=product AND status=edge
```

`summary.json` declara disponibilidad de entradas, conteos por rol/estado/
dirección, genes con y sin reacción, EC/acc sin mapa Rhea, masters sin
participantes, truncamiento, reglas y límites. El bloque `benchmark` es
`partial`/`no_gold`.

## Estados

| `status` | Significado | ¿Es arista? |
|---|---|---|
| `edge` | producto de una reacción no-transporte | sí |
| `consume` | sustrato consumido | no |
| `transport_reaction` | producto de una reacción Rhea de transporte | no (biosíntesis) |

## API

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("metabolic_edges")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
result = mod.run(ctx, "ecoli_k12")
print(result.ok, result.outputs["tsv"], result.metrics)
```

Funciones reutilizables:

```python
from modules.metabolic_edges.module import (
    DEFAULTS, OUTPUT_COLUMNS, build_rows, load_genes, load_rhea_catalog,
    resolve_inputs,
)
```

- `status_fn(data_root)` comprueba participantes, al menos un mapa y algún
  `genes.tsv`.
- `selftest_fn()` usa tablas temporales mínimas, sin red.
- `mode=catalog` lee la salida existente y **no recalcula**; `mode=species`
  deriva desde Rhea.

## Opciones

| Opción | Default | Rango | Qué controla |
|---|---:|---|---|
| `mode` | `species` | `species`/`catalog` | derivar o reutilizar la salida |
| `include_substrates` | `true` | bool | publicar sustratos como `consume` |
| `include_transport_reactions` | `true` | bool | publicar productos de transporte como `transport_reaction` |
| `use_equations` | `true` | bool | añadir la ecuación Rhea a `evidence` |
| `max_rows` | `0` | 0–1.000.000 | cota de filas; `0` = todas |

## Cómo se ejecuta

```bash
python -m modules --describe metabolic_edges
python -m modules --selftest metabolic_edges
```

Desde la GUI: **Módulos → Aristas metabólicas → Construir aristas
metabólicas**. Para un genoma con `genes.tsv`, la ejecución tarda segundos
porque solo lee tablas; no ejecuta DIAMOND ni descarga nada.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **Rhea** | reacciones, participantes, direcciones y ecuaciones | CC BY 4.0 · [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **ChEBI** | identificadores y nombres de metabolito | CC BY 4.0 · [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **UniProt / Swiss-Prot** | accesiones para enlazar gen y Rhea | CC BY 4.0 · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **IUBMB / EC** | números de enzima ya anotados | uso académico; no se redistribuye la base |
| **NCBI RefSeq / GenBank** | genes y proteínas del genoma consultado | dominio público (NCBI) |

El proyecto **no redistribuye** bases comerciales. Los créditos completos y las
licencias están en [`CREDITOS.md`](../../CREDITOS.md); las condiciones de uso,
en [`DATA_NOTICE.md`](../../DATA_NOTICE.md). El módulo no ejecuta MEME, DIAMOND,
P2Rank ni ningún binario externo.

## Benchmark

**Estado:** `partial` · **Dataset:** genomas del proyecto con `genes.tsv` ·
**Métrica:** reacciones con producto Rhea / genes con EC o accesión · **Gold:**
`no_gold`.

No existe un gold universal reacción→metabolito por genoma. La métrica mide
**cobertura de participantes Rhea**, no flujo metabólico ni producción medida.
No se reporta F1.

## Límites

- Un producto Rhea no demuestra dirección fisiológica, estequiometría ni flujo.
- La dirección se elige por preferencia `UN > LR > RL > BI`; las ecuaciones no
  prueban la dirección in vivo.
- Una EC puede mapear a varias reacciones; `reaction_id` las separa por master.
- Una EC/acc sin Rhea no produce fila; es deuda de datos, no una reacción
  inventada.
- Los nombres de metabolito conservan la etiqueta ChEBI; la normalización de
  estereoquímica/alias corresponde al consumidor.
- Las reacciones de transporte no se publican como biosíntesis; sin
  `transport_edges`, el importe queda fuera.
- El modo catálogo no revalida Rhea: reutiliza lo escrito.
- El artefacto `metabolic_edges` todavía no está registrado en
  `modules/artifacts.py`; el módulo declara su producción, pero el registro del
  DAG es deuda de integración.

## Documentación relacionada

- [Contrato compartido de aristas](../../docs/METABOLIC_TRANSPORT_EDGES.md)
- [Ciclos regulatorios](../regulatory_cycles/README.md)
- [Aristas de transporte](../transport_edges/README.md)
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
| `id` | `metabolic_edges` |
| `name` | Aristas metabólicas |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `catalog` (Catálogo) · `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `metabolic_edges` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `rhea_panel` | `data/metabolism/rhea2uniprot_sprot.tsv` | Panel Rhea↔UniProt para metabolismo. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `metabolic_edges`.
- **Carpeta de ejecución**: `out/metabolic_edges/<genoma>/` (o `out/metabolic_edges/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — reacciones y metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — anotación y genomas (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **Rhea** (`SRC:rhea`) — reacciones y metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación y genomas (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | Rhea | productos reacción→metabolito | 3.219 aristas K-12; sin gold | `docs/METABOLIC_TRANSPORT_EDGES.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `mode`, `include_substrates`, `include_transport_reactions`, `use_equations`, `max_rows`.
- Botón de ejecución: «Construir aristas metabólicas»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
