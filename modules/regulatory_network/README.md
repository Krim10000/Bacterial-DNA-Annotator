# regulatory_network

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 48 · **Categoría:** regulación
> **Alcance:** `catalog_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Es el **conector canónico de datos para ciclos**. Externaliza el grafo que
antes construía `regulatory_cycles`: convierte artefactos ya producidos por el
proyecto en dos tablas estables (`nodes.tsv`, `edges.tsv`) con procedencia
explícita, más `unresolved.tsv` y `summary.json`.

**No enumera ciclos**, no detecta motivos, no lee `CASES` y no usa RegulonDB GT
como entrada. Tampoco escribe en `out/regulatory_cycles/`. Un consumidor
(p. ej. el detector de ciclos) puede leer estas tablas sin volver a interpretar
cada fuente.

```text
data/regulation/<genoma>/regulon.json              TF → operón
data/regulation/<genoma>/sigma_promoters.tsv       sigma → operón (si existe)
data/sigma/<genoma>/sigma_promoters.tsv            ubicación alternativa
data/regulation/<genoma>/operons.tsv               etiquetas y respaldo
data/regulation/<genoma>/operon_genes.tsv          operón → gen
data/regulation/<genoma>/genes.tsv                 anotación de genes
        │
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
                                                   gen → reacción → metabolito
out/transport_edges/<genoma>/transport_edges.tsv   ambiente → metabolito
out/effector_consensus/<genoma>/tf_effector_edges.tsv
                                                   metabolito/condición → TF
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
                                                   apoyo estructural ligando → TF
        │
        ▼
out/regulatory_network/<genoma>/{nodes.tsv,edges.tsv,
                                unresolved.tsv,summary.json}
```

## Entradas

| Entrada | Uso | Obligatoria |
|---|---|---|
| `data/regulation/<genoma>/regulon.json` | `tf_operon` con signo y evidencia | no |
| `data/regulation/<genoma>/sigma_promoters.tsv` | `sigma_operon` (apoyo de promotor) | no |
| `data/sigma/<genoma>/sigma_promoters.tsv` | alternativa si falta la anterior | no |
| `data/regulation/<genoma>/operons.tsv` | etiquetas de operón; respaldo de pertenencia | no |
| `data/regulation/<genoma>/operon_genes.tsv` | `operon_gene` | no |
| `data/regulation/<genoma>/genes.tsv` | nodos `gene`, etiquetas, EC/accesión | no |
| `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | `gene_reaction` y `reaction_metabolite` | no |
| `out/transport_edges/<genoma>/transport_edges.tsv` | `environment_metabolite` | no |
| `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | `metabolite_tf`, `condition_tf` | no |
| `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | apoyo estructural de `metabolite_tf`/`condition_tf` | no |
| `data/metabolism/tsv/rhea_participants.tsv` | respaldo Rhea si falta `reaction_metabolite.tsv` | no |
| `data/metabolism/tsv/rhea2ec.tsv` | respaldo Rhea EC → master | no |
| `data/metabolism/tsv/rhea2uniprot_sprot.tsv` | respaldo Rhea accesión → master | no |
| `data/metabolism/tsv/chebiId_name.tsv` | nombres ChEBI en el respaldo | no |

El módulo no descarga nada. Si una entrada falta, no se inventa: se declara en
`summary.json` y, cuando corresponde, en `unresolved.tsv`.

## Salidas y contrato

`nodes.tsv` usa exactamente estas columnas:

```text
node_id,node_type,label,source,evidence,status
```

`edges.tsv` usa exactamente estas columnas:

```text
edge_id,source,target,source_type,target_type,edge_type,sign,evidence,
source_artifact,source_ref,claim_level,status,conflict
```

`unresolved.tsv` conserva una fila de entrada que no pudo convertirse en
arista:

```text
edge_type,source,target,source_type,target_type,reason,detail,
source_artifact,source_ref,evidence,status
```

`summary.json` declara módulo, versión, genoma, contrato, disponibilidad de
entradas, fuente elegida por capa, conteos, conflictos, advertencias, reglas,
límites y benchmark.

### Identificadores

| `node_type` | `node_id` | Etiqueta |
|---|---|---|
| `tf` | `tf:<nombre>` | nombre del TF |
| `sigma` | `sigma:<factor>` | `sigma70`, `sigma24`, … |
| `operon` | `operon:<operon_id>` | etiqueta del operón |
| `gene` | `gene:<gene_id>` | `gene_name` si existe |
| `reaction` | `reaction:<EC o RHEA:master>` | primera EC válida; si no, `RHEA:<master>` |
| `metabolite` | `metabolite:<clave_normalizada>` | etiqueta canónica (prefiere `L-`) |
| `condition` | `condition:<clave_normalizada>` | condición declarada |
| `environment` | `environment:extracellular` | ambiente extracelular |

`edge_id` es determinista: `edge:` + SHA-1 truncado de
`(edge_type, source, target)`. Los nodos y aristas se ordenan por tipo y por
identificador.

## Tipos de arista

| `edge_type` | source → target | Regla |
|---|---|---|
| `tf_operon` | `tf` → `operon` | `regulon.json`; signo `+`/`-`/`bend`/`dual`/`unknown` |
| `sigma_operon` | `sigma` → `operon` | apoyo de promotor; `sigma_status` assigned/ambiguous; `unresolved` no se publica |
| `operon_gene` | `operon` → `gene` | pertenencia estructural; `sign=+` |
| `gene_reaction` | `gene` → `reaction` | catálisis anotada; EC/Rhea de la tabla o del respaldo |
| `reaction_metabolite` | `reaction` → `metabolite` | **solo** `role=product` y `status=edge` |
| `metabolite_tf` | `metabolite` → `tf` | efector de `effector_consensus`; apoyo de `tf_ligand_evidence` |
| `condition_tf` | `condition` → `tf` | condición declarada (`effector_type=condition/environment`) |
| `environment_metabolite` | `environment` → `metabolite` | **solo** `status=transport_reviewed` y `direction=import` |

### Reglas duras

1. **Reutilizar primero.** Si existe
   `out/metabolic_edges/<genoma>/reaction_metabolite.tsv`, se usa. Solo si no
   existe se cae a Rhea (`rhea2ec`/`rhea2uniprot` + `rhea_participants`). No se
   inventa una reacción: una EC o accesión sin mapa Rhea no genera arista.
2. **`reaction_metabolite` solo producto/arista.**
   `role=consume` se cuenta como diagnóstico y no crea producción.
   `status=transport_reaction` no es biosíntesis: queda en `unresolved.tsv`.
3. **`environment_metabolite` solo importe revisado.**
   Cualquier otro `status`/`direction` queda en `unresolved.tsv`; no se
   convierte en un importe.
4. **Deduplicar conservando procedencia.**
   La clave es `(source, target, edge_type)`. Al fusionar se conservan
   `source_artifact`, `source_ref` y `evidence` de todas las fuentes; el
   resumen cuenta las fusiones.
5. **Conflicto explícito.**
   Si dos fuentes asignan signos `+` y `-` a la misma arista, o una fuente
   declara `conflict=yes`, la salida queda `conflict=yes`, `sign=unknown`,
   `status=conflict` y `claim_level=unknown`. No se elige un signo en
   silencio.
6. **Sin ciclos, sin `CASES`, sin GT de entrada.**
   El módulo no enumera ciclos ni lee `CASES`/`gt_tus`. RegulonDB GT no es
   entrada; si un consumidor quiere benchmark, lo hace aparte.

## Claims y estados

`claim_level` usa el vocabulario del proyecto:

```text
documented > curated_reference > ortholog_candidate > motif >
context_candidate > candidate > structural_candidate > unknown
```

`status` conserva el estado de la fuente o el estado del nodo:

- `documented`, `motif`, `consensus`, `novel`, `anomalous` para aristas
  regulatorias/promotoras;
- `structural` para pertenencia (`operon_gene`); la catálisis reutilizada de
  `metabolic_edges` queda `curated_reference`;
- `curated_reference` para metabolismo reutilizado o Rhea;
- `transport_reviewed` para un importe revisado;
- `ligand_candidate`/`pocket_only` para apoyo estructural (claim
  `structural_candidate`);
- `conflict` cuando hay contradicción;
- `annotation`/`isolated` para nodos sin arista o solo anotados.

Un nodo hereda el mejor `status` de sus aristas; un gen sin aristas queda
`annotation` y un nodo sin uso queda `isolated`. Un `status` alto no convierte
una arista topológica en una validación experimental.

## Respaldo Rhea

Solo se activa si **no** existe `reaction_metabolite.tsv` y
`rhea_fallback=true`:

1. `genes.tsv` aporta EC y accesión.
2. `rhea2ec.tsv`/`rhea2uniprot_sprot.tsv` traducen a reacción maestra.
3. `rhea_participants.tsv` aporta productos y sustratos; se elige una dirección
   por maestro (`UN > LR > RL > BI`).
4. Solo los productos generan `reaction_metabolite`; una reacción
   `TRANSPORT=true` no se publica como biosíntesis ni como importe.

El resumen lo declara en `inputs.sources.metabolic_edges`:
`reused` | `rhea_fallback` | `not_available` | `disabled`.

## Uso

Desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("regulatory_network")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "ecoli_k12")
print(res.ok, res.error, res.metrics)
```

Construir sin escribir (útil para tests y conteos):

```python
from pathlib import Path
from modules.regulatory_network.module import build, write_result

result = build(Path("data"), Path("out"), "ecoli_k12")
print(result["summary"]["counts"])
write_result(result, Path("/tmp/salida"))
```

API pública principal:

| Símbolo | Uso |
|---|---|
| `build(data_root, out_root, genome, options=None)` | devuelve nodos, aristas, no resueltos, stats y resumen; no escribe |
| `write_result(result, out_root)` | escribe las cuatro salidas y devuelve sus rutas |
| `resolve_inputs(data_root, out_root, genome)` | resuelve rutas reales, incluidas las dos ubicaciones de sigma |
| `Network` | grafo con deduplicación y conflicto explícito |
| `MODULE` | especificación GUI (opciones, estado, autoprueba) |
| `NODE_COLUMNS`, `EDGE_COLUMNS`, `UNRESOLVED_COLUMNS` | contrato de columnas |
| `NODE_TYPES`, `EDGE_TYPES` | vocabulario cerrado |

Autoprueba sintética, sin red ni datos del proyecto:

```bash
python -m modules --describe regulatory_network
python -m modules --selftest regulatory_network
python -m pytest tests/test_regulatory_network.py -q
```

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `include_sigma` | `true` | publica `sigma_operon`; no lo convierte en validación |
| `include_ligand_evidence` | `true` | añade `tf_ligand_evidence` con claim estructural |
| `include_transport` | `true` | publica `environment_metabolite` solo con importe revisado |
| `rhea_fallback` | `true` | respaldo Rhea si falta `reaction_metabolite.tsv` |
| `max_unresolved` | `20000` | cota de `unresolved.tsv`; 0 = todos |
| `max_metabolites_per_reaction` | `25` | cota de productos por reacción en el respaldo Rhea |

## K-12 (conteos reales)

Construido **en memoria** sobre `data/` y `out/` del proyecto, sin escribir
`out/regulatory_network/`:

| Métrica | Valor |
|---|---:|
| nodos | 9411 |
| aristas | 11098 |
| no resueltos | 2208 |
| aristas en conflicto | 65 |
| fusiones por deduplicación | 11692 |
| `metabolic_edges` | `reused` |

Nodos por tipo:

```text
tf 94 · sigma 6 · operon 2544 · gene 4533 · reaction 1317 ·
metabolite 913 · condition 4 · environment 0
```

Aristas por tipo:

```text
tf_operon 65 · sigma_operon 1614 · operon_gene 4344 ·
gene_reaction 1931 · reaction_metabolite 3019 · metabolite_tf 120 ·
condition_tf 5 · environment_metabolite 0
```

No resueltos por motivo:

```text
status_transport_reaction 1269 · sigma_unresolved 930 ·
unsupported_effector_type 5 · status_not_checked+direction_condition 4
```

Los 65 conflictos son de efector: 62 `metabolite_tf` y 3 `condition_tf`. La
tabla de transporte de K-12 solo trae `not_checked`/`condition`, así que no
agrega `environment_metabolite`.

Estos conteos **no son directamente comparables** con los de
`regulatory_cycles` (9647 nodos / 10221 aristas): el contrato es distinto.
Este módulo publica `sigma_operon`, no crea `gene_tf` de codificación y usa una
sola etiqueta de reacción por fila (primera EC, o `RHEA:<master>`).

## Benchmark

- **`partial`**: hay aristas con procedencia y estados, pero no un gold
  universal de la red regulatoria por genoma.
- **`no_gold`**: no se reporta F1. `summary.json` publica conteos, conflictos,
  no resueltos y cobertura por tipo.
- RegulonDB GT **no** se usa como entrada. Si se necesita una comparación
  externa, es un benchmark aparte y no modifica `nodes.tsv`/`edges.tsv`.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Crédito |
|---|---|---|
| **RegulonDB** (`SRC:regulondb`) | TF→operón y evidencia curada de K-12 | académico, no comercial; no redistribuir. [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **PRODORIC** (`SRC:prodoric`) | matrices/efectores curados que llegan vía `effector_consensus` | académico; verificar licencia. [PRODORIC](https://www.prodoric.de/) |
| **DBTBS** (`SRC:dbtbs`) | promotores/sigma de *B. subtilis* vía la capa `sigma` | académico; registro. [DBTBS](http://dbtbs.hgc.jp/) |
| **Rhea** (`SRC:rhea`) | respaldo reacción→metabolito | CC BY 4.0. [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **ChEBI** (`SRC:chebi`) | nombres de metabolitos en el respaldo | CC BY 4.0. [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **Python** (csv, json, hashlib) | lectura/escritura y `edge_id` | PSF. [python.org](https://www.python.org/) |
| **Módulos internos** `regulon`, `sigma`, `metabolic_edges`, `transport_edges`, `effector_consensus`, `tf_ligand_evidence` | artefactos de entrada | proyecto; no son fuentes externas |

El registro completo está en [`CREDITOS.md`](../../CREDITOS.md) y
[`provenance/sources.tsv`](../../provenance/sources.tsv). Este módulo **no**
modifica esos archivos: solo los cita.

## Créditos

Este módulo no introduce herramientas ni bases nuevas: reutiliza los
artefactos de los módulos `regulon`, `sigma`, `metabolic_edges`,
`transport_edges`, `effector_consensus` y `tf_ligand_evidence`. La atribución
de las fuentes externas (RegulonDB, PRODORIC, DBTBS, Rhea, ChEBI) está en la
tabla anterior y en [`CREDITOS.md`](../../CREDITOS.md). No se acredita una
fuente que el módulo no consume y no se redistribuye ninguna base.

## Límites

- Una arista topológica no es una validación experimental. El `status` y el
  `claim_level` declaran la evidencia de la fuente.
- `sigma_operon` se apoya en PWM/contexto; un promotor no demuestra regulación
  in vivo.
- La deduplicación usa `(source,target,edge_type)`. Un conflicto de signo se
  marca, no se resuelve.
- La normalización de metabolitos descarta prefijos `L-`/`D-`/`alpha-`/`beta-`;
  la estereoquímica queda en la etiqueta y la evidencia.
- La reacción se etiqueta con la primera EC válida de la fila. Varias EC pueden
  compartir una reacción; no se crea una arista por cada EC de la misma fila.
- `role=consume` y `status=transport_reaction` son diagnóstico: no producen
  `reaction_metabolite` ni `environment_metabolite`.
- El respaldo Rhea no recalcula `metabolic_edges` ni inventa reacciones.
- `tf_ligand_evidence` solo aporta apoyo estructural; no demuestra unión in
  vivo.
- No hay gold universal de la red regulatoria por genoma: benchmark
  `partial`/`no_gold`, sin F1.
- Los nodos de gen se publican para todo `genes.tsv`; un nodo aislado no
  implica función ni regulación.
- El módulo no escribe `out/regulatory_cycles/`; la detección de ciclos sigue
  siendo responsabilidad de `regulatory_cycles`.

## Archivos

```text
modules/regulatory_network/module.py     implementación y spec GUI
modules/regulatory_network/__init__.py   paquete
modules/regulatory_network/README.md     este documento
tests/test_regulatory_network.py         pruebas sintéticas, sin red
docs/REGULATORY_NETWORK.md               contrato y contexto de la red canónica
```

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `regulatory_network` |
| `name` | Red regulatoria canónica |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `regulatory_network` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `sigma_promoters` | `data/sigma/{genome}/sigma_promoters.tsv` | Promotores sigma-dependientes y factor asignado. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport_edges` | `out/transport_edges/<genoma>/transport_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulatory_network` | `out/regulatory_network/<genoma>/edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `regulatory_network`.
- **Carpeta de ejecución**: `out/regulatory_network/<genoma>/` (o `out/regulatory_network/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — reacciones y metabolitos (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **DBTBS** (`SRC:dbtbs`) — curaduría regulatoria (decorador `@credit`) · [http://dbtbs.hgc.jp/](http://dbtbs.hgc.jp/)
- **PRODORIC** (`SRC:prodoric`) — curaduría regulatoria (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría regulatoria (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **Rhea** (`SRC:rhea`) — reacciones y metabolitos (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | artefactos existentes | nodos/aristas/procedencia | K-12 con tablas reutilizadas; sin gold | `docs/REGULATORY_NETWORK.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **6 opciones**: `include_sigma`, `include_ligand_evidence`, `include_transport`, `rhea_fallback`, `max_unresolved`, `max_metabolites_per_reaction`.
- Botón de ejecución: «Construir red canónica»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
