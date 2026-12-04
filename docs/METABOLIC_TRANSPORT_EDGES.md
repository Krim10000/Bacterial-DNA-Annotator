# Aristas metabólicas y de transporte

> **Última modificación:** 2026-11-29
> **Estado:** contrato de dos productores nuevos · **Benchmark:** `partial` /
> `no_gold`
> **Módulos:** [`metabolic_edges`](../modules/metabolic_edges/README.md) y
> [`transport_edges`](../modules/transport_edges/README.md)

## 1. Objetivo

`regulatory_cycles` necesita dos familias de aristas que hoy deriva dentro de su
propio grafo:

```text
reacción → metabolito      (productos Rhea; sustratos = consumo)
ambiente → metabolito      (transporte/importe con evidencia)
```

Este documento fija el contrato de dos **productores independientes** que
publican esas aristas una sola vez, por genoma, para que un consumidor las
reutilice **sin recalcular** Rhea ni las tablas de transporte.

La integración en `regulatory_cycles` **no se hizo en esta entrega** porque la
instrucción prohíbe modificar módulos existentes. `regulatory_cycles` sigue
calculando sus aristas internamente; las tablas descritas aquí son el contrato
para una lectura posterior. Los dos productores no tocan `regulatory_cycles`,
`webapp`, `docs` preexistentes, créditos ni datos.

## 2. Flujo

```text
genes.tsv (todos los genes)
        │ EC / accesión
        ▼
Rhea: rhea2ec + rhea2uniprot + participantes + ecuaciones
        │
        ▼
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
        │  role=product, status=edge
        │
        │
out/effector_consensus/<genoma>/tf_effector_edges.tsv
        │  effector_type=condition/import
        ▼
transport*.tsv + chebi_transport_rhea.tsv + rhea2acc_transport.tsv
        │
        ▼
out/transport_edges/<genoma>/transport_edges.tsv
```

Ninguno de los dos módulos inventa una reacción, un transportador o una
dirección. Si falta evidencia, el resultado es vacío o `not_checked`, y el
`summary.json` lo declara.

## 3. `metabolic_edges`

### 3.1 Entradas

| Entrada | Uso |
|---|---|
| `data/metabolism/tsv/rhea_participants.tsv` | rol `substrates`/`products`, ChEBI, `TRANSPORT`, dirección |
| `data/metabolism/tsv/rhea_equations.tsv` | ecuación en la evidencia |
| `data/metabolism/tsv/rhea2ec.tsv` | EC → Rhea master |
| `data/metabolism/tsv/rhea2uniprot_sprot.tsv` | accesión → Rhea master |
| `data/metabolism/tsv/chebiId_name.tsv` | ChEBI → nombre (opcional) |
| `data/regulation/<genoma>/genes.tsv` | EC/acc de **todos** los genes |

### 3.2 Salida

```text
out/metabolic_edges/<genoma>/reaction_metabolite.tsv
out/metabolic_edges/<genoma>/summary.json
```

Columnas:

```text
genome, gene, protein_id, ec, rhea_id, reaction_id, direction,
metabolite, role, source, evidence, status
```

### 3.3 Semántica

| Campo | Valor | Regla |
|---|---|---|
| `role` | `product` | genera `reaction → metabolite` |
| `role` | `consume` | sustrato; **no** es una arista de producción |
| `status` | `edge` | producto de reacción no-transporte |
| `status` | `consume` | sustrato consumido |
| `status` | `transport_reaction` | producto de reacción `TRANSPORT=true`; no es biosíntesis |
| `rhea_id` / `reaction_id` | `RHEA:<master>` | maestro único; no se inventa |
| `direction` | `UN`/`LR`/`RL`/`BI` | elegida por `UN > LR > RL > BI` |

Filtro para un consumidor que solo quiera producción:

```text
role=product AND status=edge
```

Los sustratos se conservan para demostrar **consumo** de un efector. Un producto
de transporte no se publica como producción: su importe pertenece a
`transport_edges`.

### 3.4 Fuente global

Se indexan todos los genes de `genes.tsv`, no solo los de un operón. El módulo
no lee `operon_genes.tsv` ni `regulon.json`. Así un productor fuera del operón
diana sigue estando disponible para el consumidor.

### 3.5 No invención

- EC o accesión sin Rhea → ninguna fila.
- Rhea master sin participantes → ninguna fila.
- Variantes de dirección no elegidas → no se publican.
- El resumen cuenta `n_ec_without_rhea`, `n_acc_without_rhea`,
  `n_masters_without_participants` y `n_genes_without_rhea`.

## 4. `transport_edges`

### 4.1 Entradas

| Entrada | Uso |
|---|---|
| `data/metabolism/transport*.tsv` | evidencia por genoma: estado, Rhea, transportador, `tier` |
| `data/metabolism/transport_t1/ref/chebi_transport_rhea.tsv` | ChEBI → Rhea de transporte (global) |
| `data/metabolism/transport_t1/ref/rhea2acc_transport.tsv` | Rhea → accesión/organismo |
| `data/metabolism/tsv/chebiId_name.tsv` | ChEBI → nombre (opcional) |
| `data/regulation/<genoma>/genes.tsv` | accesión → gen/proteína local |
| `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | candidatos `effector_type=condition/import` |

### 4.2 Salida

```text
out/transport_edges/<genoma>/transport_edges.tsv
out/transport_edges/<genoma>/summary.json
```

Columnas:

```text
genome, gene, protein_id, metabolite, direction, transporter,
rhea_id, source, evidence, status
```

### 4.3 Niveles y estados

| Nivel | Origen | `status` | `direction` | ¿Importe? |
|---|---|---|---|---|
| T1 | `t1_bacterial`, `imported`, homólogo aceptado | `transport_reviewed` | `import` si `effector_type=import` | sí |
| T1 revisión | `t1_review` | `transport_review` | `transport` | no |
| T2 | `transport_reaction_only` | `transport_reaction_only` | `transport` | no |
| T3 | `no_transport`, `not_found` | `no_transport` | `unknown` | no |
| sin cobertura | no hay tabla aplicable | `not_checked` | `unknown`/`condition` | no |

Regla conservadora:

```text
importe admitido = status=transport_reviewed AND direction=import
```

`transport_review` y `transport_reaction_only` son cola de revisión. Una
reacción Rhea de transporte no demuestra que el genoma tenga ese transportador.
Una tabla que no cubre el genoma deja `not_checked`, no ausencia.

### 4.4 Mapeo local

- El gen/proteína local se asigna solo por **accesión exacta** entre el
  transportador y `genes.tsv`.
- `rhea2acc_transport.tsv` es global; una accesión de otra especie no se
  convierte en gen local. Si no hay coincidencia, `gene` y `protein_id` quedan
  vacíos y la accesión se conserva en `transporter`.
- `chebi_transport_rhea.tsv` aporta la reacción global, no un transportador
  local.
- La dirección no se deduce de una tabla que no la declara.

## 5. Uso previsto por `regulatory_cycles`

Cuando se habilite la lectura (fuera de esta entrega), el consumidor puede:

1. Leer `reaction_metabolite.tsv` y quedarse con
   `role=product AND status=edge`.
2. Usar `reaction_id`/`rhea_id` para el nodo reacción y `ec` para enlazar con
   el gen.
3. Leer `transport_edges.tsv` y crear `environment → metabolite` solo para
   `status=transport_reviewed AND direction=import`; el resto se conserva como
   estado, no como arista.
4. Conservar `source` y `evidence` en la arista del ciclo para no perder
   procedencia.

Nada de esto cambia el contrato actual de `regulatory_cycles`; es una vía de
reutilización documentada.

## 6. Modos y caché

Ambos módulos declaran:

```text
scope = catalog_species
modes = ("catalog", "species")
```

- `species` deriva desde las tablas y escribe la salida.
- `catalog` lee la salida ya escrita y **no recalcula**.
- `status()` informa disponibilidad; `selftest()` es sintético y sin red.

## 7. Benchmarks

| Módulo | Estado | Gold | Métrica |
|---|---|---|---|
| `metabolic_edges` | `partial` | `no_gold` | reacciones con producto Rhea / genes con EC o accesión |
| `transport_edges` | `partial` | `no_gold` | metabolitos con evidencia de transporte / candidatos |

No existe un gold universal por genoma para ninguna de las dos familias. No se
reporta F1. Las métricas miden **cobertura de evidencia declarada**, no flujo
metabólico, importe medido ni actividad.

## 8. Límites compartidos

- Producto Rhea ≠ producción in vivo; transporte con evidencia ≠ importe
  medido.
- La dirección metabólica se elige por preferencia; la de transporte solo se
  afirma en T1.
- Los nombres de metabolito conservan la etiqueta de origen; la normalización
  fina es del consumidor.
- Las tablas de transporte pueden no cubrir un genoma: `not_checked` es deuda
  de datos.
- Los mapas Rhea → accesión tienen sesgo de Swiss-Prot y de los organismos
  representados.
- Los artefactos `metabolic_edges` y `transport_edges` aún no están registrados
  en `modules/artifacts.py`; el registro del DAG es deuda de integración.
- No se modificó `regulatory_cycles`, `webapp`, créditos ni datos.

## 9. Herramientas y bases de datos

| Recurso | Uso | Licencia / crédito |
|---|---|---|
| **Rhea** | reacciones, participantes, direcciones, transporte | CC BY 4.0 · [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **ChEBI** | metabolitos y nombres | CC BY 4.0 · [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **UniProt / Swiss-Prot** | accesiones y transportadores | CC BY 4.0 · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **IUBMB / EC** | números de enzima | uso académico; no se redistribuye |
| **NCBI RefSeq / GenBank** | genes y proteínas del genoma | dominio público (NCBI) |
| **TRANSPORT_LAYER del proyecto** | niveles T1/T2/T3 y tablas `transport*` | datos internos; ver [`TRANSPORT_LAYER.md`](../data/metabolism/TRANSPORT_LAYER.md) |

Créditos completos: [`CREDITOS.md`](../CREDITOS.md). Condiciones de uso:
[`DATA_NOTICE.md`](../DATA_NOTICE.md).

## 10. Documentación relacionada

- [`metabolic_edges`](../modules/metabolic_edges/README.md)
- [`transport_edges`](../modules/transport_edges/README.md)
- [`regulatory_cycles`](../modules/regulatory_cycles/README.md)
- [Alcance de módulos](MODULE_SCOPES.md)
- [Modos de ejecución](MODULE_MODES.md)
- [Capa de transporte](../data/metabolism/TRANSPORT_LAYER.md)
- [Créditos](../CREDITOS.md)
