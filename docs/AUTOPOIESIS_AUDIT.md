# Auditoría de autopoiesis por subsistemas

> **Última modificación:** 2026-12-01
> **Qué es:** ficha técnica y conceptual del módulo
> [`autopoiesis_audit`](../modules/autopoiesis_audit/module.py).
> **Qué no es:** un veredicto «autopoiético / no autopoiético» ni un score
> único de vida.
> **Documentos relacionados:** [`AUTOPOIESIS.md`](AUTOPOIESIS.md),
> [`AUTOPOIETIC_GAP_ANALYSIS.md`](AUTOPOIETIC_GAP_ANALYSIS.md),
> [`PROJECT_STATE_AND_EXPECTATIONS.md`](PROJECT_STATE_AND_EXPECTATIONS.md),
> [`GLOBAL_STATE_AND_MODULE_AUDIT.md`](GLOBAL_STATE_AND_MODULE_AUDIT.md).

## 1. Principio

En la formulación de Maturana, Varela y Uribe, un sistema autopoiético es una
**red de procesos** que produce continuamente los componentes que la
constituyen, mantiene un **límite** frente al entorno y se reproduce como red.
La **organización** es la red de relaciones; la **estructura** es su
realización concreta (enzimas, lípidos, genoma). Una bacteria puede perder
genes, adquirir plásmidos o depender de un hospedador y seguir conservando la
organización autopoiética.

De ahí las dos reglas que este módulo hace operativas:

```text
la autopoiesis es una propiedad de la red, no de una lista de genes
no se declara autopoiesis sin medio/condición
```

El módulo no calcula un número global. Audita **seis subsistemas** por
separado y publica el estado y la evidencia de cada uno. Un subsistema
`partial`, `requires_environment` o `unknown` no convierte al organismo en
«no autopoiético»: describe qué parte de la red no se puede sostener con los
datos disponibles en la condición declarada.

## 2. Subsistemas auditados

| `subsystem` | Qué cubre | Fuentes principales |
|---|---|---|
| `precursor_metabolism` | biosíntesis de aminoácidos, nucleótidos, cofactores y precursores centrales | `data/metabolism/essential/essential_pathways.tsv`, `essential_priority_targets.tsv`, `out/metabolic_edges/<genoma>/` |
| `energy_redox` | glucólisis, TCA, anaplerosis, cadena respiratoria, quinonas, glutatión/tioredoxina | el mismo catálogo curado + red metabólica del genoma |
| `membrane_transport` | lípidos de membrana, pared, LPS, terpenoides de membrana y maquinaria de transporte | catálogo curado + `out/transport_inference/`, `data/metabolism/transport_curated.tsv`, `data/membrane/` (si existe) |
| `information` | replicación de ADN, transcripción, traducción/ribosoma, aminoacil-tRNA, plegamiento | `data/labels/gene_evidence/<genoma>.tsv` (GO) o, como respaldo, familias génicas de `genes.tsv` |
| `regulation_homeostasis` | regulación transcripcional, transducción de señal, estrés, homeostasis de metales | GO local, `data/tf_candidates/`, `out/regulatory_network/` (si existe) |
| `repair_replication` | reparación de ADN, recombinación, división celular | GO local o familias génicas de respaldo |

Cada fila de la salida es un **componente** de un subsistema: una ruta curada,
un conjunto de términos GO o una familia génica. El componente no es una
prueba de función: es la unidad mínima que se puede auditar con evidencia
declarada.

## 3. Estados

Solo se publican estos cuatro estados:

| `status` | Significado operativo |
|---|---|
| `self_maintaining` | todos los componentes auditables del subsistema están presentes en la red anotada |
| `partial` | hay componentes presentes y ausentes; la red no se cierra con lo auditado |
| `requires_environment` | la producción interna no alcanza y hay evidencia de suministro desde el entorno (transporte/medio) |
| `unknown` | no hay datos suficientes para decidir; **la ausencia no está demostrada** |

Reglas de agregación del resumen:

```text
todos los componentes self_maintaining -> self_maintaining
algún componente partial              -> partial
sin partial y algún requires_environment -> requires_environment
en cualquier otro caso                -> unknown
```

No existe un estado «no autopoiético» y no existe una fila agregada de
genoma con un score global. `n_present` cuenta componentes `self_maintaining`;
`n_missing` es el resto y **no** significa que falte el componente en el
genoma.

## 4. Condición y medio

`requires_environment` exige una condición y una fuente de suministro. Si el
componente no tiene ninguna unidad interna presente y la cobertura del entorno
es solo parcial, `missing` lo declara (`cobertura_entorno=parcial(n/m)`): el
estado indica dependencia del entorno, no que todas las unidades estén
cubiertas. El módulo construye la evidencia local con:

- `out/transport_inference/<genoma>/transport_inference.tsv`
  (candidatos de importación; se excluye `direction=unknown`),
- `data/metabolism/transport_curated.tsv` (transporte curado del genoma),
- `data/metabolism/boundaries.json` (fuentes del medio del proyecto).

Sin medio declarado no se puede afirmar que el entorno cubra una ausencia. Por
eso el resumen lo escribe explícitamente en `notes`:

```text
condicion_medio=mineral_definido (según boundaries.json; no validada experimentalmente)
no declara autopoiesis global
```

Ser auxótrofo, simbionte, parásito o depender de transporte **no** convierte a
una bacteria en «no autopoiética»: cambia qué componentes sostiene la red con
lo que fabrica y qué componentes sostiene con lo que importa.

## 5. Entradas

| Entrada | Obligatoria | Uso |
|---|---|---|
| `data/regulation/<genoma>/genes.tsv` | una de las dos | genes y familias génicas; calidad de anotación |
| `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | una de las dos | presencia de reacciones con gen/proteína |
| `data/metabolism/essential/essential_pathways.tsv` | no | catálogo curado de rutas; sin él se cae a KEGG |
| `data/metabolism/essential/essential_priority_targets.tsv` | no | unidades (targets) por ruta |
| `data/metabolism/essential/essential_exceptions.tsv` | no | excepciones documentadas: ausencia no es error |
| `data/kegg/pathway_reactions.tsv` | no | respaldo de reacciones de ruta |
| `data/labels/gene_evidence/<genoma>.tsv` | no | anotación GO (evidencia de información/regulación/reparación) |
| `out/transport_inference/<genoma>/transport_inference.tsv` | no | suministro desde el entorno |
| `data/metabolism/transport_curated.tsv` | no | transporte curado |
| `data/metabolism/boundaries.json` | no | fuentes del medio |
| `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | evidencia de reguladores |
| `out/regulatory_network/<genoma>/edges.tsv` | no | red regulatoria ya publicada |
| `data/membrane/<genoma>.tsv` | no | proteínas de membrana ya clasificadas |

Ninguna fuente se inventa y ninguna ausencia se interpreta como ausencia física:
la falta de un fichero produce estado `unknown`, no `missing`.

## 6. Salidas

```text
out/autopoiesis_audit/<genoma>/autopoiesis_subsystems.tsv
out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv
```

`autopoiesis_subsystems.tsv`:

```text
genome, subsystem, component, status, missing, evidence
```

`autopoiesis_summary.tsv`:

```text
genome, subsystem, n_components, n_present, n_missing, status, notes
```

Las columnas `evidence` y `missing` son pares `clave=valor` separados por `;`
sin tabuladores. `missing` enumera las unidades ausentes o no comprobadas; su
lectura correcta es «no demostrado», nunca «cerrado como ausente».

## 7. Cómo ejecutarlo

```bash
cd dna_poc
python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext

m = get("autopoiesis_audit")
ctx = RunContext(Path("data"), Path("out"), m.config({}))
res = m.run(ctx, "ecoli_k12")
print(res.ok, res.metrics)
PY
```

La GUI lo descubre automáticamente (`modules/registry.py`); no hay registro
central que editar. Cada ejecución deja además `run_manifest.json` con
contrato, opciones, entradas, salidas y créditos (`modules/store.py`).

## 8. Resultados de referencia

Primera implementación sobre los datos locales del proyecto (salida en
`out_root` temporal; ~2,5 s por genoma):

| `subsystem` | K-12 (`ecoli_k12`) | B. subtilis (`subtilis`) |
|---|---|---|
| `precursor_metabolism` | `partial` (22 componentes, 6 `self_maintaining`) | `partial` (22, 5) |
| `energy_redox` | `partial` (8, 0) | `partial` (8, 0) |
| `membrane_transport` | `partial` (6, 2) | `partial` (6, 2) |
| `information` | `self_maintaining` (5, 5) | `self_maintaining` (5, 5) |
| `regulation_homeostasis` | `self_maintaining` (4, 4) | `self_maintaining` (4, 4) |
| `repair_replication` | `self_maintaining` (3, 3) | `self_maintaining` (3, 3) |

Estados de los 48 componentes por genoma: K-12 = 20 `self_maintaining`,
19 `partial`, 3 `requires_environment`, 6 `unknown`; B. subtilis = 19, 21, 0,
8. Condición declarada en ambos: `mineral_definido`
(`data/metabolism/boundaries.json`; no validada experimentalmente) y
`global_status=not_declared_without_condition`.

Ejemplos reales de `requires_environment` (K-12): `map00220` (L-ornitina
importada), `map00230` (guanosina importada), `map00564`
(CDP-etanolamina/etanolamina). Ejemplos de `unknown`: `map00190` (no hay
reacciones para ese mapa en `data/kegg/pathway_reactions.tsv`, `not_checked`,
no ausencia) y rutas con `excepcion_documentada=true`.

Lectura honesta: `self_maintaining` en `information`/`regulation`/`repair` se
apoya en anotación GO (p. ej. 30 genes de replicación con término GO en K-12)
y umbrales curados internos; no demuestra que el subsistema funcione. Los
subsistemas metabólicos quedan `partial` porque la red local no cubre todas
las reacciones del catálogo KEGG, no porque la bacteria carezca de ellas.

## 9. Límites

- No demuestra autopoiesis: audita componentes y declara el estado.
- No demuestra ausencia de función: una ruta no detectada puede ser anotación
  incompleta, homología remota, pérdida real o dependencia ecológica.
- GO es evidencia de anotación, no de actividad; su ausencia no es ausencia.
- Las familias génicas de respaldo usan nombre/producto: son una heurística
  declarada, no una prueba.
- No hay medio experimental por genoma; `requires_environment` usa el medio del
  proyecto (`boundaries.json`) y el transporte inferido.
- No hay gold universal de autopoiesis ni de rutas para los 400 genomas.
- Un `self_maintaining` significa «los componentes auditables están presentes
  en la anotación», no «la bacteria está viva» ni «el subsistema funciona».

## 10. Créditos y agradecimientos

Este módulo no existiría conceptualmente sin la obra de **Humberto Maturana** y
**Francisco Varela**. Su definición de autopoiesis —la organización de un
sistema vivo como red de procesos que se produce a sí misma— es la perspectiva
que orienta este módulo: no puntuar «vida», sino auditar qué componentes de la
red están y qué condiciones requiere la red para seguir produciéndose. Les
agradecemos esa mirada, que convierte una lista de genes en una pregunta por la
red.

Referencias:

- Varela, F. J., Maturana, H. R., & Uribe, R. (1974). *Autopoiesis: the
  organization of living systems, its characterization and a model*. BioSystems
  5(4):187–196. DOI:
  [10.1016/0303-2647(74)90031-8](https://doi.org/10.1016/0303-2647(74)90031-8).
- Maturana, H. R., & Varela, F. J. (1980). *Autopoiesis and Cognition: The
  Realization of the Living*. D. Reidel.
- Maturana, H. R., & Varela, F. J. (1973). *De máquinas y seres vivos:
  una teoría sobre la organización biológica*. Editorial Universitaria.

**Nota de honestidad:** las referencias son el marco conceptual del módulo;
los autores no participaron en el diseño ni en la implementación, y los
errores o interpretaciones son responsabilidad del proyecto.

Fuentes de datos que el módulo sí consume y que deben acreditarse en
[`CREDITOS.md`](../CREDITOS.md): **KEGG** (rutas), **Rhea** (reacciones),
**GO/GOA** (anotación) y **UniProt** (si se usa anotación transferida). Los
pesos y umbrales de los componentes son curaduría interna del proyecto; no
provienen de una base externa.

### Estado en `CREDITOS.md`

Desde la integración del 2026-12-01, [`CREDITOS.md`](../CREDITOS.md) incluye la
sección **«Perspectiva conceptual: autopoiesis»** con las referencias de
Maturana/Varela y el agradecimiento, y la tabla «Qué usa cada módulo» incluye
las entradas de `metabolic_completeness_audit` y `autopoiesis_audit`. Este
documento conserva la versión larga del texto para trazabilidad:

> La auditoría de autopoiesis se apoya en la formulación de **Humberto
> Maturana** y **Francisco Varela**: un sistema autopoiético es una red de
> procesos que produce los componentes que la constituyen, mantiene un límite
> frente al entorno y se reproduce como red. Esa perspectiva guía el diseño:
> auditar subsistemas y condiciones, no puntuar «vida» ni declarar un
> organismo «no autopoiético».
>
> Agradecemos a Maturana y Varela la forma en que su trabajo nos da una nueva
> perspectiva: la bacteria deja de ser una lista de genes y pasa a ser una red
> que se produce y que depende de condiciones. El proyecto es responsable de
> cualquier error de interpretación.

## 11. Integración (estado)

Estado verificado en el árbol de trabajo (2026-12-01):

- los ids de artefacto `autopoiesis_subsystems` y `autopoiesis_summary` están
  declarados en `modules/artifacts.py::UNREGISTERED_ARTIFACTS` (deuda visible)
  y las filas de los dos módulos aparecen en `CREDITOS.md`;
- `modules/graph.py::FASTA_POLICY` incluye `autopoiesis_audit` como módulo de
  tipo proyecto, `benchmarks/registry.tsv` tiene una fila `no_gold` y
  `docs/MODULE_REGISTRY.*` y `docs/CREDITS_MODULES.*` están regenerados;
- la sección conceptual de Maturana/Varela está integrada en `CREDITOS.md`
  (§ «Perspectiva conceptual: autopoiesis»);
- opcional para el lead: registrar `autopoiesis_subsystems`/`autopoiesis_summary`
  en `modules/planner.py::OUT_ARTIFACTS` si se quieren resolver en el DAG; no es
  imprescindible porque `ModuleResult.outputs` ya usa las claves de artefacto.
- Los tests sintéticos del módulo no dependen de esta integración.
