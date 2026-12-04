# Inferencia suave de transporte (`transport_inference`)

> **Última modificación:** 2026-11-30
> **Estado:** implementado · **Módulo:** `transport_inference` · **Versión:** 0.1.0
> **Implementación:** [`modules/transport_inference/module.py`](../modules/transport_inference/module.py)
> **Pruebas:** [`tests/test_transport_inference.py`](../tests/test_transport_inference.py)
> **README del módulo:** [`modules/transport_inference/README.md`](../modules/transport_inference/README.md)

## 1. Objetivo

Inferir, con **evidencia suave y trazable**, qué metabolitos podrían ser
importados o exportados por transportadores de un genoma bacteriano, sin
depender de `transport_curated.tsv` y sin afirmar que el transporte está
demostrado.

El resultado es una **cola de revisión**:

```text
claim_level = soft_inference
status      ∈ {transport_candidate, import_candidate, export_candidate,
               not_checked}
```

Este documento fija el contrato, el método, el score, las garantías de no
invención y los límites. El README del módulo es la guía de uso; este
documento es la referencia de diseño.

## 2. No objetivos

- No demuestra importe/exporte.
- No mide flux, concentración, expresión ni actividad.
- No sustituye `transport_edges` ni la capa `transport_reviewed`.
- No predice estructura, topología ni número de segmentos transmembrana.
- No usa red, ni bases comerciales, ni curación manual.
- No reporta F1 ni accuracy contra un gold inexistente.

`soft_inference` **no** es `transport_reviewed`.

## 3. Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | sí | producto, `gene_name`, EC, acc, familia |
| Anotación ab initio | `data/annotations_ab_initio/<genoma>/functional.tsv` | no | descripción DIAMOND cuando `genes.tsv` no basta |
| Aristas metabólicas | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | no | `role=product/consume` por gen |
| Consenso de efectores | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | metabolito/condición asociado a TF |
| Red regulatoria | `out/regulatory_network/<genoma>/edges.tsv` | no | TF → operón |
| Operones | `data/regulation/<genoma>/operon_genes.tsv` | no | co-localización de genes |
| Nombres ChEBI | `data/metabolism/tsv/chebiId_name.tsv` | no | léxico de nombres de metabolito |

Notas de formato:

- `genes.tsv` se lee con cabecera. `gene_id` se usa como `protein_id` de salida;
  `gene_name`/`locus_tag` como etiqueta `gene`.
- `functional.tsv` puede tener cabecera o ser el TSV posicional de DIAMOND:
  `query, target, pident, length, mismatch, gapopen, qstart, qend, sstart,
  send, evalue, bitscore, description`. Se conserva el mejor hit por `query`.
- `reaction_metabolite.tsv` usa `gene`/`protein_id` y `role`; se aceptan
  variantes `consume/consumes/substrate` y `product/products`.
- `operon_genes.tsv` usa `operon_id`, `position`, `gene_id`/`gene_name`.
- En `tf_effector_edges.tsv` se descartan efectores de tipo `protein`; las
  condiciones solo se aceptan si su nombre ya existe en ChEBI/reacciones.
- `chebiId_name.tsv` tiene dos columnas separadas por tabulador, con posible
  espacio inicial en el nombre; se limpia.

Ninguna tabla se modifica. El módulo solo lee y escribe bajo
`out/transport_inference/<genoma>/`.

## 4. Método

### 4.1 Detección del transportador

Se combinan `product`, `gene_name`, `fam`, la descripción funcional y la
anotación del gen. Se detecta por:

- palabras clave: `transport`, `permease`, `ABC`, `MFS`, `symporter`,
  `antiporter`, `uniporter`, `translocase`, `channel`, `porin`, `pump`,
  `efflux`, `exporter`, `importer`, `uptake`, `major facilitator`;
- EC 7.x (translocasas), aunque no aparezca la palabra «transport».

La familia publicada se decide con prioridad:

```text
abc > mfs > symporter > antiporter > channel > ec7 > efflux > permease >
transporter
```

Es una etiqueta textual para trazabilidad, no una clasificación evolutiva.

### 4.2 Asignación del metabolito candidato

Para cada transportador se construye un conjunto de candidatos:

1. **Producto/operón (texto).** Se buscan nombres del léxico (ChEBI,
   reacciones, efectores) en el producto del transportador o en el producto de
   los co-miembros de su operón. La búsqueda usa secuencias de tokens, no
   subcadenas, para reducir falsos positivos.
2. **Enzima catabólica que consume.** Filas `role=consume` de genes del
   operón. Se conservan el gen consumidor, EC y Rhea en `evidence`.
3. **Efectores.** Metabolitos del consenso para los TF que regulan el operón
   (según `edges.tsv`) o que pertenecen a él.
4. **Producto de una enzima del operón.** Solo si el transportador se anota
   como bomba de exporte o el producto tiene nombre tóxico/exportable.

Se excluyen metabolitos de moneda/ubicuos (`ATP`, `ADP`, `H+`, `H2O`,
fosfato, `NAD(P)`, `CoA`, `O2`, `CO2`, amonio, etc.) y nombres genéricos
(`acid`, `ion`, `metal`, `compound`). Sin un nombre válido no hay candidato.

El nombre normalizado se usa como clave interna; el nombre publicado es el de
la fuente. Esto puede agrupar estereoisómeros o sales, y es una limitación
declarada.

### 4.3 Dirección

```text
import_signal = enzima_del_operon_consume(metabolito)
                OR (sin_biosintesis_observada AND metabolito_es_sustrato)

export_signal = transportador_anotado_como_bomba_de_exporte
                OR metabolito_anotado_como_toxico/exportable

si import_signal AND export_signal  → unknown        (conflicto)
si export_signal                   → export_candidate
si import_signal                   → import_candidate
si no                              → unknown
```

- `sin_biosintesis_observada` solo se evalúa si existe
  `reaction_metabolite.tsv`. Significa que el metabolito no aparece como
  `role=product` en el genoma; no prueba auxotrofía.
- `metabolito_es_sustrato` significa que aparece como `role=consume` en
  cualquier gen del genoma con esa tabla.
- La señal de exporte del transportador se busca en su anotación
  (`efflux`, `export`, `detox`, `resistance`, `multidrug`, `drug`, `toxin`,
  `antibiotic`, `pump`, `arsenite`, `tellurite`, mercurio, cadmio, cromato,
  etc.).
- La señal tóxica del metabolito usa el mismo vocabulario, más
  antibióticos/toxinas. No se usan metales esenciales aislados (`zinc`,
  `cobre`, `cobalto`, `níquel`) para no convertir una importación en
  exportación solo por el nombre del metal.

### 4.4 Score

El score es una suma acotada de evidencias, no una probabilidad:

| Componente | Peso | Evidencia |
|---|---:|---|
| `transportador` | 0.30 | transportador detectado |
| `metabolito_en_producto_operon` | 0.25 | metabolito en producto/operón o producto de enzima del operón |
| `enzima_catabolica_consume` | 0.25 | enzima del operón consume el metabolito |
| `sin_ruta_biosintetica` | 0.10 | no aparece como producto observado |
| `contexto_operon` | 0.10 | co-miembro de operón o TF que lo regula |

```text
score = min(1.0, 0.30·T + 0.25·M + 0.25·C + 0.10·B + 0.10·O)
```

Cada componente aparece una sola vez. El detalle se publica como
`components=transportador:0.30,...` en `evidence`. Una fila `not_checked` no
tiene componente `transportador`.

### 4.5 Estado

| Transportador | Metabolito | Dirección | `status` |
|---|---|---|---|
| sí | sí | import | `import_candidate` |
| sí | sí | export | `export_candidate` |
| sí | sí | unknown | `transport_candidate` |
| no | sí | unknown | `not_checked` |
| sí | no | — | no se emite fila; se cuenta en el resumen |

`not_checked` es cobertura insuficiente, **no** evidencia negativa.

## 5. Contrato de salida

`out/transport_inference/<genoma>/transport_inference.tsv`, columnas exactas:

```text
genome, gene, protein_id, metabolite, direction, transporter_family,
score, reasons, source, evidence, claim_level, status
```

- Ordenadas por `gene`, `metabolite`, `direction`, `status`.
- `score` con tres decimales, en `[0, 1]`.
- `claim_level` siempre `soft_inference`.
- `status` nunca `transport_reviewed`.
- En `not_checked` sin transportador, `gene`, `protein_id` y
  `transporter_family` quedan vacíos; `source` y `evidence` explican por qué.
- No se emiten filas con `metabolite` vacío.

`summary.json` incluye:

- disponibilidad de cada entrada;
- `counts`: genes, transportadores, transportadores sin metabolito,
  candidatos, efectores, huérfanos, filas por estado/dirección/familia,
  truncamientos y `n_transport_reviewed` (siempre 0);
- `score_components` con los pesos;
- `options`, `rules`, `limitations`, `warnings`;
- `benchmark`: `status=partial`, `gold=no_gold`, métrica de cobertura y nota
  de que no se reporta F1.

## 6. Garantías de no invención

1. Sin coincidencia de transportador, no se crea un gen/proteína
   transportadora.
2. Sin nombre de metabolito válido, no se crea una fila.
3. Sin tabla de reacciones, no se afirma ausencia de biosíntesis ni consumo.
4. Sin señal de dirección, no se elige importe/exporte.
5. Ante señales contradictorias, no se elige: `unknown`.
6. Ninguna fila se promueve a `transport_reviewed`.
7. No se usa `transport_curated.tsv`.

## 7. Validación

`tests/test_transport_inference.py` usa datos sintéticos en `tmp_path`, sin red
ni datos reales. Cubre:

- contrato de columnas, registro, `status_fn` y autoprueba;
- transportador + consumo catabólico → `import_candidate` con score 1.0;
- biosíntesis observada → se retira el componente de ausencia (score 0.9);
- bomba de exporte → `export_candidate`;
- sin transportador → `not_checked` sin gen/proteína;
- sin metabolito → cero filas y contador explícito;
- score acotado y suma de componentes coherente con `evidence`;
- resumen `partial`/`no_gold`, `soft_inference` y cero `transport_reviewed`;
- detección por `functional.tsv`;
- efector como candidato sin componente extra;
- `include_not_checked`, truncamiento y error explícito sin `genes.tsv`.

## 8. Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** candidatos con
evidencia suave / candidatos revisables.

No existe un gold universal transporte→gen por genoma. La métrica mide
cobertura y trazabilidad, no importe medido. No se reporta F1, accuracy ni
AUC.

## 9. Límites y deuda

- La detección textual puede sobreanotar proteínas de membrana.
- La coincidencia por nombre puede confundir compuestos homónimos.
- La ausencia de biosíntesis depende de una tabla incompleta.
- El contexto de operón es co-localización, no co-expresión.
- El consumo observado se usa como proxy de catabolismo; no se distingue
  catabolismo de anabolismo.
- El consenso de efectores no demuestra unión TF–metabolito.
- El score no está calibrado y se satura en 1.0.
- `transport_inference` aún no está registrado en `modules/artifacts.py`; la
  integración en el DAG es deuda separada.
- La validación es sintética; falta una revisión manual de una muestra de
  genomas para estimar precisión.

## 10. Créditos

- **ChEBI** (nombres de metabolito): CC BY 4.0.
- **Rhea** (identificadores de reacción): CC BY 4.0.
- **UniProt/Swiss-Prot** (accesiones y descripciones): CC BY 4.0.
- **NCBI RefSeq/GenBank** (genes y proteínas): dominio público.
- **DIAMOND** (anotación funcional consumida, no ejecutada): BSD.
- **Pyrodigal** (origen de `genes.tsv`, no invocado): ver
  [`CREDITOS.md`](../CREDITOS.md).

Los créditos completos están en [`CREDITOS.md`](../CREDITOS.md); las
condiciones de uso, en [`DATA_NOTICE.md`](../DATA_NOTICE.md).
