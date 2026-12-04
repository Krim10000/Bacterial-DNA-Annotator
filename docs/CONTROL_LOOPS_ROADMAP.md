# Roadmap: de grafo candidato a lazos de control

> **Última modificación:** 2026-11-27
> **Punto de partida:** el proyecto ya tiene un grafo candidato σ/TF/operón
> (786.389 aristas estructurales, 65 aristas TF→operón en K-12, 5 FFL y 3.198
> CASES), pero **cero lazos con signo, condición y validación**.
> **Objetivo:** pasar de “topología” a “control”: aristas firmadas, condiciones,
> efectores y ciclos con evidencia combinada.

## 1. Diagnóstico

| Pieza | Estado | Qué falta |
|---|---|---|
| σ→operón | 🟡 73.202 asignaciones | signo y condición |
| TF→operón | 🟡 65 aristas K-12 (8 TF) | más TF y especies |
| TF→gen sigma | ⛔ 0 aristas | **cierra ciclos** |
| Signo | ⛔ | activador/represor curado o inferido |
| Efector | 🟡 parcial | metabolito→TF |
| Condición | ⛔ | expresión/perturbación |
| Feedback | ⛔ | arista de vuelta + signo |
| Validación | ⛔ | gold de ciclos |

**Conclusión:** el cuello de botella no es el número de aristas; es la
**arista de vuelta TF→sigma** y la **evidencia de signo/condición**.

## 2. Definición operativa

Un lazo de control se anota solo si tiene:

```text
nodo regulador (TF/sigma)
  → borde dirigido y firmado (activa/reprime)
  → nodo diana (gen/operón)
  → condición (p. ej. heat shock)
  → evidencia (curada, transferida, motif+contexto, expresión)
  → confianza y fuente recuperable
```

Estados:

| Estado | Significado |
|---|---|
| `structural_cycle_candidate` | ciclo topológico sin signo/condición |
| `functional_loop_candidate` | ciclo con signo y condición inferidos, sin gold |
| `validated_loop` | ciclo con evidencia curada/experimental independiente |

No se usa “lazo” para un ciclo topológico sin signo.

## 3. Plan por fases

### Fase A — cerrar el grafo (base hecha; ampliar cobertura)

Detalle: [`TF_SIGMA_EDGES.md`](TF_SIGMA_EDGES.md).

**Antes de ampliar TF→sigma:** el TF tiene que existir. Cómo detectarlo sin
depender de la anotación está en
[`TF_DETECTION_WITHOUT_ANNOTATION.md`](TF_DETECTION_WITHOUT_ANNOTATION.md)
y primera prueba en [`TF_DETECTION_BENCHMARK.md`](TF_DETECTION_BENCHMARK.md):
dominio + arquitectura + estructura + ortología + contexto, con evidencia
separada y benchmark contra K-12/*B. subtilis*.

1. **TF→gen sigma**: tabla construida (`data/regulatory/tf_sigma_edges.tsv`,
   49 aristas K-12; benchmark en `TF_SIGMA_BENCHMARK.md`). Falta ampliar a más
   especies y TF.
   - RegulonDB `TF-RISet` y `NetworkRegulatorGene`.
   - PRODORIC (409 matrices; 3.215 sitios).
   - DBTBS para *B. subtilis*.
   - CollecTF/RegPrecise si hay descarga estable.
   - Si no hay curado: transferencia por ortología, marcada `orthology_transfer`.
2. **Signo**: conservar `+`/`-` curado y marcar `unknown` cuando no exista.
3. **Posición**: clasificar el sitio respecto al promotor (CASE grammar:
   activador clase I/II, represor estérico, represor aguas arriba).
4. **Insertar en el grafo**: hecho; el grafo pasó de 0 a 1 ciclo firmado
   (`signed_cycle_candidate`, baja confianza).
5. **Benchmark mínimo**: hecho para TF→sigma K-12; falta ciclos/FFL de
   *B. subtilis* y más especies.

### Fase B — evidencia independiente (2–4 semanas)

1. **Conservación**: transferir aristas a los 400 genomas por ortología;
   conservar solo las que aparecen en ≥2 genomas del mismo género.
2. **Contexto**: módulos funcionales, operón, vecindad, sigma; usar
   `93_scan_tf_sites.py` y `94_cross_evidence.py`.
3. **Expresión pública**: GEO/Expression Atlas; no integrar sin metadatos de
   condición y sin declarar que es correlación.
4. **Controles negativos**: aristas barajadas, signos invertidos, TFs sin sitio;
   medir falsos positivos.
5. **Incertidumbre**: reportar intervalo/confianza, no un score único.

### Fase C — acoplamiento metabólico y cinética (1–3 meses)

1. **Efector→TF**: unir metabolito (ChEBI/Rhea) con TF y con la reacción que
   produce/consume el efector.
2. **Termodinámica**: eQuilibrator para dirección/ΔG.
3. **Cinética**: SABIO-RK/BRENDA para Km/kcat; COPASI/libRoadRunner para
   simular el lazo.
4. **Validación**: comparar el ciclo con crecimiento/expresión; diseñar
   mutantes/EMSA para los 5–10 ciclos prioritarios.

## 4. Herramientas recomendadas

| Necesidad | Herramienta | Coste | Nota |
|---|---|---|---|
| TF→gen/sitio | RegulonDB, DBTBS, PRODORIC | bajo | curado; K-12/B. subtilis |
| TF→gen en otras especies | OrthoDB/eggNOG + ortología | bajo | transferencia, no curado |
| Motivos/posición | MEME/FIMO, PyProBound | bajo/medio | no confundir motivo con unión |
| Expresión | GEO, Expression Atlas | medio | metadatos y condición obligatorios |
| Red | NetworkX/igraph, Cytoscape | bajo | análisis de ciclos y motivos |
| Metabolismo | Rhea, ChEBI, BRENDA, SABIO-RK | bajo | licencias |
| Termodinámica | eQuilibrator | bajo | dirección, no flujo |
| Cinética | COPASI, libRoadRunner | medio | ajuste y simulación |
| Estructura de efectores | P2Rank, fpocket, AlphaFill, BioMetAll | bajo | bolsillo ≠ función |
| Catálogo/consultas | SQLite/DuckDB | bajo | ya hay prototipo |

## 5. Modelo de evidencia

Cada arista debe llevar:

```text
edge_id
genome
source_node       TF/sigma
target_node       gen/operón
sign              + | - | unknown
condition         heat_shock | stationary | SOS | ...
mechanism         class_I | class_II | steric | sigma | unknown
evidence_code     curated | orthology | motif+context | expression | predicted
source_id         SRC:...
confidence
validation_status
notes
```

**Regla:** no se promedia `curated` + `predicted` como si fueran independientes.
Se reporta el vector de evidencia y se usa un modelo calibrado solo cuando hay
gold.

## 6. Benchmark de lazos

Gold mínimo:

- K-12: ciclos y FFL de RegulonDB con signo y condición.
- *B. subtilis*: DBTBS/BSGatlas.
- Negativos: aristas sin sitio, signos invertidos, TF no expresado.

Métricas:

```text
precision/recall de aristas TF→sigma
precision/recall de ciclos
exactitud de signo
cobertura de condición
calibración (Brier/ECE) si hay probabilidades
```

Criterio para llamar `functional_loop_candidate`:

```text
arista de ida + arista de vuelta + signo en ambas
+ al menos 2 evidencias independientes
+ condición declarada
+ ausencia de contradicción curada
```

## 7. Primer entregable concreto

Antes de tocar expresión o cinética:

```text
1. tabla TF→gen sigma (curada + ortología)
2. integrarla en 90_build_control_graph.py
3. recalcular ciclos y FFL en K-12
4. benchmark contra RegulonDB/DBTBS
5. informe con los ciclos candidatos y sus límites
```

Si no aparecen ciclos ni con TF→sigma, el problema es la cobertura del regulón,
no el algoritmo.

## 8. Qué no hacer

- No llamar “lazo” a un ciclo sin signo.
- No usar expresión correlacional como prueba de unión.
- No mezclar RegulonDB y EcoCyc como fuentes independientes.
- No entrenar con `unknown`.
- No presentar un score único sin procedencia.
