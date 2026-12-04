# TF → gen sigma: la arista que cierra los ciclos

> **Última modificación:** 2026-11-27
> **Qué es:** tabla curada de unión de factores de transcripción y sRNAs a
> genes de factores sigma. Es la **arista de vuelta** que faltaba para cerrar
> ciclos σ↔TF.
> **Salida:** `data/regulatory/tf_sigma_edges.tsv`.
> **Script:** [`scripts/regulatory/03_build_tf_sigma_edges.py`](../scripts/regulatory/03_build_tf_sigma_edges.py).

## 1. Por qué

El grafo anterior tenía 2.615 aristas y **0 ciclos** porque no había ninguna
arista TF→gen sigma. Un ciclo de control necesita:

```text
sigma → gen de TF
TF → gen de sigma
```

La segunda no estaba en `regulon.json`; sí estaba en otras tablas de RegulonDB
y en PRODORIC.

## 2. Fuentes

| Fuente | Aporta | Cobertura |
|---|---|---|
| RegulonDB `NetworkRegulatorGene` | signo curado TF/sRNA→gen | K-12 |
| RegulonDB `TF-RISet` | sitio, distancia al promotor, PMIDs | K-12 |
| PRODORIC | aristas curadas de otras especies | K-12, *B. subtilis*, *P. aeruginosa* |

No se inventa signo. Si dos fuentes discrepan, la fila queda `conflict`.

## 3. Método

1. Se cargan los genes sigma del genoma (`data/sigma/<genoma>/sigma_factors.tsv`;
   K-12 tiene un fallback).
2. Se buscan dianas sigma en `NetworkRegulatorGene` y en `TF-RISet`
   (`rpoE-rseABC` → `rpoE`).
3. Se conserva el signo (`activator`→`+`, `repressor`→`-`).
4. Se clasifica la posición con la distancia al promotor:
   - `+` y ≤ −70: activador clase I candidato;
   - `+` y −70..−20: activador clase II candidato;
   - `−` y ≥ −20: represor estérico candidato;
   - `−` y < −20: represor aguas arriba;
   - distancia > 0: sitio aguas abajo.
5. Se agrega por `(genoma, TF, sigma)` conservando fuentes, PMIDs, número de
   fuentes y conflictos.

## 4. Resultado K-12

```text
aristas TF→sigma: 49
  + : 23
  - : 22
  conflict : 4
fuentes: RegulonDB 46, PRODORIC 3
```

Genes sigma cubiertos: `rpoS`, `fliA`, `rpoE`, `rpoH`, `rseD`, `rpoD`, `fecI`,
`rpoN`.

## 5. Benchmark

Ver [`TF_SIGMA_BENCHMARK.md`](TF_SIGMA_BENCHMARK.md).

| Comparación | precision | recall | F1 |
|---|---:|---:|---:|
| TF-RISet vs NetworkRegulatorGene | 1,000 | 0,458 | 0,629 |
| PRODORIC vs NetworkRegulatorGene | 0,500 | 0,104 | 0,172 |

Acuerdo de signo en la intersección: **20/22 (90,9 %)**.

El recall es bajo porque el gold incluye sRNAs y ppGpp que TF-RISet no modela.
No es una medida de precisión biológica: las tablas comparten RegulonDB.

## 6. Efecto en el grafo de control

Antes:

```text
2.615 aristas · 0 ciclos
```

Después de integrar la tabla:

```text
2.658 aristas · 1 ciclo firmado
```

Ciclo encontrado:

```text
LexA --| sigma70
sigma70 --+ LexA
```

Es un **candidato de retroalimentación negativa** (LexA reprime el gen de σ70
y σ70 transcribe LexA), con confianza baja porque la arista σ70→LexA viene de
un promotor sigma ambiguo. Se reporta como `signed_cycle_candidate`, no como
lazo validado.

## 6.1 De dónde salen los TF

Esta tabla solo contiene TF que ya están en RegulonDB/PRODORIC. Detectar TF en
un proteoma sin anotación es otro problema:
[`TF_DETECTION_WITHOUT_ANNOTATION.md`](TF_DETECTION_WITHOUT_ANNOTATION.md).

## 7. Límites

- K-12 es la única especie con gold de signo; PRODORIC cubre poco.
- La distancia al promotor no siempre está disponible; 35/49 filas quedan
  `not_available` en posición.
- Un conflicto de signo no se resuelve por mayoría: se marca `conflict`.
- La arista σ→TF sigue siendo un candidato de promotor, no un TSS medido.
- No hay condición (heat shock, SOS) ni validación experimental.

## 8. Reproducir

```bash
python scripts/regulatory/03_build_tf_sigma_edges.py
python scripts/regulatory/04_benchmark_tf_sigma.py
python scripts/sigma/90_build_control_graph.py --genome ecoli_k12
```
