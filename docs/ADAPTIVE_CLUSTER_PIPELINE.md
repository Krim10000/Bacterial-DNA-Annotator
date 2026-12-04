# Pipeline adaptativo para todos los clusters

## Caché primero

Antes de cualquier cálculo, consultar `DATA_ASSET_REGISTRY.md` y `data/metabolism/targets/CACHE_MANIFEST.tsv`.

## Principio

No todos los clusters merecen el mismo esfuerzo.

```text
Tier 0: todos
Tier 1: prioritarios
Tier 2: candidatos
Tier 3: experimentales
```

La pipeline de O07609 es una instancia del Tier 2–3, no la regla para todos.

## Tier 0 — todos los clusters

Barato, CPU, automático:

- secuencia: 2.006 clusters;
- estructura: 1.383 clusters;
- tamaño;
- genomas;
- filos;
- copias por genoma;
- pLDDT/pTM;
- anotación;
- prioridad.

Salida:

```text
cluster_taxonomy.tsv
cluster_priority.png
```

## Tier 1 — top 20–50

Solo clusters con:

- ≥10 miembros;
- ≥8 genomas;
- pLDDT ≥0,70;
- amplitud taxonómica.

Análisis:

- conservación de vecindad;
- GC del gen vs genoma;
- P2Rank en representantes;
- M-CSA;
- AlphaFill selectivo.

Salida:

```text
context_score.tsv
gc_deviation.tsv
pockets/
```

## Tier 2 — candidatos

Solo si Tier 1 es prometedor:

- DIAMOND contra 400 proteomas;
- copias reales;
- MSA FAMSA;
- árbol NJ/ML;
- HGT;
- contaminación;
- conservación de bolsillos.

Salida:

```text
family_hits.tsv
family_tree.nwk/png
phyla.png
copy_number.png
pocket_conservation.tsv
```

## Tier 3 — experimental

Solo tras resolver:

- HGT vs contaminación;
- familia real;
- cofactor/sustrato.

Experimentos:

- clonar/expresar;
- SEC-MALS;
- ITC/UV-vis;
- ensayo enzimático;
- mutantes;
- complementación.

## Ramas de decisión

### A. Genoma

```text
QC ok → seguir
QC falla → contaminación → retirar
```

### B. Contexto

```text
vecindad conservada → posible operón
vecindad distinta → HGT/independiente
sin vecinos → no concluir
```

### C. Estructura

```text
pocket conservado → enzima candidata
sin pocket → estructural/otra
pLDDT bajo → archivar
```

### D. Evolución

```text
clados por filo → herencia vertical
mezcla de filos → HGT
query fuera de su filo → HGT/contaminación
```

### E. Función

```text
cofactor + sustrato → enzima
solo cofactor → binding
nada → huérfana
```

## Matriz de prioridad

```text
priority =
  0,35 · tamaño
+ 0,25 · genomas
+ 0,20 · filos
+ 0,20 · pLDDT
```

No es una probabilidad; es un orden de trabajo.

## Top actual

| cluster | miembros | genomas | filos | lectura |
|---|---:|---:|---:|---|
| O07609 | 49 | 38 | 17 | sugar epimerase/YhfK |
| Q49WV8 | 32 | 28 | 18 | N-acetiltransferasa |
| P9WG84 | 30 | 27 | 16 | MFS |
| Q04835 | 25 | 22 | 16 | membrana |
| P96688 | 24 | 22 | 15 | carboxilesterasa |
| P9WLY8 | 20 | 19 | 14 | desconocida |
| P47306 | 16 | 15 | 12 | glicosiltransferasa |
| P0ACR7 | 19 | 16 | 8 | HTH |

## Cómo se modifica la pipeline

Cada hallazgo puede añadir una rama:

- O07609 añadió **HGT/contaminación**.
- Los HTH añadieron **regulador**.
- Los MFS añadieron **transporte**.
- Los clusters pequeños añadieron **archivar**.

Registrar:

```text
pipeline_version
fecha
cambio
evidencia
```

## Regla

> **Tier 0 para todos; Tier 1 para decenas; Tier 2 para pocos; Tier 3 para uno o dos.**

---

_Última modificación: 2026-11-26._
