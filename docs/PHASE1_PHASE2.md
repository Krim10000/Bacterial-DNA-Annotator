# Fase 1 y fase 2: benchmarks e integración externa

> **Última modificación:** 2026-11-28
> **Fase 1:** medir contra gold local.
> **Fase 2:** importar evidencia externa sin convertirla en gold.

## Fase 1 — benchmarks locales

### Operones K-12

```bash
python tools/benchmark_operons.py \
  --gold data/regulondb/gt/gt_operons.tsv \
  --pred data/regulation/ecoli_k12/operons.tsv \
  --genome ecoli_k12
```

Resultado:

```text
gold:       827 operones (≥2 genes)
pred:       851 operones (≥2 genes)
gen:        P 0.863  R 0.761  F1 0.808
intervalo:  P 0.799  R 0.822  F1 0.810
exact-set:  0.620
```

### Control K-12

```text
227 aristas TF→operón
134 apoyadas por RegulonDB GT
 93 no encontradas
documented  93/93
motif       41/134
```

### Herramientas externas

Fuera del backlog por no disponibilidad:

```text
DOOR, Abasy, ProOpDB, PhyloString, GATE, GeConT, reaCTS
```

No se reintentan ni se consideran pendientes.

Operon-mapper web no procesa; su imagen Docker y la salida cacheada K-12 sí
se usaron:

```text
operon-mapper cached K-12: 2.332 operones
gen F1: 0.782 · intervalo F1: 0.809
nuestro gen F1: 0.808 · intervalo F1: 0.810
```

No se adopta como superior; ver
[`OPERON_MAPPER_INTEGRATION.md`](OPERON_MAPPER_INTEGRATION.md).

GapMind y gapseq sí se ejecutaron en local sobre un genoma de prueba:

```text
GCF_000006985.1_ASM698v1
209 pasos
18 rutas
```

Se importan como `external_candidate`, no como gold:
[`GAPMIND_INTEGRATION.md`](GAPMIND_INTEGRATION.md) y
[`GAPSEQ_INTEGRATION.md`](GAPSEQ_INTEGRATION.md).

gapseq:

```text
1.929 rutas evaluadas
  442 TRUE
17.445 hits de reacción
297 s con -A diamond
```

Comparaciones:

- [`GAPMIND_COMPARISON.md`](GAPMIND_COMPARISON.md)
- [`GAPSEQ_COMPARISON.md`](GAPSEQ_COMPARISON.md)

No hay gold de brechas por metabolito; no se calcula F1 de brechas.

No se inventó el resultado de las que faltan.

## Fase 2 — contrato de evidencia externa

Cuando se instale una herramienta, debe escribir:

```text
data/regulation/<genoma>/external_edges.tsv
```

Columnas:

```text
genome
source            abasy | operon_mapper | gapmind | gapseq
kind              tf_operon | operon | gap_candidate
tf
operon_id
target_label
sign
score
confidence
status            external_candidate
evidence
```

Reglas:

1. `external_candidate` nunca `trusted`.
2. No sobrescribe `documented`.
3. Se muestra en la vista de aristas.
4. Se compara con GT antes de usarse.
5. Cada herramienta nueva va a créditos.

## Orden

```text
1. Operon-mapper Docker/cache → benchmark de operones
2. RegulonDB → benchmark de aristas
3. GapMind (ya importado) / gapseq → candidatos de rescate
4. Solo después: influir en decisiones
```

## Límite

Un benchmark local no valida los 400. Los 400 solo tienen cobertura y
estabilidad, no F1.
