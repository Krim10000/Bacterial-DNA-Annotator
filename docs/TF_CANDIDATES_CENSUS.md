# Censo de candidatos a TF en los genomas en estudio

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿tenemos unión + arquitectura para los 400 genomas?
> **Respuesta corta:** hay **400 proteomas** y el módulo puede correrlos todos,
> pero el censo completo **todavía no está hecho**. Hay una muestra
> estratificada de 24 genomas y el comando para lanzar el resto.

## 1. Qué hay

| Dato | Valor | Dónde |
|---|---:|---|
| Genomas con proteoma | **400** | `data/annotations_ab_initio/*/proteins.faa` |
| Genomas con tablas de regulación | 442 | `data/regulation/*/genes.tsv` |
| Genomas con clases de proteína | 442 | `data/labels/protein_class/*.tsv` |
| Benchmark K-12 | 228 positivos / 348 negativos | `docs/TF_DETECTION_BENCHMARK.md` |
| Benchmark *B. subtilis* | 60 positivos / 80 negativos | `docs/TF_DETECTION_BSU.md` |

No existen todavía `data/tf_candidates/<GCF>/...` para los 400. El módulo
`tf_candidates` los puede generar; el censo es un paso de ejecución, no de
diseño.

## 2. Censo completo 400

El censo terminó:

```text
400/400 genomas
1.337.745 proteínas
 42.787 candidatos
  3.881 alta confianza
mediana 77,5 candidatos
mediana 2,62 % del proteoma
```

Detalle: [`TF_CANDIDATES_CENSUS_400.md`](TF_CANDIDATES_CENSUS_400.md).

## 3. Muestra histórica

Hay **74 genomas** con salida de `tf_candidates` entre corridas (muestra
sistemática y los tres genomas gold), no los 400:

```text
proteínas:       208.119
candidatos:       6.665
ratio mediana:    2,5 %
```

Tabla por genoma: `data/tf_candidates/_all/by_genome.tsv` cuando termine el
batch; mientras tanto, cada `data/tf_candidates/<genoma>/tf_candidates_summary.json`.

La muestra no es un benchmark: no hay gold para esos genomas.

## 3. Censo completo

```bash
python scripts/regulatory/07_batch_tf_candidates.py --workers 4 --threads 2
```

Salidas:

```text
data/tf_candidates/<genoma>/tf_candidates.tsv
data/tf_candidates/<genoma>/tf_candidates_summary.json
data/tf_candidates/_all/by_genome.tsv
data/tf_candidates/_all/summary.json
```

Coste observado: ~18 s por genoma con 2 hilos; 400 genomas con 4 workers
≈ 30–50 min. No se ejecutó completo en esta sesión.

## 4. Qué significa “unión + arquitectura”

Por genoma:

```text
HMM DBD ∪ DIAMOND TF
  → arquitectura móvil descarta HTH de transposasa/integrasa
  → contexto operón/sigma se reporta como prior
```

No se aplica un filtro de contexto porque en varios genomas falta el operón o
el sigma. El candidato queda con `status`, `confidence`, `evidence` y
`missing_reason`.

## 5. Límites

- Candidato ≠ TF confirmado.
- El panel HMM está sesgado a *E. coli*; en *B. subtilis* el recall baja.
- La arquitectura solo se corre sobre los que pasan HMM/DIAMOND.
- No hay estructura para la mayoría; Foldseek queda fuera del censo.
- Los 400 genomas no tienen gold; el censo no es validación.

## 6. Lo que falta

1. Correr el censo completo y agregar por filo/género.
2. Comparar tasas de candidatos con el tamaño del proteoma.
3. Revisar los genomas con tasa anómala (muchos o pocos candidatos).
4. Cruzar candidatos con `control_graph` y `tf_sigma_edges`.
