# Tercera especie: *Pseudomonas aeruginosa* PAO1

> **Última modificación:** 2026-11-27
> **Genoma:** PAO1 (GCF_000006765.1 / NC_002516.2).
> **Positivos:** TF únicos con aristas PRODORIC.
> **Negativos:** enzimas, transportadores y ribosomales del GFF.
> **Difíciles:** móviles, chaperonas, flagelares y accesorios.

## 1. Proteoma

Se tradujeron los CDS del GFF de NCBI:

```text
proteínas: 5.573
genes:     5.573
tabla:     data/regulation/paeruginosa/genes.tsv
FASTA:     data/regulation/paeruginosa/proteins.faa
```

La tabla vieja (`cds_1`, “hypothetical protein”) se reemplazó por una con
producto, gen y locus_tag; si no, PRODORIC no se podía mapear.

## 2. Conjuntos

| Conjunto | n |
|---|---:|
| Positivos PRODORIC | 40 |
| Negativos fáciles | 40 |
| Negativos difíciles | 40 |

## 3. Resultados

| Capa | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| HMM DBD | 25 | 15 | 0 | 80 | 1,000 | 0,625 | 0,769 |
| DIAMOND TF | 24 | 16 | 0 | 80 | 1,000 | 0,600 | 0,750 |
| Unión | 32 | 8 | 0 | 80 | 1,000 | 0,800 | 0,889 |
| Módulo con familia | **34** | **6** | **0** | **80** | **1,000** | **0,850** | **0,919** |

El módulo rescató 24 candidatos y vetó 8; 39 quedaron en revisión
(sigma regulators, sensores, arquitectónicos). No hubo FP nuevos.

## 4. Lectura

- *P. aeruginosa* es **Pseudomonadota**, el mismo filo que K-12. Esto prueba
  transferencia **dentro del filo**, no entre filos.
- El baseline sube respecto a *B. subtilis* (F1 0,889 vs 0,868), pero sigue
  perdiendo 8 positivos.
- La familia recupera 2 más y mantiene precision 1,0.
- PRODORIC no es un catálogo completo de TF de PAO1; el recall real puede ser
  mayor. Los 6 FN restantes no son necesariamente “no TF”.

## 5. Contexto de operón

PAO1 ya tiene operones generados con el motor de reglas:

```bash
python scripts/regulation/11_predict_operons.py --genome paeruginosa
```

```text
2.572 unidades · 1.216 multigénicas · 75,67 % CDS
t_lo = 48 pb (histogram_valley)
```

Ejemplo `dnaA`:

```text
operon_products  DNA polymerase III subunit beta; RecF; DNA gyrase subunit B
operon_size      4
```

El benchmark de TF no usa el operón para decidir; lo usa como contexto.

## 6. Reproducir

```bash
python scripts/regulation/15_prepare_paeruginosa.py
python scripts/regulatory/16_benchmark_tf_paeruginosa.py
```

Salidas:

```text
data/benchmark/tf_detection/pae/sets.tsv
data/benchmark/tf_detection/pae/results.json
data/tf_candidates/paeruginosa/tf_candidates.tsv
```
