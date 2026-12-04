# Detección de TF en la segunda especie: *Bacillus subtilis*

> **Última modificación:** 2026-11-27
> **Genoma:** *B. subtilis* 168 (BSGatlas/NC_000964.3).
> **Positivos:** TF con aristas curadas en PRODORIC (`genome=subtilis`).
> **Negativos:** clases `enzyme_like`, `transporter`, `ribosomal`.
> **Negativos difíciles:** `structural_accessory` (integrasas/transposasas y
> accesorios), no TF.

## 1. Proteoma

`data/regulation/subtilis/proteins.faa` se tradujo desde el GFF de BSGatlas y
el genoma (`basu168`): **4.329 CDS** con ID `BSGatlas-gene-*`, sin usar la
anotación como entrada del detector.

## 2. Conjuntos

| Conjunto | n | Fuente |
|---|---:|---|
| Positivos | 60 | PRODORIC, TF únicos mapeados a gen |
| Negativos fáciles | 60 | `protein_class`: enzyme_like/transporter/ribosomal |
| Negativos difíciles | 20 | `structural_accessory` |

## 3. Resultados

| Capa | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| HMM DBD | 33 | 27 | 0 | 80 | 1,000 | 0,550 | 0,710 |
| DIAMOND TF | 36 | 24 | 0 | 80 | 1,000 | 0,600 | 0,750 |
| Unión | 46 | 14 | 0 | 80 | 1,000 | 0,767 | 0,868 |
| Unión + arquitectura | 46 | 14 | 0 | 80 | 1,000 | 0,767 | 0,868 |

La arquitectura no cambia el resultado en este conjunto: los negativos
difíciles no tienen un HTH móvil que dispare el detector.

## 4. Módulo

Corrida de `tf_candidates` sobre `subtilis`:

```text
proteínas:       4.329
candidatos:        281
alta confianza:    174
```

## 5. Lectura

- El HMM baja de 0,675 (K-12) a **0,550** en *B. subtilis*: el panel está
  sesgado a familias de *E. coli*.
- DIAMOND recupera más (0,600) pero sigue limitado por Swiss-Prot.
- La unión llega a **0,767**, por debajo de K-12 (0,864).
- El gold de PRODORIC es incompleto: hay TF de *B. subtilis* que no están en
  la tabla y cuentan como falsos negativos.
- `structural_accessory` no es un gold perfecto de “no TF”; es un conjunto
  difícil, no una verdad absoluta.

## 6. Reproducir

```bash
python scripts/regulatory/08_benchmark_tf_bsu.py
```
