# Foldseek contra templates de TF: prueba de subconjunto

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿puede este equipo correr Foldseek y ayuda a separar TF de
> transposasa/integrasa?
> **Respuesta corta:** sí puede correrlo, pero **no hay estructuras para el
> 98 % del benchmark**. La capa estructural queda como evidencia opcional,
> no como filtro global.

## 1. Capacidad del equipo

```text
foldseek  941cd33ff0771cd2e3f144e3293e22a2b87e9fda
CPU       8
RAM       23 GiB (6,7 GiB libres)
GPU       no
```

Prueba inicial contra `data/db/foldseek_swissprot`:

```text
LacI.pdb → 1 consulta
1 min 16 s · 2,1 GB RAM · 2 hilos
```

Funciona, pero una consulta contra la base completa es demasiado lenta para
576 candidatos. Por eso la prueba usa una **DB pequeña de 35 templates TF**
(`data/allostery/work/af/*.pdb`).

## 2. Cobertura

| Conjunto | n | con PDB local | cobertura |
|---|---:|---:|---:|
| Positivos | 228 | 6 | 2,6 % |
| Negativos fáciles | 228 | 4 | 1,8 % |
| Negativos difíciles | 120 | 4 | 3,3 % |
| **Total** | **576** | **14** | **2,4 %** |

No se inventaron estructuras para el resto. AlphaFold DB devolvió 403 en esta
sesión y no hay GPU/ESMFold local.

## 3. Resultado del subconjunto

Umbral: `evalue ≤ 1e-5` contra 35 templates TF.

| Conjunto | n | `foldseek_tf` | recall |
|---|---:|---:|---:|
| Positivos | 6 | 2 | 0,333 |
| Negativos fáciles | 4 | 0 | 0,000 |
| Negativos difíciles | 4 | 0 | 0,000 |

Detalle: `data/benchmark/tf_detection/foldseek/results.tsv`.

Lectura:

- Foldseek **no reemplaza** HMM/DIAMOND: con 35 templates y 14 estructuras,
  el recall es bajo.
- En los 4 negativos difíciles con estructura **no** disparó, lo que apoya la
  idea de usarlo como filtro cuando hay modelo.
- La muestra es demasiado pequeña para concluir precisión global.

## 4. Por qué no entra al benchmark completo

```text
576 candidatos
  − 14 con PDB local
  = 562 sin estructura
```

Sin estructura no hay Foldseek. Para usarlo a escala hace falta:

1. un **structure store** con AFDB/PDB por accesión;
2. o generar modelos con ESMFold/AlphaFold (GPU o CPU lenta);
3. o limitar la capa a los candidatos con estructura experimental.

Mientras eso no exista, Foldseek se reporta como `structure_available=false` y
no se usa para excluir candidatos.

## 5. Reproducir

```bash
python scripts/regulatory/06_foldseek_tf_subset.py
```

Salidas:

```text
data/benchmark/tf_detection/foldseek/results.tsv
data/benchmark/tf_detection/foldseek/summary.json
```
