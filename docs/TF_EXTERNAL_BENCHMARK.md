# Benchmark contra herramientas externas de TF

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿estamos reinventando la detección de TF?
> **Respuesta:** no del todo. DeepTFactor ya detecta TF; nuestro valor es el
> consenso con componente, operón, familia y gold auditado.

## 1. Herramientas

| Herramienta | Estado | Qué aporta |
|---|---|---|
| **DeepTFactor** | ejecutada | probabilidad de TF por CNN |
| **PredicTF** | ejecutada vía port Python 3 | clasificador de 755 familias; no tiene clase no-TF |
| **DBD / P2TF** | no ejecutadas | bases estáticas/predichas, no un binario local |
| **HMM DBD + DIAMOND** | ejecutada | dominio + homología |

DeepTFactor se clonó y se corrió con torch CPU:

```bash
python tf_running.py -i sets.faa -o result -g cpu
```

## 2. DeepTFactor solo

| Genoma | TP | FN | FP | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| K-12 | 211 | 17 | 10 | 0,955 | 0,925 | 0,940 |
| *B. subtilis* | 53 | 7 | 1 | 0,982 | 0,883 | 0,930 |
| *P. aeruginosa* | 33 | 7 | 0 | 1,000 | 0,825 | 0,904 |

## 3. Nuestro módulo vs DeepTFactor

| Genoma | Nuestro F1 | DeepTFactor F1 | Unión F1 | Intersección F1 |
|---|---:|---:|---:|---:|
| K-12 | 0,932 | 0,940 | **0,958** | 0,912 |
| *B. subtilis* | 0,938 | 0,930 | **0,966** | 0,899 |
| *P. aeruginosa* | 0,919 | 0,904 | **0,974** | 0,841 |

La **unión** es mejor en los tres. La intersección es demasiado conservadora.

## 4. Integración en el módulo

`tf_candidates` tiene la opción:

```text
use_external = true
```

Lee:

```text
data/tf_external/<genoma>.tsv
protein_id	tf	score	source
```

Si `tf=true`, el candidato se rescata como `external_rescue` y se reporta
`external_tf`, `external_score`, `external_source`.

Resultado integrado:

| Genoma | TP | FN | FP | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| K-12 | 218 | 10 | 4 | 0,982 | 0,956 | **0,969** |
| *B. subtilis* | 57 | 3 | 0 | 1,000 | 0,950 | **0,974** |
| *P. aeruginosa* | 38 | 2 | 0 | 1,000 | 0,950 | **0,974** |

K-12 gana recall pero aparecen 4 FP; en las otras dos no hay FP nuevos.

## 5. Cómo reproducir

```bash
# una vez: clonar DeepTFactor e instalar torch CPU
python scripts/regulatory/17_run_deeptfactor.py \
  --genome ecoli_k12 \
  --fasta data/regulation/ecoli_k12/proteins.faa \
  --deeptfactor-dir .scratch/external/deeptfactor
```

Luego ejecutar `tf_candidates`. El módulo **no** ejecuta DeepTFactor: solo lee
la evidencia precalculada.

## 5.1 PredicTF portado a Python 3

El usuario recuperó `model_LS.pkl` y `metadata_LS.pkl`; el agente
`predic-tf-porter` reimplementó la inferencia sin Theano:

- DIAMOND 2.1.11 contra BacTFDB;
- filtros identidad ≥30 %, e-value ≤1e-10, cobertura ≥80 %;
- matriz 11.952 features, MinMaxScaler por lote;
- red densa 11952→2000→1000→500→100→755, ReLU + softmax.

Resultados (deduplicando `protein_id`):

| Genoma | TP | FN | FP | TN | precision | recall | F1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| K-12 | 126 | 102 | 83 | 246 | 0,603 | 0,553 | 0,577 |
| *B. subtilis* | 33 | 27 | 24 | 56 | 0,579 | 0,550 | 0,564 |
| *P. aeruginosa* | 36 | 4 | 18 | 62 | 0,667 | 0,900 | 0,766 |

**PredicTF no se usa para rescatar candidatos.** El modelo no tiene clase
`no-TF`: `tf=true` significa “familia top-1 con softmax ≥0,8”. Sus F1 son
inferiores al baseline trivial en K-12 y *B. subtilis*. Se guarda como
evidencia de familia en `data/tf_external/predicTF/`, no como TF confirmado.

Detalle del port: [`PREDICTF_PY3.md`](PREDICTF_PY3.md).

### Ajuste post-hoc de PredicTF

No se tocaron pesos. Se probó un filtro por clase no-TF (peptidasa, ABC, Mur,
chaperona…):

| Genoma | base F1 | + filtro |
|---|---:|---:|
| K-12 | 0,577 | 0,621 |
| *B. subtilis* | 0,564 | 0,673 |
| *P. aeruginosa* | 0,766 | 0,935 |

Mejora, pero no alcanza a DeepTFactor/consenso. Se mantiene untrusted.
Filtro: `scripts/regulatory/19_filter_predicTF.py`.

## 5.2 Fuentes confiables

`tf_candidates` solo rescata candidatos de fuentes en `TRUSTED_EXTERNAL`:

```text
DeepTFactor  → trusted
PredicTF     → untrusted (familia; revisión)
```

Así PredicTF no degrada el consenso. Para ascender una fuente a trusted hace
falta un benchmark independiente y una calibración por especie/familia.

## 6. Límites

- DeepTFactor predice TF, no familia, operón ni contexto.
- Fue entrenado en *E. coli*; en PAO1 y *B. subtilis* su recall baja.
- PredicTF no se pudo correr por sus dependencias Python 2.7/Theano/DeepARG y
  la descarga del modelo con credenciales.
- DBD y P2TF son bases estáticas/predichas; no se usaron como gold.
- Los TSV externos del benchmark cubren solo los IDs evaluados, no el proteoma
  completo.
- La unión mejora F1, pero no garantiza cero FP/FN.

## 7. Conclusión

No hay que reimplementar DeepTFactor. Hay que **usarlo como evidencia** y
mantener la capa de consenso:

```text
DeepTFactor ∪ HMM ∪ DIAMOND ∪ arquitectura ∪ componente ∪ operón
```

La ganancia es real: K-12 0,932 → 0,969; *B. subtilis* 0,938 → 0,974;
*P. aeruginosa* 0,919 → 0,974.
