# Prior alostérico: AlloSite, AlloPred y PASSer

> **Módulo:** la tabla por bolsillo está en
> [`modules/pocket_allostery`](../modules/pocket_allostery/README.md). Este
> documento conserva la investigación y los límites.

> **Pregunta:** ¿los pockets son sitios alostéricos?
>
> **Respuesta corta:** no había ningún predictor alostérico ejecutado en el
> pipeline. Se verificaron los dos servicios previstos (AlloSite y AlloPred),
> se portó AlloPred a Python 3 cuando se confirmó que su servidor está caído,
> y se ejecutó un prior alostérico real con PASSer (API documentada) sobre las
> **275 estructuras** con pocket catalítico. Un prior alto **no** demuestra
> alostería.

---

## 1. Estado de los servicios

| Servicio | Verificación | Estado | Qué se hizo |
|---|---|---|---|
| **AlloPred** (web) | `https://www.sbg.bio.ic.ac.uk/allopred/` → 302 → 404 | **retirado** | no se enviaron estructuras |
| **AlloPred** (código) | `https://github.com/jgreener64/allopred` (MIT) | **portado a Python 3** | `tools/allopred_py3/` |
| **AlloSite** (AlloSitePro 2.0) | `https://mdl.shsmu.edu.cn/AST/` → 200 | **web-only** | app ExtJS sin API; no se automatiza |
| **PASSer** | `https://passer.smu.edu/api` → 200 | **API** | 275 estructuras |

Comprobación reproducible:

```bash
PYTHONPATH=webapp python -m webapp.allosteric_adapter
```

`webapp/allosteric_adapter.py` solo comprueba disponibilidad; no envía PDB.

---

## 2. AlloPred local (port Python 3)

Marco metodológico: Greener JG, *In-silico guided prediction of allosteric
sites on proteins* (tesis doctoral, Imperial College London, 2017;
<https://github.com/jgreener64/phd_thesis>).

El original es Python 2.7 + ProDy + fpocket 2.0 + SVM-light. El port:

- usa ProDy 2.6 (Python 3);
- soporta fpocket 4 (pockets 1-based) y fpocket 2 (0-based);
- aplica el SVM-light RBF en NumPy (sin binario `svm_light`);
- expone `run()` y `run_in_tempdir()`.

### Validación contra el ejemplo oficial

Con `example/1fx2.pdb`, sitio activo `906:A,949:A` y el `1fx2_out` oficial:

| Comprobación | Resultado |
|---|---|
| `C_200`, `E_200`, `C_all`, `E_all` (8 pockets × 4) | **32/32** valores idénticos (|Δ| < 1e-8) |
| Ranking de `1fx2.out` | **idéntico** (`[2,6,1,0,5,4,3,7]`) |

```bash
python -m pytest tests/test_allopred_py3.py -q
# 4 passed
```

### Cómo se ejecuta

```bash
python scripts/sigma/119_pocket_allosteric_allopred.py --limit 3
python scripts/sigma/119_pocket_allosteric_allopred.py --only A1RRA5,O32133
```

Sitio activo de entrada: unión de `matched_residues` de EnzyMM/M-CSA para esa
estructura. Salida por pocket de fpocket: `allopred_rank`, `allopred_score`
(decisión SVM), `C_200/E_200/C_all/E_all`, tamaño, distancia al sitio activo.

### Resultado del lote completo (2026-11-27)

| métrica | valor |
|---|---|
| Estructuras | **275/275 OK** |
| Pockets AlloPred (fpocket) | **3.798** |
| Pockets P2Rank evaluados | **1.767** |
| Prior `high` | **249** |
| Prior `high` y distinto del catalítico | **81** |
| Estructuras con top-1 distinto del catalítico | **103/275** |

### Coste y corrección BLAS

AlloPred diagonaliza el Hessiano completo por pocket. Con 15 pockets por
estructura y **un hilo BLAS por proceso** (`OMP_NUM_THREADS=1`,
`OPENBLAS_NUM_THREADS=1`, ...), el lote de 275 tardó ~35 min con 6 procesos.
Sin esa corrección, OpenBLAS abría ~8 hilos por worker, la carga del sistema
subía a ~60 y el mismo lote se volvía ~10× más lento. El script ya fuerza un
hilo y usa `spawn` para que los hijos lean la variable al importar NumPy.

---

## 3. PASSer (275 estructuras)

PASSer detecta pockets con fpocket y les asigna una probabilidad de ser
alostéricos (modelo `ensemble`: XGBoost + GCNN).

```bash
python scripts/sigma/118_pocket_allosteric_passer.py --jobs 3
```

- Caché: `data/sigma/structures/passer/<acc>.json`.
- Emparejamiento PASSer→P2Rank por Jaccard de residuos (≥ 0,30).
- Se marca si el pocket PASSer solapa los residuos catalíticos M-CSA
  (`passer_overlaps_catalytic`).
- Se calcula aparte el mejor pocket **distinto** del catalítico.

### Resultado (corte 2026-11-27)

| métrica | valor |
|---|---|
| Estructuras | 275 |
| PASSer OK | **275/275** |
| Pockets PASSer | **5.570** |
| Pockets P2Rank evaluados | **1.767** |
| Prior `high` | **100** |
| Prior `high` y distinto del catalítico | **25** |
| Estructuras cuyo top PASSer solapa el catalítico | **157/275** |
| Estructuras con pocket distinto del catalítico y prob ≥ 0,50 | **39** |

Lectura: en **157 de 275** estructuras el bolsillo mejor puntuado por PASSer es
el mismo (o solapa) el sitio catalítico. Eso no es un fallo: es la conocida
confusión ortostérico/alostérico. El subconjunto realmente interesante son las
**39 estructuras con un bolsillo distinto del catalítico y probabilidad
≥ 0,50**, y los **25 pockets P2Rank** con prior `high` que no contienen
residuos M-CSA.

---

## 4. Consenso PASSer × AlloPred

`scripts/sigma/120_allosteric_consensus.py` compara, por estructura, el top-1
de cada método y el mejor pocket distinto del catalítico, por Jaccard de
residuos (≥ 0,30).

| métrica | estructuras |
|---|---:|
| Con ambas predicciones | **275** |
| Top-1 coincide | **141** |
| Mejor distinto coincide | **113** |
| PASSer top-1 solapa catalítico | **157** |
| AlloPred top-1 solapa catalítico | **172** |
| Ambos top-1 solapan catalítico | **122** |
| Ambos top-1 distintos y de acuerdo | **33** |
| Ambos top-1 distintos y en desacuerdo | **35** |

En las **39** estructuras donde PASSer tiene un pocket distinto del catalítico
con probabilidad ≥ 0,50: AlloPred también encuentra un pocket distinto en
**26**, coincide en el top-1 en **14** y en el mejor distinto en **21**.

Lectura: los dos métodos convergen en que **la mayoría de los pockets mejor
puntuados son el bolsillo catalítico/ortostérico** (122 estructuras). Hay un
subconjunto pequeño y consistente de candidatos alostéricos **distintos**
(33 estructuras con acuerdo top-1), que es donde tiene sentido mirar
mutagénesis o acoplamiento.

---

## 5. Cómo leer el prior

- **`high`**: el pocket P2Rank coincide (Jaccard ≥ 0,30) con el pocket mejor
  puntuado por el predictor.
- **`distinct_from_catalytic`**: ese pocket no contiene residuos catalíticos
  M-CSA. Es el caso interesante: un candidato alostérico **distinto** del
  sitio activo.
- Si el top-1 solapa el sitio catalítico, **no** es un hallazgo de alostería
  nueva: es el mismo bolsillo ortostérico. La literatura de PASSer/AlloPred ya
  documenta esta confusión.

---

## 6. Límites

1. Un prior (probabilidad o ranking) **no** demuestra alostería: falta
   acoplamiento, mutagénesis o ensayo.
2. PASSer y AlloPred usan fpocket; sus pockets no son los de P2Rank. El
   emparejamiento es geométrico (Jaccard).
3. AlloPred se calibró con fpocket 2 y un set de 40 proteínas; aquí se usa
   fpocket 4.
4. El sitio activo de AlloPred es una predicción M-CSA, no una anotación
   experimental.
5. AlloSite no se ejecutó: sin API, no se automatiza el envío de 275 PDB a un
   formulario web.
6. El prior es por **pocket geométrico**, no por residuo ni por estado
   conformacional.

---

## 7. Archivos

```text
webapp/allosteric_adapter.py                     # estado de servicios
tools/allopred_py3/                              # port AlloPred (MIT)
scripts/sigma/118_pocket_allosteric_passer.py    # PASSer
scripts/sigma/119_pocket_allosteric_allopred.py  # AlloPred
scripts/sigma/120_allosteric_consensus.py        # consenso
data/sigma/structures/passer_pockets.tsv
data/sigma/structures/pocket_allosteric_prior.tsv
data/sigma/structures/passer_structure_summary.tsv
data/sigma/structures/passer_summary.json
data/sigma/structures/allopred_pockets.tsv
data/sigma/structures/pocket_allosteric_allopred.tsv
data/sigma/structures/allopred_structure_summary.tsv
data/sigma/structures/allopred_summary.json
data/sigma/structures/allosteric_consensus.tsv
data/sigma/structures/allosteric_consensus_summary.json
```

---

_Última modificación: 2026-11-27._
