# Métricas estratificadas

Script:

```bash
python scripts/structure/benchmark_stratified.py \
  --labels <labels.tsv> \
  --filters <filters.tsv> \
  --out <stratified.tsv>
```

Estratos:

```text
all
source_group=PDB | AFDB | AF2LOCAL
length_bin=150-199 | 200-299 | ...
```

Predictores:

```text
f1, f2, f3, >=2
```

Campos:

```text
stratum, predictor, n, pos, neg, tp, fp, tn, fn,
precision, recall, f1
```

## Por qué importa

Un número global puede ocultar:

- diferencia PDB vs AF2;
- efecto del tamaño;
- bins con pocos casos;
- F3 inflado por cavidades en negativos.

No declara calibración por sí solo.

---

_Última modificación: 2026-11-26._
