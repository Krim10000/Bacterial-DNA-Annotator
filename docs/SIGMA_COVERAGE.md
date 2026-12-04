# Cobertura de sigma antes de los lazos

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿se corrió sigma sobre las 400 antes de control_loops?

## Respuesta

**Sí, sobre el conjunto de 401 genomas GCF**, y se completó para las especies
del catálogo que faltaban.

## Cifras

```text
sigma_promoters.tsv:        442 genomas
sigma_summary.json:         442 genomas
control_loops candidatos:   401 genomas
```

Los 401 son:

```text
400 GCF del proyecto + ecoli_k12
```

## Por qué aparecía “sin sigma”

No era un fallo del módulo. Había dos poblaciones:

```text
402 salidas sigma iniciales (25 nov)
 40 especies del catálogo sin salida sigma
```

Las 40 especies con `regulation/` y `operons/` pero sin `data/sigma/<genoma>/`
mostraban:

```text
sin sigma
```

correctamente: no había archivo.

## Corrección

Se ejecutó sigma sobre las 40 especies faltantes:

```bash
cat .scratch/missing_sigma.txt | xargs -P 6 -I{} \
  .venv/bin/python scripts/sigma/10_annotate_sigma.py --genome {}
```

Estado final:

```text
442/442 con sigma_promoters.tsv
0 especies con regulation/ y sin sigma
```

## Lazos

Sigma está completo, pero `control_loops` sigue teniendo **401** candidatos
porque exige además:

```text
regulon.json
operons.tsv
sigma_promoters.tsv
```

Las especies del catálogo sin `regulon.json` muestran sigma, pero no lazos TF.
Eso no es un fallo: no hay regulón inferido/curado para ellas.

## Límite

- Sigma es una **hipótesis** de promotor; no es validación experimental.
- K-12 top-1 57,0 %; mayoría trivial 62,6 %.
- Un `sin sigma` restante solo puede significar que el genoma no está en
  `data/regulation/` o no tiene `operons.tsv`.

## Comandos de verificación

```bash
find data/sigma -name sigma_promoters.tsv | wc -l
python - <<'PY'
from pathlib import Path
reg = {p.name for p in Path("data/regulation").iterdir()
       if p.is_dir() and (p / "operons.tsv").exists()}
sig = {p.name for p in Path("data/sigma").iterdir()
       if p.is_dir() and (p / "sigma_promoters.tsv").exists()}
print("sin sigma:", len(reg - sig))
PY
```
