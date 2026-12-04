# Recuperación de estructuras para candidatos TF

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿hay estructuras para *B. subtilis* y *P. aeruginosa*?
> **Respuesta:** sí, para los candidatos TF. No para el proteoma completo.

## 1. Estrategia

Se mapeó secuencia → accesión UniProt con el proteoma de UniProt:

```text
B. subtilis 224308 → 4.295 proteínas
P. aeruginosa 208964 → 5.583 proteínas
```

Luego se buscó la estructura en:

```text
data/sigma/structures/pdb/<acc>.pdb
data/metabolism/targets/afdb25k/<acc>.pdb
```

Si faltaba, se descargó AlphaFold DB v6:

```text
https://alphafold.ebi.ac.uk/files/AF-<acc>-F1-model_v6.pdb
```

El endpoint exige User-Agent de navegador; sin él devuelve 403. Con descargas
paralelas aparece 429, así que el script reintenta con `--retry` y throttle.

## 2. Cobertura de candidatos

| Genoma | Candidatos | Local | Descargadas | Sin accesión | Fallidas |
|---|---:|---:|---:|---:|---:|
| *B. subtilis* | 316 | 76 | 154 | 82 | 4 |
| *P. aeruginosa* | 456 | 0 | 401 | 55 | 0 |

```text
estructuras nuevas: 555 PDB
tamaño:             93 MB
```

## 3. Dónde están

```text
data/structures/afdb/subtilis/<acc>.pdb
data/structures/afdb/paeruginosa/<acc>.pdb
data/structures/subtilis_tf_candidate_structures.tsv
data/structures/paeruginosa_tf_candidate_structures.tsv
```

Tabla:

```text
genome	protein_id	accession	structure	status	source
```

## 4. Límite

- Solo se recuperaron estructuras de **candidatos TF**, no de todo el proteoma.
- 82 + 55 candidatos no tienen accesión UniProt mapeada por secuencia exacta.
- 4 de *B. subtilis* fallaron por rate limit; se pueden reintentar.
- AlphaFold es un modelo predicho, no una estructura experimental.
- Tener estructura no significa tener bolsillo funcional; el siguiente paso es
  P2Rank/fpocket y evidencia de cofactor.

## 5. Reproducir

```bash
python scripts/regulatory/21_recover_structures.py --workers 2
```

Usar `--workers 2` para evitar 429; el script reutiliza lo ya descargado.

## 6. P2Rank

P2Rank se ejecutó sobre las 555 estructuras:

```text
433/555 con al menos un pocket
999 pockets en total
```

Detalle: [`P2RANK_555.md`](P2RANK_555.md).

fpocket también se ejecutó:

```text
555/555 con pocket
10.807 pockets
```

P2Rank y fpocket no son intercambiables: P2Rank es más selectivo
(433/555, 999 pockets); fpocket es más permisivo. Detalle:
[`FPOCKET_555.md`](FPOCKET_555.md).

## 7. Siguiente

1. Reintentar los 4 fallos de *B. subtilis*.
2. Cruzar pockets con `pocket_metals`/`pocket_allostery`.
3. No interpretar un pocket como cofactor confirmado.
