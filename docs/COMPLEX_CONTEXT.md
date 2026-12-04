# Contexto de complejo en tf_candidates

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿el pipeline usa complejos candidatos como contexto?
> **Respuesta:** sí, como contexto; no como prueba de interacción.

## 1. Tablas generadas

Se generaron con `webapp.complexes.infer` desde `genes.tsv`:

| Genoma | Complejos | Archivo |
|---|---:|---|
| K-12 | 14 | `data/complexes/ecoli_k12.complexes.tsv` |
| *B. subtilis* | 6 | `data/complexes/subtilis.complexes.tsv` |
| *P. aeruginosa* | 11 | `data/complexes/paeruginosa.complexes.tsv` |

## 2. Campos en `tf_candidates`

```text
complex_id
complex_name
complex_status
complex_confidence
```

Si la proteína es subunidad de un complejo candidato, se reporta. Si no, vacío.
No se usa para vetar ni para rescatar TF.

## 3. Ejemplo

K-12 `FtsZ`:

```text
complex_id          FTS_RING:NC_000913.3:91413
complex_name        Fts divisome ring
complex_status      complex_complete
complex_confidence  high
```

## 4. Límite

El complejo se infiere por **vecindad génica y firmas curadas**; no demuestra
interacción física, estequiometría ni ensamblaje. `complex_complete` significa
que están las subunidades esperadas en el operón, no que el complejo exista.

## 5. Pockets

Ya hay estructuras para **candidatos TF** de *B. subtilis* y *P. aeruginosa*:
555 PDB recuperadas de AlphaFold DB (`docs/STRUCTURE_RECOVERY.md`). No son
estructuras de todo el proteoma. P2Rank/fpocket es el siguiente paso; no se debe
interpretar un pocket como cofactor confirmado.

## 6. Reproducir

```bash
python scripts/regulatory/20_build_complex_tables.py   ecoli_k12 subtilis paeruginosa
```
