# Comparación de rutas: k-mer, TREEMM, half-site y ensemble

> **Estado:** benchmark exploratorio en K-12; 7 casos con distancia
> documentada. No es un benchmark multi-especie ni una validación biológica.
> **Casos:** `lacZYA` (401/92), `araBAD` (211), `galETKM` (113),
> `deoCABD` (280/600/880), `melR` (177), `melAB` (177), `glnA` (390).

## Resultado por caso

Delta = distancia absoluta al par documentado más cercano.

| Operón | k-mer | TREEMM | ensemble | half-site |
|---|---:|---:|---:|---:|
| `lacZYA` | 32 | 49 | 53 | 71 |
| `araBAD` | 37 | 41 | 37 | 133 |
| `galETKM` | 447 | 152 | 363 | **30** |
| `deoCABD` | **5** | 31 | 31 | **2** |
| `melR` | 19 | **16** | 196 | 311 |
| `melAB` | 369 | **3** | 79 | 110 |
| `glnA` | **22** | 31 | 22 | 93 |

## Agregado

| Ruta | Media Δ | Mediana Δ | ≤30 pb | ≤50 pb |
|---|---:|---:|---:|---:|
| k-mer | 133.0 | 32 | 3/7 | 5/7 |
| **TREEMM** | **46.1** | **31** | 2/7 | **6/7** |
| ensemble | 111.6 | 53 | 1/7 | 3/7 |
| half-site | 107.1 | 93 | 2/7 | 2/7 |

## Lectura

- **TREEMM es la mejor ruta individual** en este set: media 46 pb y 6/7
  dentro de 50 pb.
- **k-mer es complementaria**: gana en `lacZYA`, `araBAD`, `deoCABD` y `glnA`;
  TREEMM gana en `galETKM`, `melR` y `melAB`.
- **half-site** gana en `galETKM` (30 pb) y `deoCABD` (2 pb), pero falla en el
  resto; es una capa de nicho, no la principal.
- **ensemble ingenuo empeora** (media 111.6, 3/7 a ≤50 pb). La unión de motivos
  diluye el ranking y el tope de 10 pares por operón desplaza el par bueno.
  No alcanza con unir listas; hace falta un reranking calibrado o no truncar
  antes de comparar.

## Recomendación

1. **TREEMM como ruta primaria** para este tipo de benchmark.
2. **k-mer como ruta complementaria** para recall.
3. **half-site solo como capa de nicho** (posibles repeticiones locales).
4. **No usar el ensemble ingenuo**; si se usa, rerankear el pool completo y
   calibrar con casos no vistos.
5. Repetir en un set ciego más grande; 7 casos no alcanzan.

## Límites

- Solo K-12 y 7 casos; no multi-especie.
- Los motivos son de novo; TREEMM usa `box1 + spacer + box2` aproximado, no el
  modelo exacto.
- Un delta de 30 pb no es el loop documentado; es una aproximación.
- No hay validación experimental ni gold de loops físicos.
- Los resultados no se usaron para ajustar las rutas.

---

_Última modificación: 2026-11-30._
