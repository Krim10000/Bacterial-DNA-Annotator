# Registro de activos y caché

## Regla

Antes de calcular:

```text
1. buscar caché
2. verificar hash/version
3. reusar si coincide
4. calcular solo lo faltante
5. registrar procedencia
```

## P2Rank

| item | valor |
|---|---|
| estructura actual | 2.223 |
| con directorio P2Rank | **1.819** |
| con bolsillos en tabla | **1.468** |
| sin P2Rank | **404** |
| sin bolsillos en tabla | 351 |
| tabla consolidada | `p2rank_tier_all/pockets.tsv` |
| filas de bolsillos | 6.738 |
| cache JSON | `filter_cache/p2rank_*.json` |

Acción:

- **no recalcular las 1.819**;
- usar `p2rank_tier_all/pockets.tsv`;
- calcular solo las 404 faltantes si el cluster las necesita.

## EnzyMM / M-CSA

| item | valor |
|---|---|
| directorios de caché | **1.440** |
| filas de hits | **3.967** |
| query IDs con hit | **237** |
| solapamiento con las 2.223 actuales | **186** |
| actuales con hit M-CSA | **30** |
| filas de hit en actuales | 126 |

Ruta:

```text
data/metabolism/targets/structures/filter_cache/enzymm_<sha256>/
```

Acción:

- reusar por **SHA256 del PDB**;
- no repetir los 1.440 cacheados;
- calcular solo representantes de clusters prioritarios;
- `no_template` es un resultado, no un error.

## AlphaFill

| item | valor |
|---|---|
| filas | 59 |
| UniProt únicos | 4 |
| solapamiento con las 2.223 actuales | **0** |

Acción:

- no usar como caché global;
- correr solo en candidatos seleccionados;
- AlphaFill no cubre todas las proteínas.

## Foldseek / clustering

Ya existen:

```text
data/metabolism/clustering/
  struct_clusters.tsv
  seq_clusters_30.tsv
  struct_cluster_summary.tsv
  cluster_taxonomy.tsv
  ALL587_STRUCTURAL_HITS.tsv
  FIVE_FILTERS_1000*
```

Acción:

- **no repetir** Foldseek all-vs-all de las 2.223;
- usar los clusters y hits existentes;
- solo buscar una familia nueva si no está en la tabla.

## Genómica / contexto

| activo | cobertura |
|---|---|
| gene maps | **400 genomas** |
| operones | **402 genomas** |
| taxonomía | **400 genomas** |
| DIAMOND proteomas | **492 MB** |

Acción:

- reusar;
- no reconstruir mapas ni taxonomía;
- para una familia, consultar el genoma y sus vecinos en las tablas existentes.

## Sitios activos

| activo | cobertura |
|---|---|
| `ACTIVE_SITES.tsv` | 53 filas |
| `ACTIVE_SITE_STRUCTURAL_MAP.tsv` | 47 filas |

Acción:

- es parcial;
- no extrapolar;
- usar solo si el UniProt está presente.

## Herramientas

Instaladas:

- P2Rank;
- Foldseek;
- DIAMOND;
- EnzyMM/PyJess;
- FAMSA vía `pyfamsa`.

No requieren GPU.

## Regla de oro

> **Ningún paso debe recalcular un activo que ya existe y coincide por hash. La pipeline debe ser idempotente.**

---

_Última modificación: 2026-11-26._
