# Nuevas estructuras Kaggler: origen y estado

> **Corte actual:** 2.223 estructuras Kaggler; 510 nuevas respecto al corte
> anterior de 1.713.

---

## 1. Origen

Todas las nuevas son:

```text
origin = self_folded_kaggle
```

No son AFDB ni PDB experimental: son pliegues propios de Kaggler/ESMFold.

Bloques nuevos:

```text
set_008.zip ... set_021.zip
```

| Bloque | n |
|---|---:|
| set_008 | 61 |
| set_009 | 54 |
| set_010 | 48 |
| set_011 | 44 |
| set_012 | 41 |
| set_013 | 38 |
| set_014 | 35 |
| set_015 | 33 |
| set_016 | 31 |
| set_017 | 28 |
| set_018 | 27 |
| set_019 | 25 |
| set_020 | 23 |
| set_021 | 22 |
| **Total** | **510** |

---

## 2. Calidad

| Métrica | Valor |
|---|---:|
| Tier A | **356** |
| Tier B | **117** |
| Tier C | **37** |
| pLDDT mediano | **0,84** |
| pLDDT mínimo | 0,28 |
| Genomas | **220** |
| Descripción “uncharacterized” | **502/510** |

La mayoría son proteínas desconocidas; el pLDDT mediano es alto, pero hay
outliers C.

---

## 3. P2Rank

P2Rank está completo para el corte anterior (1.713), **no** para las 510 nuevas.

| Tier | P2Rank hechas | Total actual | Faltan |
|---|---:|---:|---:|
| A | 616 | 972 | **356** |
| B | 597 | 714 | **117** |
| C | 500 | 537 | **37** |
| **Total** | **1.713** | **2.223** | **510** |

---

## 4. Siguiente paso

```bash
python scripts/sigma/102_p2rank_batch.py --tier A --jobs 8 --missing --limit 60
python scripts/sigma/102_p2rank_batch.py --tier B --jobs 8 --missing --limit 60
python scripts/sigma/102_p2rank_batch.py --tier C --jobs 8 --missing --limit 60
```

Luego:

```bash
python scripts/sigma/102_p2rank_batch.py --tier A --rebuild
python scripts/sigma/102_p2rank_batch.py --tier B --rebuild
python scripts/sigma/102_p2rank_batch.py --tier C --rebuild
python scripts/sigma/105_build_pocket_dictionary.py \
  --pockets data/sigma/structures/p2rank_tier_all/pockets.tsv
```

---

## 5. Frase

**Las 510 nuevas son pliegues propios de Kaggler (set_008–set_021), no catálogo:
356 A, 117 B, 37 C, mediana pLDDT 0,84, 220 genomas. P2Rank todavía no las
procesó; ese es el siguiente paso antes de reconstruir el diccionario.**

---

## 7. Actualización: 113 nuevos (set_022–set_027)

| Métrica | Valor |
|---|---:|
| Kaggler únicas | **2.336** |
| Nuevas | **113** |
| Tier A | **88** |
| Tier B | **23** |
| Tier C | **2** |
| pLDDT mediano | **0,84** |
| Genomas | 81 |
| “uncharacterized” | 108/113 |
| Cobertura | **3.528/3.931 (89,8 %)** |
| Sin estructura | **403** |

Bloques:

```text
set_022 21
set_023 20
set_024 19
set_025 18
set_026 18
set_027 17
```

P2Rank al detectarlos: **2.223/2.336**. Los nuevos se procesan con
`--tier A/B/C --missing`.

Cola cuaternaria actualizada:

```text
ready_both        14
needs_fold_partner 353
no_structure      8.961
```

---

_Última modificación: 2026-11-26._
