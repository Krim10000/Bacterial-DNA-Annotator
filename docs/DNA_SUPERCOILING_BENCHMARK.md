# Benchmark de `dna_supercoiling` contra casos documentados

> **Estado:** exploratorio; no es una validación del módulo.
> **Corpus:** 22 casos, 8 datasets, `docs/DNA_SUPERCOILING_LITERATURE_CASES.md`.
> **Predicciones:** `supercoiling_gene_candidates.tsv` por especie.
> **Resultado:** 10/22 en top-50; 1 control negativo marcado como candidato.

## Definición de hit

Un caso es `hit` si su gen/operón aparece en un candidato `candidate` dentro
del top-50 de la especie, usando:
- `gene` del candidato;
- genes flanqueantes del intergénico;
- label/ID de operón.

No se evalúa dirección (`up`/`down`) ni σ/ΔLk: el módulo no los predice.

## Resultado

| Grupo | Casos | Hits top-50 |
|---|---:|---:|
| Positivos | 18 | 9 |
| Controles negativos | 4 | 1 |
| Total | 22 | 10 |

Hits positivos: `gyrAB_Ec`, `topA_Ec`, `fis_Ec`, `fimS_Ec`, `rRNA_Bsub`,
`gyrB_Spn`, `topA_Spn`, `gyr_Mtb`, `topoI_Mtb`.

Falso positivo de control: `gyrA_parEC_Spn_negative`.

Sin match: `ilvPG_Ec`, `proU_Styphimurium`, `recA_Sa`,
`recF_gyrB_gyrA_Sa`, `arlRS_Sa`, `SHC_Sc`, `acfA_acfD_Vc`, etc.

`leu500_Ec` y `ompF_Ec` tienen candidato, pero fuera del top-50.

## Por qué falla

- **0/22** casos tienen coordenadas genómicas absolutas; el cruce es por gen,
  operón o intergénico, no por promotor exacto.
- Varias especies tienen `gene_name` vacío o `hypothetical`; el GFF local
  recupera algunos símbolos, no todos.
- Casos de genes no presentes en la anotación local, o de promotores que no
  caen en el intergénico inmediato.
- El score es heurístico; no está calibrado con casos ni con dirección.
- Solo **3** filas tienen ΔLk/σ directo; no hay gold de medición.
- El control `gyrA_parEC` cae como candidato: el módulo no distingue control de
  caso positivo.

## Qué falta para “detectar” de verdad

1. **Coordenadas o región promotora** para cada caso (o TSS local).
2. **Mapa de símbolos** completo para todas las especies (GFF + locus_tag).
3. **Negativos y dirección** para calibrar, no solo positivos.
4. **Mediciones locales** ΔLk/σ o datasets procesados (psoralen/topo-seq/RNA-seq).
5. **Split ciego** por especie/condición y métricas `hit@k`/FPR.
6. Un modelo o reglas calibradas; hoy el score es una heurística.

## Lectura honesta

El módulo **detecta algunos casos** (topoisomerasas, `fimS`, rRNA), pero **no
detecta la mayoría** y produce un falso positivo de control. No debe
presentarse como detector validado de supercoiling.

---

_Última modificación: 2026-11-30._

## Prueba con clases de proteína (subconjunto)

Se agregó `protein_class` desde predicciones del clasificador de subconjunto
(120 genomas). Resultado: **10/22, sin mejora**.

| Caso | Rank antes | Rank con clases |
|---|---:|---:|
| `gyrAB_Ec` | 7 | 15 |
| `topA_Ec` | 3 | 9 |
| `fimS_Ec` | 20 | 42 |
| `fis_Ec` | 14 | 13 |

El score sube, pero también aparecen más candidatos y se diluye el top-50.
`fimA_Ec_negative` sube de score (2.86 → 3.66) pero sigue fuera. No se usa como
mejora validada.

---

_Última modificación: 2026-11-30._
