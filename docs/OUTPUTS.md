# Salidas de los módulos y dónde buscan sus entradas

> Este documento aclara el mapa de datos. Es la referencia para no volver a
> meter resultados nuevos en carpetas históricas.

## 1. Carpetas históricas vs nuevas

| Ruta | Qué contiene | Estado |
|---|---|---|
| `data/sigma/` | **nombre histórico**: capas sigma por genoma **y** evidencia estructural precalculada (bolsillos, metales, alostería, AlphaFill, EnzyMM, cruces) | legado; solo lectura para análisis de catálogo |
| `data/sigma/structures/` | tablas estructurales consolidadas del catálogo | legado precalculado |
| `out_fl/function_catalog/` | análisis de función de pliegues nuevos (índice, registro, P2Rank/fpocket/PROSITE/AlphaFill) | **nuevo y preferido** |
| `out_fl/folding_queue/` | cola de plegado, logs y benchmark de longitud/tiempo | nuevo |
| `out_fl/convergence/` | candidatos de convergencia catalítica global | **nuevo** |
| `out_fl/mcsa_cache/` | mecanismos M-CSA consultados bajo demanda | **nuevo** |
| `data/metabolism/targets/` | catálogo de estructuras AFDB/ESMFold-Kaggle y tablas de filtros | catálogo |

**No se debe escribir análisis nuevo en `data/sigma/`.** El nombre quedó de la
fase de factores sigma; hoy contiene mucho más. La migración completa de las
743 referencias históricas es un cambio aparte.

## 2. Entradas/salidas por módulo estructural

| Módulo/script | Entradas | Salidas |
|---|---|---|
| `pockets` / `pocket_pipeline` | PDB/P2Rank/fpocket | `data/sigma/structures/pocket_*` |
| `117_pocket_catalytic_cross.py` | bolsillos + EnzyMM | `pocket_catalytic_cross.tsv` |
| `pocket_metals` | bolsillos + MetalPDB/BioLiP/BioMetAll/LMetalSite | etiquetas metal por bolsillo |
| `pocket_allostery` | PASSer/AlloPred/fpocket | prior/consenso |
| `pocket_evidence` | tablas 117/126/134 | `pocket_multievidence*.tsv` |
| `hypotheses_ui` | `UNCHAR_AFDB_PRESENT_filters.tsv` | página Hipótesis estructurales |
| lote nuevo | FASTA/PDB seleccionados | `out_fl/function_catalog/`, resumen de cola |
| `scripts/structure/convergence_scan.py` | EnzyMM + PDBs + cross | `out_fl/convergence/` |
| `webapp/mcsa_mechanism.py` | API M-CSA (`/api/entries/<id>/`) | `out_fl/mcsa_cache/` |

## 3. FASTA subido con estructura ya existente

Flujo actual:

1. **Empezar → Anotar FASTA**.
2. DIAMOND/Swiss-Prot asigna UniProt y camino A/B/C.
3. `structural_b.run` busca estructura local:
   - `data/metabolism/targets/afdb25k/<uniprot>.pdb`;
   - catálogo consolidado `structure_catalog.tsv` (AFDB/ESMFold-Kaggle);
   - PDB del proyecto.
4. Si hay estructura, marca `structural_status=afdb_model_available` y deja
   manifiesto.
5. Si hay estructura local, se ejecutan automáticamente los filtros locales
   disponibles **aunque no haya base Foldseek**:
   - F2 EnzyMM, F3 P2Rank y F5 sitios activos locales → sí;
   - F1 Foldseek → solo con base local;
   - F4 AlphaFill → solo en modo externo/API.
6. La página **Plegado local** es independiente y no rellena la anotación
   automáticamente.

Lo que **sí** es automático: detectar que existe una estructura catalogada y
dejar constancia de ello. Lo que **no**: descargar AFDB/PDB, correr filtros o
transferir función desde esa estructura sin pedirlo.

## 4. Dónde documentar cada salida

Cada módulo debe declarar en su `README.md`:

- entradas requeridas y su ruta;
- salidas y su ruta canónica;
- si cruza datos o solo los presenta;
- licencia y límite científico.

---

_Última modificación: 2026-12-03._
