# Módulo `pocket_pipeline`: productor base de bolsillos

> **Fecha:** 2026-11-29
> **Módulo:** [`modules/pocket_pipeline`](../modules/pocket_pipeline/README.md)
> **Contrato:** `id=pocket_pipeline`, `consumes=(structures, pdb_panel)`,
> `produces=(pockets, pocket_candidates_enriched, pocket_catalytic_cross,
> pocket_allosteric_prior, pocket_allosteric_allopred, allosteric_consensus,
> pocket_multievidence, pocket_metal_v3)`.
> **Alcance:** módulo `scope=catalog`, `modes=(catalog,)`; internamente cada
> paso es `scope=project`. No procesa un genoma aislado.

## 1. Qué agrega

Antes de este módulo, la cadena de bolsillos existía como scripts sueltos y
como módulos de lectura. `pocket_pipeline` es el **productor**: ejecuta los
scripts reales, impone preflight, timeouts y postcondiciones, y no deja que un
paso fallido se convierta en una tabla vacía silenciosa.

No asigna función. No calcula scores nuevos. No rellena datos faltantes con
`not_available` para “seguir adelante”: si falta un insumo, corta.

## 2. Cadena y comandos

El orden es el de los scripts, no el de la prosa del contrato:

```text
102 P2Rank
  -> 105 pocket_candidates
  -> 108 pLDDT local
  -> 109 pocket_candidates_enriched
  -> 117 EnzyMM/M-CSA catalytic_cross
  -> 118 PASSer
  -> 119 AlloPred
  -> 120 consenso
  -> 125 identidad estructura/UniProt
  -> 126 multievidencia
  -> 134 metal v3
```

| Paso | Comando base confirmado | Scope | Salida |
|---|---|---|---|
| 102 | `python scripts/sigma/102_p2rank_batch.py --tier A --jobs 4` | project | `p2rank_tier_a/pockets.tsv` |
| 105 | `python scripts/sigma/105_build_pocket_dictionary.py --pockets data/sigma/structures/p2rank_tier_all/pockets.tsv` | project | `pocket_candidates.tsv` |
| 108 | `python scripts/sigma/108_local_plddt.py --pockets data/sigma/structures/p2rank_tier_all/pockets.tsv` | project | `pocket_local_plddt.tsv` |
| 109 | `python scripts/sigma/109_join_local_plddt.py` | project | `pocket_candidates_enriched.tsv` |
| 117 | `python scripts/sigma/117_pocket_catalytic_cross.py` | project | `pocket_catalytic_cross.tsv` |
| 118 | `python scripts/sigma/118_pocket_allosteric_passer.py` | project | `pocket_allosteric_prior.tsv` |
| 119 | `python scripts/sigma/119_pocket_allosteric_allopred.py` | project | `pocket_allosteric_allopred.tsv` |
| 120 | `python scripts/sigma/120_allosteric_consensus.py` | project | `allosteric_consensus.tsv` |
| 125 | `python scripts/sigma/125_structure_identity.py` | project | `structure_identity.tsv` |
| 126 | `python scripts/sigma/126_pocket_multievidence.py` | project | `pocket_multievidence.tsv` |
| 134 | `python scripts/sigma/134_pocket_metal_v3.py --docs <out>/docs` | project | `pocket_multievidence_v3.tsv`, `metal_candidates_v3.tsv` |

### Desviaciones deliberadas y documentadas

1. **134 y `docs/`.** El script escribe por defecto
   `docs/POCKET_CANDIDATES_V3.md`. El módulo redirige `--docs` a
   `out_root/pocket_pipeline/docs` para no reescribir documentación versionada.
2. **102 y la consolidada.** `102 --tier A` actualiza `p2rank_tier_a`, pero
   105/108 consumen `p2rank_tier_all`. El módulo no inventa una consolidación:
   exige que `p2rank_tier_all/pockets.tsv` exista y avisa de que puede estar
   desactualizada.
3. **`genome` ignorado.** Todos los scripts son project-wide. El argumento
   `genome` se acepta por contrato de la GUI, se registra en el log y no se usa.

## 3. Preflight (qué comprueba el `status_fn`)

- **Scripts**: los 11 pasos y `scripts/structure/11_enzymm_scan.py` (productor
  del insumo EnzyMM).
- **Herramientas**: `p2rank`, `fpocket`, `tools/allopred_py3/run_allopred.py`,
  `svm_model.txt`, y los módulos Python `numpy`, `prody`, `requests`.
- **Tablas base**: catálogo Kaggler, features estructurales, panel
  `pdb_panel`, filtros, AlphaFill, sitios UniProt, `p2rank_tier_all`,
  `local_uniprot_map`.
- **Prerrequisitos**: EnzyMM/M-CSA, metal curado, BioMetAll por pocket y
  LMetalSite por pocket.
- **Directorios**: `data/Kaggler` o `sigma/structures/pdb`,
  `data/sigma/structures`, `AUTO_20MIN_SETS/AUTO_20MIN`.

`status_fn` devuelve `available=false` con motivos agrupados (“Faltan
herramientas…”, “Faltan tablas base…”) y un `detail` con las listas. No lanza,
no toca la red y funciona con un `data_root` inexistente.

## 4. Política de fallos

```text
preflight falla -> no se ejecuta nada
timeout         -> error con paso, comando y cola de stderr/stdout
returncode != 0 -> error con paso, comando y cola de stderr/stdout
salida ausente  -> error: no se continúa
salida vacía    -> error: no se continúa
fallo parcial   -> advertencia visible desde el summary del script
```

La postcondición revisa que cada TSV exista, no esté vacío y tenga al menos una
fila de datos. Las cachés de PASSer/AlloPred se revisan como directorios no
vacíos. Los resúmenes de 118/119/120/125 se leen para convertir errores
parciales en advertencias, no en silencios.

## 5. Universos

| Universo | Estructuras / accesiones | Pockets | ¿Entra? |
|---|---:|---:|---|
| Base general | 2.187 estructuras | 12.371 | sí |
| Base, `moderate` metal v3 | — | 343 | subconjunto |
| Metal BioMetAll | 72 accesiones | 423 | subconjunto |
| Alostería PASSer/AlloPred | 275 estructuras | 1.767 | subconjunto |
| TF 555/999 | 555 estructuras | 999 | **no** |

El módulo compara los conteos observados con estos números y avisa si cambian.
No fusiona el universo TF 555/999 con la base general ni presenta sus pockets
como si fueran los 12.371 del pipeline base.

## 6. Insumos externos y licencias

EnzyMM/M-CSA, metal curado (MetalPDB/BioLiP/UniProt), BioMetAll y LMetalSite
no se generan en esta cadena. Se exigen como tablas y su procedencia está en
[`CREDITOS.md`](../CREDITOS.md) y [`DATA_NOTICE.md`](../DATA_NOTICE.md).

El módulo **no escribe** estructuras crudas, PDB de terceros ni tablas de bases
con licencia restrictiva. Solo escribe tablas derivadas bajo
`data/sigma/structures/` y el informe de 134 bajo `out_root`. No debe
commitearse ningún dato crudo ni licencia restrictiva.

## 7. Relación con el catálogo de artefactos

`modules/artifacts.py` todavía atribuye `pockets` a `pockets` y
`pocket_multievidence`/`pocket_metal_v3` a `pocket_evidence`. El nuevo módulo
declara el contrato de productor, pero **no se editó** el catálogo para no
tocar módulos existentes en este cambio. Consecuencia: el DAG muestra varios
productores para esos artefactos y marca como “no registrados” algunos outputs
nuevos. Es deuda de contrato, no un fallo de ejecución.

## 8. Benchmark

**Estado:** `partial` (cobertura/tiers); **`no_gold`** (no hay gold bacteriano
de función por pocket). No se reporta F1 universal.

## 9. Cómo se prueba

```bash
python -m pytest tests/test_pocket_pipeline.py -q
python -m modules --selftest pocket_pipeline
```

Las pruebas no ejecutan la cadena completa: verifican contrato, secuencia de
scripts, argumentos declarados, preflight, universos y que un fallo no se
silencie. La corrida real queda para la GUI o para una sesión con datos,
red y `prody`/`fpocket`/`p2rank` instalados.

---

_Última modificación: 2026-11-28._
