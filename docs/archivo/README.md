# Archivo documental

> **Última modificación:** 2026-11-27
> **Qué es:** documentos que se conservan por trazabilidad pero **no son fuente
> de verdad**. No se borran: se mueven aquí y se enlazan desde el mapa de
> consolidación.
> **Regla:** si necesitas un dato de un documento archivado, contrástalo con el
> canónico actual y cita la versión vigente; no lo uses como base de una
> decisión nueva.

## Contenido

### `sigma/` — 23 documentos históricos

Planes, handoffs, auditorías y experimentos de la fase sigma anteriores a la
especificación vigente. La fuente de verdad actual es:

- [`docs/SIGMA_SPEC.md`](../SIGMA_SPEC.md)
- [`docs/SIGMA_STRATEGIES.md`](../SIGMA_STRATEGIES.md)
- [`docs/SIGMA_INVENTORY.md`](../SIGMA_INVENTORY.md)
- [`docs/SIGMA_GOLD.md`](../SIGMA_GOLD.md)
- [`docs/SIGMA_BENCHMARK.md`](../SIGMA_BENCHMARK.md)
- [`literatura/literatura_sigma.md`](../../literatura/literatura_sigma.md)

| Documento | Por qué está archivado |
|---|---|
| `SIGMA_HANDOFF.md` | traspaso de una fase cerrada |
| `SIGMA_CASES.md` | casos exploratorios, no gold |
| `SIGMA_GROUPS.md` | agrupación previa, sustituida por `20_group_sigma.py` |
| `SIGMA_LAYERED_EVAL.md` | evaluación por capas anterior |
| `SIGMA_AUDIT.md` | auditoría puntual |
| `SIGMA_CANDIDATES.md` | candidatos de una iteración |
| `SIGMA_CROSS_EVIDENCE.md` | evidencia cruzada previa |
| `SIGMA_EXPERIMENTAL_PLAN.md` | plan ya ejecutado o descartado |
| `SIGMA_FEATURE_COMBINATIONS.md` | combinaciones exploradas |
| `SIGMA_ITERATION2.md` | iteración cerrada |
| `SIGMA_LOCALIZATION.md` | localización previa |
| `SIGMA_LOOP_ASSEMBLY.md` | ensamblaje de bucles exploratorio |
| `SIGMA_MODULES.md` | módulos previos, sustituidos por `modules/sigma/` |
| `SIGMA_MOTIF_CALIBRATION.md` | calibración anterior |
| `SIGMA_MULTIPATHWAY_ASSEMBLY.md` | ensamblaje exploratorio |
| `SIGMA_NEXT_STAGE.md` | plan de una fase ya cerrada |
| `SIGMA_PARTNER_CANDIDATES.md` | candidatos de pareja |
| `SIGMA_PARTNERS_ALL.md` | barrido de parejas |
| `SIGMA_PATHWAY_PRIOR.md` | prior de ruta anterior |
| `SIGMA_REGULON.md` | regulón previo |
| `SIGMA_SITE_CROSS.md` | cruce de sitios |
| `SIGMA_TF_SCAN.md` | barrido de TF |
| `SIGMA_VALIDATION.md` | validación anterior a la especificación |

## Cómo archivar en el futuro

1. Comprueba que el documento está marcado como histórico en
   [`docs/CONSOLIDACION.md`](../CONSOLIDACION.md) o en
   [`docs/SIGMA_DOCS_INDEX.md`](../SIGMA_DOCS_INDEX.md).
2. Muévelo con `mv` (o `git mv` si está versionado) a `docs/archivo/<tema>/`.
3. Actualiza los enlaces y este índice.
4. Ejecuta `python tools/docs/check_links.py --fail`.
