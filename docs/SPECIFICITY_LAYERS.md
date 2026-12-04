# Benchmark por capas de especificidad M16 (143)

**Versión:** 2026-11-29. **Split:** GroupKFold 5 por sustrato.
**Métrica principal:** PR-AUC (con 177 positivos y negativos duros).

## Capas

| Capa | Modelo | Negativos |
|---|---|---|
| L0 | PWM global | barajados |
| L1 | PWM global | mutados + proteoma |
| L2 | PWM por subfamilia | mutados + proteoma |
| L3 | logística con propiedades | mutados + proteoma |
| L4 | ensemble PWM familia + logística | mutados + proteoma |
| L5 | gradient boosting | mutados + proteoma |
| L6 | ensemble PWM familia + gboost | mutados + proteoma |

## Resultados

| Capa | ROC-AUC | PR-AUC | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|
| L0 PWM barajado | 0,709 | **0,435** | 0,405 | 0,341 | **0,360** |
| L1 PWM global duro | 0,714 | 0,217 | 0,199 | 0,346 | 0,247 |
| L2 PWM familia | 0,737 | 0,240 | 0,240 | 0,366 | 0,279 |
| L3 logística | 0,698 | 0,179 | 0,168 | 0,403 | 0,230 |
| L4 ensemble PWM+logit | 0,743 | 0,237 | 0,231 | 0,324 | 0,257 |
| L5 gboost | 0,722 | 0,221 | 0,200 | 0,470 | 0,276 |
| **L6 ensemble PWM familia+gboost** | **0,757** | **0,264** | **0,250** | 0,370 | 0,277 |

## Lectura

1. **L0 está inflado por negativos fáciles.** Barajar el sitio conserva composición
   pero rompe el motivo; PR-AUC 0,435 no es realista.
2. **L1 con negativos duros baja a PR-AUC 0,217.** Es el benchmark más honesto.
3. **L2 por subfamilia mejora L1** (PR 0,240; ROC 0,737): la heterogeneidad
   M16 era parte del problema.
4. **L3 logística no mejora PR**; con 177 sitios, las features posicionales
   no aportan y sobreajustan.
5. **L4/L6 ensemble mejoran ROC/PR**; L6 es el mejor (ROC 0,757, PR 0,264),
   pero el F1 sigue ~0,28.
6. **El techo del PWM de 8 aa es bajo.** Añadir features baratas no cambia
   radicalmente; hace falta estructura, exositios o más datos.

## Conclusión

- Mejor capa actual: **L6**.
- PR-AUC 0,264 con negativos duros es modesto; no es un predictor validado.
- L0–L6 están en `data/benchmark/catalytic_funnel/specificity_layers.tsv/json`.
- Umbral elegido en train, **no CV anidada**; siguiente mejora metodológica.

## Próximos pasos

1. CV anidada para umbral/hiperparámetros.
2. Profile HMM por subfamilia.
3. Features de estructura/exositio.
4. Más sitios M16/UniProt.

---

_Última modificación: 2026-11-29._
