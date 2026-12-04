# Registro de benchmarks por módulo

> Regla: cada módulo declara **qué benchmark le corresponde**, con qué etiquetas
> y qué estado. Un módulo sin benchmark se marca como tal; no se inventa una
> métrica.

| Módulo | Qué evalúa | Benchmark / etiquetas | Estado |
|---|---|---|---|
| **136 coordinación/conservación** | ¿Los residuos coordinantes están conservados? | `P77539` + 9 negativos estrictos; `lmetalsite_positional10` | Hecho: 7/7, 0,46 % FP residuo-level |
| **137 contexto genómico/funcional** | ¿La clase/contexto coincide con anotación? | `protein_class`, `protein_context_evidence`; **no hay gold curado** | Cobertura only; sin FP/FN |
| **138 matriz de decisión** | ¿Los buckets separan riesgo/función? | No hay gold de decisión; se reportan conteos y reglas | Sin benchmark de acierto |
| **139 ecología/cultivo/riesgo** | Cobertura y seguridad, no accuracy | 401 filas; fuente por fila; 0 BSL≥2 con cultivo directo | Cobertura/safety OK; sin gold de traits |
| **140 compatibilidad péptido–pocket** | ¿El score recupera sustratos? | No hay etiquetas de sustrato; no hay docking | Exploratorio; sin benchmark |
| **141 embudo catalítico** | Gate de enzima/proteasa y PWM | `labels80`, `labels_audited60`, `protease_ec34_subset`, MEROPS M16 | Gate/PWM; L0–L6 por capas; L6 ROC ≈0,76/PR ≈0,26 con negativos duros; funnel no validado |
| **substrate_search / M16 (group)** | GroupKFold por sustrato + LFO por familia | MEROPS M16, 177 sitios; negativos barajados | Parcial: ROC 0,65–0,74; PR 0,26–0,35; LFO PR 0,09–0,17 |
| **substrate_search / M13 (group)** | GroupKFold + LFO | MEROPS M13, 206 sitios | Parcial: ROC 0,60–0,70; PR 0,15–0,22; M13.011 ≈ azar |
| **substrate_search / S1 (group)** | GroupKFold + LFO | MEROPS S1, 3302 sitios (subconjunto) | Parcial: ROC 0,77–0,84; PR 0,32–0,43; S01.010 ≈ azar |
| **substrate_search / M20 C-terminal** | GroupKFold + LFO | MEROPS M20, 78 sitios | Parcial/experimental: ROC 0,52–0,76; orientación P1/P1′ no validada |
| **substrate_search / small_molecule** | Cobertura EC→Rhea→sustrato→SMILES | Rhea/ChEBI local | Cobertura; no accuracy; docking pendiente |
| **MIB2** | FP/FN de sitios metálicos | 18 casos (8 positivos, 0 controles al cierre) | Bloqueado por cupo; sin FP real |
| **LMetalSite** | Recall/FP de sitios metálicos | `P77539` + 9 negativos estrictos; validación 57 | Hecho; n pequeño |

## Lectura

- **136, 139 y 141** tienen benchmark real (aunque 141 sea parcial).
- **137, 138 y 140** no tienen gold; no se presentan como calibrados.
- **MIB2** no tiene controles; no se usa como evidencia positiva.
- **LMetalSite** tiene el mejor test posicional, pero n=1 positivo.

## Regla

> Un número sin etiqueta oficial no es un benchmark. Un benchmark con n<30 no
> se usa para calibrar; se reporta como descriptivo.

---

_Última modificación: 2026-11-28._
