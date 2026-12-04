# Auditoría: análisis de estructuras plegadas

## Qué existe y qué cruza información

| Capa / módulo | Entrada | Cruza | Presentación |
|---|---|---|---|
| `pockets` / `pocket_pipeline` | PDB | P2Rank + fpocket + pLDDT | tablas de bolsillos |
| `scripts/sigma/117_pocket_catalytic_cross.py` | bolsillos + EnzyMM | **sí**: residuos catalíticos × bolsillo | `pocket_catalytic_cross.tsv` |
| `pocket_metals` | bolsillos + metal curado/predicho | sí, por solapamiento | etiquetas `metal`/`metal_weak` |
| `pocket_allostery` | PASSer/AlloPred/fpocket | sí, por bolsillo | prior/consenso |
| `pocket_evidence` | 117/126/134 | **sí**: catálisis+metal+alostería+AlphaFill | `pocket_multievidence*.tsv` |
| `hypotheses_ui` | tablas precalculadas | sí, muestra hipótesis con confianza | página Hipótesis estructurales |
| **batch de pliegues nuevos** | PDB nuevo | **sí desde v2.16**: EnzyMM × P2Rank/fpocket + roles/cofactores | consola “Hallazgos interesantes” |

## Cómo se le dice al usuario que hay algo interesante

1. **Hallazgos** en la consola de análisis:
   - plantilla M-CSA/EC compartida por ≥2 proteínas distintas del lote;
   - hits de EnzyMM dentro de un bolsillo P2Rank/fpocket;
   - tabla de cruce con solapamiento y fracción.
2. **Hipótesis estructurales** para el catálogo: confianza conservadora
   (`supported_hypothesis`, etc.) y fuentes.
3. **Nunca** se presenta como función confirmada: hipótesis geométrica.

## Mecanismo M-CSA

La GUI puede consultar bajo demanda el mecanismo curado de una plantilla
M-CSA (`webapp/mcsa_mechanism.py`, caché `out_fl/mcsa_cache/`). Muestra texto,
pasos, compuestos y referencias. No todas las entradas tienen mecanismo
detallado: M-CSA tiene ~1.003 entradas, ~734 con mecanismo detallado.

## Pendiente / no integrado

- **PDBe-KB**: anotaciones agregadas de PDB/UniProt; requiere mapeo por
  alineamiento; útil para PDB/homólogos, no para folds huérfanos.
- **EzCatDB**: mecanismos curados por entrada/PDB; requiere descarga/parseo;
  se usaría para residuos del sitio activo, no para detectar bolsillos.
- **InterProScan completo**: ~15 GB y Java; no se instala por defecto.
- **M-CSA mecanismos**: consulta bajo demanda ya integrada; no se ingieren en
  lote ni se usan para reordenar automáticamente. Las entradas sin mecanismo
  detallado no se inventan.

---

_Última modificación: 2026-12-03._

## Convergencia catalítica en todo el catálogo

Script:

```bash
.venv/bin/python scripts/structure/convergence_scan.py --identity 0.35
```

Pasos:

1. Lee los hits EnzyMM ya calculados (no vuelve a correr la herramienta).
2. Agrupa por `template_mcsa_id`/EC.
3. Calcula identidad de secuencia entre pares de estructuras del grupo.
4. Marca candidatos con identidad baja (<0,35) y, si existe, cruce con
   bolsillos/catalytic_overlap.
5. Añade roles y cofactores M-CSA.

Corrida actual: **2.436 PDB escaneados, 321 con hits, 176 grupos, 7 candidatos**
con identidad <0,35. Los candidatos son hipótesis: identidad baja no descarta
homología remota; hay que revisar estructura/fold/literatura.

Salidas nuevas: `out_fl/convergence/convergence_candidates.tsv` y
`convergence_summary.json` (ya no se escribe en `data/sigma/`).
