# Auditoría de pipelines → módulos

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿qué pipelines ya se aplicaron a las ~400 especies y todavía no
> tienen módulo?
> **Criterio de módulo:** una pregunta, una carpeta, un `MODULE`, estado,
> autoprueba, ejecución, entradas/salidas declaradas y créditos. Si el pipeline
> hace dos preguntas, se parte.

## 1. Estado actual

| Pipeline | Cobertura real | ¿Módulo? | Dónde |
|---|---|---|---|
| Anotación ab initio (CDS/tRNA/rRNA/ORFs) | ~401 genomas | sí | `annotation` |
| rRNA (Infernal/Rfam + barrnap) | ~400 genomas | **sí, nuevo** | `rrna` |
| oriC (ORCA + skew + DoriC) | ~389 genomas | **sí, nuevo** | `oric` |
| Metabolismo (DIAMOND→Rhea, brechas) | ~400 genomas | sí | `metabolism` |
| Regulación L2/L3 (operones, TSS/TTS) | ~442 genomas | sí (resumen) | `regulation` + `scripts/regulation` |
| Sigma (inventario + promotores) | ~401 genomas | sí | `sigma` |
| GO MF/CC, BP, ARN | ~442 genomas | sí | `go_mf_cc`, `go_bp`, `ncrna_go` |
| Etiquetas de proceso | ~442 genomas | sí | `labels` |
| Bolsillos geométricos (P2Rank/fpocket) | 12.371 bolsillos / 2.187 estructuras | **sí, nuevo** | `pockets` |
| Metales en bolsillos | 423 bolsillos | **sí, nuevo** | `pocket_metals` |
| Complejos proteicos | ~797 tablas | **sí, nuevo** | `complexes` |
| Alostería (PASSer/AlloPred/ANM) | ~275 estructuras | **sí, nuevo** | `pocket_allostery` |
| Evidencia de brechas (homología+dominio) | ~500 brechas/lote | **sí, nuevo** | `evidence` |
| Coste de aminoácidos (longitud × coste) | 401 proteomas / 1,34 M proteínas | **sí, nuevo** | `protein_cost` |
| Clasificación de proteínas por capas | 442 genomas / 1,52 M genes | **sí, nuevo** | `protein_class` |
| Detección de TF sin anotación | K-12: 228 TF / 348 negativos | **sí, nuevo** | `tf_candidates` |
| Genomas de referencia / paridad | ~40 genomas | no | `scripts/reference` |
| Taxonomía / ANI | ~18 genomas piloto | sí (resumen) | `taxonomy` |
| Móviles / membrana | ~20 genomas piloto | sí (resumen) | `mobile`, `membrane` |
| Modelo de ADN / interpretabilidad | experimental | no (no es anotador) | `scripts/07_ml`, `scripts/interpretability` |

## 2. Por qué se partió estructura

`structure` era un módulo que resumía cinco filtros y, a la vez, hablaba de
bolsillos, ligandos, catálisis y alostería. Eso viola “una pregunta por módulo”.
La separación actual:

| Módulo | Pregunta | Salida |
|---|---|---|
| `pockets` | ¿dónde están las cavidades? | tabla geométrica |
| `pocket_metals` | ¿hay evidencia de ion metálico? | etiqueta por bolsillo |
| `complexes` | ¿qué subunidades forman un complejo? | candidatos y completitud |
| `structure` | ¿qué filtros 3D pasaron? | resumen de F1–F5 |

Siguiente separación recomendada:

- `pocket_catalytic` — M-CSA/EnzyMM por bolsillo.
- `pocket_allostery` — PASSer/AlloPred/ANM por bolsillo.
- `pocket_dna` — contactos ADN-PDB y etiqueta `dna_binding`.
- `pocket_effector` — residuos de sitio efector.

## 3. Pipelines que aún no son módulo

| Pipeline | Qué falta | Prioridad |
|---|---|---|
| Alostería | ampliar cobertura y validar contra ASBench | media |
| Evidencia de brechas | ejecutar el pipeline desde la GUI, no solo resumir | media |
| Referencia/paridad | módulo de panel, no de genoma suelto | baja |
| Regulación L2/L3 construcción | el módulo actual solo resume; la construcción sigue en CLI | media |
| Benchmark/calibración | no es un módulo de anotación; es validación | baja |

## 4. Regla para el siguiente pipeline

Antes de crear otro `*_PIPELINE.md` o un script nuevo:

1. ¿Responde una sola pregunta? Si no, pártelo.
2. ¿Tiene entrada/salida declarada y una tabla de evidencia?
3. ¿Puede resumirse en un módulo con `status`, `selftest` y `run`?
4. ¿Sus herramientas y bases están en `CREDITOS.md`?
5. ¿Su ficha vive en `modules/<id>/README.md`?
6. ¿La cobertura real está declarada (400, 275, 20, piloto)?

Si la respuesta es sí, se crea el módulo. Si no, se queda como componente y se
documenta por qué.

## 4.1 Nuevos módulos de esta fase

```text
rrna              rRNA sobre FASTA
oric              oriC sobre FASTA
pockets           P2Rank/fpocket sobre PDB/mmCIF
pocket_metals     evidencia de metales por bolsillo
pocket_allostery  prior PASSer/AlloPred por bolsillo
complexes         candidatos a complejo por genoma
gap_context       gen diana → operón → complejo
control_loops     TF/sigma/efector → lazo
evidence          evidencia homología+dominio por brecha
protein_cost      longitud × coste por proteoma
tf_candidates     dominio + arquitectura + homología + contexto
protein_class     capas → clase → rama
```

Total: **35 módulos**. Los que siguen sin módulo están en la tabla §3 y tienen
ficha de componente.

## 4.2 Qué corre con un FASTA nuevo

El pipeline base ejecuta `core` y luego encadena los `derived` con staging y
gating de dependencias. `structure` y `project` se omiten con motivo. Orden y
plan: [`FASTA_PIPELINE.md`](FASTA_PIPELINE.md) y
`python -m modules --plan-fasta`.

## 5. Herramientas para la meta

La lista priorizada de herramientas para pasar de “anotar” a “lazos de control
metabólicos” está en [`TOOLS_FOR_GOAL.md`](TOOLS_FOR_GOAL.md).

## 6. Nota de coordinación

El agente de **bolsillos metálicos** conserva `docs/POCKET_METAL_*.md`,
`data/sigma/structures/pocket_metal_*` y la decisión científica sobre
BioMetAll/LMetalSite. El módulo `pocket_metals` solo lee esas tablas y las
expone; no duplica la investigación.