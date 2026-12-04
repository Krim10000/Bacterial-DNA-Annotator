# Pipeline v2 de identificación y priorización de pockets (diseño)

> **Estado:** diseño. Se implementa cuando terminen las fases de datos curados
> (`POCKET_METAL_CURATED.md`) y predicciones CPU (`POCKET_METAL_TOOLS_RUN.md`).
>
> **Restricción:** CPU-only. La GPU integrada no se usa; ningún paso del
> pipeline por defecto requiere CUDA ni modelos >1 GB sin autorización.
>
> **Objetivo:** pasar de "P2Rank dijo que hay una cavidad" a "esta cavidad es
> un candidato metálico/catalítico/alostérico, con esta evidencia, esta fuente
> y este nivel de confianza".


---

## 0. Hallazgo crítico de Fase 2: el mapeo estructura ↔ UniProt no es válido

La Fase 2 de datos curados descubrió que **2.175 de 2.187 modelos locales no
corresponden a la secuencia UniProt de su accesión** (identidad mediana 0,34;
12 con identidad ≥0,95, de los cuales 10 también cumplen cobertura ≥0,90;
mediana |Δlongitud| = 13 aa). La secuencia del modelo no es la de la accesión:
el `accession` del catálogo es una **anotación por homología** sobre un ORF
genómico, no la proteína modelada.

El criterio completo, con umbrales y permisos, está en
[`STRUCTURE_IDENTITY_CRITERION.md`](STRUCTURE_IDENTITY_CRITERION.md) y se
materializa en `data/sigma/structures/structure_identity.tsv`:

| clase | n | qué permite |
|---|---:|---|
| `positional` | 10 | join posicional a UniProt |
| `homology` | 463 | transferencia por homología marcada `predicted` |
| `none` | 1.714 | solo métodos estructurales |
| `mismatch` | 0 | — |
| `unknown` | 0 | — |

Consecuencias que el pipeline debe asumir:

1. **Los resultados estructurales siguen siendo válidos por estructura**
   (P2Rank, EnzyMM/M-CSA, PASSer, AlloPred trabajan sobre el PDB, no sobre
   UniProt). Lo que no es fiable es la etiqueta de accesión/genoma.
2. **Los joins a bases curadas son dato faltante, no negativo.** El cruce
   metal–pocket da 1/12.371 pockets con metal curado; eso **no** significa que
   los demás no sean metálicos.
3. **La hipótesis metálica se testea con predicción estructural** (BioMetAll,
   AllMetal3D, LMetalSite) y, si se quiere validar con curado, antes hay que
   arreglar el mapeo.
4. **QC obligatorio en el pipeline v2:**

```text
identity_pdb_vs_uniprot   0-1
map_valid                 yes/no
map_reason                ok | sequence_differs | length_differs | no_uniprot
```

Reglas:

- `map_valid=yes` (12 accesiones): úsese el join curado.
- `map_valid=no`: el join curado se marca `not_usable`; se permite transferencia
  por homología **solo** con `evidence_level=predicted` y `confidence` nativa,
  nunca como curado.
- Para el resto: remapear la secuencia del PDB contra UniProt (DIAMOND/MMseqs)
  o re-plegar desde UniProt; mientras tanto, predicción estructural.

El detalle y la auditoría por accesión están en
[`POCKET_METAL_CURATED.md`](POCKET_METAL_CURATED.md) y
`data/sigma/literature/local_uniprot_map.tsv`.

---

## 1. Arquitectura

```text
[1] Estructura + QC
      pLDDT, pTM, tier, numeración vs UniProt
        │
[2] Detección multi-detector
      P2Rank (score) + fpocket (druggability/volumen)
      → pockets consenso por Jaccard de residuos
      → detector_support = {p2rank, fpocket, ambos}
        │
[3] Evidencia por pocket
      catálisis  : EnzyMM/M-CSA (residuos)
      metales    : MetalPDB/BioLiP/UniProt (curado)
                   BioMetAll / AllMetal3D / LMetalSite (predicho)
      alostería  : PASSer + AlloPred (consenso)
      ligando    : AlphaFill / HETATM (nivel proteína)
      interfaz   : PISA/PDBe (fase posterior)
      conservación: ConSurf/MSA (fase posterior)
        │
[4] Integración con procedencia
      pocket_multievidence.tsv
      clase compatible + evidence_tier + confidence nativa por fuente
        │
[5] Salidas
      ranking, informe, pestaña GUI, TSV descargable
```

---

## 2. Paso 1: QC de estructura

| Campo | Fuente | Uso |
|---|---|---|
| `plddt`, `ptm` | estructura/AFDB | quality gate |
| `tier` | catálogo | prioridad global |
| `local_class` | pLDDT de residuos del pocket | ¿la cavidad está bien modelada? |
| `numbering_ok` | longitud/seq vs UniProt | habilita joins posicionales |

Regla existente: `quality_gate` (`webapp/structural_filters.py`) ya bloquea
F3/F4 con pLDDT/pTM bajos. El pipeline v2 debe propagar ese gate a todas las
capas: **una predicción metálica en una región `low` no se interpreta**.

---

## 3. Paso 2: detección multi-detector

Hoy: P2Rank (12.371 pockets) y fpocket (instalado). El pipeline:

1. Corre **fpocket** sobre la misma estructura (CPU, ~3 s).
2. Empareja cada pocket P2Rank con fpocket por **Jaccard de residuos**
   (`webapp/pocket_compare.py`; umbral 0.30, documentado en `POCKET_COMPARE.md`).
3. Crea un registro de pocket consenso:

```text
consensus_id        accession|chain|rank
p2rank_rank, p2rank_score
fpocket_id, fpocket_score, druggability, volume, sasa
jaccard
detector_support    p2rank | fpocket | both
residues            unión o intersección (configurable)
```

4. No se descartan pockets de un solo detector: se etiquetan
   `detector_support` y se usa como evidencia de calidad geométrica.

**Opcional CPU** (solo si se valida): CASTp/MDpocket/GHECOM local. La revisión
(`literatura_bolsillos_herramientas.md`) los deja como `needs_install`; no entran por defecto.

---

## 4. Paso 3: capas de evidencia

### 4.1 Catálisis (ya implementado)

- `pocket_catalytic_cross.tsv`: `catalytic_overlap`, `catalytic_residues`,
  `catalytic_ecs`, `catalytic_templates`, `evidence_strength`.
- Fuente: EnzyMM/M-CSA. Es una hipótesis, no función confirmada.

### 4.2 Metales curados (Fase 2 A)

- `metal_reference.tsv`: residuos metálicos de MetalPDB/BioLiP/UniProt con
  `source`, `confidence`, `evidence_level`.
- `pocket_metal_curated.tsv`: intersección por `(accession, chain, resnum)`.

### 4.3 Metales predichos (Fase 2 B)

- `pocket_metal_predictions.tsv`: BioMetAll (región del pocket),
  AllMetal3D/LMetalSite si CPU lo permite.
- Cada fila lleva `tool`, `score`, `ion`, `source_url`, `confidence`.
- **LMetalSite está instalado, probado y ejecutado en 2.187** (14 h en 20 chunks, prioridad baja):
  **1.326/12.371 pockets (10,72 %)** con ≥1 residuo predicho. Acierta
  `P77539` 7/7 Zn (precisión 87,5 %, 44,8×) y los 9 `strict` negativos tienen
  2/9 estructuras con sitio. Entra como `metal_lmetalsite` **débil**, sin subir
  el score; no separa el set AlphaFill del control en el test de 57.

### 4.4 Alostería (ya implementado)

- `pocket_allosteric_prior.tsv` (PASSer) y
  `pocket_allosteric_allopred.tsv` (AlloPred).
- `allosteric_consensus.tsv`: acuerdo top-1 y "distinto del catalítico".

### 4.5 Ligando / cofactor (ya implementado a nivel proteína)

- `ligand` en el diccionario (AlphaFill/PDB HETATM).
- Limitación vigente: el ligando es de la proteína, no del pocket. No se puede
  usar como prueba de que ese ion está en esa cavidad.

### 4.6 Interfaz / conservación (fase posterior)

- PISA/PDBe-KB para interfaces; ConSurf para conservación. No entran en v2.0.

---

## 5. Paso 4: integración y confianza

### 5.1 Contrato de evidencia (una fila por evidencia)

```text
accession, pocket_rank, layer, source, source_url, source_version,
retrieved_at, evidence_level (curated|experimental|predicted),
confidence (0-1 o vacío), confidence_type, confidence_raw,
residues, n_residues, notes
```

Ninguna fila se escribe sin `source` y `retrieved_at`. Si la fuente no publica
confianza, `confidence` vacío y `confidence_type=none`; **no se inventa**.

### 5.2 Cómo se combina (sin falsa precisión)

No se usa una probabilidad única inventada. Se usan dos ejes:

1. **`evidence_tier`** (ordinal, auditable):
   - `A`: ≥1 evidencia curada/experimental que toca el pocket (MetalPDB/
     BioLiP/UniProt metal, M-CSA) **y** coincidencia geométrica P2Rank+fpocket.
   - `B`: ≥1 predicción CPU con score alto que toca el pocket (BioMetAll/
     AllMetal3D/LMetalSite) sin evidencia curada.
   - `C`: solo geometría (P2Rank/fpocket) o predicción débil.
   - `D`: pocket en región de baja calidad estructural.
2. **`pocket_class` multi-label**: `metal`, `catalytic`, `allosteric`,
   `ligand`, `interface`, `unknown`; `primary_class` por prioridad
   metal > catalytic > allosteric > ligand > unknown.

`confidence` por fuente se conserva tal cual (p. ej. `metalpdb_mfs`,
`biolip_score`, `biometall_score`); el `evidence_tier` es lo que ordena la
revisión, no un número calibrado.

### 5.3 Reglas de decisión propuestas (a calibrar en el piloto)

| Clase | Regla mínima |
|---|---|
| `metal` | overlap ≥1 con metal curado **o** (BioMetAll positivo en ≥2 residuos del pocket **y** overlap ≥0.3 con P2Rank) |
| `catalytic` | `catalytic_overlap ≥1` (ya existente); `strong` si ≥3 y `predicted_correct` |
| `allosteric` | PASSer prob ≥0.5 **y** AlloPred top-1, ambos distintos del catalítico |
| `ligand` | ligando AlphaFill presente (siempre `protein_level=true`) |
| `interface` | fase posterior |

Un pocket puede ser `metal` y `catalytic` a la vez; no se fuerza exclusividad.

---

## 6. Paso 5: salidas

```text
data/sigma/structures/pocket_multievidence.tsv     # una fila por pocket
data/sigma/structures/pocket_multievidence_summary.json
data/sigma/structures/pocket_multievidence_report.md
docs/POCKET_PIPELINE_V2.md                         # este documento
tests/test_pocket_multievidence.py                 # joins, tiers, no inventar confianza
```

Columnas mínimas de `pocket_multievidence.tsv`:

```text
accession, tier, pocket_rank, consensus_id, detector_support,
p2rank_score, fpocket_score, jaccard,
catalytic_overlap, catalytic_ecs, catalytic_strength,
metal_curated_overlap, metal_curated_ions, metal_curated_sources,
metal_curated_confidence, metal_predicted_hits, metal_predicted_tools,
metal_predicted_score,
allosteric_passer, allosteric_allopred, allosteric_consensus,
ligand, local_class,
pocket_class, primary_class, evidence_tier,
sources, confidence_summary, notes
```

---

## 7. Scripts y orden de implementación

| # | Script | Estado |
|---|---|---|
| 117 | `pocket_catalytic_cross.py` | hecho |
| 118 | `pocket_allosteric_passer.py` | hecho |
| 119 | `pocket_allosteric_allopred.py` | hecho |
| 120 | `allosteric_consensus.py` | hecho |
| 121 | `pocket_metal_curated.py` (join DBs) | Fase 2 A |
| 122 | `pocket_metal_predictions.py` (join tools) | Fase 2 B |
| 123 | `pocket_consensus_detection.py` (P2Rank+fpocket) | diseño |
| 124 | `pocket_multievidence.py` (integración + tiers) | diseño |
| 125 | `pocket_multievidence_report.py` (informe/GUI) | diseño |

Cada script: argparse + `--selftest` + escritura TSV/JSON + tests puros.

---

## 8. Validación

1. **Metales:** recuperar el ion conocido en las 24 estructuras con metal
   AlphaFill; controles negativos en 30 sin metal. Métrica: recuperación y
   falsos positivos por pocket.
2. **Catálisis:** ya validado contra M-CSA (386 pockets, 32/32 valores en el
   ejemplo AlloPred).
3. **Alostería:** 33 estructuras con consenso top-1; ASBench/ASD solo donde
   haya homólogo eucariota.
4. **Submuestra MIB2:** 10–20 casos a mano para estimar acuerdo con un método
   independiente (web, no batch).
5. **Números que faltan:** precisión/recall reales de metales no se pueden
   declarar sin un gold bacteriano; se reportan como recuperación en el piloto,
   no como validación global.

---

## 9. Riesgos y mitigaciones

| Riesgo | Mitigación |
|---|---|
| AF model vs PDB experimental: numeración | validar longitud/secuencia; `numbering_ok`; no forzar joins |
| Ligando AlphaFill a nivel proteína | marcar `protein_level=true`; no usarlo como prueba por pocket |
| Predictores metálicos sin calibración | conservar score nativo; `evidence_tier` ordinal; validar 18+30 |
| CPU-only y modelos grandes | BioMetAll primero; LMetalSite/AllMetal3D solo con autorización |
| Falsos positivos geométricos | exigir `detector_support=both` o evidencia independiente para tier A/B |
| Solapamiento de fuentes | deduplicar por `(source, accession, chain, resnum, ion)` |

---

## 10. Criterio de "pipeline completo"

El pipeline v2 se considerará operativo cuando:

1. genere `pocket_multievidence.tsv` para todos los pockets;
2. cada fila tenga `source` y, si existe, `confidence` nativa;
3. `evidence_tier` sea reproducible con un test;
4. el piloto de metales recupere ≥12/18 y no dispare falsos positivos en los 30
   controles;
5. la GUI muestre `pocket_class` y `evidence_tier` sin convertir el tier en
   probabilidad.

---

## 11. Implementación v1 (2026-11-27)

`scripts/sigma/126_pocket_multievidence.py` implementa la integración con las
capas disponibles:

```text
117 catálisis + 118/119/120 alostería + metal curado (Fase 2 A)
+ BioMetAll (Fase 2 B) + AlphaFill + identidad (125)
→ data/sigma/structures/pocket_multievidence.tsv
```

Reglas efectivas:

- `metal` exige metal curado **y** `curated_join_allowed=True`; hoy hay **1**
  pocket (`P77539`).
- BioMetAll entra como **`metal_weak`** (182 pockets) y **no sube el score**.
- `allosteric` exige PASSer y AlloPred `high` **y** consenso estructura-level
  (10 pockets); un solo método queda como `allosteric_candidate` (90 primarios).
- `ligand` es AlphaFill a nivel proteína.
- `evidence_tier`: A 211 · B 239 · C 10.297 · D 1.624.

El estado de la hipótesis metálica (test nulo de BioMetAll, AllMetal3D
descartado, LMetalSite pendiente) está en
[`POCKET_METAL_STATUS.md`](POCKET_METAL_STATUS.md).

---

_Última modificación: 2026-11-27._
