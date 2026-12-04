# Pipeline de pockets metálicos v3 (diseño)

> **Fecha:** 2026-11-28
> **Base:** 2.187 estructuras, 12.371 pockets P2Rank, 1.326 pockets con
> LMetalSite, 386 catalíticos, 275 con alostería, 8 positivos MIB2.
> **Principio:** evidencia ordinal y trazable, no probabilidades inventadas.

## 1. Qué sabemos de cada capa

| Capa | Cobertura | Qué aporta | Límite |
|---|---|---|---|
| **P2Rank** | 12.371 pockets / 2.187 estructuras | detección geométrica | no dice función |
| **fpocket** | descriptores geométricos | druggability, volumen | no integrado en esta corrida |
| **EnzyMM / M-CSA** | 386 pockets | residuos catalíticos | no todo sitio catalítico es metálico |
| **PASSer + AlloPred** | 275 estructuras / 1.767 pockets | consenso alostérico | no dice metal |
| **LMetalSite** | 2.187 secuencias / 1.326 pockets | metal por secuencia (Zn, Ca, Mg, Mn) | sin Ni/Co/Fe/Cu; n de validación pequeño |
| **BioMetAll** | 72 accesiones / 423 pockets | metal geométrico | muy permisivo; **no es genome-wide** |
| **MIB2** | 8/18 positivos | 18 iones por homología | permisivo; **0 controles**; sin FP real |
| **AlphaFill** | 24 estructuras con metal | contexto de ion/ligando | metadato, sin coordenadas; no es verdad |
| **Metal curado** | 60 accesiones; **1 pocket posicional** | máxima evidencia | cobertura mínima; identidad posicional obligatoria |

### Lo que cambió con los datos actuales

1. **LMetalSite es la única capa metálica genome-wide**. Cubre las 2.187
   estructuras y 1.326 pockets. BioMetAll y MIB2 no cubren el genoma.
2. **MIB2 es un superset, no un discriminador**: cubre 57/58 pockets de los 8
   positivos, 100 % de LMetalSite y 58 % de BioMetAll, pero solo 21 % de sus
   residuos corresponden a iones que AlphaFill tiene. Sin controles, no se
   puede usar como evidencia positiva.
3. **LMetalSite es selectivo en los negativos estrictos**: 12/2.630 residuos
   (0,46 %), 3/9 estructuras con algún residuo, 2/9 con sitio en pocket; y 7/7
   en `P77539`. Es la señal más limpia, con n pequeño.
4. **El test de 57 no valida contra AlphaFill**: sus etiquetas no son un
   positivo/negativo limpio. No se usa para calibrar; solo como sanidad.

## 2. Principios de diseño

1. **Separar detección de anotación**: P2Rank/fpocket detectan; las capas
   funcionales y metálicas anotan.
2. **Puerta de identidad**: solo se unen residuos curados si la identidad es
   posicional (≥0,95 y cobertura ≥0,90). Si no, la accesión es contexto, no
   verdad.
3. **Una capa metálica de producción**: LMetalSite. Las demás son apoyo o
   validación.
4. **No sumar herramientas correlacionadas**: LMetalSite, BioMetAll y MIB2
   solapan; se usan reglas, no un score aditivo.
5. **Nada de probabilidades heurísticas**: niveles ordinales (`confirmed`,
   `strong`, `moderate`, `weak`, `none`) y prioridades P1–P5.
6. **Sin veto por ausencia**: que MIB2 o BioMetAll no predigan no elimina un
   candidato; que AlphaFill no tenga metal no lo convierte en negativo.
7. **Trazabilidad**: cada pocket guarda fuente, versión, umbral y motivo.

## 3. Arquitectura

```
2.187 estructuras (modelos ORF/AF)
        │
        ├─ identidad (positional / homology / none)
        │
        ▼
P2Rank: 12.371 pockets ──► (fpocket opcional)
        │
        ├─ EnzyMM / M-CSA ──► solape catalítico
        ├─ PASSer + AlloPred ──► consenso / candidato alostérico
        ├─ AlphaFill ──► tipo de ion/ligando (contexto)
        │
        ├─ LMetalSite (2.187) ──► residuos metálicos por pocket
        ├─ BioMetAll (subconjunto) ──► apoyo/validación
        ├─ MIB2 (8/18) ──► validación; no-boost
        └─ Metal curado posicional ──► confirmed
        │
        ▼
agregación por pocket ──► nivel de evidencia metálica
        │
        ▼
soporte funcional ──► prioridad P1–P5 ──► GUI / candidatos / validación
```

## 4. Reglas de evidencia metálica

### 4.1 Nivel por pocket

| Nivel | Regla |
|---|---|
| `confirmed` | metal curado con identidad posicional dentro del pocket |
| `strong` | LMetalSite: **≥2 residuos** y `max_prob ≥ 0,90` |
| `moderate` | LMetalSite: 1 residuo con `max_prob ≥ 0,90`, **o** ≥2 residuos con `0,70 ≤ max_prob < 0,90` |
| `weak` | LMetalSite por debajo de `moderate`; **o** solo BioMetAll/MIB2/AlphaFill |
| `none` | sin ninguna predicción |

Los umbrales son **provisionales**. Se calibran con:
- los 9 negativos estrictos (FP residuo-level);
- `P77539` (recall/precisión);
- los controles MIB2 cuando estén.

No se usa MIB2 para subir el nivel: como máximo, `weak` si es la única capa.

### 4.2 Soporte funcional

| Soporte | Regla |
|---|---|
| `catalytic_strong` | `catalytic_overlap ≥ 2` |
| `catalytic_weak` | `catalytic_overlap == 1` |
| `allosteric_consensus` | PASSer y AlloPred `high` **y** consenso estructura-level |
| `allosteric_candidate` | un solo método `high` |
| `ligand_context` | AlphaFill reporta metal (contexto, no prueba) |

## 5. Prioridad de candidatos

| Prioridad | Regla | Acción |
|---|---|---|
| **P1** | `confirmed` | revisión inmediata; es el único con metal curado |
| **P2** | `strong` + (`catalytic_strong` o `allosteric_consensus`) + tier A/B | lista corta experimental |
| **P3** | `strong` + (`catalytic_weak` o `allosteric_candidate`); o `strong` solo con `prob ≥ 0,95` y ≥3 residuos | segunda ronda |
| **P4** | `moderate` + soporte funcional; o `strong` solo | exploratoria |
| **P5** | `weak` (solo BioMetAll/MIB2/AlphaFill) o `metal_only` sin función | no priorizar sin otra evidencia |

Dentro de cada prioridad se ordena por:
1. `max_prob` (desc),
2. `n_residuos` (desc),
3. `catalytic_overlap` (desc),
4. consenso alostérico,
5. pLDDT / druggability.

**No** se combina en un score único ni se presenta como probabilidad.

## 6. Esquema de salida

`data/sigma/structures/pocket_multievidence_v3.tsv`:

```text
accession, tier, pocket_rank, pocket_type, plddt_mean,
n_pocket_residues, local_plddt_mean, pocket_score,
catalytic_overlap, catalytic_ecs, catalytic_templates,
passer_prior, allopred_prior, allosteric_consensus,
alpha_fill_metals, metal_curated, metal_curated_source,
lmetalsite_n_residues, lmetalsite_max_prob, lmetalsite_metals,
biometall_sites,
metal_evidence_level, functional_support, candidate_priority,
candidate_class, reasons, provenance
```

`candidate_class`:
- `metal_catalytic`
- `metal_allosteric`
- `metal_both`
- `metal_only`
- `metal_weak`
- `none`

Salidas derivadas:
- `metal_candidates_v3.tsv` (P1–P4, ordenado).
- `pocket_multievidence_v3_summary.json`.
- `docs/POCKET_CANDIDATES_V3.md` (top 30 + reglas).
- Validación: `metal_validation_v3.json` (strict 10 + MIB2 18).

## 7. Validación y calibración

### 7.1 Ahora

| Test | Uso | Estado |
|---|---|---|
| `P77539` + 9 negativos estrictos | recall/precisión LMetalSite; calibrar `strong` | hecho: 7/7, 87,5 %, 0,46 % FP |
| 57 AlphaFill | sanidad, no verdad | hecho: nulo; etiquetas débiles |
| MIB2 18 casos | FP/FN reales de MIB2 | **8/18; faltan 9 controles + Q9ZFU6** |
| Metal curado | solo posicional | 1 pocket; no expandir sin identidad |

### 7.2 Regla de decisión para MIB2

- **Hasta tener los 9 controles:** MIB2 = `no-veto` (si no predice, no se
  elimina; si predice, no sube prioridad).
- **Con controles:** si la especificidad estructura-level es ≥70 % y la
  sensibilidad ≥50 %, puede entrar como `weak`/apoyo; si no, se queda como
  validación.

### 7.3 Próximos pasos

1. Enviar los 9 controles MIB2 (8/día) y Q9ZFU6.
2. Implementar `134_pocket_metal_v3.py` con las reglas P1–P5.
3. Añadir a la GUI: `metal_evidence_level`, `candidate_priority`,
   `functional_support`, con tooltips que expliquen los límites.
4. Revisar los P1–P2 (1 + ~129) y elegir 10–20 para validación experimental.

## 8. Lo que NO haría

1. **No** usar MIB2 como score ni como filtro positivo mientras no haya
   controles.
2. **No** usar BioMetAll solo: en los 57 controles, 32/33 tenían sitio.
3. **No** tratar “sin metal en AlphaFill” como negativo: es ausencia de
   anotación, no prueba.
4. **No** sumar LMetalSite + BioMetAll + MIB2 como si fueran independientes.
5. **No** reportar una probabilidad compuesta a partir de pesos elegidos a mano.
6. **No** usar el test de 57 como validación de metal: sus etiquetas AlphaFill
   no son un positivo/negativo limpio.
7. **No** unir residuos curados de UniProt a modelos ORF si la identidad no es
   posicional.

## 9. Implementación propuesta

| Paso | Script | Salida |
|---|---|---|
| 1 | `134_pocket_metal_v3.py` | `pocket_multievidence_v3.tsv` |
| 2 | mismo | `metal_candidates_v3.tsv`, summary, doc |
| 3 | `tests/test_pocket_metal_v3.py` | reglas y bordes de umbral |
| 4 | `webapp/pockets_view.py` | columnas y filtros |
| 5 | `135_metal_validation_v3.py` | strict 10 + MIB2 18 |

El pipeline v2 se conserva; v3 es una capa nueva, no un reemplazo destructivo.

---

_Última modificación: 2026-11-28._


## 10. Estado de implementación (2026-11-28)

- `scripts/sigma/134_pocket_metal_v3.py` implementado y ejecutado.
- `pocket_multievidence_v3.tsv`: **12.371** pockets.
- Niveles: confirmed 1, strong 394, moderate 343, weak 770, none 10.863.
- Prioridades: P1 1, **P2 113**, P3 143, P4 196, P5 1.055.
- Clases: metal_catalytic 95, metal_both 85, metal_allosteric 7,
  metal_only 550, metal_weak 770.
- `metal_candidates_v3.tsv`: **453** candidatos P1–P4.
- GUI: columnas `metal_evidence_level`, `candidate_priority`,
  `candidate_class`, `functional_support`, `lmetalsite_n_residues`,
  `lmetalsite_metals`; filtros “Evidencia metálica” y “Prioridad metálica”.
- Tests: `tests/test_pocket_metal_v3.py` y ampliación de
  `tests/test_pockets_view.py`.
- MIB2: 9/18 (P9WKQ4, control, enviado); los controles siguen entrando en
  ventanas de 8/día. Hasta completarlos, MIB2 no cambia ninguna prioridad.

---

_Última modificación: 2026-11-28._


## 11. Módulo de coordinación + conservación (136)

- `scripts/sigma/136_coordination_conservation.py`.
- 113 P2 analizados: **A 6**, **B 106**, **C 1**.
- Capas: composición Cys/His/Asp/Glu/Met, motivos (CxxC, CxxxC, HxH,
  HExxH, DxDxDG), tipo de metal orientativo y conservación con DIAMOND
  contra `all_proteomes` (≥3 homólogos para A).
- Salida: `coordination_conservation.tsv`.
- No modifica prioridades v3; es una capa ortogonal de plausibilidad.

---

_Última modificación: 2026-11-28._


## 12. Extensión y contexto (2026-11-28)

- 136 extendido a **P1–P4**: 453 pockets, 369 proteínas, 196 genomas;
  **A 31**, B 408, C 14.
- 137 implementado: contexto genómico/funcional de los 453;
  **A 19**, B 16, C 418.
- Reutiliza `protein_context_evidence.tsv` y `protein_class`; no recalcula
  operones ni predictores.
- Salidas: `coordination_conservation_p1p4.tsv`,
  `candidate_context_p1p4.tsv`.

---

_Última modificación: 2026-11-28._


## 13. Matriz 138 y GUI (2026-11-28)

- 138 cruza 453 candidatos con 136, 137 y 139.
- Buckets: ready 7, review_risk 248, exclude_risk 45, exploratory 153.
- `decision` vacía: el usuario filtra; no hay shortlist automática.
- GUI: Herramientas → Mapa de metales; Especie activa → Estructura → Metales.
- 139: 401 filas, 401 con fuente, 0 BSL≥2 con cultivo directo.

---

_Última modificación: 2026-11-28._


## 14. Escaneo de sustratos 140 (piloto)

- `scripts/sigma/140_substrate_scan.py`.
- Piloto Q68XF0 p4: 2.052 proteínas, 609.530 ventanas de 9 aa.
- Ranking por compatibilidad fisicoquímica global; **no docking**.
- Top 50 proteínas con la mejor ventana; `substrate_scan_Q68XF0_p4.tsv`.
- Límite: sin Zn modelado, sin subsitios reales, sin peptidómica.

---

_Última modificación: 2026-11-28._


## 15. Embudo catalítico 141 (2026-11-29)

- Motor con adaptadores: `protease` implementado; esterasas/glicosidasas/
  oxidorreductasas/transferasas son stubs que declaran el dato faltante.
- M16 usa **HXXEH**; Q68XF0 lo tiene. PWM construido desde 214 sitios MEROPS
  (177 completos).
- Benchmark: `labels80` precision 0,737/recall 0,350; `labels_audited60`
  0,429/0,150; proteasa EC 3.4 n=1 → no calibrable.
- PWM M16 retrospectivo: AUC 0,786 (in-sample; no held-out).
- Sin etiquetas oficiales de sustrato; no se puede validar especificidad.
- Q68XF0 con PWM: 2.052 proteínas puntuadas → top 50. Sin PWM: 185 por HxxxH.

---

_Última modificación: 2026-11-28._
