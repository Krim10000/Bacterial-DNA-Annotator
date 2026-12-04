# Detectar factores de transcripción sin anotación previa

> **Última modificación:** 2026-11-27
> **Pregunta:** si solo hay ADN, ¿cómo se detecta un TF y cómo se evita que la
> detección dependa de la anotación que queremos producir?
> **Respuesta corta:** se detecta **potencial de unión a ADN y arquitectura de
> TF**, no su función. La función (operador, signo, condición) necesita
> evidencia adicional. La superposición de capas es correcta; el error sería
> convertir una capa en una etiqueta única.

## 1. Qué puede decir la secuencia sola

| Señal | Qué aporta | Qué no aporta |
|---|---|---|
| ORF/CDS | existencia de una proteína | si es TF |
| Dominio HTH / zinc finger | potencial de unión a ADN | operador, signo, condición |
| Arquitectura de dominios | familia probable (LysR, TetR, CRP…) | diana |
| Homología estructural | pliegue de TF | especificidad |
| Ortología | familia y posible función | regulón real |
| Contexto (operón, vecindad) | candidato a regulador | prueba |
| Motivo en promotor | sitio candidato | qué TF lo ocupa |
| Bolsillo/efector | posible ligando | identidad del ligando |

La secuencia **no codifica** “soy represor de `lacZ` en presencia de lactosa”.
Codifica una proteína; la función se infiere combinando capas.

## 2. Por qué la anotación no puede ser el punto de partida

Si para detectar un TF se exige que ya esté anotado como TF, se cae en
circularidad:

```text
anotación → TF → regulón → validación contra la misma anotación
```

Hay que detectar **señales independientes** de la anotación textual:

- dominio proteico;
- estructura;
- ortología;
- contexto genómico;
- motivo de ADN;
- conservación.

La anotación existente se usa como **evidencia de contraste**, no como
requisito.

## 3. Capas de evidencia

### A. Dominio de unión a ADN

- HMMER/Pfam: `HTH`, `HTH_3`, `HTH_8`, `HTH_11`, `HTH_17`, `HTH_18`,
  `HTH_19`, `HTH_24`, `HTH_28`, `Sigma70_r2/r4`, `ZnF_*`, `bZIP`, etc.
- `DBD` (Wilson et al.) como panel curado de dominios de unión a ADN.
- InterProScan para integración de dominios.
- Regla: **un HTH no convierte una proteína en TF**; muchas proteínas tienen
  HTH y otra función.

### B. Arquitectura de familia

| Familia | Señal típica |
|---|---|
| LysR | LysR_substrate + HTH_1 |
| TetR | TetR_N + HTH_TetR |
| AraC | AraC_binding + HTH_AraC |
| CRP/FNR | CRP/FNR + HTH |
| LuxR | HTH_LuxR + receptor |
| MarR | MarR + HTH |
| GntR | UTRA + HTH |
| LacI | Peripla_BP_1 + HTH |
| Two-component | REC + HTH (response regulator) |
| Sigma | Sigma70_r2/r3/r4, Sigma54 |

La arquitectura es más informativa que un dominio aislado.

### C. Estructura

- Foldseek contra PDB/AlphaFold de TFs curados.
- Pliegue de unión a ADN (wHTH, HTH, β-sheet).
- AlphaFold/ESMFold para proteínas sin estructura.
- Límite: pliegue ≠ especificidad; un TF puede tener el mismo pliegue que un
  enzima.

### D. Ortología

- OrthoDB/eggNOG contra TFs curados de RegulonDB/PRODORIC/RegPrecise.
- Transferencia marcada como `orthology_transfer`, no como curado.
- Requiere genoma completo y proteoma; no depende de la anotación textual.

### E. Contexto

- Vecindad de genes diana.
- Operón y promotor.
- Presencia de sigma alternativo.
- Autoregulación (el TF está en su propio operón).
- Sistemas de dos componentes: `REC` + `HTH` + gen sensor vecino.
- Límite: el contexto prioriza, no prueba.

### F. Motivo de ADN

- Escanear promotores con PWMs de familias (RegulonDB/DBTBS/PRODORIC).
- Descubrimiento de motivos (MEME/FIMO) en regiones upstream de genes
  co-regulados.
- Límite: un motivo no dice qué TF lo ocupa; y un TF puede unir motivos
  degenerados.

### G. Efector/bolsillo

- P2Rank/fpocket/AlphaFill/BioMetAll.
- Un bolsillo de efector no identifica el ligando.
- Útil para priorizar, no para nombrar.

## 4. Arquitectura propuesta

```text
proteoma
  ├─ dominios HMMER/Pfam/DBD → familia candidata
  ├─ arquitectura de dominios → TF-like
  ├─ Foldseek vs TF templates
  ├─ ortología vs TFs curados
  ├─ contexto (operón, sigma, vecindad)
  └─ estructura/pocket (opcional)
        ↓
  evidencia por proteína (vector, no score único)
        ↓
  tf_candidate + tf_family + dna_binding_domain
        ↓
  cruce con promotores y regulón candidato
```

Salida por proteína:

```text
genome
protein_id
tf_candidate        yes | no | unknown
tf_family
dna_binding_domain
evidence_code       curated | domain+architecture | structure | orthology | context
source_id           SRC:...
confidence
missing_reason
```

## 5. Reglas de decisión

No usar un clasificador único. Reglas conservadoras:

```text
tf_candidate = yes
  si (HMM de dominio + arquitectura) y (ortología o estructura)
  o si (ortología curada) y (contexto)

tf_candidate = unknown
  si solo hay un dominio aislado, sin arquitectura ni contexto
```

Un `unknown` no es “no TF”; es “no hay evidencia suficiente”.

## 6. Benchmark

Gold:

- K-12: RegulonDB `RegulatorSet` / `NetworkRegulatorGene`.
- *B. subtilis*: DBTBS/PRODORIC.
- Negativos: enzimas, transportadores, ribosomales, estructurales.

Métricas:

```text
precision/recall de TF
precisión por familia
calibración
cobertura
falsos positivos por dominio HTH
```

Controles:

- Proteínas con HTH que no son TF.
- TFs sin HTH (algunos reguladores).
- TFs de linaje raro.
- Evaluación LOSO/LOCO.

## 7. Errores que hay que evitar

1. **HTH = TF**. Un HTH aislado no basta.
2. **Ortología = función**. La transferencia puede propagar errores.
3. **Motivo = TF**. El motivo es un sitio, no una identidad.
4. **Pocket = función**. Geometría no es catálisis ni unión.
5. **Anotación = verdad**. La anotación puede estar ausente o equivocada.
6. **Un score único**. Sin procedencia no se puede auditar.
7. **Entrenar con `unknown`**. Contamina el benchmark.

## 8. Cómo encaja con el proyecto

- `protein_class` ya distingue `sigma_regulator`, `other_regulator` y
  `unknown`; es un punto de partida, no la respuesta.
- `protein_evidence` ya reúne estructura, pLDDT, pocket, Foldseek y ligandos.
- `tf_sigma_edges` aporta la arista TF→sigma cuando el TF ya está identificado.
- `control_graph` cruza sigma, TF, operón y motivos.

La capa que falta es **`tf_candidates`**: detectar TF desde proteoma+contexto,
sin exigir que la anotación lo diga. Debe ser un módulo pequeño, con benchmark,
y alimentar al grafo de control.

## 9. Prueba positiva/negativa ya hecha

Se corrió sobre K-12 con:

- **228 positivos**: genes de RegulonDB `TFSet`.
- **228 negativos fáciles**: enzimas, transportadores y ribosomales sin
  producto de TF.
- **120 negativos difíciles**: integrasas, transposasas, recombinasas, ATPasas
  y otras proteínas con pliegue de unión a ADN que no son TF clásicos.

| Capa | precision | recall | F1 |
|---|---:|---:|---:|
| HMM de dominio DBD | 0,957 | 0,675 | 0,792 |
| DIAMOND vs Swiss-Prot TF | 1,000 | 0,671 | 0,803 |
| Unión HMM ∪ DIAMOND | **0,966** | **0,864** | **0,912** |

Detalle, falsos negativos y falsos positivos:
[`TF_DETECTION_BENCHMARK.md`](TF_DETECTION_BENCHMARK.md).

En la segunda especie, *B. subtilis* (60 positivos PRODORIC, 60 negativos,
20 difíciles), la unión da F1 **0,868** y recall **0,767**. Baja respecto a
K-12 porque el panel HMM está sesgado a *E. coli*. Detalle:
[`TF_DETECTION_BSU.md`](TF_DETECTION_BSU.md).

Arquitectura de dominios móviles: **7 → 1 falso positivo** sin perder
positivos. Foldseek se probó en un subconjunto con estructura
([`TF_FOLDSEEK_SUBSET.md`](TF_FOLDSEEK_SUBSET.md)); no cubre el benchmark
completo porque faltan estructuras.

Lectura:

- el HMM solo recupera dos tercios de los TF curados;
- la homología recupera otro tercio, pero no todo;
- la unión mejora el recall a 86 % con 7 falsos positivos difíciles;
- los 7 falsos positivos son HTH de transposasas/integrasas: confirman que el
  dominio solo no basta.

## 10. Módulo creado

La capa ya está en [`modules/tf_candidates/`](../modules/tf_candidates/README.md)
como módulo pequeño (`order=27`, `input_kind=genome`). Corre en ~35 s para el
proteoma de K-12 y produce:

```text
data/tf_candidates/<genoma>/tf_candidates.tsv
data/tf_candidates/<genoma>/tf_candidates_summary.json
```

En K-12: **197/228** positivos, **0/228** negativos fáciles y **1/120**
negativos difíciles marcados `yes` (los otros 6 quedan `unknown`).

## 11. Próximo entregable

```text
1. panel HMM de dominios/familias TF (Pfam + DBD) — **base hecha**
2. reglas de arquitectura por familia — **siguiente**
3. Foldseek contra templates TF
4. ortología contra TFs curados
5. tabla tf_candidates.tsv con evidencia por capa
6. benchmark K-12/B. subtilis — **primera versión hecha**
7. integración en control_graph
```

Sin ese paso, el grafo de control solo verá TFs que ya estaban anotados; con
él, puede proponer TFs nuevos y marcar su evidencia.
