# Benchmark v4 — calibración de filtros estructurales

**Fecha:** 2026-11-26  
**Estado global:** `curated_100x100` — **100 enzimas + 100 no enzimas curadas; NO calibrado**  
**Archivo de etiquetas:** [`data/benchmark/structural_filters/v4/labels.tsv`](../data/benchmark/structural_filters/v4/labels.tsv)  
**Alcance:** construir el conjunto curado y verificar rutas/unicidad. **No** se ejecutó calibración, umbrales, P2Rank, Foldseek, EnzyMM ni GPU. Solo consultas pequeñas de metadatos UniProt/RCSB.

---

## 1. Resumen ejecutivo

| Métrica | Valor |
|---|---:|
| Positivos (enzimas) | **100** |
| Negativos (no enzimas) | **100** |
| UniProt únicos | **200** (100 + 100, sin solapamiento) |
| PDB locales únicos | **200** |
| Rutas de estructura faltantes | **0/200** |
| Bins de longitud emparejados | **7/7** |
| Estado | **`curated_100x100`** |

**Respuesta corta a “¿alcanza para 100+100?”**

- **Sí, en conteo y en emparejamiento por bin:** hay 100 positivos revisados con EC y 100 negativos revisados sin EC, con el mismo número de filas en cada bin de longitud.
- **Sí, para una calibración estratificada por bin y por fuente**, con las salvedades de la §9: 96 % de los positivos y 100 % de los negativos son modelos AF2; solo hay **8 positivos experimentales PDB** y **0 negativos experimentales**.
- **No, para una calibración experimental-only** ni para calibrar de forma robusta cada clase de negativo: sigma (2), ribosomal (3) y estructural (4) son minoritarias; los bins 700–899 (6+6) y 900+ (8+8) son los más pequeños.
- **No se calibró nada:** este documento solo define el criterio con el que *podría* calibrarse.

---

## 2. Esquema de `labels.tsv`

Columnas exactas:

| Columna | Descripción |
|---|---|
| `pdb` | Nombre del archivo PDB local (clave primaria del benchmark). |
| `label` | `1` enzima; `0` no enzima. |
| `label_status` | `curated_enzyme` o `non_enzyme_curated`. |
| `uniprot` | Accesión UniProt; una sola fila por accesión. |
| `ec` | EC no vacío en positivos; vacío en negativos. |
| `length` | Longitud modelada: nº de CA de la cadena más larga (PDB/AF2 local) o longitud completa (AFDB). |
| `length_bin` | `150-199`, `200-299`, `300-399`, `400-499`, `500-699`, `700-899`, `900+`. |
| `source` | `PDB:<ruta>`, `AFDB:<ruta>` o `AF2LOCAL:<ruta>`, relativa a la raíz del repo. |
| `notes` | Nombre, EC, organismo, pLDDT, constructo y salvedades. `[v3]` marca continuidad con v3. |

Convención de `source`:

- `PDB:` estructura experimental.
- `AFDB:` modelo AlphaFold DB (cabecera `ALPHAFOLD MONOMER V2.0`), full-length verificado contra UniProt.
- `AF2LOCAL:` modelo AF2 local sin cabecera AFDB (banco `data/sigma/structures/pdb/`). La longitud modelada puede diferir de la longitud UniProt; se indica en `notes`.

Convención de `label_status`:

- `curated_enzyme`: UniProt **reviewed**, EC no vacío y estructura local. En 2 PDB el EC es parcial/preliminar (ver §5.3); se mantienen como `curated_enzyme` con salvedad explícita, igual que en v3.
- `non_enzyme_curated`: UniProt **reviewed**, EC vacío, función no enzimática explícita en nombre o keyword curada, estructura local.

No se usó `data/labels/gene_evidence.tsv` como etiqueta: es evidencia GO secundaria, no una etiqueta curada.

---

## 3. Conteos y balance global

### 3.1 Composición por fuente

| Fuente | Positivos | Negativos | Total |
|---|---:|---:|---:|
| PDB experimental | 8 | 0 | 8 |
| AFDB (afdb25k + allostery) | 92 | 97 | 189 |
| AF2LOCAL (sigma_structures) | 0 | 3 | 3 |
| **Total** | **100** | **100** | **200** |

- Positivos AFDB: 92 modelos de `data/metabolism/targets/afdb25k/` (full-length).
- Negativos AFDB: 89 de `afdb25k` + 8 de `data/allostery/work/af/` (full-length).
- Negativos AF2LOCAL: 3 proteínas fimbriales de `data/sigma/structures/pdb/` (YfcR, YqiH, ElfG).
- **No hay negativos experimentales PDB** en el repo.

### 3.2 Balance por bin de longitud

| Bin | Positivos | Negativos | Mediana pos | Mediana neg |
|---|---:|---:|---:|---:|
| 150–199 | 15 | 15 | 180 | 187 |
| 200–299 | 32 | 32 | 251.5 | 256.5 |
| 300–399 | 18 | 18 | 363 | 337.5 |
| 400–499 | 12 | 12 | 446 | 443 |
| 500–699 | 9 | 9 | 596 | 546 |
| 700–899 | 6 | 6 | 790.5 | 773.5 |
| 900+ | 8 | 8 | 1048 | 1044.5 |
| **Total** | **100** | **100** | | |

Los conteos están **exactamente empatados en los 7 bins**. Las medianas son cercanas salvo `300–399` (pos +25.5 aa) y `500–699` (pos +50 aa); no usar longitud como feature sin controlar el bin.

### 3.3 Clases de negativos

| Clase | n |
|---|---:|
| TF / regulador | 40 |
| Transportador / canal / permeasa / receptor / secreción | 51 |
| Estructural (encapsulina + fimbrial) | 4 |
| Ribosomal | 3 |
| Sigma | 2 |
| **Total** | **100** |

Las cinco clases pedidas están representadas. La distribución no es uniforme: transporter + TF = 91 %. En 700–899 y 900+ el 100 % son transportadores, porque a esas longitudes no aparecieron candidatos limpios de TF/ribosomal/estructural en los bancos locales.

### 3.4 Clase × bin

| Bin | TF | Transporter | Estructural | Ribosomal | Sigma |
|---|---:|---:|---:|---:|---:|
| 150–199 | 10 | 1 | 1 | 2 | 1 |
| 200–299 | 21 | 8 | 2 | 1 | 0 |
| 300–399 | 9 | 8 | 1 | 0 | 0 |
| 400–499 | 0 | 11 | 0 | 0 | 1 |
| 500–699 | 0 | 9 | 0 | 0 | 0 |
| 700–899 | 0 | 6 | 0 | 0 | 0 |
| 900+ | 0 | 8 | 0 | 0 | 0 |

La clase está **confundida con el bin**: los bins altos son 100 % transportadores y los bajos concentran TF.

### 3.5 Clases EC de los positivos

| Clase EC | n |
|---|---:|
| 1. Oxidorrectasas | 30 |
| 2. Transferasas | 19 |
| 3. Hidrolasas | 26 |
| 4. Liasas | 15 |
| 5. Isomerasas | 8 |
| 6. Ligasas | 1 |
| 7. Translocasas | 1 |
| **Total** | **100** |

Hay 10 pares de positivos que comparten el mismo EC (p. ej. `5.3.1.15`, `1.11.1.24`, `1.5.1.39`, `4.6.1.26`, `1.2.7.11`). Ningún EC aparece más de 2 veces. Las clases 6 y 7 quedan con 1 representante cada una.

### 3.6 Organismos y dispersión

| Grupo | Organismos únicos | Concentración máxima |
|---|---:|---|
| Positivos | **81** | *Homo sapiens* 5 (los 5 PDB humanos); resto ≤2 |
| Negativos | **66** | *E. coli* K-12 12; *B. subtilis* 6; *P. aeruginosa* 5 |

No hay un organismo mayoritario: el máximo es 12 % (E. coli K-12 en negativos) y 5 % (humanos en positivos). Los 12 negativos de E. coli K-12 incluyen 8 TF heredados de v3 (BetI, Zur, AlsR, SrlR, LacI, GalR, CytR, GntR), 1 transportador de v3 (YbbP) y 3 fimbriales nuevos.

### 3.7 pLDDT (solo modelos AF2)

| Grupo | n | mín | p25 | mediana | p75 | máx |
|---|---:|---:|---:|---:|---:|---:|
| Positivos AF2 | 92 | 85.1 | 94.8 | 96.25 | 96.8 | 98.3 |
| Negativos AF2 | 100 | 69.7 | 87.1 | 90.4 | 92.9 | 95.9 |

- Los 8 PDB no tienen pLDDT.
- 10/100 negativos están por debajo de 80 (la mayoría en bins altos o clases escasas: sigma-54, HPF, YCED, ElfG, EsnA, UpaG, etc.).
- **No usar pLDDT como feature** sin declararlo: separa parcialmente por sí solo. Reportar un baseline pLDDT-only como control.

---

## 4. Criterio de positivos

Se aplicó, en este orden:

1. Enzima con **EC no vacío**.
2. UniProt **reviewed** (Swiss-Prot); verificado por metadatos UniProt el 2026-11-26.
3. Estructura local existente y legible.
4. Una sola proteína por accesión UniProt.
5. Exclusión explícita de mioglobinas, `10DT` (FGR SH3-SH2 sin dominio kinasa) y constructos sin dominio catalítico.
6. Para PDB: se conservó el constructo modelado solo si el dominio catalítico está presente (auditoría v3).
7. Para AF2: modelo **full-length** (`length` = longitud UniProt) con EC verificado; pLDDT ≥ 80 (en la práctica ≥85.1).

No se usó `data/labels/gene_evidence.tsv` como etiqueta.

### 4.1 Positivos PDB experimentales (8)

| PDB | UniProt | EC | Longitud modelada | Nota |
|---|---|---|---:|---|
| `102L` | P00720 | 3.2.1.17 | 163 | T4 lisozima; cadena A 1–162; dominio catalítico completo. |
| `10AX` | Q8NB12 | 2.1.1.354 | 449 | SMYD1; constructo 7–469; SET domain; sinefungina. |
| `10BE` | Q9UKV8 | 3.1.26.n2 | 792 | AGO2; cadena A 22–859; PIWI domain; EC preliminar. |
| `10BZ` | P48651 | 2.7.8.29 | 339 | PTDSS1; constructo 41–410; dominio catalítico; Ca²⁺. |
| `10DC` | P01112 | 3.6.5.2 | 162 | HRas; constructo 1–166; mutante R68A fuera del sitio catalítico. |
| `10DJ` | P06241 | 2.7.10.2 | 277 | Fyn kinasa; dominio kinasa 263–537; saracatinib. |
| `10EQ` | Q8VZF3 | 3.4.21.- | 806 | Endopeptidasa cloroplástica; EC parcial; dominio catalítico. |
| `10FA` | P0A847 | 2.4.2.29 | 373 | TGT; constructo 2–375; cuatro cadenas; tags. |

Verificación RCSB (2026-11-26): UniProt coincide en los 8; EC de RCSB coincide en 6. `10EQ` y `10BE` no tienen EC en RCSB, pero sí EC parcial/preliminar en UniProt; se marcan en `notes`.

### 4.2 Positivos AF2 (92)

- 92 modelos de `data/metabolism/targets/afdb25k/`, todos full-length (longitud = UniProt) y con EC completo en UniProt.
- EC clases 1–7 representadas; 81 organismos distintos.
- No se usaron modelos AF2LOCAL (fragmentos/constructos) como positivos.

### 4.3 Reservas experimentales excluidas (5)

v3 incluía 5 positivos experimentales de baja confianza que **no** entran en los 100 primarios porque su UniProt no está revisado o está retirado:

| PDB | UniProt | Motivo |
|---|---|---|
| `10AF` | A0A0J9XUF2 | UniProt unreviewed; EC 5.2.1.8. |
| `10BV` | A0A060IEI9 | Accesión UniProt retirada; EC 3.1.1.-. |
| `10EI` | A0A4Y1WXT9 | UniProt unreviewed; EC 3.2.1.18. |
| `10EM` | A0AA37NJA5 | Accesión UniProt retirada; EC 3.2.1.18. |
| `10BY` | A0A3Q2IAQ2 | UniProt unreviewed; EC 2.7.8.29. |

Si se aceptaran, habría 105 positivos (13 PDB), pero se perdería la regla “reviewed” en 5 filas. Se dejan como reserva documentada, no como parte del conjunto primario.

---

## 5. Criterio de negativos

1. UniProt **reviewed** (Swiss-Prot).
2. **EC vacío** en UniProt.
3. Función no enzimática **explícita**: factor sigma, regulador/represor transcripcional, transportador/permeasa/canal/receptor, proteína ribosomal o proteína estructural/fimbrial.
4. Estructura local.
5. Una por UniProt.
6. Asignación al bin de longitud modelada, con cuotas empatadas a los positivos.
7. Se excluyeron nombres con actividad enzimática aparente (`hidrolasa`, `transferasa`, `oxidorreductasa`, `ATPasa`, etc.) y el caso `FtsE` (división celular, no transporte).

Verificación: las 200 accesiones se consultaron en UniProt REST (metadatos) el 2026-11-26. Los 100 negativos devolvieron `Reviewed = reviewed` y EC vacío; los 100 positivos devolvieron `reviewed` y EC no vacío. 8/100 negativos aparecen en `rhea2uniprot_sprot.tsv` (transportadores/receptores con reacciones Rhea), pero **ninguno tiene EC asignado en UniProt**; Rhea no se usó como etiqueta.

### 5.1 Composición de los negativos

- **TF/regulador (40):** 8 TFs de v3 (E. coli) + 32 HTH/response regulators de `afdb25k` y `allostery`.
- **Transportador (51):** canales, permeasas, simportadores, antiportadores, receptores TonB, ABC/MFS/RND y sistemas de secreción.
- **Estructural (4):** encapsulina (1) + fimbrial-like/chaperone (3).
- **Ribosomal (3):** uL6, HPF y YCED.
- **Sigma (2):** SigF y sigma-54.

### 5.2 Salvedades de los negativos

- Los 3 fimbriales son modelos **AF2LOCAL** del banco `sigma_structures`; su longitud modelada difiere de UniProt (167/170, 244/249, 380/356). Son las únicas filas **AF2** no full-length; los 8 PDB son constructos experimentales por diseño.
- Varios negativos se llaman “Uncharacterized …” pero la clase está explícita en el nombre: “Uncharacterized HTH-type transcriptional regulator”, “Uncharacterized ABC transporter permease”, “Uncharacterized MFS-type transporter”, etc. No se usaron ORFs ambiguos sin clase.
- `P31827` (YddB) y otros de bins altos dependen de la keyword curada `Transport`; se documentan en `notes`.
- `O59672` es una subunidad ATP-binding de ABC transporter; tiene ATP-binding pero EC vacío y función de transporte explícita.
- `A0A0H2XFP1` (EsaA) es factor accesorio del sistema de secreción tipo VII; se clasifica como transporte/secreción.

---

## 6. Solapamiento con v3

v3 tenía **30+30** en estado `pilot`. v4 conserva:

| Grupo | Retenidos de v3 | Nuevos | Total |
|---|---:|---:|---:|
| Positivos | 25 | 75 | 100 |
| Negativos | 30 | 70 | 100 |
| **Total** | **55** | **145** | **200** |

- **Positivos v3 retenidos:** 25/30. Se excluyen los 5 `curated_enzyme_low_confidence` listados en §4.3.
- **Negativos v3 retenidos:** 30/30.
- **Solapamiento por UniProt:** 25 positivos + 30 negativos = **55**.
- **Solapamiento por nombre de PDB:** 55.
- Los 55 rows retenidos llevan `[v3]` al final de `notes`.

**Implicación:** v3 **no es un test independiente** de v4 (55/60 filas de v3 están dentro). No calibrar en v4 y evaluar en v3, ni viceversa, sin separar por accesión.

---

## 7. Diversidad, sesgos y limitaciones

1. **Confusión por fuente (sesgo principal).** 92/100 positivos y 100/100 negativos son AF2; solo 8 positivos son PDB y no hay negativos PDB. Un clasificador puede aprender “PDB vs AF2” en lugar de “enzima vs no enzima”. La comparación primaria source-matched debe ser **AF2-only: 92 positivos vs 100 negativos**.
2. **Bins altos pequeños.** 700–899 tiene 6+6 y 900+ 8+8. Las métricas por bin tendrán intervalos de confianza anchos; no calibrar un umbral único por bin con n=6.
3. **Clase × bin confundida.** 700–899 y 900+ son 100 % transportadores; 400–499 no tiene TF; 150–199 concentra TF. No interpretar “clase” y “longitud” como efectos separados.
4. **Clases minoritarias.** Sigma 2, ribosomal 3, estructural 4. No alcanza para calibrar por clase; solo para reportar cobertura.
5. **Concentración de organismos.** E. coli K-12 = 12 % de los negativos (8 TFs de v3 + YbbP + 3 fimbriales). B. subtilis = 6 %. No es mayoritario, pero es un sesgo.
6. **Fimbriales E. coli.** Los 3 AF2LOCAL estructurales son fimbriales de E. coli K-12; la clase estructural está dominada por una familia y un organismo.
7. **pLDDT.** Positivos AF2 ≥85.1; negativos hasta 69.7. Un baseline pLDDT-only puede separar parcialmente. Reportarlo como control; no usarlo como feature sin declararlo.
8. **AF2 sin ligando/cofactor.** Los 8 PDB suelen ser holo (GppNHp, saracatinib, sinefungina, Ca²⁺, etc.); los AF2 son apo. Un filtro de bolsillo puede rendir distinto.
9. **Constructos PDB.** Las longitudes de PDB son las modeladas, no las de UniProt (p. ej. 10DJ 277/537). El dominio catalítico está presente, pero el constructo no es full-length.
10. **EC parcial/preliminar.** `10EQ` (3.4.21.-) y `10BE` (3.1.26.n2). Sensibilidad recomendada: excluirlos y recalcular con 98 positivos.
11. **Redundancia funcional.** 10 pares de positivos comparten EC; ningún EC >2. Hay 2 NDUFAF7 (2.1.1.320), 2 FMN reductasas (1.5.1.39), etc.
12. **AF2LOCAL no full-length.** Las 3 filas fimbriales tienen longitud modelada distinta de UniProt; los bins usan la longitud modelada. Sensibilidad: excluirlas y recalcular con 97 negativos.

---

## 8. Rutas faltantes y faltantes de cobertura

**Rutas:** 0/200 faltantes. Las 200 filas abren y su `length` coincide con el conteo de CA de la cadena más larga (verificado). Las 200 accesiones son únicas y no hay solapamiento positivo/negativo.

**Faltantes de cobertura (no de archivos):**

| Brecha | Detalle |
|---|---|
| Negativos experimentales | **0**. No hay PDBs negativos curados en el repo. Para un benchmark experimental-only faltan 100. |
| Positivos experimentales | Solo **8** revisados (13 si se aceptan los 5 low-confidence). Para 100 experimentales faltan 92. |
| Bins 700–899 / 900+ | 6+6 y 8+8. No se encontraron más no enzimas explícitos en esos bins en los bancos locales. |
| Sigma | Solo 2 (SigF 179, sigma-54 497). El banco `sigma_structures` no contiene factores sigma; contiene proteínas diversas. |
| Ribosomal | Solo 3 en bins (uL6 180, HPF 187, YCED 293). uS8/uS14/uS17 caen <150. |
| Estructural | Solo 4 (encapsulina 282 + 3 fimbriales). No hay S-layer/flagelina/pilina en los bins. |
| Full-length | Los 189 AFDB son full-length (longitud = UniProt); los 8 PDB son constructos con dominio catalítico; los 3 AF2LOCAL no son full-length. |

**Conclusión:** se alcanza el objetivo **100+100** con bins empatados, pero no se alcanza un benchmark experimental-only ni una calibración robusta por clase. El máximo defendible *experimental* sigue siendo 8 positivos + 0 negativos; el máximo defendible *mixto* es 100+100.

---

## 9. Criterio de calibración (no ejecutado)

Este conjunto **no está calibrado**. Si se usa para calibrar, se recomienda:

1. **Congelar** `labels.tsv` y no ajustar umbrales con las mismas filas que se reportan.
2. **Estratificar por bin** (7 bins) y reportar positivos/negativos, AUROC/AUPRC y IC bootstrap por bin. No agregar un único umbral global sin mostrar los bins altos.
3. **Comparación primaria source-matched:** AF2-only 92 positivos vs 100 negativos (excluir los 8 PDB). Reportar también el conjunto completo 100+100.
4. **Sensibilidades obligatorias:**
   - excluir los 2 positivos con EC parcial/preliminar (`10EQ`, `10BE`) → 98+100;
   - excluir los 3 negativos AF2LOCAL → 100+97;
   - excluir ambos → 98+97.
5. **Baseline pLDDT-only** como control negativo de diseño; si un filtro no supera claramente a pLDDT, no es evidencia de señal estructural.
6. **Reportar por clase de negativo** (TF, transporter, ribosomal, structural, sigma) aunque sea descriptivo; no calibrar umbrales por clase con n=2–4.
7. **No usar v3 como test independiente**: 55/60 filas de v3 están en v4. Para validación externa hace falta un holdout por accesión/organismo o un conjunto experimental nuevo.
8. **Documentar la fuente** en cada métrica: PDB vs AFDB vs AF2LOCAL. Un AUROC agregado sin estratificar por fuente no es interpretable.

---

## 10. Verificación realizada

- Inventario local: 6.131 PDBs escaneados; 4.423 accesiones únicas consultadas en UniProt REST (metadatos, por lotes; sin descargar estructuras).
- 200/200 `source` existen; 200/200 `length` coinciden con el conteo de CA de la cadena más larga.
- 200/200 `pdb` únicos; 200/200 `uniprot` únicos; 0 solapamiento positivo/negativo.
- 7/7 bins con conteos pos = neg.
- 100/100 positivos con EC no vacío; 100/100 negativos con EC vacío; 200/200 `reviewed`.
- 8/8 PDB positivos verificados contra RCSB (UniProt y EC cuando existe).
- Sin myoglobinas (`P02185`), sin `10DT` (`P09769`), sin los 5 low-confidence en el conjunto primario.
- Sin cambios en código, tests, v1/v2/v3 ni `labels30.tsv`.

---

## 11. Archivos

- [`data/benchmark/structural_filters/v4/labels.tsv`](../data/benchmark/structural_filters/v4/labels.tsv) — 200 filas, esquema de §2.
- [`docs/BENCHMARK_V4.md`](BENCHMARK_V4.md) — este documento.

**Estado:** `curated_100x100`; **no calibrado**.

---

_Última modificación: 2026-11-26._
