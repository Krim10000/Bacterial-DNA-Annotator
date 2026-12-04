# Benchmark v3 — calibración de filtros estructurales

**Fecha:** 2026-11-26  
**Estado global:** `pilot` (cobertura 30+30; **no calibrado**)  
**Archivo de etiquetas:** [`data/benchmark/structural_filters/v3/labels.tsv`](../data/benchmark/structural_filters/v3/labels.tsv)  
**Alcance:** construir el conjunto curado; **no** se ejecutó ninguna calibración, umbral, P2Rank, Foldseek, EnzyMM ni uso de GPU.

---

## 1. Resumen ejecutivo

| Métrica | Valor |
|---|---:|
| Positivos (enzimas) | **30** |
| Negativos (no enzimas) | **30** |
| UniProt únicos | **60** (30 + 30, sin solapamiento) |
| Duplicados por UniProt | **0** |
| Rutas de estructura faltantes | **0/60** |
| Bins de longitud empatados | **6/6** |
| Estado | **pilot** |

**Respuesta corta a “¿alcanza para calibrar?”**

- **Sí, para un pilot de calibración estratificado por fuente y por bin**, usando los 30+30 y reportando por separado PDB vs AF2. Hay 25 positivos de alta confianza (`curated_enzyme`) y 30 negativos curados.
- **No, para una calibración experimental-only**: solo hay **13 positivos con estructura experimental PDB** y **0 negativos experimentales curados**. Faltan 17 positivos experimentales para llegar a 30.
- Si se aceptan modelos AF2 locales como “estructura local”, se alcanza 30+30, pero con los sesgos de fuente, pLDDT y longitud que se documentan abajo.

---

## 2. Esquema de `labels.tsv`

Columnas exactas:

| Columna | Descripción |
|---|---|
| `pdb` | Nombre del archivo PDB local (clave primaria). |
| `label` | `1` enzima; `0` no enzima. |
| `label_status` | `curated_enzyme`, `curated_enzyme_low_confidence` o `non_enzyme_curated`. |
| `uniprot` | Accesión UniProt (una por proteína). |
| `ec` | Número EC para positivos; vacío en negativos. |
| `length` | Longitud modelada (PDB: cadena más larga; AF2: longitud completa). |
| `length_bin` | `150-199`, `200-299`, `300-399`, `400-499`, `500-699`, `700-899`. |
| `source` | `PDB:<ruta>` o `AFDB:<ruta>` relativa a la raíz del repo. |
| `notes` | Evidencia, nombre, EC, revisión, pLDDT y salvedades. |

Convención de `label_status`:

- `curated_enzyme`: EC no vacío y UniProt revisado con EC, o PDB con EC RCSB y accesión viva. Es el subconjunto primario.
- `curated_enzyme_low_confidence`: EC RCSB/UniProt existe pero la accesión UniProt está retirada (**10BV, 10EM**) o no está revisada (**10AF, 10BY, 10EI**). Se incluye para cobertura, pero se recomienda excluirlo de la calibración primaria.
- `non_enzyme_curated`: UniProt revisado, sin EC, con función no enzimática explícita (sigma, TF/regulador, transportador, ribosomal o estructural).

---

## 3. Conteos y balance

### 3.1 Composición global

| Grupo | n | Fuente |
|---|---:|---|
| Positivos PDB experimentales | 13 | 12 auditados de v2 + `10FA` (nuevo) |
| Positivos AF2 locales | 17 | `data/metabolism/targets/afdb25k/` |
| **Total positivos** | **30** | |
| Negativos AF2 (allostery TFs) | 8 | `data/allostery/work/af/` |
| Negativos AF2 (afdb25k) | 22 | `data/metabolism/targets/afdb25k/` |
| **Total negativos** | **30** | |

Continuidad: se conservan los 12 positivos únicos y los 12 negativos del piloto v2; se añaden `10FA` + 17 positivos AF2 y 18 negativos AF2.

### 3.2 Balance por bin de longitud

| Bin | Positivos | Negativos | Mediana pos | Mediana neg |
|---|---:|---:|---:|---:|
| 150–199 | 5 | 5 | 165 | 180 |
| 200–299 | 5 | 5 | 266 | 259 |
| 300–399 | 5 | 5 | 353 | 341 |
| 400–499 | 5 | 5 | 449 | 449 |
| 500–699 | 6 | 6 | 626.5 | 533.5 |
| 700–899 | 4 | 4 | 790.5 | 773.5 |
| **Total** | **30** | **30** | | |

Los conteos por bin están **exactamente empatados**. Las medianas son cercanas salvo en `500–699`, donde los negativos son más cortos (533.5 vs 626.5). No usar longitud como feature sin controlar el bin.

### 3.3 Clases de negativos

| Clase | n |
|---|---:|
| TF / regulador | 8 |
| Transportador / canal / permeasa / receptor | 18 |
| Sigma | 2 |
| Ribosomal | 1 |
| Estructural | 1 |
| **Total** | **30** |

Las cinco clases pedidas están representadas. La clase ribosomal y la estructural tienen un solo representante cada una (ver §6).

### 3.4 Distribución de `label_status` en positivos

| Estado | n |
|---|---:|
| `curated_enzyme` | 25 |
| `curated_enzyme_low_confidence` | 5 |
| **Total** | **30** |

---

## 4. Criterio de positivos

Se aplicó, en este orden:

1. Enzima con EC no vacío.
2. Una sola proteína por accesión UniProt.
3. Estructura local existente y legible.
4. Exclusión explícita de mioglobinas, `10DT` y constructos sin dominio catalítico.
5. Para PDB: se conservó el constructo modelado, verificando que el dominio catalítico esté presente.
6. Para AF2: modelo full-length (`DBREF 1..L`) con EC verificado en UniProt; pLDDT medio ≥ 90 en los 17 seleccionados.

No se usó `data/labels/gene_evidence.tsv` como etiqueta: es evidencia GO secundaria y no sustituye una etiqueta curada.

### 4.1 Positivos PDB (13)

Los 12 positivos únicos del piloto v2 (procedentes de `labels_audited.tsv`) más `10FA`:

- Se mantienen `10BV` y `10EM` como `curated_enzyme_low_confidence` porque su accesión UniProt está retirada, aunque el PDB/RCSB sí tiene EC.
- Se marcan como low-confidence `10AF`, `10BY` y `10EI` porque su UniProt no está revisado; el EC existe en UniProt/PDB.
- `10BE` conserva EC preliminar `3.1.26.n2`; `10EQ` conserva EC parcial `3.4.21.-`.

### 4.2 Positivos AF2 (17)

Los 1.976 modelos de `afdb25k` son un conjunto **mixto** (no solo sigma/transportadores/ribosomales): contienen enzimas nombradas. Se cruzó cada accesión con el mapeo local Rhea→EC (`data/metabolism/tsv/rhea2ec.tsv` + `rhea2uniprot_sprot.tsv`) y se verificó el EC, la revisión y la longitud contra UniProt REST (solo metadatos; no se descargaron estructuras).

Cobertura: 338 accesiones de `afdb25k` tienen EC vía Rhea; se eligieron 17 con pLDDT ≥ 90, EC completo (o parcial justificado), una por UniProt y clases funcionales diversas.

### 4.3 Excluidos y reservas

| Candidato | Motivo |
|---|---|
| `101M`, `102M`–`109M` | Mioglobinas; no son enzimas clásicas. |
| `10DT` | FGR SH3-SH2-linker sin dominio kinasa. |
| `10FS`, `10FV`, `10GA` | FGR SH3-SH2; sin dominio kinasa. |
| `103L`, `104L`, `107L`, `108L`, `109L` | Misma proteína que `102L` (P00720). |
| `10BW` | Misma proteína que `10BY` (A0A3Q2IAQ2). |
| `10EO`, `10EP`, `10ER`–`10EU` | Misma proteína que `10EQ` (Q8VZF3). |
| `10EW` | GH33 sialidasa con EC RCSB 3.2.1.18, pero UniProt V8BL81 retirado y ya hay dos sialidasas; queda en reserva, no se contó. |
| ORFs ambiguos de v1 (`A0A089QKZ7`, `C0H3Q2`, …) | Sin función asignada; no son negativos curados. |

Ninguna proteína se reutiliza: 30 UniProt distintos en positivos.

---

## 5. Criterio de negativos

Se aplicó:

1. UniProt **reviewed** (Swiss-Prot).
2. EC vacío en UniProt.
3. Función no enzimática **explícita** en el nombre/descripción: factor sigma, regulador/represor transcripcional, transportador/permeasa/canal/receptor, proteína ribosomal o proteína estructural.
4. Estructura AF2 local.
5. Una por UniProt.
6. Asignación a un bin de longitud, con cuotas empatadas a los positivos.

Verificación: las 30 accesiones se consultaron en UniProt REST el 2026-11-26; las 30 devolvieron `Reviewed = reviewed` y `EC number` vacío. Además, **0/30** aparecen en el mapeo local Rhea→EC. No se usaron los ORFs ambiguos del benchmark v1.

---

## 6. Rutas faltantes y brechas de datos

**No falta ninguna ruta de estructura referenciada:** 60/60 `source` existen y abren. Las brechas son de *cobertura*, no de archivos:

| Brecha | Detalle |
|---|---|
| Positivos experimentales | Solo 13 PDB únicos utilizables. Para 30 experimentales faltan 17. El máximo experimental defendible es 13 (12 auditados + `10FA`). |
| Negativos experimentales | 0 PDB negativos curados. Los 40 `pdb/neg` y `pdb30/neg` de v1 son ORFs ambiguos, no negativos curados. |
| `data/registry/` | No existe en este checkout. |
| `data/annotations/` | No contiene PDBs (solo `.faa/.gbff/.gff`). |
| `data/structures/` | Existe pero tiene 0 PDBs. |
| `data/metabolism/essential/ACTIVE_SITES_*` | Son tablas de sitios activos, no rutas de estructura; 0 PDBs. |
| `data/metabolism/targets/structures/` | 17 PDBs en total; 11 AF2 en `structures/afdb/` (reserva), 6 en carpetas neurosnap/neuros_nap. No es un banco de enzimas con EC. |
| Clase ribosomal | Solo 1 negativo en bin (`uL6`, 180 aa). `uS8` (138), `uS14` (61), `uS17` (105) caen fuera de bins. |
| Clase estructural | Solo 1 negativo en bin (encapsulina, 282 aa). No hay flagelina/pilina/S-layer AF2 en los bins. |
| Sigma | Solo 2 (SigF 179, sigma-54 497) en `afdb25k`; no hay sigma-70 AF2 local en los bins. |
| Bin 700–899 | Solo 4 negativos no enzimáticos limpios; por eso el bin tiene 4+4 y no 5+5. |

---

## 7. Sesgos y limitaciones

1. **Confusión por fuente (el sesgo principal).** Los 13 positivos PDB son experimentales; los 30 negativos son AF2. Un clasificador puede aprender “PDB vs AF2” en lugar de “enzima vs no enzima”. La calibración primaria debe estratificar por fuente; el subconjunto source-matched es AF2-only (17 positivos AF2 vs 17 negativos AF2, ver §8).
2. **pLDDT.** Los 17 positivos AF2 tienen pLDDT 90.0–98.0 (media 94.8); los 30 negativos AF2 tienen 76.7–95.3 (media 89.9) y 11/30 están por debajo de 90. Un baseline que use solo pLDDT puede separar parcialmente. Reportar pLDDT-only AUROC como control; no usar pLDDT como feature sin declararlo.
3. **Longitud dentro del bin.** Los conteos por bin están empatados, pero en `500–699` los negativos son más cortos (mediana 533.5 vs 626.5). No usar longitud como feature sin controlar el bin.
4. **Clase × bin confundidos.** `300–399` es 4 TF + 1 transportador; `500–699` y `700–899` son 100% transportadores. La clase no está balanceada dentro de cada bin.
5. **AF2 sin ligando/cofactor.** Los positivos PDB suelen ser holo (GppNHp, saracatinib, sinefungin, Ca²⁺, ácido siálico); los AF2 son apo. Un filtro de bolsillo puede rendir distinto por esta razón.
6. **Selección de positivos AF2 por pLDDT alto.** Se eligieron modelos ≥90; no es una muestra aleatoria de enzimas. Esto refuerza el sesgo 2.
7. **Calidad de EC.** `10BE` tiene EC preliminar (`3.1.26.n2`), `10EQ` EC parcial (`3.4.21.-`), `10BV` EC parcial (`3.1.1.-`); `10BV`/`10EM` tienen UniProt retirado; `10AF`/`10BY`/`10EI` no están revisados. Los 25 `curated_enzyme` son el subconjunto recomendado (con salvedades de EC parcial/preliminar en `10BE`/`10EQ`).
8. **Organismo.** Los negativos son mayoritariamente bacterianos; los positivos AF2 incluyen enzimas eucariotas (plantas, hongos, metazoos) y los PDB incluyen humanas. No es un benchmark exclusivamente bacteriano.
9. **Multidominio.** Algunos positivos AF2 son enzimas multidominio/fusión (p. ej. PdeA, TGT, citrato sintasa). El filtro puede responder a dominios no catalíticos.
10. **Negativos con “uncharacterized”.** `YbbP` es “uncharacterized ABC transporter permease”: la clase es explícita, pero la función específica no. Es el único negativo con esa etiqueta.
11. **Redundancia funcional en positivos.** `10EI` y `10EM` son dos GH33 sialidasas (misma EC 3.2.1.18); `10BZ` y `10BY` son PTDSS1/2 (misma EC 2.7.8.29). Son proteínas distintas (UniProt único), pero reducen la diversidad funcional.

---

## 8. Criterio de calibración (no ejecutado)

Este archivo es el **conjunto de evaluación**, no un conjunto de entrenamiento. No se calibró nada.

### 8.1 Orden recomendado

1. **Primario:** 30 positivos vs 30 negativos, con métricas **por bin** y **por fuente**; AUROC y AP; IC bootstrap; sin ajustar umbral sobre el mismo conjunto.
2. **Alta confianza:** filtrar `label_status == curated_enzyme` → 25 positivos (8 PDB + 17 AF2) vs 30 negativos. Reportar aparte; para comparación pareada, submuestrear negativos a los bins `4/4/2/5/6/4` (suman 25).
3. **Source-matched AF2-only:** 17 positivos AF2 vs 17 negativos AF2, submuestreados por bin: `150–199`: 2, `200–299`: 3, `300–399`: 0, `400–499`: 4, `500–699`: 6, `700–899`: 2. Es el diseño menos confundido, pero **no cubre 300–399** y pierde los PDB.
4. **Experimental-only:** 13 positivos vs 0 negativos curados → **no calibrable**. Usar solo como sanity check externo, no como calibración.

### 8.2 Controles obligatorios

- Baseline pLDDT-only (usar la media del modelo) para cuantificar el atajo de calidad.
- Baseline longitud-only, para cuantificar el atajo de tamaño.
- Reportar métricas por bin; no pool sin ponderar.
- No usar el mismo conjunto para elegir umbral y reportar rendimiento.

### 8.3 Veredicto

| Objetivo | ¿Alcanza? |
|---|---|
| Pilot 30+30 con estratificación por fuente | **Sí** (estado `pilot`). |
| Benchmark definitivo con 30 enzimas experimentales | **No**: 13/30; faltan 17. |
| Benchmark source-matched AF2-only de 30+30 | **No**: solo 17 positivos AF2 en bins; faltan 13 y el bin 300–399 quedaría vacío. |
| Calibración experimental-only | **No**: 0 negativos experimentales curados. |

---

## Anexo A. Tablas de etiquetas

### Positivos con estructura experimental (PDB)

| PDB | UniProt | EC | Length | Bin | label_status |
|---|---|---|---:|---|---|
| 10AF.pdb | A0A0J9XUF2 | 5.2.1.8 | 179 | 150-199 | curated_enzyme_low_confidence |
| 102L.pdb | P00720 | 3.2.1.17 | 163 | 150-199 | curated_enzyme |
| 10DC.pdb | P01112 | 3.6.5.2 | 162 | 150-199 | curated_enzyme |
| 10DJ.pdb | P06241 | 2.7.10.2 | 277 | 200-299 | curated_enzyme |
| 10BV.pdb | A0A060IEI9 | 3.1.1.- | 248 | 200-299 | curated_enzyme_low_confidence |
| 10FA.pdb | P0A847 | 2.4.2.29 | 373 | 300-399 | curated_enzyme |
| 10EI.pdb | A0A4Y1WXT9 | 3.2.1.18 | 364 | 300-399 | curated_enzyme_low_confidence |
| 10EM.pdb | A0AA37NJA5 | 3.2.1.18 | 353 | 300-399 | curated_enzyme_low_confidence |
| 10BY.pdb | A0A3Q2IAQ2 | 2.7.8.29 | 349 | 300-399 | curated_enzyme_low_confidence |
| 10BZ.pdb | P48651 | 2.7.8.29 | 339 | 300-399 | curated_enzyme |
| 10AX.pdb | Q8NB12 | 2.1.1.354 | 449 | 400-499 | curated_enzyme |
| 10EQ.pdb | Q8VZF3 | 3.4.21.- | 806 | 700-899 | curated_enzyme |
| 10BE.pdb | Q9UKV8 | 3.1.26.n2 | 792 | 700-899 | curated_enzyme |

### Positivos con modelo AF2 local

| PDB | UniProt | EC | Length | Bin | Proteína |
|---|---|---|---:|---|---|
| A0A0H3KB98.pdb | A0A0H3KB98 | 3.5.1.88 | 181 | 150-199 | Peptide deformylase 1 (PDF) |
| A0A0H2XEA6.pdb | A0A0H2XEA6 | 1.14.14.18 | 165 | 150-199 | Heme oxygenase |
| A0A0H3JU78.pdb | A0A0H3JU78 | 5.1.1.24 | 273 | 200-299 | Histidine racemase |
| A0A0F7KYQ8.pdb | A0A0F7KYQ8 | 3.5.2.6 | 266 | 200-299 | Metallo-beta-lactamase VIM-1 |
| A0A0H3KB22.pdb | A0A0H3KB22 | 4.3.99.3 | 210 | 200-299 | 7-carboxy-7-deazaguanine synthase (QueE) |
| A0A0H2X5R2.pdb | A0A0H2X5R2 | 2.4.2.12 | 468 | 400-499 | Nicotinamide phosphoribosyltransferase (NAMPT) |
| A0A0H3AL67.pdb | A0A0H3AL67 | 4.3.2.2 | 456 | 400-499 | Adenylosuccinate lyase |
| A0A0S3QTD0.pdb | A0A0S3QTD0 | 2.3.3.16 | 442 | 400-499 | Citrate synthase |
| A0A1D8PEL1.pdb | A0A1D8PEL1 | 2.7.1.36 | 431 | 400-499 | Mevalonate kinase |
| A0A1H1XG33.pdb | A0A1H1XG33 | 3.2.1.216 | 676 | 500-699 | Kojibiose hydrolase |
| A0A0I9QGZ2.pdb | A0A0I9QGZ2 | 2.2.1.1 | 668 | 500-699 | Transketolase |
| A0A0H3GCG4.pdb | A0A0H3GCG4 | 3.1.4.59 | 657 | 500-699 | Cyclic-di-AMP phosphodiesterase PdeA |
| A0A089LCJ8.pdb | A0A089LCJ8 | 3.2.1.31 | 596 | 500-699 | Beta-glucuronidase |
| A0A0G4DBU7.pdb | A0A0G4DBU7 | 4.1.1.57 | 557 | 500-699 | L-methionine decarboxylase |
| A0A1E7MYN1.pdb | A0A1E7MYN1 | 1.14.19.49 | 555 | 500-699 | Tetracycline 7-halogenase |
| A0A031WDE4.pdb | A0A031WDE4 | 4.2.1.172 | 789 | 700-899 | Trans-4-hydroxy-L-proline dehydratase |
| A0A089LI24.pdb | A0A089LI24 | 2.4.1.389 | 768 | 700-899 | Solabiose phosphorylase |

### Negativos curados

| PDB | UniProt | Clase | Length | Bin | Fuente | Proteína |
|---|---|---|---:|---|---|---|
| BetI.pdb | P17446 | TF | 195 | 150-199 | allostery/af | HTH-type transcriptional regulator BetI |
| A0A086F3E3.pdb | A0A086F3E3 | transport | 192 | 150-199 | afdb25k | Potassium channel HX13_20290 |
| A0A0M9ADP1.pdb | A0A0M9ADP1 | ribosomal | 180 | 150-199 | afdb25k | 50S ribosomal protein uL6 |
| A0A0H3CCX2.pdb | A0A0H3CCX2 | sigma | 179 | 150-199 | afdb25k | ECF RNA polymerase sigma factor SigF |
| Zur.pdb | P0AC51 | TF | 171 | 150-199 | allostery/af | Zinc uptake regulation protein (Fur-family TF) |
| AlsR.pdb | P0ACS7 | TF | 296 | 200-299 | allostery/af | HTH-type transcriptional regulator RpiR (Als operon repressor) |
| A0A0F5HPP7.pdb | A0A0F5HPP7 | structural | 282 | 200-299 | afdb25k | Type 1 encapsulin shell protein |
| A0A140NFA3.pdb | A0A140NFA3 | transport | 259 | 200-299 | afdb25k | Phosphonate transport system permease PhnE |
| A0A1C4F9S9.pdb | A0A1C4F9S9 | transport | 259 | 200-299 | afdb25k | Formate channel BtFdhC |
| SrlR.pdb | P15082 | TF | 257 | 200-299 | allostery/af | Glucitol operon repressor SrlR |
| LacI.pdb | P03023 | TF | 360 | 300-399 | allostery/af | Lactose operon repressor LacI |
| GalR.pdb | P03024 | TF | 343 | 300-399 | allostery/af | HTH-type transcriptional regulator GalR |
| CytR.pdb | P0ACN7 | TF | 341 | 300-399 | allostery/af | HTH-type transcriptional repressor CytR |
| GntR.pdb | P0ACP5 | TF | 331 | 300-399 | allostery/af | HTH-type transcriptional regulator GntR |
| A0A0H2ZFV0.pdb | A0A0H2ZFV0 | transport | 303 | 300-399 | afdb25k | Di/tripeptide transport system permease DppC |
| A0A0H2ZGR9.pdb | A0A0H2ZGR9 | sigma | 497 | 400-499 | afdb25k | RNA polymerase sigma-54 factor |
| A0A0H2V254.pdb | A0A0H2V254 | transport | 493 | 400-499 | afdb25k | Outer membrane protein TolC (multidrug efflux channel) |
| A0A0C4VYV1.pdb | A0A0C4VYV1 | transport | 449 | 400-499 | afdb25k | MFS-type transporter 1 |
| A0A0H2VAP9.pdb | A0A0H2VAP9 | transport | 445 | 400-499 | afdb25k | D-serine transporter DsdX (permease) |
| A0A2A5K1W4.pdb | A0A2A5K1W4 | transport | 421 | 400-499 | afdb25k | Uracil permease (PlUP) |
| A0A2Z4HQ03.pdb | A0A2Z4HQ03 | transport | 696 | 500-699 | afdb25k | Probable transporter EfuK |
| A0A1L9WQV4.pdb | A0A1L9WQV4 | transport | 554 | 500-699 | afdb25k | Acurin A biosynthesis cluster MFS-type transporter |
| A0A0H2URD6.pdb | A0A0H2URD6 | transport | 538 | 500-699 | afdb25k | Fructooligosaccharide ABC transporter substrate-binding protein FusA |
| A0A0B5RUB0.pdb | A0A0B5RUB0 | transport | 529 | 500-699 | afdb25k | Trimethylamine transporter (TMA transporter) |
| A0A2R9TD79.pdb | A0A2R9TD79 | transport | 511 | 500-699 | afdb25k | Peptide transporter YePEPT |
| A0A0H2ZQB9.pdb | A0A0H2ZQB9 | transport | 506 | 500-699 | afdb25k | Ergothioneine transporter EgtUBC |
| A0A0H3KP92.pdb | A0A0H3KP92 | transport | 877 | 700-899 | afdb25k | Hopanoid transporter HpnN (RND) |
| P77504.pdb | P77504 | transport | 804 | 700-899 | afdb25k | Uncharacterized ABC transporter permease YbbP |
| A0A481WQK1.pdb | A0A481WQK1 | transport | 743 | 700-899 | afdb25k | ABC-type transporter ClaG |
| A0A0H2ZI93.pdb | A0A0H2ZI93 | transport | 708 | 700-899 | afdb25k | Metal-pseudopaline receptor CntO |

---

## Anexo B. Verificación reproducible

Comandos usados (desde la raíz del repo):

```bash
# 1) Conteos y duplicados
awk -F'\t' 'NR>1{c[$2]++} END{for(k in c) print k,c[k]}' \
  data/benchmark/structural_filters/v3/labels.tsv
awk -F'\t' 'NR>1{print $4}' data/benchmark/structural_filters/v3/labels.tsv \
  | sort | uniq -d

# 2) Rutas existentes (Python, para no romper campos vacíos)
python3 - <<'PY'
import csv, os
rows=list(csv.DictReader(open('data/benchmark/structural_filters/v3/labels.tsv'), delimiter='\t'))
missing=[r['pdb'] for r in rows if not os.path.isfile(r['source'].split(':',1)[1])]
print('rows', len(rows), 'missing', missing)
PY

# 3) Bins empatados
awk -F'\t' 'NR>1{c[$2" "$7]++} END{for(k in c) print k,c[k]}' \
  data/benchmark/structural_filters/v3/labels.tsv | sort
```

Resultados esperados:

- 60 filas de datos; `label=1`: 30; `label=0`: 30.
- 60 UniProt únicos; 0 duplicados por UniProt; 0 duplicados por `pdb`.
- 60/60 `source` existen.
- Bins: `5/5`, `5/5`, `5/5`, `5/5`, `6/6`, `4/4`.
- Positivos con EC vacío: 0; negativos con EC no vacío: 0.

No se modificaron código, tests, v1, v2 ni `labels30.tsv`. No se ejecutó P2Rank, Foldseek, EnzyMM, GPU ni descarga de estructuras. Las únicas consultas externas fueron metadatos UniProt/RCSB (texto pequeño) para verificar revisión, EC y longitud.

---

## Anexo C. Archivos entregados

| Archivo | Contenido |
|---|---|
| [`data/benchmark/structural_filters/v3/labels.tsv`](../data/benchmark/structural_filters/v3/labels.tsv) | 30 positivos + 30 negativos, esquema de 9 columnas. |
| [`docs/BENCHMARK_V3.md`](BENCHMARK_V3.md) | Este documento: conteos, balance, brechas, sesgos y criterio de calibración. |

**Estado final:** `pilot`. Cobertura nominal 30+30; calibración **no ejecutada**.

---

_Última modificación: 2026-11-26._
