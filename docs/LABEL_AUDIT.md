# Auditoria de etiquetas del benchmark 30+30

Fecha: 2026-11-26. Alcance: `labels30.tsv`, `pdb30/pos`, `pdb30/neg`, `filters30.tsv`, `metrics30.tsv`.
Sin GPU, sin ejecutar filtros, sin ejecutar P2Rank, sin modificar `labels30.tsv` ni codigo/tests.

Salida de esta auditoria: `data/benchmark/structural_filters/labels_audited.tsv` (60 filas).

## 1. Veredicto

**El 30+30 no es una calibracion y no puede presentarse como tal.** La auditoria encuentra tres problemas
independientes, cada uno suficiente para invalidar el numero:

1. **Positivos redundantes y en parte no enzimaticos.** 30 estructuras corresponden a solo **14 proteinas
   UniProt** distintas. 9 son **mioglobinas** (misma proteina, P02185, mutantes) y 6 son **T4 lisozima**
   (P00720). La mioglobina no tiene EC curado: es una globina de transporte de O2. Quitando 9 mioglobinas
   (+1 constructo sin dominio catalitico, `10DT`), quedan **20 positivos utilizables (12 proteinas)**.
2. **Los negativos no son sigma factors.** Los 30 son **ORFs pequenos (32-61 aa)** de genomas bacterianos,
   nombrados con el acceso UniProt de su mejor homologo. 29/30 son "Uncharacterized protein"; ninguno tiene
   EC; ninguno es un factor sigma (los sigma tienen ~190-700 aa). Ademas, ninguna secuencia de modelo es
   identica a la entrada UniProt del nombre: 3 casi identicas, 23 homologas (54-89%), 1 lejana (39%) y
   3 fragmentos de proteinas de 412-591 aa.
3. **Sesgo de tamano puro.** Positivos: 153-807 aa por cadena (mediana 246). Negativos: 32-61 aa (mediana 50,
   0/30 cadenas >100 aa). P2Rank da 0 bolsillos en 26/30 negativos y >=1 en 29/30 positivos. La separacion
   que mide `f3_pocket` es, en gran parte, "proteina grande vs peptido", no "enzima vs no enzima".

Consecuencia practica: las metricas de `metrics30.tsv` **no deben citarse** como calibracion de F1/F2/F3
(F3 "precision 0,879") sin la advertencia explicita de que los negativos son peptidos de 50 aa y que 9 de
los 30 positivos no son enzimas.

## 2. Que se hizo (y que no)

- Se leyeron `HEADER`, `TITLE`, `COMPND`, `DBREF`, `SEQRES` y `ATOM` de los 60 PDB locales.
- Se consulto la **RCSB Data API** (`/rest/v1/core/entry/<ID>` y `/rest/v1/core/polymer_entity/<ID>/<n>`)
  para titulo, EC y rango declarado por cadena de los 30 positivos.
- Se consulto la **UniProt REST API** para nombre, EC, keywords y secuencia de las 35 proteinas implicadas.
- Se comparo la secuencia extraida de cada PDB con su entrada UniProt (alineamiento global simple) y se
  contaron residuos/cadenas por estructura.
- Se reutilizaron `filters30.tsv` y `p2rank_scores.tsv` **solo para analisis de sensibilidad** (no se
  ejecutaron filtros; los booleanos ya existian).
- **No** se descargaron estructuras, **no** se ejecuto P2Rank, **no** se modifico `labels30.tsv`, codigo ni tests.

## 3. Reglas de decision

`label_status` (por fila):

| status | criterio aplicado |
|---|---|
| `curated_enzyme` | la entrada PDB/UniProt tiene EC curado (completo o parcial 3.1.1.-/3.4.21.-/3.1.26.n2) y el constructo contiene el dominio catalitico de la cadena anotada |
| `construct_mismatch` | la proteina es enzima, pero el constructo no contiene el dominio catalitico |
| `experimental_enzyme` | solo con evidencia experimental explicita de actividad en la entrada (no se encontro ninguna) |
| `ambiguous` | la evidencia no permite sostener ni rechazar la etiqueta original (anotacion ausente, EC solo de subclase, constructo/modelo no identificable) |
| `non_enzyme_curated` | anotacion curada de funcion no enzimatica (sigma, regulador, transportador, ribosomal, estructural) |

`recommended_label` (uso propuesto, separado de la calidad de la evidencia): `1` positivo, `0` negativo,
`-1` excluir del benchmark. Un negativo `ambiguous` puede llevar `0` si, pese a la anotacion pobre, es
utilizable como negativo debil (aqui: peptidos sin anotacion catalitica).

## 4. Conteos

| original_label | label_status | n |
|---|---|---:|
| 1 | curated_enzyme | 20 |
| 1 | construct_mismatch | 1 |
| 1 | ambiguous | 9 |
| 0 | non_enzyme_curated | 0 |
| 0 | ambiguous | 30 |
| — | experimental_enzyme | 0 |
| **total** | | **60** |

`recommended_label`: **20** con `1`, **30** con `0`, **10** con `-1`.

## 5. Positivos (30)

| PDB | label_status | EC | constructo | proteina | bolsillos P2Rank |
|---|---|---|---|---|---:|
| `101M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (F46V) | 1 |
| `102L.pdb` | curated_enzyme | 3.2.1.17 | A 1-162 | T4 lisozima | 3 |
| `102M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (H64A) | 1 |
| `103L.pdb` | curated_enzyme | 3.2.1.17 | A 1-162 | T4 lisozima | 3 |
| `103M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (H64A) | 3 |
| `104L.pdb` | curated_enzyme | 3.2.1.17 | A+B 1-162 | T4 lisozima | 8 |
| `104M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 | 2 |
| `105M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 | 2 |
| `106M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (V68F) | 3 |
| `107L.pdb` | curated_enzyme | 3.2.1.17 | A 1-162 | T4 lisozima | 3 |
| `107M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (V68F) | 2 |
| `108L.pdb` | curated_enzyme | 3.2.1.17 | A 1-162 | T4 lisozima | 2 |
| `108M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (V68F) | 2 |
| `109L.pdb` | curated_enzyme | 3.2.1.17 | A 1-162 | T4 lisozima | 3 |
| `109M.pdb` | **ambiguous** | — | A 1-153 | Globina O2 (D122N) | 2 |
| `10AF.pdb` | curated_enzyme | 5.2.1.8 | A 1-171 | Ciclofilina B (PPIasa) | 2 |
| `10AX.pdb` | curated_enzyme | 2.1.1.354 | A 7-469 | SMYD1 (metiltransferasa) | 6 |
| `10BE.pdb` | curated_enzyme | 3.1.26.n2 | A 22-859 | Argonaute-2 (PIWI) | 12 |
| `10BV.pdb` | curated_enzyme | 3.1.1.- | A-F 1-246 | Esterasa de acido clorogenico | 36 |
| `10BW.pdb` | curated_enzyme | 2.7.8.29 | A/C 67-432 | PTDSS2 | 20 |
| `10BY.pdb` | curated_enzyme | 2.7.8.29 | A/C 67-508 | PTDSS2 | 26 |
| `10BZ.pdb` | curated_enzyme | 2.7.8.29 | A/B 41-410 | PTDSS1 | 27 |
| `10DC.pdb` | curated_enzyme | 3.6.5.2 | A 1-166 | HRas GTPasa | 2 |
| `10DJ.pdb` | curated_enzyme | 2.7.10.2 | A/B 263-537 | Fyn (dominio kinasa) | 5 |
| `10DT.pdb` | **construct_mismatch** | 2.7.10.2 | A 83-259 | Fgr SH3-SH2 (sin kinasa) | 0 |
| `10EI.pdb` | curated_enzyme | 3.2.1.18 | A 24-385 | Sialidasa GH33 | 3 |
| `10EM.pdb` | curated_enzyme | 3.2.1.18 | A 24-375 | Sialidasa GH33 | 4 |
| `10EO.pdb` | curated_enzyme | 3.4.21.- | A/B 108-915 | Glutamil endopeptidasa (S781R) | 34 |
| `10EP.pdb` | curated_enzyme | 3.4.21.- | A/B 108-915 | Glutamil endopeptidasa (S781R) | 40 |
| `10EQ.pdb` | curated_enzyme | 3.4.21.- | A/B 110-915 | Glutamil endopeptidasa (WT) | 36 |

Notas:

- Los 6 T4 lisozimas son la misma proteina (P00720), mutantes de helicas; los 9 mioglobinas son la misma
  proteina (P02185), mutantes del bolsillo hemo. **15 de 30 "positivos" son 2 proteinas.**
- `10EO`/`10EP` son el mutante S781R (probable Ser catalitica) y `10EQ` el WT de la misma proteina
  (Q8VZF3): 3 estructuras, 1 proteina.
- `10BW` y `10BY` son la misma proteina (PTDSS2) con y sin ligando.
- Positivos por cadena: 153-807 aa, mediana 246. Ninguno es un peptido.

### 5.1 Caso conocido: `101M` (y las otras 8 mioglobinas)

- `HEADER OXYGEN TRANSPORT`; `TITLE ... MYOGLOBIN`; UniProt **P02185 Myoglobin**, **sin numero EC**
  (solo el keyword `Oxidoreductase`).
- La RCSB Data API devuelve un linaje EC **incompleto** para la entidad: `1.11.1` (Peroxidases) y `1.7`;
  no hay cuarto nivel (`pdbx_ec = null`). Es decir, el "RCSB EC" que usa `labels30.tsv` es un EC de
  subclase derivado de la actividad **pseudo-peroxidasa** de la mioglobina, no la funcion curada.
- La funcion curada es almacenamiento/transporte de O2 en musculo; el "sitio" es el bolsillo hemo, no un
  centro catalitico.
- **Decision: `ambiguous`, `recommended_label = -1`.** No es `construct_mismatch` porque el constructo esta
  completo (1-153): el problema es la anotacion enzimatica, no el constructo. Las otras 8 (`102M`, `103M`,
  `104M`, `105M`, `106M`, `107M`, `108M`, `109M`) son la misma situacion.
- Efecto medido: las 9 mioglobinas tienen los scores P2Rank **mas altos del set** (37-61; el maximo global
  es 60,95 en `105M`), compatible con un bolsillo grande como el hemo. Como positivos inflan el recall de F3;
  como negativos duros (bolsillo hemo) hunden su precision (ver seccion 8).

### 5.2 Caso conocido: `10DT`

- Fgr es tirosina-kinasa (EC 2.7.10.2, P09769), pero `DBREF 10DT A 84 259` y el titulo lo dicen:
  "Fgr SH3-SH2-Linker Domains". El dominio kinasa (~270-520) **no esta en el constructo**.
- **Decision: `construct_mismatch`, `recommended_label = -1`.** Confirmado. P2Rank da 0 bolsillos, por lo
  que F3 lo cuenta como FN: es un FN **correcto** del filtro, no un fallo.

### 5.3 Otros positivos que conviene mirar

- `10BE` (AGO2): EC `3.1.26.n2` **preliminar** (UniProt) y funcion principal RNA-binding; dominio PIWI
  completo. Se mantiene `curated_enzyme` como caso limite, pero el EC no es definitivo.
- `10BV` (esterasa) y `10EM` (sialidasa): UniProt no les asigna EC; el EC viene de RCSB y es parcial
  (`3.1.1.-`) o de la entrada (`3.2.1.18`). Se aceptan por plegamiento hidrolasa + dominio completo.
- `10EO`/`10EP`: mutante S781R (probablemente cataliticamente inactivo). El **dominio** esta: valido como
  positivo estructural, **no** como evidencia de actividad.
- `10BZ` (41-410 de 473), `10BW` (67-432 de 498): constructos recortados en los extremos; se asume dominio
  catalitico presente por el titulo y el ligando (Ca2+), no verificado contra Pfam/InterPro.
- `10DC` (R68A) y `10AF` (K5H/S166A): mutaciones fuera del sitio catalitico canonico.

## 6. Negativos (30): el hallazgo grande

`labels30.tsv` declara `label_source = "sigma factor curated"` para los 30. **Ninguno es un factor sigma.**

Evidencia:

1. **Nombres UniProt**: 29/30 son `Uncharacterized protein` / `Uncharacterized membrane protein` /
   `Uncharacterized lipoprotein` / `Short DUF1127 protein`; 1 es `Putative uncharacterized protein YbfI`
   (keywords `DNA-binding`, `Transcription`). Ningun nombre ni keyword dice "sigma factor".
2. **Sin EC**: 0/30 tienen numero EC en UniProt (consultado via REST).
3. **Tamano**: 32-61 aa por cadena (mediana 50). Un factor sigma tiene ~190-700 aa. Es imposible que estos
   modelos sean sigma factors completos.
4. **Procedencia**: las secuencias de los modelos coinciden exactamente con ORFs de
   `AUTO_20MIN_SETS/AUTO_20MIN/set_001.tsv` (26/30 verificados), es decir, son **peptidos pequenos de
   genomas anotados por el propio pipeline** (pyrodigal + mejor hit UniProt), no entradas curadas.
5. **La secuencia no es identica a la entrada del nombre**: 3/30 son casi identicas (>=92%), 23/30 son
   homologas (54-89%), 1/30 es lejana (39%) y 3/30 son **fragmentos** (6-11%) de proteinas de 412-591 aa.
   El nombre del archivo es el **mejor homologo**, no la proteina modelada (identidad global mediana 61%).

Por eso: **0 `non_enzyme_curated`, 30 `ambiguous`**. Se recomienda `recommended_label = 0` solo como
**negativo debil** (peptido sin anotacion catalitica), nunca como "no enzima curado".

| PDB | entrada UniProt del nombre | largo UniProt | largo modelo | identidad | bolsillos |
|---|---|---:|---:|---:|---:|
| `A0A089QKZ7.pdb` | Uncharacterized protein Rv1155A | 62 | 55 | 65% | 0 |
| `C0H3Q2.pdb` | Uncharacterized protein YtzL | 52 | 53 | 61% | 1 |
| `C0H3R0.pdb` | Uncharacterized protein YuzL | 48 | 49 | 74% | 0 |
| `C0H3V0.pdb` | Uncharacterized membrane protein YczM | 29 | 33 | 70% | 0 |
| `C0H432.pdb` | Uncharacterized protein YoyE | 41 | 52 | 63% | 0 |
| `C0H443.pdb` | Uncharacterized protein YpzF | 48 | 50 | 59% | 0 |
| `C0H445.pdb` | Uncharacterized protein YpzH | 64 | 61 | 60% | 0 |
| `C0H446.pdb` | Uncharacterized protein YpzI | 45 | 44 | 57% | 0 |
| `C0H452.pdb` | Uncharacterized protein YqzL | 47 | 47 | 60% | 0 |
| `C0H453.pdb` | Uncharacterized membrane protein YqzM | 44 | 44 | 70% | 0 |
| `C1P602.pdb` | Uncharacterized membrane protein YoaK | 32 | 32 | 94% | 0 |
| `C1P614.pdb` | Uncharacterized protein YqfG | 41 | 41 | 60% | 0 |
| `C1P620.pdb` | Uncharacterized protein YshB | 36 | 36 | 92% | 0 |
| `O07606.pdb` | Uncharacterized protein YhfH | 46 | 45 | 60% | 0 |
| `O32110.pdb` | Uncharacterized protein YuiA | 47 | 45 | 56% | 0 |
| `O83244.pdb` | Uncharacterized protein TP_0214 | 65 | 58 | 55% | 0 |
| `P0DY13.pdb` | Short DUF1127 protein 3 | 48 | 48 | 94% | 0 |
| `P21361.pdb` | Uncharacterized protein YciG | 59 | 61 | 85% | 0 |
| `P33276.pdb` | Uncharacterized lipoprotein MYCGA2980 | 584 | 35 | 6% | 0 |
| `P37481.pdb` | Uncharacterized protein YycC | 46 | 50 | 62% | 0 |
| `P39901.pdb` | Putative uncharacterized protein YbfI (DNA-binding) | 65 | 37 | 39% | 0 |
| `P42625.pdb` | Uncharacterized protein YhaL | 54 | 53 | 68% | 0 |
| `P45807.pdb` | Uncharacterized protein YbaM | 53 | 55 | 54% | 0 |
| `P47286.pdb` | Uncharacterized lipoprotein MG040 | 591 | 50 | 8% | 1 |
| `P54500.pdb` | Uncharacterized protein YqgW | 57 | 58 | 58% | 1 |
| `P64621.pdb` | Uncharacterized protein YhdU | 59 | 54 | 77% | 0 |
| `P64629.pdb` | Uncharacterized protein YhfL | 55 | 57 | 67% | 0 |
| `P64656.pdb` | Uncharacterized protein jhp_0123 | 44 | 44 | 89% | 0 |
| `P64756.pdb` | Uncharacterized membrane protein ArfB | 50 | 50 | 57% | 0 |
| `P75241.pdb` | Uncharacterized protein MG360 homolog | 412 | 57 | 11% | 1 |

## 7. Casos dudosos (resumen)

| caso | decision | justificacion |
|---|---|---|
| `101M` + 8 mioglobinas | `ambiguous` / -1 | globina de transporte; UniProt sin EC; EC RCSB solo de subclase 1.11.1/1.7 |
| `10DT` | `construct_mismatch` / -1 | SH3-SH2-linker; falta el dominio kinasa |
| `10BE` (AGO2) | `curated_enzyme` | dominio PIWI completo, EC preliminar 3.1.26.n2; caso limite |
| `10BV`, `10EM` | `curated_enzyme` | EC parcial (3.1.1.-) o solo RCSB; plegamiento hidrolasa completo |
| `10EO`, `10EP` | `curated_enzyme` | mutante S781R, dominio presente, actividad probablemente abolida |
| `10BZ`, `10BW` | `curated_enzyme` | constructos recortados en extremos; dominio catalitico asumido, no verificado en Pfam |
| `P33276`, `P47286`, `P75241` | `ambiguous` / 0 | modelos truncados (6-11% identidad); no representan la proteina |
| `P39901` | `ambiguous` / 0 | posible regulador (DNA-binding), pero el modelo es un ORF de 37 aa al 39%: no se transfiere |

## 8. Cuantos quedan utilizables

| uso | positivos | negativos | comentario |
|---|---:|---:|---|
| Estricto (solo anotacion curada) | 20 | 0 | no hay calibracion posible |
| Piloto (positivos curados + negativos debiles) | 20 | 30 | util solo como sanity check, con sesgo de tamano |
| Como estaba (sin auditar) | 30 | 30 | 9 positivos no enzimaticos, 10DT sin dominio, 30 negativos no curados |

**Recomendacion: no calibrar con este set.** Si se necesita un numero ya, reportar 20 positivos vs 30
negativos **debil**, con la etiqueta explicita "piloto, no calibracion", y nunca el F3 0,879 solo.

### Sensibilidad de las metricas ya calculadas

Reutilizando `filters30.tsv` (sin re-ejecutar filtros) sobre las etiquetas auditadas:

| conjunto | F1 P / R / F1 | F2 P / R / F1 | F3 P / R / F1 |
|---|---|---|---|
| D) sin auditar (30+30) = `metrics30.tsv` | 0,571 / 0,667 / 0,615 | 0,714 / 0,167 / 0,270 | 0,879 / 0,967 / 0,921 |
| A) 20 curados vs 30 ORF (excluye mioglobinas y 10DT) | 0,400 / 0,500 / 0,444 | 0,714 / 0,250 / 0,370 | 0,833 / 1,000 / 0,909 |
| B) 20 curados vs 39 (mioglobinas como negativos duros) | 0,294 / 0,500 / 0,370 | 0,714 / 0,250 / 0,370 | **0,606** / 1,000 / 0,755 |
| C) 21 vs 30 (solo saca 10DT del positivo) | 0,423 / 0,524 / 0,468 | 0,714 / 0,238 / 0,357 | 0,833 / 0,952 / 0,889 |

Lectura: el unico cambio de etiquetas que casi no mueve nada es sacar `10DT` (C). Lo que mueve todo es la
composicion de positivos/negativos. Con las mioglobinas como negativos (B), **F3 baja de 0,879 a 0,606** y
**F1 de 0,571 a 0,294**. Eso es exactamente lo que ya insinuaba `CALIBRATION_WEAK_LABELS.md` (F3 0,494 con
negativos diversos): el rendimiento de P2Rank depende del tipo de negativo.

## 9. Recomendaciones

1. **No citar `metrics30.tsv` como calibracion.** Mantenerlo como piloto interno con la nota de composicion.
2. **Rehacer los negativos**: no-enzimas **curados** (transportadores, reguladores no sigma, ribosomales,
   estructurales/membrana), **emparejados por longitud** (>=150 aa) y, si se puede, por plegamiento. Nada de
   ORFs de 50 aa.
3. **Rehacer los positivos sin redundancia**: 1 estructura por proteina UniProt (o agrupar por proteina al
   calcular intervalos), sin series de mutantes (9 mioglobinas, 6 lisozimas, 3 glutamil endopeptidasas). Mezclar clases EC.
4. **Usar las mioglobinas como negativos duros** (bolsillo hemo sin actividad enzimatica curada): es el test
   mas informativo que ya tenemos y separa "detector de bolsillo" de "detector de enzima".
5. **Excluir `10DT`** del set, o conservarlo etiquetado como constructo no catalitico (negativo duro).
6. **Reportar por clase/tamano**, no un unico F1, y con intervalos por proteina (bootstrap agrupado).
7. **Corregir la documentacion** que dice "30 sigma factors" (`BENCHMARK_CALIBRATION.md`,
   `CALIBRATION_BENCHMARK30.md`, `CALIBRATION_FAILURE_ANALYSIS.md`): no hay sigma factors en el set.
8. Mantener `labels30.tsv` intacto (hecho): la auditoria es una capa separada, `labels_audited.tsv`.

## 10. Limitaciones

- La verificacion es **de anotacion** (PDB/UniProt/RCSB), no de literatura primaria ni de actividad medida.
  `curated_enzyme` significa "EC + dominio presente", no "actividad demostrada en esta entrada".
- El EC de RCSB puede ser derivado o incompleto (el caso de la mioglobina lo muestra: solo subclase).
- La identidad de los negativos se calculo con un alineamiento global simple (gap lineal), sin correccion
  estadistica; sirve para separar "misma proteina" de "homologo" y para detectar los 3 truncados, no como
  identidad fina.
- No se verifico el limite exacto del dominio catalitico de `10BW`/`10BY`/`10BZ` contra Pfam/InterPro
  (no se descargaron estructuras ni se consultaron bases de dominios).
- No se re-ejecutaron filtros ni P2Rank; la seccion 8 reutiliza `filters30.tsv`/`p2rank_scores.tsv`, que
  pueden arrastrar errores propios de esa corrida.
- No se audito `labels.tsv` (40+40) ni `weak_labels.tsv`; esta capa cubre solo el 30+30.
- `labels30.tsv` y `pdb30/` estan fuera de git; la reproducibilidad depende de estos archivos locales.

## 11. Archivos

- `data/benchmark/structural_filters/labels_audited.tsv` — 60 filas, columnas
  `pdb, original_label, label_status, recommended_label, pdb_title, reason`.
- `docs/LABEL_AUDIT.md` — este informe.

Fuentes externas: RCSB Data API (`https://data.rcsb.org/rest/v1/core/...`) y UniProt REST
(`https://rest.uniprot.org/uniprotkb/...`).

---

_Última modificación: 2026-11-26._
