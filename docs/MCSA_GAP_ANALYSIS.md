# Análisis de brechas M-CSA en F2/EnzyMM

> **Alcance.** El benchmark 30+30 está retractado. Este documento **no recalibra F2**,
> no cambia el pipeline y **no promete cobertura total**. Solo diagnostica por qué
> F2/EnzyMM no reporta 25 de los 30 positivos y separa las causas.

Fecha del análisis: 2026-11-26. EnzyMM 0.5.0 / PyJess 0.10.1, snapshot de
plantillas `jess_templates_20230210`. Todo se ejecutó en CPU, con `nice -n 19`
y `-j 1`/`-j 2`; no se usó GPU.

## 1. Resumen ejecutivo

- F2 reporta **5/30 positivos** y **2/30 negativos** (TP=5, FP=2, TN=28, FN=25;
  recall 0.1667, precision 0.7143, F1 0.2703). Es diagnóstico, no una métrica
  válida: el benchmark está retractado.
- De los 25 positivos sin hit:

| Causa | n | Positivos |
|---|---:|---|
| `template_absent` | 5 | 10BE, 10BW, 10BY, 10BZ, 10DC |
| `template_exists_geometry_fail` | 10 | 102L, 103L, 104L, 107L, 108L, 109L, 10AF, 10EO, 10EP, 10EQ |
| `construct_mismatch` | 1 | 10DT |
| `not_enzyme` | 9 | 101M, 102M, 103M, 104M, 105M, 106M, 107M, 108M, 109M |
| `unknown` | 0 | — |

- **9/25 son brecha de familia/plantilla**, no de parámetros: las lisozimas T4
  (EC 3.2.1.17) y la peptidasa cloroplástica (EC 3.4.21.-) tienen plantillas
  M-CSA, pero de otras familias; no hay match ni con `--unfiltered`,
  `--match-small-templates` ni RMSD 3.0 Å.
- **1/25 (10AF, ciclofilina B) sí es un fallo de umbral**: el match existe, es
  del sitio activo correcto y lo descarta `effective_size < 3`. Se recupera con
  `--match-small-templates` (RMSD 0.10/0.24, `predicted_correct=True`).
- **5/25 no tienen ninguna plantilla M-CSA** para su EC (PTDSS 2.7.8.29,
  HRas 3.6.5.2, Argonaute 3.1.26.n2). Ningún parámetro puede crear esa
  plantilla.
- **9/25 no son enzimas**: las mioglobinas. La auditoría ya las marca
  `ambiguous` y `recommended_label=-1`; la etiqueta positiva no se sostiene.
- **1/25 es un constructo truncado**: 10DT (Fgr) solo contiene SH3-SH2-linker,
  sin dominio kinasa.
- **3 de los 5 hits tienen EC consistente** (10BV, 10EI, 10EM); 2 son cross-EC
  (10AX, 10DJ). El benchmark cuenta como TP cualquier hit, no un hit con la EC
  correcta; eso infla la lectura de F2.

**Recomendación en una frase:** priorizar plantillas de las familias ausentes
(T4-like GH24, glutamil endopeptidasa), corregir las etiquetas no enzimáticas y
el constructo 10DT, y usar `--match-small-templates` **solo con el filtro
logístico y validación en negativos**; no usar `--unfiltered` ni relajar
RMSD/distancia como solución general.

## 2. Datos y método

### 2.1 Tamaño real del snapshot

El paquete de EnzyMM trae **7.605 ficheros `.pdb` de plantilla**. El conteo de
10.284 que aparece en el contexto incluye los 2.679 subdirectorios
(`find … | wc -l` = 10.284 entradas; `find … -name '*.pdb'` = 7.605).

| Elemento | Valor |
|---|---:|
| Entradas en `MCSA_EC_mapping.json` | 1.003 |
| EC únicas en el mapping | 874 |
| MCSA IDs con al menos una plantilla | 813 |
| MCSA IDs del mapping sin fichero de plantilla | 190 |
| Plantillas `.pdb` | 7.605 |
| Plantillas con `effective_size < 3` | 816 (10,7 %) |

Distribución de `effective_size` (n.º de residuos específicos de cadena lateral,
sin backbone/ANY):

| effective_size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| plantillas | 30 | 177 | 609 | 2.702 | 1.841 | 1.049 | 657 | 359 | 181 |

El default de EnzyMM descarta las plantillas con `effective_size < 3`; son
justamente 816 (10,7 %) y suman 1.395 residuos específicos. El umbral es una
decisión de especificidad, no un detalle: las plantillas de 2 residuos pueden
corresponder a un sitio parcial real (10AF) o a un parche superficial (riesgo
de FP).

### 2.2 Fuentes

- `labels30.tsv`: 30 positivos originales.
- `labels_audited.tsv`: EC, UniProt, estado y razón auditada de cada PDB.
- `run30/enzymm/enzymm.tsv`: hits de F2 (baseline full-DB).
- `MCSA_EC_mapping.json`: MCSA ID → EC.
- `pdb_sifts.json`: EC extra que EnzyMM añade a las plantillas vía SIFTS
  (`Template.ec` = REMARK EC + mapping M-CSA + SIFTS).
- Plantillas: parseadas desde sus cabeceras `REMARK` y líneas `ATOM`, sin cargar
  pyjess (el catálogo reproducible lo hace `analyze_mcsa_gaps.py`).

**Distinción importante:** una plantilla puede llevar una EC “primaria”
(`REMARK EC` o mapping M-CSA) o solo “cross-EC” vía SIFTS. Ejemplo: 1u8u
(MCSA 755, lipasa) lleva `3.4.21.-` solo por SIFTS; no es cobertura M-CSA de
esa EC. El TSV separa `templates_total` (primarias) de
`templates_cross_ec_sifts_only`.

### 2.3 Los 5 hits de F2 y su EC

Mejor hit por `log_evalue` de cada positivo con hit:

| PDB | EC consultada | Mejor hit | EC del hit | ¿EC consistente? |
|---|---|---|---|---|
| 10AX | 2.1.1.354 | 4gh1 / MCSA 881 | 2.4.2.29 | no |
| 10BV | 3.1.1.- | 3om8 / MCSA 733 | 3.1.1.- | sí (subclase) |
| 10DJ | 2.7.10.2 | 3tm0 / MCSA 640 | 2.7.1.95 | no |
| 10EI | 3.2.1.18 | 1f8d / MCSA 828 | 3.2.1.18 | sí |
| 10EM | 3.2.1.18 | 1f8d / MCSA 828 | 3.2.1.18 | sí |

Los 5 tienen `predicted_correct=True`. 10BV también tiene un hit a 1vz3
(EC 3.4.21.26) con mejor RMSD (0.184) que el hit correcto 3om8 (RMSD 0.294);
el orden por `log_evalue` prioriza 3om8. Esto muestra que F2 puede reportar
varias ECs para un mismo positivo y que “hit” ≠ “EC correcta”.

## 3. Taxonomía de causas

| Categoría | Definición operativa |
|---|---|
| `template_absent` | La EC no tiene ninguna plantilla M-CSA primaria (0 ficheros; mapping y cabeceras REMARK vacíos). |
| `template_exists_geometry_fail` | La EC tiene plantilla(s) primaria(s), pero F2 no reporta hit. Se subdivide por el mecanismo. |
| `construct_mismatch` | El PDB no contiene el dominio catalítico; ninguna plantilla puede rescatar el dominio ausente. |
| `not_enzyme` | La etiqueta positiva no corresponde a una enzima (globina de transporte de O2, sin EC curado). |
| `unknown` | No se pudo atribuir con la evidencia disponible. |

### 3.1 Detalle de los 25 positivos sin hit

“Plantillas primarias” = ficheros con la EC en `REMARK EC` o en el mapping
M-CSA; entre paréntesis, cuántas tienen `effective_size >= 3`.

| PDB | EC | Plantillas primarias (eff≥3) | Causa | Subcausa | Evidencia clave |
|---|---|---|---:|---|---|
| 10BE | 3.1.26.n2 | 0 (0) | `template_absent` | `no_mcsa_template_for_ec` | EC provisional de Argonaute; no está en el mapping (874 EC), ni en cabeceras, ni en SIFTS. |
| 10BW | 2.7.8.29 | 0 (0) | `template_absent` | `no_mcsa_template_for_ec` | PTDSS2; EC ausente del mapping y de las 7.605 plantillas. |
| 10BY | 2.7.8.29 | 0 (0) | `template_absent` | `no_mcsa_template_for_ec` | PTDSS2; ídem. |
| 10BZ | 2.7.8.29 | 0 (0) | `template_absent` | `no_mcsa_template_for_ec` | PTDSS1; ídem. |
| 10DC | 3.6.5.2 | 0 (0) | `template_absent` | `no_mcsa_template_for_ec` | HRas GTPasa; M-CSA no cubre GTPasas pequeñas. |
| 102L | 3.2.1.17 | 8 (8) | `template_exists_geometry_fail` | `template_family_mismatch` | Plantillas MCSA 203 (6qqf, lisozima *Gallus gallus* P00698, GH22) y 774 (1h09, fago CP-1 P15057); 921 sin ficheros. T4 P00720 es GH24; 0 hits con default, small+unfiltered y RMSD 3.0 Å. |
| 103L | 3.2.1.17 | 8 (8) | `template_exists_geometry_fail` | `template_family_mismatch` | Ídem 102L (misma EC/familia). |
| 104L | 3.2.1.17 | 8 (8) | `template_exists_geometry_fail` | `template_family_mismatch` | Ídem 102L. |
| 107L | 3.2.1.17 | 8 (8) | `template_exists_geometry_fail` | `template_family_mismatch` | Ídem 102L. |
| 108L | 3.2.1.17 | 8 (8) | `template_exists_geometry_fail` | `template_family_mismatch` | Ídem 102L. |
| 109L | 3.2.1.17 | 8 (8) | `template_exists_geometry_fail` | `template_family_mismatch` | Ídem 102L. |
| 10AF | 5.2.1.8 | 42 (38) | `template_exists_geometry_fail` | `match_discarded_by_effective_size_filter` | MCSA 189/362/511. Default y `--unfiltered` no dan hit; `--match-small-templates --unfiltered` da 2 hits a MCSA 189 eff=2 (6gjn RMSD 0.100, 6fk1 RMSD 0.239, `predicted_correct=True`), en el sitio activo N109/L129/H133. |
| 10EO | 3.4.21.- | 4 (0) | `template_exists_geometry_fail` | `only_small_templates_no_match` | MCSA 808 (1k32, tricorn proteasa) y 724 (1i4v, UmuD'), todas eff≤2. SIFTS añade 4 plantillas de 1u8u (MCSA 755, acil-CoA tioesterasa I) con `3.4.21.-` solo cross-EC (3 con eff≥3). 0 hits primarios incluso con small+unfiltered; relajado solo da un cross-EC malo. |
| 10EP | 3.4.21.- | 4 (0) | `template_exists_geometry_fail` | `only_small_templates_no_match` | Ídem 10EO (misma proteína/EC; mutante S781R). |
| 10EQ | 3.4.21.- | 4 (0) | `template_exists_geometry_fail` | `only_small_templates_no_match` | Ídem 10EO (WT de la misma proteína/EC). |
| 10DT | 2.7.10.2 | 2 (2) | `construct_mismatch` | `construct_lacks_catalytic_domain` | MCSA 246 (1xba, SYK, eff 3-4) lleva 2.7.10.2 en REMARK EC, pero el constructo 83-259 es SH3-SH2-linker: el dominio kinasa (~270-520) no está. La auditoría lo confirma. |
| 101M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Globina P02185, sin EC curado; auditoría `ambiguous`, `recommended_label=-1`. |
| 102M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M (mutante H64A). |
| 103M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M (mutante H64A). |
| 104M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M. |
| 105M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M. |
| 106M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M (mutante V68F). |
| 107M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M (mutante V68F). |
| 108M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M (mutante V68F). |
| 109M | — | 0 (0) | `not_enzyme` | `positive_not_enzyme_globin` | Ídem 101M (mutante D122N). |

## 4. Prueba de sensibilidad (pequeña y controlada)

No se cambió el pipeline: se usó el binario `enzymm` 0.5.0 con los flags
documentados y, para atribuir el fallo a la EC, se restringió el template dir
(`-t`) al subconjunto de plantillas que llevan esa EC en `Template.ec`
(primarias + cross-EC SIFTS). El baseline full-DB es `run30/enzymm/enzymm.tsv`.
Los subconjuntos y salidas van a `/tmp`.

| PDB | EC | default | `--unfiltered` | `--match-small-templates --unfiltered` | + RMSD 3.0 Å / dist 2.0 Å | Lectura |
|---|---|---|---|---|---|---|
| 102L | 3.2.1.17 | 0 | 0 | 0 | 0 | No hay match geométrico: brecha de familia, no de umbral. |
| 10AF | 5.2.1.8 | 0 | 0 | **2** (MCSA 189, eff 2, RMSD 0.100/0.239, pc=True) | no ejecutado | Match real del sitio activo descartado por `effective_size < 3`. |
| 10EO | 3.4.21.- | 0 (full-DB) | — | 0 primarios | 1 cross-EC (1u8u/MCSA 755, RMSD 0.891, logE +1.08, pc vacío) | Sin match primario; el relajado solo añade un cross-EC de mala calidad. |
| 10BW | 2.7.8.29 | 0 (full-DB) | — | — | — | `template_absent`; los flags no crean una plantilla que no existe. |

Notas:

- **10AF (ciclofilina B).** El hit de 6gjn/6fk1 mapea la plantilla
  `HIS126/LEU122/ANY102` (numeración de ciclofilina A, MCSA 189) a
  `HIS133/LEU129/ASN109` de 10AF. El constructo numera +7 en esa zona
  (N109/L129/H133 equivalen a N102/L122/H126 de la ciclofilina A); el sitio es
  el correcto, no un parche superficial.
  Además, una corrida full-DB con `--match-small-templates` (filtro logístico
  activo) reporta **2 hits correctos** (6gjn, 6fk1; EC 5.2.1.8) **y 1 cross-EC**
  (4aad/MCSA 233; EC 3.1.-.-,3.1.21.-; RMSD 0.197; pc=True). El coste es ese
  cross-EC extra.
- **10EO (peptidasa cloroplástica).** Las 4 plantillas primarias de 3.4.21.-
  son tricorn/UmuD', todas eff≤2, y no hay match ni con small+unfiltered. Con
  RMSD 3.0/dist 2.0 aparece un único hit a 1u8u (acil-CoA tioesterasa I, MCSA 755), que lleva
  3.4.21.- solo por SIFTS; RMSD 0.891, `log_evalue` +1.08 y sin
  `predicted_correct`. No es recall de la EC.
- **102L (lisozima T4).** Las 8 plantillas de 3.2.1.17 son GH22 de gallina
  (6qqf/P00698) y del fago CP-1 (1h09/P15057), no GH24/T4. Ni siquiera con
  RMSD 3.0 Å hay un match; no es un problema de filtro logístico.
- **10BW (PTDSS2).** No hay plantilla para 2.7.8.29. Un flag permisivo solo
  podría producir un cross-EC (como 10AX o 10DJ en el baseline), no cobertura
  de la EC.

### 4.1 ¿Aumenta el recall? ¿A qué coste?

- **Recall (diagnóstico, no recalibración):** `--match-small-templates`
  recupera 10AF, es decir **+1 de 25** positivos sin hit; el baseline pasaría
  de 5/30 a 6/30 (16,7 % → 20,0 %). No recupera 102L, 10EO ni 10BW. La mayor
  parte de los 25 FN no se arregla con parámetros.
- **Coste de plantillas:** se habilitan 816 plantillas con eff<3 (10,7 % del
  total), muchas con residuos `ANY`/backbone. En 10AF, además de los 2 hits
  correctos, aparece 1 hit cross-EC (4aad). No se hizo un barrido de los 30
  negativos con small templates (habría sido un barrido grande, fuera del
  alcance de esta prueba); por tanto **el coste en FP no está cuantificado**. Los 2 FP actuales del baseline (C0H3Q2, O32110) vienen de
  plantillas eff≥3, así que no explican el riesgo de las pequeñas.
- **Coste de `--unfiltered`:** no recupera ninguno de los 3 casos probados por
  sí solo; elimina el filtro logístico y no se recomienda.
- **Coste de relajar RMSD/distancia:** en 10EO solo produce un cross-EC con
  RMSD 0.891, `log_evalue` positivo y sin soporte del modelo. No es una vía
  válida de recall.

## 5. Recomendación concreta

### 5.1 Plantilla (prioridad alta)

Añadir plantillas M-CSA/PDB de las familias que faltan. Es la única vía para
los 9 casos de `template_family_mismatch` y los 5 `template_absent`:

1. **EC 3.2.1.17, GH24 T4-like:** añadir una estructura T4-like independiente
   (no las variantes 102L/103L del benchmark, para no circular) con los
   residuos catalíticos E11/D20. Las plantillas actuales (GH22 de gallina y
   CP-1) no representan la familia T4.
2. **EC 3.4.21.-, glutamil endopeptidasa cloroplástica (Q8VZF3):** añadir una
   estructura de la familia; 1k32 (tricorn) y 1i4v (UmuD') no son la misma
   familia y sus plantillas son de 1-2 residuos específicos.
3. **EC 2.7.8.29 (PTDSS1/2), 3.6.5.2 (HRas) y 3.1.26.n2 (Argonaute PIWI):**
   no hay entrada M-CSA. Añadirlas exige anotación M-CSA nueva, no solo copiar
   PDBs. Si el producto necesita estas familias, complementar F2 con
   pocket/AlphaFill u otro filtro; F2 no las va a cubrir con parámetros.
4. **10DT (Fgr):** no es un fallo de plantilla; el constructo no tiene el
   dominio kinasa. Usar un constructo con el dominio completo o excluirlo de
   los positivos de enzima completa.

Cada plantilla nueva debe probarse contra su positivo y contra los 30 negativos,
exigiendo EC consistente y `predicted_correct=True`. No asumir que añadir una
plantilla resuelve toda la EC: M-CSA 2023 solo mapea 874 ECs y 190 MCSA IDs del
mapping no tienen fichero de plantilla.

### 5.2 Parámetros (prioridad media, alcance limitado)

- **`--match-small-templates` con el filtro logístico activo** (sin
  `--unfiltered`) es la única palanca de parámetros con ganancia demostrada:
  recupera 10AF con 2 hits correctos al sitio activo. Merece la pena probarla
  en producción **solo si** se valida en negativos y se añade una guarda
  same-EC para eff<3 (p. ej. aceptar solo si la EC de la plantilla coincide con
  la EC consultada y RMSD ≤ 0,5 Å). Los hits de 10AF cumplen 0,10/0,24; el
  cross-EC 4aad quedaría fuera por EC.
- **No usar `--unfiltered`** como solución general: no recupera los casos
  probados y elimina el filtro que controla FP.
- **No relajar RMSD/distancia globalmente:** solo añade hits cross-EC de mala
  calidad (10EO → 1u8u, RMSD 0.891, logE +1.08).

### 5.3 Etiqueta (prioridad alta para la higiene del benchmark)

- **9 mioglobinas** (101M-109M): no son enzimas. La auditoría ya las marca
  `ambiguous`/`-1`. Reetiquetar a 0 o sacarlas de los positivos.
- **10DT**: `construct_mismatch`; no es un FN de F2. Excluir o cambiar el
  constructo.
- **10BE**: EC provisional 3.1.26.n2; marcarla como “no cubierta por M-CSA
  2023” en lugar de contarla como fallo de F2. Sigue siendo enzima, pero F2 no
  puede cubrirla sin una entrada M-CSA.
- El benchmark está retractado: estos cambios son para futuros benchmarks, no
  para recalibrar F2 con estos 30+30.

### 5.4 Qué no prometer

No se puede prometer cobertura total de enzimas con F2/EnzyMM. Es un minero de
motivos geométricos sobre un snapshot incompleto de M-CSA (874 ECs, 7.605
plantillas, 190 IDs del mapping sin plantilla). Aun añadiendo las plantillas de
las familias de este análisis, seguirá habiendo ECs y familias sin cobertura.
La recomendación es usar F2 como **filtro de precisión con recall limitado**,
no como clasificador completo de enzimas.

## 6. Limitaciones

- Benchmark 30+30 retractado y pequeño; los porcentajes son diagnóstico, no
  calibración.
- La EC de la auditoría es texto libre; algunas son parciales (`3.1.1.-`,
  `3.4.21.-`) o provisionales (`3.1.26.n2`). El script extrae la primera
  coincidencia `EC <token>` y no interpreta jerarquías.
- `Template.ec` incluye EC de SIFTS; una plantilla puede llevar una EC
  “cross-EC” que no es cobertura M-CSA de esa EC. El TSV separa ambos conteos.
- Las pruebas de 102L/10AF/10EO usan subconjuntos de plantillas de su EC para
  atribuir el fallo; el baseline full-DB es la referencia. No se corrieron los
  30 negativos con small templates (barrido grande), así que el coste en FP de
  esa opción no está cerrado.
- Hay anotaciones erróneas en el snapshot: 6qqf aparece como “Green fluorescent
  protein” pero es lisozima P00698; 1u8u es una acil-CoA tioesterasa I que lleva 3.4.21.- solo
  por SIFTS. No se corrigieron (no era el objetivo y no se toca el benchmark).
- No se usó GPU; las corridas se hicieron con prioridad baja y `-j 1`/`-j 2`.

## 7. Reproducción

```bash
# Catálogo + clasificación (sin probes; rápido, solo lectura)
.venv/bin/python scripts/structure/analyze_mcsa_gaps.py

# Clasificación + prueba de sensibilidad con EnzyMM sobre subconjuntos de EC
# (escribe subconjuntos/salidas en /tmp/mcsa_gap_probe; usa -j 1)
nice -n 19 .venv/bin/python scripts/structure/analyze_mcsa_gaps.py --probes

# Confirmación full-DB de 10AF con small templates (opcional, más lenta)
nice -n 19 .venv/bin/enzymm \
  -i data/benchmark/structural_filters/pdb30/pos/10AF.pdb \
  -o /tmp/10AF_full_small.tsv -j 2 --match-small-templates
```

El TSV se escribe en
`data/benchmark/structural_filters/mcsa_gap_analysis.tsv`. El script no
modifica el benchmark, `webapp/`, tests ni `filters30.tsv`.

## 8. Archivos

- `scripts/structure/analyze_mcsa_gaps.py` — script reproducible de análisis y
  probes; solo escribe el TSV de salida y `/tmp`.
- `data/benchmark/structural_filters/mcsa_gap_analysis.tsv` — 25 positivos sin
  hit, con EC, conteo de plantillas, causa, subcausa, evidencia y probe.
- `docs/MCSA_GAP_ANALYSIS.md` — este documento.

---

_Última modificación: 2026-11-26._
