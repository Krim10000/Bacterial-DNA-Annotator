# Sitios metálicos curados: descarga, normalización y cruce con pockets P2Rank

> **Fecha:** 2026-11-27. Subagente `curated-dbs` (dueño de `DB:*`), fase 2.
> **Objetivo:** descargar datos curados de metales, normalizarlos con procedencia
> y confianza explícitas, y unirlos a los 12.371 pockets P2Rank.
> **Entregables:**
> - `data/sigma/structures/metal_reference.tsv` (421 filas)
> - `data/sigma/structures/pocket_metal_curated.tsv` (12.371 filas, 1 positiva)
> - este documento
> - auditoría de mapeo: `data/sigma/literature/local_uniprot_map.tsv`
> - scripts y crudos: `data/sigma/literature/metal_raw/`

---

## 0. Resumen (leer antes que las tablas)

1. Se descargaron **164 MB** (límite 250 MB) de MetalPDB, BioLiP, SIFTS y
   UniProt, más la lista de iones del CCD. Sin registro, sin instalar nada.
2. `metal_reference.tsv` tiene **421 residuos** de metal curados en
   **60 accesiones** (2,7 % de las 2.187), con 3 fuentes y 7 iones.
3. El cruce residuo a residuo con los pockets da **1 pocket de 12.371**
   (0,008 %): `P77539`, Zn, 3 residuos, evidencia UniProt curada.
4. **La causa no es la falta de metales en las DBs, es el mapeo modelo↔UniProt:**
   de 2.187 modelos locales, **2.175 no corresponden a la secuencia UniProt de
   su accesión** (identidad mediana 0,34). Solo 12 pasan el control de identidad.
5. **Consecuencia para la hipótesis del usuario:** con datos curados no se puede
   afirmar ni refutar que "muchos pockets son sitios de metales" en este
   dataset. El techo es bajo por dos motivos independientes: solo el 2,7 % de
   las accesiones tiene anotación de metal, y el 99,5 % de los modelos no se
   puede mapear a su UniProt.

---

## 1. Qué se descargó

| Archivo | Tamaño | md5 (12) | Fuente | Uso |
|---|---:|---|---|---|
| `metalpdb_flat.xml.gz` | 39.993.608 B (40,0 MB) | `c8f614655b66` | MetalPDB `/download?t=flatdb` | sitios metálicos por residuo |
| `metalpdb_cspheres.tar.gz` | 32.165.823 B (32,2 MB) | `f0c483a65988` | MetalPDB `/download?t=cspheres` | descargado, **no usado** (redundante con el flat) |
| `biolip.txt.gz` | 85.506.180 B (85,5 MB) | `856ca51f66dd` | BioLiP3 `download/BioLiP.txt.gz` | sitios de unión a ion (subconjunto metálico) |
| `pdb_chain_uniprot.tsv.gz` | 6.291.479 B (6,3 MB) | `3be55301d1d1` | SIFTS (2026-11-22; PDB 47.26 / UniProt 2026.04) | PDB→UniProt por segmento |
| `ccd_ions.tsv` | 1.760 B | `89bbe047a175` | RCSB chemcomp API (53 iones) | lista autoritativa de iones |
| `uniprot_tsv/batch_*.tsv` | 22 lotes, ~3 MB | — | UniProt REST `/accessions` | Binding site con `/ligand=` |

- **Total descargado: ~164 MB** (164 MB de crudos + cachés UniProt; muy por
  debajo de 250 MB).
- BioLiP: `Last-Modified` del servidor **2026-11-08**.
- UniProt: **release 2026_04 (2026-11-04)**, confirmado por la cabecera
  `x-uniprot-release`.
- MetalPDB no publica release ni fecha en el flat file: `source_version` queda
  como "descargado 2026-11-27; sin release público".
- Se descargó `coordination_sphere.tar.gz` por indicación, pero **no se parseó**:
  las 210.977 esferas no añaden residuos que no estén ya en el flat XML.

### 1.1 Por qué UniProt se pidió en TSV y no en JSON

El JSON de UniProt pone el ligando en `featureCrossReferences` (ChEBI) y deja
`description` vacío; el TSV expone `/ligand="Zn(2+)"` con posiciones y códigos
ECO. Se conservó el JSON (secuencias) y se añadió el TSV (features). El intento
inicial de leer solo el JSON dio **0 filas de metal** en 2.187 proteínas: era un
falso negativo del parser, no ausencia de metales.

---

## 2. `metal_reference.tsv`

15 columnas: `accession, pdb_id, chain, resnum, resname, ion, source,
source_url, source_version, retrieved_at, evidence_level, confidence,
confidence_type, confidence_raw, notes`.

**421 filas**, **60 accesiones**, **296** combinaciones únicas
(accesión, residuo, ion), **16 PDB IDs**.

| Fuente | Filas | Accesiones | `evidence_level` | Índice de confianza |
|---|---:|---:|---|---|
| `uniprot` | 233 | 55 | curated 111 / predicted 118 / experimental 4 | `uniprot_evidence` (ECO en `confidence_raw`) |
| `metalpdb` | 127 | 4 | experimental 127 | `none` (MetalPDB no da score por sitio) |
| `biolip` | 61 | 3 | curated 61 | `none` (BioLiP no da score de unión) |

| Ion | Filas | Reparto |
|---|---:|---|
| Zn | 154 | uniprot 143 · metalpdb 9 · biolip 2 |
| Na | 90 | metalpdb 65 · biolip 25 |
| Ca | 78 | metalpdb 35 · biolip 33 · uniprot 10 |
| Mn | 51 | uniprot 51 |
| Mg | 28 | uniprot 27 · biolip 1 |
| Sr | 15 | metalpdb 15 |
| Ni | 5 | metalpdb 3 · uniprot 2 |

### 2.1 Reglas aplicadas

- **Coordenadas UniProt.** `resnum` es la posición en la secuencia UniProt de
  `accession`, no la numeración del PDB de origen. La numeración original del
  PDB queda en `notes` (`pdb_resnum=…; sifts_sp=…`).
- **Confianza vacía, no inventada.** Ninguna de las tres fuentes publica un
  score numérico por sitio. `confidence` queda vacío y `confidence_type` refleja
  lo que sí hay: `uniprot_evidence` (código ECO) o `none`. `confidence_raw`
  guarda el valor original (ECO completo) o vacío.
- **`evidence_level`:**
  - `experimental` = ion observado en estructura PDB, o ECO:0000269/0007744.
  - `curated` = anotación manual de UniProt sin evidencia experimental explícita,
    o sitio BioLiP (semi-curado).
  - `predicted` = UniProt con ECO:0000250 (transferencia por homología).
- **Deduplicado** por `(accession, resnum, ion, source, pdb_id)`; las notas de
  duplicados se fusionan (de 498 a 421 filas).
- **Nada extrapolado:** los residuos que SIFTS no mapea se descartan y se
  cuentan en `metal_raw/metal_reference_stats.json`.

### 2.2 Ejemplo de fila

```text
P77539  (sin pdb_id)  (sin cadena)  39  C  Zn  uniprot
https://rest.uniprot.org/uniprotkb/accessions?format=json
UniProt release 2026_04 (2026-11-04)  2026-11-27  curated
(vacío)  uniprot_evidence  no_eco  feature=Binding site; ligand=Zn(2+); eco=none
```

`P77539` es YdjL de *E. coli* (zinc-type alcohol dehydrogenase-like); UniProt le
anota 7 residuos de Zn (39, 61, 92, 95, 98, 106, 157) sin código ECO (aserción
manual, por eso `curated` y `confidence_raw=no_eco`). Es la única accesión con
metal que además tiene mapeo modelo↔UniProt válido.

---

## 3. Normalización PDB→UniProt con SIFTS

| Fuente | Filas crudas | Mapeadas | Descartadas | Motivo |
|---|---:|---:|---:|---|
| MetalPDB | 305 | 150 | 155 | sin segmento SIFTS para (pdb, cadena) o segmento no lineal |
| BioLiP | 82 filas de sitio (de 237.896 de ion en total) | 89 residuos | 95 residuos | ídem |

SIFTS se cargó una sola vez filtrando por los PDB necesarios. No se usó
`pdb_chain_uniprot` para las 2.187 accesiones porque el problema está en el otro
extremo (los modelos no son PDB experimentales).

---

## 4. Auditoría del mapeo modelo local ↔ UniProt (hallazgo principal)

Método (`metal_lib.local_pdb_map`): secuencia de la cadena A del PDB local vs
secuencia UniProt de la accesión, alineamiento global con `difflib`; solo se
aceptan bloques de coincidencia **exacta**; se mide identidad, consistencia de
offset y cobertura.

| Métrica | Valor |
|---|---:|
| Modelos locales | 2.187 |
| Empiezan en residuo 1 | 2.187 (100 %) |
| Longitud local == longitud UniProt | 151 (6,9 %) |
| Diferencia de longitud mediana (local − UniProt, valor absoluto) | 13 aa |
| **Identidad mediana** | **0,337** |
| Identidad ≥ 0,99 | 4 |
| Identidad ≥ 0,95 | **12** |
| Identidad ≥ 0,90 | 49 |
| Identidad ≥ 0,70 | 198 |
| Identidad ≥ 0,50 | 490 |
| `map_valid=no` por `sequence_differs` | 2.175 (99,5 %) |
| `map_valid=yes` | 12 (0,5 %) |

La numeración **sí** empieza en 1 en todos los modelos: el problema no es un
offset, es que **la secuencia del modelo no es la secuencia UniProt** de su
accesión. Ejemplo: `A0A384E139` (zinc ribbon de 130 aa, Zn en 20/23/34/37)
frente al modelo local de 143 aa, que también tiene motivos CxxC pero solo 17 %
de identidad global. Son proteínas relacionadas, no la misma.

Interpretación más probable: los PDB locales se plegaron a partir de secuencias
genómicas (ORF) o de plantillas, y la accesión UniProt es la **anotación por
homología** de ese ORF, no su secuencia. Esto es coherente con
`kaggler_catalog.description` (sp|…|) y con `pdb_member` (rutas `set_XXX/pdb/`).

**Consecuencia:** cualquier join que asuma `resnum local == posición UniProt`
(el supuesto de `docs/POCKET_DICTIONARY.md`) es inválido para 2.175 de 2.187
modelos. No es un problema de esta fase: afecta a cualquier anotación UniProt
(metales, sitios, features) cruzada con los pockets.

Auditoría completa por accesión: `data/sigma/literature/local_uniprot_map.tsv`
(columnas `map_valid`, `reason`, `identity`, `offset_mode_share`, `n_mapped`).

---

## 5. Cruce con pockets (`pocket_metal_curated.tsv`)

- Entrada: `pocket_catalytic_cross.tsv` (12.371 pockets, columna `residues` en
  formato `A_123`).
- Se convierte cada residuo local a posición UniProt solo si `map_valid=yes`
  (identidad ≥ 0,95, offset ≥ 0,95, cobertura ≥ 0,90) y se intersecta con
  `metal_reference`.
- Una fila por pocket, **todas** incluidas (12.370 con 0), para servir de
  negativo.

| Métrica | Valor |
|---|---:|
| Pockets | 12.371 |
| Pockets con ≥1 residuo metálico mapeado | **1 (0,008 %)** |
| Estructuras con pocket metálico | 1 / 2.187 |
| Pockets en las 12 accesiones con mapeo válido | 71 (0,57 %) |
| Pockets en las 60 accesiones con metal | 348 (2,8 %) |
| Pockets top-1 en esas 60 | 60 |

La única fila positiva:

```text
accession  P77539
tier       A
pocket_rank 1
pocket_type unknown
catalytic_overlap 0
n_residues_pocket 50
n_metal_overlap 3
metal_residues  A_157 A_39 A_61
ions       Zn
sources    uniprot
max_confidence (vacío)
confidence_type uniprot_evidence
evidence_level curated
n_sources  1
```

### 5.1 Sensibilidad (exploratoria, **no** es evidencia)

Si se relajara el criterio de identidad para aceptar transferencia por homología,
el número de pockets con solapamiento sería:

| Umbral de identidad | Accesiones con metal | Pockets con solapamiento |
|---:|---:|---:|
| ≥ 0,90 | 1 | 1 |
| ≥ 0,70 | 3 | 4 |
| ≥ 0,50 | 8 | 6 |
| ≥ 0,30 | 22 | 21 |

Aun con un criterio muy laxo (identidad ≥ 30 %, que en la práctica es
transferencia por homología y debería etiquetarse `predicted`), el techo es
**21 pockets de 12.371 (0,17 %)**. La tabla entregada **no** usa estos umbrales;
se documentan para que el lead decida si quiere una capa `predicted` separada.
El umbral se cambia en `metal_raw/cross_pockets.py` (`IDENT_MIN`).

---

## 6. Cobertura a nivel proteína (sin mapeo de residuos)

| Métrica | Valor |
|---|---:|
| Accesiones con ≥1 sitio metálico curado | **60 / 2.187 (2,7 %)** |
| De ellas, "Uncharacterized"/"Putative"/UPF | 54 / 60 |
| Tiers | A 28 · B 30 · C 2 |
| Iones (nº de accesiones) | Zn 29 · Mg 15 · Mn 10 · Ca 4 · Ni 3 · Na 1 · Sr 1 |
| PDB IDs implicados | 16 |
| Pockets en esas accesiones | 348 |

Lectura: incluso si el mapeo modelo↔UniProt fuera perfecto, el **techo** de
pockets con metal curado sería 348 (2,8 % del total), porque solo 60 accesiones
tienen anotación de metal. La mayor parte del proteoma del dataset es
"uncharacterized": UniProt no anota metales en proteínas sin función conocida.
Esto **no** significa que no sean metaloproteínas; significa que las DBs curadas
no lo dicen.

---

## 7. Límites

1. **Modelos vs PDB experimental.** Los PDB locales son modelos (ColabFold;
   pLDDT en B-factor, sin HETATM). No contienen iones: todo ion debe venir de
   una DB externa, y por eso el mapeo de secuencia es el eslabón crítico.
2. **Mapeo posicional roto** (sección 4): 2.175/2.187 modelos no son su UniProt.
   Los 0 de `pocket_metal_curated.tsv` son **dato faltante**, no ausencia de metal.
3. **Na, Ca y Sr de PDB no son funcionales por defecto.** 90 Na + 78 Ca + 15 Sr
   provienen casi todos de MetalPDB/BioLiP (iones del medio de cristalización o
   estructurales). MetalPDB tiene `physiological_relevance` por MFS, pero **no
   está en el flat XML**; solo en la web/API por sitio. Filtrarlos exigiría una
   consulta por sitio.
4. **Sin score de confianza.** MetalPDB no publica score por sitio; BioLiP no
   publica score de unión (la resolución de la estructura está en `notes`). Por
   eso `confidence` está vacío en las 421 filas y `max_confidence` en el cruce.
5. **MetalPDB sin release.** No se puede fechar el snapshot; el paper es de 2018.
6. **BioLiP sin licencia explícita** ("freely available"); MetalPDB tampoco
   publica licencia. Uso interno OK, redistribución no.
7. **SIFTS pierde segmentos no lineales** (inserciones): 155 residuos de MetalPDB
   y 95 de BioLiP quedaron sin mapear y se descartaron.
8. **UniProt cubre lo caracterizado.** 54/60 accesiones con metal son
   "uncharacterized"; el sesgo de anotación es la primera causa del 2,7 %.
9. **El cruce no distingue metal catalítico de estructural.** El ion y el
   residuo están, pero no el rol.

---

## 8. Procedencia

| `source` | `source_url` | `source_version` | `retrieved_at` | Filas |
|---|---|---|---|---:|
| `metalpdb` | `https://metalpdb.cerm.unifi.it/download?t=flatdb&id=flat_db_file.xml.gz` | flat XML 2026-11-27 (sin release) | 2026-11-27 | 127 |
| `biolip` | `https://zhanggroup.org/BioLiP/download/BioLiP.txt.gz` | BioLiP3, Last-Modified 2026-11-08 | 2026-11-27 | 61 |
| `uniprot` | `https://rest.uniprot.org/uniprotkb/accessions?format=json` | release 2026_04 (2026-11-04) | 2026-11-27 | 233 |
| `ccd` | `https://data.rcsb.org/rest/v1/core/chemcomp/{id}` | lista de 53 iones, 2026-11-27 | 2026-11-27 | (lista, no filas) |

---

## 9. Siguiente paso recomendado

La pregunta "¿muchos pockets son sitios de metales?" no se puede responder con
datos curados mientras el modelo no sea la proteína de su accesión. Tres
caminos, en orden de coste:

1. **Predicción estructural sobre los modelos reales** (agente B: BioMetAll,
   AllMetal3D). Es la única vía que anota iones sobre las estructuras que
   existen, sin depender del mapeo UniProt. Coste: CPU, ya en marcha.
2. **Arreglar el mapeo modelo↔UniProt.** O se re-pliega desde la secuencia
   UniProt, o se consigue el mapa `protein_id` genómico → UniProt con la
   secuencia exacta usada al plegar. Sin eso, cualquier capa UniProt (metales,
   sitios, features) sigue rota.
3. **Aceptar transferencia por homología** con etiqueta `predicted` y umbral
   documentado (sección 5.1). Daría 6–21 pockets; no es evidencia curada y
   debería ir en una tabla aparte, no en `pocket_metal_curated.tsv`.

Para el piloto inmediato: usar `P77539` (Zn, pocket 1) como **control positivo**
y los 60 pockets top-1 de las accesiones con metal como conjunto de inspección
manual, aunque su mapeo no sea válido.

---

## 10. Reproducir

```bash
cd data/sigma/literature/metal_raw
python3 fetch_uniprot_tsv.py        # 22 lotes, ~3 MB
python3 fetch_ccd_ions.py           # 53 iones
python3 build_metal_reference.py    # ~3,5 min (XML MetalPDB + BioLiP + SIFTS)
python3 cross_pockets.py            # ~3 min (alineamiento de 2.187 modelos)
```

Dependencias: solo stdlib + `lxml` (ya presente). No se instaló nada.
Archivos intermedios de auditoría: `metal_reference_stats.json`,
`metal_cross_stats.json`, `local_map_stats.json`, `local_maps_full.json`,
`local_uniprot_map.tsv`.

---

## Nota de actualización (2026-11-27, criterio `identity_v1`)

El control de §4 marcaba 12 accesiones con `map_valid=yes` (identidad ≥0,95).
El criterio [`STRUCTURE_IDENTITY_CRITERION.md`](STRUCTURE_IDENTITY_CRITERION.md)
refina a **10 `positional`** porque exige además **cobertura ≥0,90**:

- `P0C0K2` (identidad 0,976, cobertura 0,169) y `P15893` (0,955, 0,190) tienen
  identidad alta pero solo un fragmento alinea → clase `none`, no `positional`.
- `Q6APL9` y `Q8XIK5` sí son `positional` (cobertura 0,99).

La tabla `pocket_metal_curated.tsv` **no se modifica**. Solo cambia su lectura:
`P77539` sigue siendo el único join posicional válido; el resto de ceros son
dato faltante (`not_usable`) o estructura sin metal curado.

---

_Última modificación: 2026-11-27._
