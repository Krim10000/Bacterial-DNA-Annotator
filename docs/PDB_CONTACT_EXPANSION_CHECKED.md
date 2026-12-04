# Expansión de contactos PDB — versión checked

Fecha: 2026-11-27. Entorno CPU, `nice -n 19`, sin GPU.

Esta es una versión **independiente y verificada** de la expansión de etiquetas
de contacto ADN/efector para los negativos de v4. No sobrescribe los archivos
del lead; vive en:

```text
data/benchmark/structural_filters/v4/run/pdb_expansion_checked/
```

## 1. Conteos

### Candidatos

```text
100 negativos v4
 19 negativos con crossref PDB en UniProt
123 entradas PDB experimentales (incluye 5 ya integradas)
118 entradas nuevas (excluyendo 4MTD, 4MTE, 1EFA, 1LBG, 1JWL)
 30 PDB nuevos descargados y etiquetados (≤30)
 88 candidatos nuevos en reserva (no descargados)
```

De los 100 positivos se consultaron sus crossrefs, pero **no se seleccionaron**:
son enzimas (label 1) y no aportan negativos estructurales no enzimáticos.

### PDB nuevos

```text
30 PDB nuevos
17 TFs/reguladores
13 no TF (transportadores, canales, proteínas de unión, encapsulinas)
 6 con ADN
16 con ligando orgánico (definición literal: C, sin agua)
13 con efector biológico (excluye aditivos, glicosilaciones y derivados pesados)
 9 sin ADN y sin ligando orgánico
21 con longitud PDB 120–900 aa (comparable a v4)
```

Desglose ADN/ligando:

```text
solo ADN ................. 5  (fragmentos LacI DBD)
ADN + efector ............ 1  (2PE5)
solo efector orgánico .... 15
sin ADN ni efector ....... 9
```

Todos los contactos son geométricos: residuo proteico a ≤4 Å de ADN o de un
átomo HETATM. No son prueba de función.

### Filas de contacto

```text
30 PDB nuevos ........... 80 filas proteína-cadena
12 filas con contacto ADN
43 filas con ligando orgánico
37 filas con efector biológico
18 filas de los 5 PDB existentes (resumen aparte)
```

Combinado 35 PDB (30 nuevos + 5 existentes): 98 filas, 28 con ADN, 49 con
ligando orgánico y 43 con efector biológico. En PDB: 11 con ADN y 18 con
ligando orgánico. Archivo: `pdb_site_labels_combined98.tsv`.

## 2. PDB nuevos

| PDB | UniProt v4 | TF | ADN | Efector | Efector biol. | len PDB | grupo |
|---|---|---|---|---|---|---|---|
| 2PE5 | P03023 | sí | yes | yes | yes | 330 | tf_dna_effector |
| 1CJG | P03023 | sí | yes | no | no | 62 | tf_dna_fragment |
| 1L1M | P03023 | sí | yes | no | no | 62 | tf_dna_fragment |
| 1LCD | P03023 | sí | yes | no | no | 51 | tf_dna_fragment |
| 1OSL | P03023 | sí | yes | no | no | 62 | tf_dna_fragment |
| 2BJC | P03023 | sí | yes | no | no | 62 | tf_dna_fragment |
| 1LBH | P03023 | sí | no | yes | yes | 296 | tf_effector |
| 2P9H | P03023 | sí | no | yes | yes | 269 | tf_effector |
| 2PAF | P03023 | sí | no | yes | yes | 269 | tf_effector |
| 1TLF | P03023 | sí | no | yes | yes | 296 | tf_effector |
| 1LBI | P03023 | sí | no | no | no | 296 | tf_apo |
| 2F07 | O07001 | sí | no | yes | no | 197 | tf_ligand_additive |
| 2LCV | P0ACN7 | sí | no | no | no | 47 | tf_apo |
| 3Q7S | A0A0H3MDW1 | sí | no | yes | no | 109 | tf_ligand_additive |
| 3Q7T | A0A0H3MDW1 | sí | no | no | no | 100 | tf_apo |
| 1SGM | P42105 | sí | no | no | no | 184 | tf_apo |
| 2M1B | A0A0H3MDW1 | sí | no | no | no | 116 | tf_apo |
| 7TXK | A0A0H2ZQB9 | no | no | yes | yes | 272 | non_tf_ligand |
| 9EGH | A0A0H2ZQB9 | no | no | yes | yes | 273 | non_tf_ligand |
| 8ZXK | A0A0B5RUB0 | no | no | yes | yes | 499 | non_tf_ligand |
| 7Q0M | A0A2R9TD79 | no | no | yes | yes | 482 | non_tf_ligand |
| 3QEL | A0A1L8F5J9 | no | no | yes | yes | 355 | non_tf_ligand |
| 6E7R | A0A1L8F5J9 | no | no | yes | yes | 363 | non_tf_ligand |
| 3QF4 | Q9WYC4 | no | no | yes | yes | 588 | non_tf_ligand |
| 6QUZ | Q9WYC4 | no | no | yes | yes | 574 | non_tf_ligand |
| 6NPH | A0A0G2KTI4 | no | no | yes | no | 472 | non_tf_ligand |
| 8CT8 | A0A0B7P9G0 | no | no | no | no | 155 | non_tf_apo |
| 5TSA | A0A0H3LM39 | no | no | no | no | 233 | non_tf_apo |
| 6NJ8 | A0A0F5HPP7 | no | no | no | no | 277 | non_tf_apo |
| 8RVJ | A0A0F5HPP7 | no | no | no | no | 263 | non_tf_apo |

Lista machine-readable: `pdb_new_pdbs.tsv`.

## 3. Los 5 PDB existentes (solo resumen, no se tocaron)

| PDB | UniProt | cadenas | ADN | efector | ligando | len |
|---|---|---|---|---|---|---|
| 1EFA | P03023 | 3 | yes | yes | NPF | 333 |
| 1JWL | P03023 | 3 | yes | yes | NPF | 333 |
| 1LBG | P03023 | 4 | yes | no | — | 333 |
| 4MTD | P0AC51 | 4 | yes | no | — | 171 |
| 4MTE | P0AC51 | 4 | yes | no | — | 171 |

Los 5 tienen ADN; 1EFA y 1JWL tienen NPF (análogo de IPTG). No se
re-etiquetaron, no se re-descargaron y no se modificó ningún archivo suyo.

## 4. Definiciones de etiqueta

```text
dna_binding = yes  si algún residuo proteico está a ≤4 Å de un átomo de ADN
effector    = yes  si algún residuo proteico está a ≤4 Å de un ligando orgánico
                    (fórmula con C elemental; excluye agua e iones)
effector_biological = yes  si el ligando es orgánico y no es aditivo, buffer,
                    glicosilación o derivado pesado
```

`effector` es deliberadamente literal. `effector_biological` es la columna
recomendada para entrenamiento/calibración.

Clases de ligando (`ligand_classes`):

```text
organic       IPT, NPF, 145 (ONPG), LW8, KEN, QEL, HYS, UMQ, OPK
cofactor      ANP, AGS, ATP/ADP, NAD/FAD, etc.
additive      GOL, EDO, BTB, TRS, POV, SO4, ...
glyco         NAG, ...
heavy_atom    I3C, EMC, ...
inorganic     Zn, Cd, Na, Cl, IOD, ...
water         HOH
unknown       HETATM sin fórmula en RCSB
```

Casos concretos:

```text
2PE5  LacI + ONPG (145), ADN    → ADN + efector biológico
1LBH  LacI + IPTG               → efector biológico
2P9H  LacI + IPTG               → efector biológico
2PAF  LacI + ONPF (NPF)         → efector biológico
1TLF  LacI + IPTG + EMC         → efector biológico (IPT); EMC es derivado pesado
2F07  YvdT + BTB (buffer)       → effector=yes, biológico=no
3Q7S  ChxR + I3C (derivado)     → effector=yes, biológico=no
6NPH  NKCC1 + POV (lípido)      → effector=yes, biológico=no
5TSA  ZIPB + Cd/Zn              → effector=no (iones)
8CT8  uex + IOD                 → effector=no (ion)
```

## 5. Diferencias exactas con los archivos del lead

Archivo completo: `diff_vs_lead.tsv`. Resumen:

| Ítem | Lead | Checked |
|---|---|---|
| PDB en site labels (combinado) | 35 | 35 |
| Filas proteína-cadena (combinado) | 98 | 98 |
| Filas con ADN (combinado) | 28 | 28 |
| Filas con efector orgánico (combinado) | 49 | 49 |
| Site labels solo nuevos | 30 PDB / 80 filas | 30 PDB / 80 filas |
| Contactos ADN idénticos | 97/98 | 97/98 |
| Contactos ligando idénticos | 98/98 | 98/98 |
| Etiquetas ADN/efector distintas | 0 | 0 |
| Filas con UniProt distinto | 46 | 0 (usa acceso v4 + DBREF aparte) |
| Negative candidates: columnas | 6 | 21 |
| Negative candidates: filas | 35 | 30 nuevos + 5 existentes + combined35 |
| Negative candidates: `ec` | ausente en 35 | presente (vacío, no enzima) |
| Negative candidates: `length` | ausente en 35 | presente (longitud de cadena PDB) |
| Negative candidates: `length_bin` | ausente en 35 | presente |
| UniProt distinto en 30 negativos | 17 | 0 |

Detalle de las dos diferencias de contacto:

1. **1LCD cadena A**: el archivo del lead incluye 4 residuos extra
   (`ALA27`, `ALA32`, `GLY14`, `PRO3`) porque su parser mete en `dna_atoms`
   todos los átomos de las cadenas de ADN, incluido un ion `NA` en la cadena C.
   El parser checked filtra por residuo (`DA/DC/DG/DT/DI`), así que no cuenta
   el sodio como ADN. Los 4 residuos son contactos de Na, no de ADN.
2. **UniProt**: el lead usa el `DBREF` del PDB (p. ej. `B0BA84`, `F9YCU1`,
   `Q91977`, `NMDZ1_XENLA`) o deja vacío `2F07`. El checked usa el acceso
   UniProt de v4 y conserva el `DBREF` en `uniprot_pdb_dbref`. Ejemplos:
   `2F07` O07001, `3Q7S` A0A0H3MDW1, `2M1B` A0A0H3MDW1, `3QEL`/`6E7R`
   A0A1L8F5J9, `7Q0M` A0A2R9TD79.

Los contactos de ligando coinciden en las 80 filas compartidas: el bug de
`39_fast_pdb_contacts.py` (anotar residuos del ligando en vez de residuos
proteicos) ya estaba corregido en el archivo del lead a las 10:24. La versión
checked lo verifica explícitamente.

## 6. Limitaciones

- Solo 19 de los 100 negativos tienen crossref PDB; solo 5 de esos son TFs.
- Solo **1** complejo ADN full-length nuevo: 2PE5 (LacI 330 aa).
- Los otros 5 complejos ADN son fragmentos DBD de LacI de 51–62 aa
  (1CJG, 1L1M, 1LCD, 1OSL, 2BJC); se incluyen como excepción porque no hay
  más complejos ADN de negativos. No son comparables en longitud.
- No hay TFs nuevos con ADN además de LacI; ChxR, CytR, YvdT y YxaF tienen
  PDBs sin ADN.
- Los 5 PDB existentes no se re-etiquetaron; el resumen es agregado.
- El contacto ≤4 Å no demuestra función, afinidad ni sitio funcional.
- No hay mapeo a numeración AF2; se usa numeración PDB. `2BJC` cadena B tiene
  numeración desplazada (~101–162).
- Las estructuras NMR contienen múltiples modelos; el parser agrega contactos
  por cadena, no por modelo.
- `effector` incluye aditivos orgánicos; usar `effector_biological` para una
  definición conservadora.
- `2LCV` (47 aa), `3Q7S` (109), `3Q7T` (100) y `2M1B` (116) no son
  comparables en longitud (marcados `length_comparable=no`).
- No se corrieron pockets en esta carpeta checked. El batch del lead es aparte.
- El parser de referencia `31` es O(N²) y con la carga del host tardó >28 min
  para 30 PDBs; se usó `41_pdb_contacts_kdtree.py`, validado idéntico a `31`
  en 3Q7S, 2F07 y 1SGM (diff vacío).

## 7. Reproducibilidad

```bash
# 1) Crossrefs UniProt (metadatos; 200 labels)
python3 scripts/structure/38_uniprot_pdb_crossrefs.py --label all

# 2) Selección + descarga ≤30 + contactos + etiquetas
nice -n 19 python3 scripts/structure/39_pdb_contact_expansion.py \
  --skip-download --parser kdtree \
  --out-dir data/benchmark/structural_filters/v4/run/pdb_expansion_checked

# 3) Unir los 30 nuevos con los 18 site labels de los 5 existentes
python3 scripts/structure/42_build_combined_site_labels.py \
  --new-site data/benchmark/structural_filters/v4/run/pdb_expansion_checked/pdb_site_labels_expanded.tsv \
  --existing-site data/benchmark/structural_filters/v4/run/pdb_site_labels.tsv \
  --existing-meta data/benchmark/structural_filters/v4/run/pdb_site_pdbs.tsv \
  --out data/benchmark/structural_filters/v4/run/pdb_expansion_checked/pdb_site_labels_combined98.tsv
```

`--skip-download` usa `data/structures/pdb_contacts/` (30 PDB ya descargados,
42.9 MB). Sin ese flag, descarga los 30 desde `files.rcsb.org`.

Validación del parser:

```bash
python3 scripts/structure/31_pdb_contact_labels.py \
  --pdb 3Q7S --pdb 2F07 --pdb 1SGM --out /tmp/ref.tsv --cutoff 4.0
python3 scripts/structure/41_pdb_contacts_kdtree.py \
  --pdb 3Q7S --pdb 2F07 --pdb 1SGM --out /tmp/kd.tsv --cutoff 4.0
diff -u /tmp/ref.tsv /tmp/kd.tsv   # sin salida
```

## 8. Archivos

```text
run/pdb_expansion_checked/
  pdb_site_labels_expanded.tsv            80 filas, 30 PDB nuevos
  pdb_site_labels_combined98.tsv          98 filas, 35 PDB (30+5)
  pdb_negative_candidates_expanded.tsv    30 PDB nuevos, 21 columnas
  pdb_negative_candidates_existing5.tsv   5 PDB existentes
  pdb_negative_candidates_combined35.tsv  35 PDB (30+5), con is_new
  pdb_existing5_summary.tsv               resumen de los 5
  pdb_new_pdbs.tsv                        lista de los 30
  pdb_contacts_expanded.tsv               contactos crudos
  pdb_expansion_selection.tsv             123 candidatos + reserva
  pdb_expansion_summary.json              conteos
  uniprot_pdb_crossrefs.tsv               crossrefs UniProt
  diff_vs_lead.tsv                        diferencias exactas
```

Scripts nuevos:

```text
scripts/structure/38_uniprot_pdb_crossrefs.py
scripts/structure/39_pdb_contact_expansion.py
scripts/structure/41_pdb_contacts_kdtree.py
scripts/structure/42_build_combined_site_labels.py
```

No se modificaron `31_pdb_contact_labels.py`, `32_pdb_site_pocket_labels.py`,
`webapp/`, tests, benchmark principal, `labels.tsv` ni los 5 PDB existentes.

---

_Última modificación: 2026-11-27._
