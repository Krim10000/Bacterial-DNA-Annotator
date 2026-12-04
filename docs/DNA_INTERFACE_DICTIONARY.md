# Diccionario de interfaces proteína–ADN desde PDB locales

> **Última modificación:** 2026-11-30
> **Módulo:** [`dna_interface_dictionary`](../modules/dna_interface_dictionary/README.md)
> **Versión:** 0.1.0 · **Orden:** 59 · **Categoría:** estructura
> **Estado:** experimental, CPU, sin red, sin descargas
> **Nivel de afirmación:** `structural_contact`
> **Benchmark:** `partial` / `no_gold`

## 1. Resumen ejecutivo

El objetivo es construir un **diccionario de interfaces proteína–ADN** desde
PDB locales, no un modelo. La decisión de diseño es tabular observaciones
geométricas verificables y dejar explícitos sus límites:

- un **contacto** es un par de átomos proteína–ADN con distancia euclídea
  estrictamente menor que un corte configurable (4.0 Å por defecto);
- cada contacto se clasifica por el átomo del ADN en **base**, **fosfato** o
  **azúcar**;
- se añade el **k-mer** de ADN alrededor del residuo en contacto y una
  **firma de interfaz** por cadena proteica;
- el resultado es un catálogo de contactos, k-mers y preferencias descriptivas,
  **no** una predicción de especificidad, afinidad, unión *in vivo* ni
  secuencia canónica.

La corrida local sobre 12.497 PDB encontró 29 archivos con ácido nucleico, 23
con ADN + proteína y 7.047 contactos. El detalle está en §8.

## 2. Qué se construyó y qué no

| Se construyó | No se construyó |
|---|---|
| parser PDB de primer modelo | modelo de lenguaje o de estructura |
| detección de cadenas de ADN/ARN | predicción de especificidad |
| contactos atómicos por distancia | energía o afinidad de unión |
| clasificación base/fosfato/azúcar | anotación de función biológica |
| k-mer de contexto y orientación inferida | secuencia canónica o PWM |
| firma por cadena proteica | clustering pesado o embeddings |
| diccionario firma/aminoácido → k-mer | evaluación con gold |
| tabla de preferencias por residuo | afirmación de unión *in vivo* |
| resumen con conteos y límites | descarga o integración de datos externos |

## 3. Datos locales

- Ruta: `data/**/*.pdb`.
- Corpus observado: **12.497** archivos PDB (~49 GB).
- Archivos con alguna cadena de ácido nucleico: **29**.
- Archivos con ADN + proteína: **23**.
- Archivos con ARN: **6** (solo ARN; no se tabulan por defecto).
- Archivos con ADN ambiguo (`A/C/G/T`): **1** (`8REA`, cadena R C/G).
- No se descarga nada.
- Los PDB son heterogéneos: cristalografía, modelos AlphaFold y estructuras
  preparadas para otros análisis (p. ej. `receptor_preparado.pdb`).
- Variantes locales de una misma estructura se cuentan como archivos distintos;
  `pdb_path` permite auditarlas.

### Detección de cadenas

| Residuos | `nucleic_type` | Se tabula por defecto |
|---|---|---|
| `DA`, `DC`, `DG`, `DT` | `dna` | sí |
| `A`, `C`, `G`, `T` sin ADN explícito | `ambiguous_dna` | sí |
| `A`, `C`, `G`, `U` con `U` | `rna` | no (`include_rna=false`) |
| Aminoácidos | `none` (proteína) | como cadena proteica |

La lista de residuos del pedido (`DA/DC/DG/DT/A/C/G/T/U`) se detecta completa.
La ambigüedad `A/C/G/T` se declara en `dna_polymer=ambiguous_dna`; no se
equipara a ADN canónico. Las cadenas con `U` se tratan como ARN y solo entran
con `include_rna=true`.

## 4. Método

### 4.1 Parseo

El parser lee `ATOM` y `HETATM` con columnas PDB estándar:

| Columna | Campo |
|---|---|
| 1–6 | registro (`ATOM`/`HETATM`) |
| 7–11 | serial |
| 13–16 | nombre de átomo |
| 17 | *alternate location* |
| 18–20 | nombre de residuo |
| 22 | cadena |
| 23–26 | número de residuo |
| 27 | código de inserción |
| 31–38 / 39–46 / 47–54 | x / y / z |
| 77–78 | elemento |

Reglas:

- solo el **primer modelo** (`MODEL`/`ENDMDL`);
- un único átomo por identidad `(cadena, res_seq, i_code, resname, atom_name)`;
- coordenadas inválidas se cuentan como malformadas y se descartan;
- si falta la columna de elemento, se infiere del nombre del átomo;
- los hidrógenos se excluyen por defecto.

### 4.2 Prefiltro

Antes de parsear se busca una línea `ATOM`/`HETATM` con residuo de ácido
nucleico en las columnas 18–20. Los archivos sin esa marca se saltan y se
cuentan en `pdb_files_prefiltered`. El prefiltro es una optimización: el parser
vuelve a comprobar el residuo. Se puede desactivar con `prefilter=false`.

### 4.3 Contactos

Para cada par de cadenas proteína–ADN se calculan distancias euclídeas entre
átomos. Se emite una fila por par con:

```text
distancia < distance_cutoff
```

El corte por defecto es **4.0 Å** y es estricto: 4.0 Å exactos no entra. La
implementación usa `numpy` por bloques si está disponible; si no, un doble
bucle con poda por caja. No hay dependencia obligatoria de `numpy` para
importar el módulo.

### 4.4 Clasificación del átomo de ADN

| `contact_type` | Átomos típicos |
|---|---|
| `phosphate` | `P`, `OP1`, `OP2`, `O1P`, `O2P`, `O3P`, `O4P` |
| `sugar` | `C1'`–`C5'`, `O2'`–`O5'`, equivalentes con `*` |
| `base` | `N1`, `C2`, `N3`, `C4`, `C5`, `C6`, `N6`, `N7`, `C8`, `N9`, `O2`, `O4`, `O6`, `C5M` |

Los átomos no reconocidos caen en `base` como *fallback* documentado. No se
excluyen silenciosamente; un análisis posterior puede auditar `dna_atom`.

### 4.5 k-mer y orientación

Para un residuo de ADN en contacto se toma una ventana de `kmer` residuos
centrada en él:

- en los bordes se rellena con `N`;
- `kmer_complete=false` si la ventana sale de la cadena;
- `kmer_valid=false` si contiene `N`; esos k-mers no entran al diccionario
  agregado.

La orientación se infiere votando, para residuos consecutivos, si el `O3'` de
un residuo está más cerca del `P` siguiente que su `O5'`:

- `O3'–P` más corto → orden 5'→3';
- `O5'–P` más corto → orden 3'→5', se invierte para expresar el k-mer en
  5'→3';
- sin votos suficientes → `file_order_unknown`.

Etiquetas: `inferred_5to3`, `inferred_3to5_reversed`, `file_order_unknown`.
La orientación es una inferencia geométrica, no una anotación experimental.

### 4.6 Firma de interfaz

Por cada cadena proteica con contactos:

```text
interface_signature = "ALA:2|ARG:1|LYS:1"
```

La composición cuenta **residuos proteicos únicos** en contacto, no pares de
átomos. Además se guardan:

- `interface_base_contacts`;
- `interface_phosphate_contacts`;
- `interface_sugar_contacts`.

La firma es contable y reproducible; no es un descriptor aprendido.

### 4.7 Agregados

**Diccionario** (`interface_kmer_dictionary.tsv`):

- `entry_type=residue`: aminoácido → k-mer → tipo de contacto;
- `entry_type=chain_signature`: firma → k-mer → tipo de contacto;
- `frequency`: fracción de contactos de esa clave que cae en ese k-mer y tipo;
- sin clustering, sin pesos, sin vocabulario canónico.

**Preferencias por residuo** (`residue_base_preferences.tsv`):

- 20 aminoácidos estándar + variantes observadas;
- contactos a base/fosfato/azúcar;
- bases A/C/G/T/U contadas solo sobre contactos de tipo `base`;
- `top_base` y `top_base_fraction`;
- `preference` descriptiva: `base_majority`, `phosphate_majority`,
  `sugar_majority`, `mixed`, o `not_checked`.

## 5. Salidas

En `out/dna_interface_dictionary/`:

| Archivo | Filas en la corrida local |
|---|---:|
| `contacts.tsv` | 7.047 |
| `interface_kmer_dictionary.tsv` | 1.732 |
| `residue_base_preferences.tsv` | 35 |
| `summary.json` | 1 documento |

### 5.1 `contacts.tsv`

Campos obligatorios:

```text
pdb_id  protein_chain  protein_resname  protein_atom  dna_chain
dna_resname  dna_atom  distance  contact_type
```

Contexto y procedencia:

```text
pdb_path  pdb_id_source  protein_res_seq  protein_i_code
protein_atom_serial  dna_res_seq  dna_i_code  dna_atom_serial
dna_base  dna_polymer  kmer  kmer_len  kmer_complete  kmer_valid
kmer_orientation  dna_order_index  interface_signature
interface_base_contacts  interface_phosphate_contacts
interface_sugar_contacts  claim_level  status
```

Notas:

- `distance` se trunca a 4 decimales para que un contacto real de 3.99995 Å no
  se muestre como `4.000`; la diferencia es < 1e-4 Å;
- `status=observed` en toda fila de contacto;
- `claim_level=structural_contact`;
- `pdb_id_source` es `header` si el `HEADER` declara ID y `filename` si se usa
  el *stem* del archivo;
- `pdb_path` es la ruta relativa a `data_root` (o al directorio de trabajo si
  el archivo está fuera).

### 5.2 `interface_kmer_dictionary.tsv`

```text
entry_type  protein_resname  interface_signature  kmer  kmer_len
contact_type  n_contacts  n_residues  n_pdb  n_chains  frequency
claim_level  status
```

- `n_contacts`: pares de átomos;
- `n_residues`: residuos proteicos únicos que sostienen la entrada;
- `n_pdb`, `n_chains`: soporte;
- `frequency`: dentro de la clave; se escribe con 6 decimales y las
  frecuencias por clave suman 1 salvo redondeo;
- solo k-mers válidos (sin `N`).

### 5.3 `residue_base_preferences.tsv`

```text
protein_resname  n_contacts  n_base  n_phosphate  n_sugar
base_fraction  phosphate_fraction  sugar_fraction
n_contacting_residues  n_pdb  n_chains
a_contacts  c_contacts  g_contacts  t_contacts  u_contacts
top_base  top_base_fraction  preference  claim_level  status
```

`preference` describe el grupo de átomos del ADN mayoritario. **No** es una
preferencia de secuencia ni una medida de especificidad. Las filas sin
contactos quedan `status=not_checked` con ceros, no se inventan valores.

### 5.4 `summary.json`

Contiene:

- `module`, `version`, `generated_at`;
- `claim_level`, `status`;
- `data_root`, `parameters`, `outputs`, `output_rows`;
- `counts`: PDB descubiertos, escaneados, prefiltrados, parseados, con ácido
  nucleico, con ADN, con ARN, con ADN ambiguo, sin ADN, con proteína + ADN,
  con contactos, fallidos, cadenas, contactos por tipo, k-mers válidos, firmas,
  residuos en contacto;
- `contact_types`, `dna_bases`, `protein_residues`, `top_kmers`,
  `top_signatures`, `pdb_ids_observed`, `files_with_contacts`;
- `benchmark`: `status=no_gold`, `reference_status=partial`, `gold=false`;
- `claim`, `limits`, `warnings`, `errors`;
- `numpy`: si se usó la ruta vectorizada.

## 6. Estados y nivel de afirmación

| Estado | Significado |
|---|---|
| `observed` | hay al menos un contacto bajo el corte |
| `not_checked` | se recorrieron PDB pero no hay ADN, no hay contactos o no se pudo comprobar |

No se emiten estados `specific`, `bound_in_vivo` ni `canonical`. La etiqueta
`claim_level=structural_contact` aplica a filas y resumen.

Mensaje del resumen:

> Contacto estructural por distancia atómica; no implica especificidad,
> afinidad, unión in vivo ni secuencia canónica.

## 7. API y reproducción

```python
from pathlib import Path

from modules.base import RunContext
from modules.dna_interface_dictionary import (
    aggregate_interface_kmers,
    aggregate_residue_preferences,
    find_contacts,
    parse_pdb,
    run_fn,
)

# 1) Ejecución completa.
ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out"),
    config={"distance_cutoff": 4.0, "kmer": 3, "workers": 4},
)
result = run_fn(ctx)
print(result.metrics["counts"])

# 2) Bajo nivel: un PDB, contactos y agregados.
structure = parse_pdb("data/structures/pdb_contacts/1CJG.pdb")
contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
dictionary = aggregate_interface_kmers(contacts, kmer_len=3)
preferences = aggregate_residue_preferences(contacts)
```

Autoprueba y tests:

```bash
python -m modules --selftest dna_interface_dictionary
python -m pytest tests/test_dna_interface_dictionary.py -q
```

Las pruebas son sintéticas: PDB mínimo DNA+proteína, contacto cercano vs.
lejano, contacto a fosfato/base/azúcar, PDB sin ADN, ADN ambiguo y ARN. No usan
datos reales ni red.

## 8. Corrida local (2026-11-30)

Parámetros: `distance_cutoff=4.0`, `kmer=3`, `include_rna=false`,
`include_ambiguous=true`, `exclude_hydrogen=true`, `workers=8`.

| Métrica | Valor |
|---|---:|
| PDB descubiertos / escaneados | 12.497 |
| PDB prefiltrados sin ácido nucleico | 12.468 |
| PDB parseados con ácido nucleico | 29 |
| PDB con ADN + proteína | 23 |
| PDB con ARN (cualquier cadena) | 6 |
| PDB con ADN ambiguo (`A/C/G/T`) | 1 |
| PDB sin ADN (solo ARN) | 6 |
| PDB con contactos | 23 |
| PDB fallidos | 0 |
| Instancias de cadena de ácido nucleico | 64 |
| Instancias de cadena de ADN seleccionadas | 53 |
| Instancias de cadena de ARN | 11 |
| Instancias `ambiguous_dna` | 1 |
| Cadenas proteicas en archivos con ADN | 61 |
| Contactos totales | 7.047 |
| Contactos a base | 2.337 |
| Contactos a fosfato | 2.851 |
| Contactos a azúcar | 1.859 |
| Contactos con k-mer completo y válido | 6.914 |
| Cadenas de interfaz | 54 |
| Firmas únicas | 41 |
| k-mers únicos | 62 |
| Residuos proteicos en contacto | 1.073 |
| Filas del diccionario | 1.732 |
| Filas de preferencias | 35 |
| `pdb_id` distintos | 21 |
| Estado | `observed` |

Los 21 `pdb_id` incluyen IDs de `HEADER` y *stems* de archivos sin ID
(`RECEPTOR`, `RECEPTOR_LOCAL`, `RECEPTOR_PREPARADO`). No son 21 estructuras
independientes: hay variantes locales y duplicados de preparación. El
`pdb_path` de cada fila permite separarlos.

Ejemplo de fila real de `contacts.tsv` (recortada para legibilidad):

```text
pdb_id              protein_chain  protein_resname  protein_atom  dna_chain
dna_resname  dna_atom  distance  contact_type  kmer  kmer_orientation
RECEPTOR_PREPARADO  B              ALA              CB            A
DA           C3'       3.9929    sugar         AAC   inferred_5to3
```

No se interpreta esa fila como un contacto funcional: es un par de átomos a
3.9929 Å en un modelo local.

## 9. Benchmark

**`partial` / `no_gold`.**

- No hay gold de interfaces proteína–ADN en el repositorio.
- Los PDB locales son una referencia parcial y heterogénea.
- No se calcula F1, accuracy, AUROC ni ninguna métrica supervisada.
- No se declara especificidad ni secuencia canónica.
- Una evaluación futura necesitaría:
  1. un conjunto curado de interfaces positivas y negativas;
  2. una definición explícita de contacto (corte, átomos, hidrógenos);
  3. separación por estructura/homología para evitar fuga;
  4. una tarea concreta (p. ej. clasificar base vs. fosfato, o recuperar
     residuos de interfaz) y su métrica.

Hoy nada de eso está: por eso `no_gold` y `partial` como referencia.

## 10. Herramientas

- Python 3.10+.
- Biblioteca estándar: `pathlib`, `csv`, `json`, `re`, `math`, `dataclasses`,
  `concurrent.futures`, `datetime`.
- `numpy` opcional para vectorizar distancias.
- Parser PDB propio de columnas fijas; no requiere Biopython.
- `pytest` para las pruebas sintéticas.
- Sin red, sin descargas, sin GPU, sin servicios externos.

## 11. Límites

- El contacto es geométrico, no químico: no es un enlace ni una energía.
- El parser usa el primer modelo y una sola *alternate location* por átomo.
- La orientación 5'→3' es una inferencia; sin `O3'`/`O5'`/`P` queda
  `file_order_unknown`.
- Los k-mers de borde llevan `N` y no entran al diccionario.
- `A/C/G/T` sin `DA/DC/DG/DT` es ambiguo; no se equipara a ADN canónico.
- Las cadenas con `U` son ARN y solo entran con `include_rna=true`.
- Estructuras duplicadas/variantes se cuentan como instancias; `pdb_path`
  permite auditarlas.
- No se corrige numeración, no se reconstruyen secuencias faltantes y no se
  valida la química del PDB.
- La tabla de preferencias por residuo es descriptiva; no es un modelo de
  especificidad.
- Un contacto estructural no demuestra unión *in vivo* ni función.

## 12. Créditos

Los créditos del proyecto, las fuentes de datos y las licencias están en
[`CREDITOS.md`](../CREDITOS.md). Este documento y el módulo **no** modifican
`CREDITOS.md` ni añaden datos: solo leen PDB locales ya presentes. Las
estructuras PDB y los modelos AlphaFold conservan sus créditos y licencias
originales.

## 13. Restricciones respetadas

- No se modificaron otros módulos, `webapp`, docs existentes, créditos ni
  datos.
- Solo se crearon:
  - `modules/dna_interface_dictionary/{module.py,__init__.py,README.md}`;
  - `tests/test_dna_interface_dictionary.py`;
  - `docs/DNA_INTERFACE_DICTIONARY.md`.
- Las salidas se escriben en `out/dna_interface_dictionary/`.
- No hay commit.
