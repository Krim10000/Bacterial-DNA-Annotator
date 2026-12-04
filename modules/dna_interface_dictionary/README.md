# `dna_interface_dictionary`: diccionario de interfaces proteína–ADN

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI/CLI · **Orden:** 59 · **Categoría:** estructura
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin descargas
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/DNA_INTERFACE_DICTIONARY.md`](../../docs/DNA_INTERFACE_DICTIONARY.md).

Este módulo construye un **diccionario de interfaces proteína–ADN** a partir de
PDB locales. No entrena un modelo ni aplica uno: tabula contactos atómicos,
contexto de secuencia y preferencias descriptivas por residuo para que otros
módulos o análisis posteriores tengan una tabla auditable.

La regla central es separar **contacto estructural** de **función**:

- un contacto es un par de átomos proteína–ADN por debajo de un corte de
  distancia;
- un contacto **no** demuestra especificidad, afinidad, unión *in vivo* ni una
  secuencia canónica de unión;
- el diccionario es un catálogo de observaciones, no un modelo predictivo.

## Qué hace

1. Descubre PDB locales bajo `data/**/*.pdb` (12.497 archivos en la corrida
   local; no descarga nada).
2. Prefiltra con una búsqueda rápida de líneas `ATOM`/`HETATM` de ácido
   nucleico para no parsear proteínas solas.
3. Parsea el **primer modelo** de cada PDB con columnas fijas: cadena, residuo,
   nombre de átomo, número de residuo, código de inserción y coordenadas.
4. Detecta cadenas de ADN (`DA`, `DC`, `DG`, `DT` y, de forma explícita,
   `A`, `C`, `G`, `T`, `U`) y cadenas proteicas.
5. Tabula todos los pares de átomos proteína–ADN con distancia euclídea
   **estrictamente menor** que `distance_cutoff` (4.0 Å por defecto).
6. Clasifica el átomo del ADN en `base`, `phosphate` o `sugar`.
7. Añade contexto: k-mer de la cadena de ADN alrededor del residuo en contacto,
   con orientación 5'→3' inferida cuando las distancias O3'–P / O5'–P lo
   permiten.
8. Calcula una firma por cadena proteica: composición de residuos en contacto
   y número de contactos a base/fosfato/azúcar.
9. Agrega el diccionario firma/aminoácido → k-mer y una tabla de preferencias
   descriptivas por residuo.
10. Escribe `contacts.tsv`, `interface_kmer_dictionary.tsv`,
    `residue_base_preferences.tsv` y `summary.json`.

## Qué NO hace

- **No** demuestra unión específica, afinidad ni función biológica.
- **No** afirma una secuencia canónica de unión ni un motivo consenso.
- **No** infiere unión *in vivo*: un PDB es una estructura, no un experimento
  de ocupación.
- **No** entrena, ajusta ni evalúa un modelo; no hay scores aprendidos.
- **No** hace clustering pesado ni alineamientos múltiples.
- **No** descarga datos ni usa red.
- **No** modifica otros módulos, `webapp`, docs existentes, créditos ni datos.
- **No** crea ni actualiza `CREDITOS.md`; solo enlaza los créditos existentes.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| PDB locales | `data/**/*.pdb` | sí (o `inputs` explícito) | estructuras proteína–ADN |
| Opciones | `RunContext.config` | no | corte, k-mer, ARN, prefiltro, workers |

No hay archivos de secuencia externos ni tablas de gold. La unidad de conteo
es el **archivo PDB**; copias locales de una misma estructura (por ejemplo
`original_1tro.pdb` y `receptor.pdb`) se cuentan como instancias distintas y
conservan su `pdb_path`.

### Detección de cadenas

| Residuos en la cadena | `nucleic_type` | Se tabula por defecto |
|---|---|---|
| `DA`, `DC`, `DG`, `DT` | `dna` | sí |
| `A`, `C`, `G`, `T` sin ADN explícito | `ambiguous_dna` | sí (`include_ambiguous=true`) |
| `A`, `C`, `G`, `U` con `U` | `rna` | no (`include_rna=false`) |
| Aminoácidos | `none` (proteína) | como cadena proteica |

`A/C/G/T` sin `DA/DC/DG/DT` se marca como `ambiguous_dna`: no se equipara a
ADN canónico. Las cadenas con `U` se tratan como ARN y solo entran si se activa
`include_rna`.

## Método

### 1. Parseo y primer modelo

El parser lee `ATOM` y `HETATM` con columnas PDB estándar. Conserva un solo
átomo por identidad `(cadena, res_seq, i_code, resname, atom_name)`, de modo
que las *alternate locations* no dupliquen contactos. Si el archivo tiene
varios `MODEL`, solo analiza el primero.

### 2. Contactos

Para cada par de cadenas proteína–ADN se calculan distancias euclídeas entre
átomos. Se emite una fila por par de átomos con `distancia < distance_cutoff`.
El valor por defecto es 4.0 Å. Un contacto de 4.0 Å exactos **no** entra.

La implementación usa `numpy` vectorizado por bloques si está disponible y cae
a un doble bucle con poda por caja si no. No hay dependencia obligatoria de
`numpy` para importar el módulo.

### 3. Clasificación del átomo de ADN

| `contact_type` | Átomos típicos |
|---|---|
| `phosphate` | `P`, `OP1`, `OP2`, `O1P`, `O2P`, `O3P` |
| `sugar` | `C1'`–`C5'`, `O2'`–`O5'` (y equivalentes con `*`) |
| `base` | `N1`, `C2`, `N3`, `C4`, `C5`, `C6`, `N6`, `N7`, `C8`, `N9`, `O2`, `O4`, `O6`, `C5M` |

Los átomos no reconocidos caen en `base` como *fallback* documentado; no se
excluyen silenciosamente. Los hidrógenos se excluyen por defecto.

### 4. k-mer y orientación

Para cada residuo de ADN en contacto se toma una ventana de `kmer` residuos
centrada en él. En los bordes se rellena con `N` y se marca
`kmer_complete=false`; los k-mers con `N` no entran al diccionario agregado
(`kmer_valid=false`).

La orientación se infiere votando, para residuos consecutivos, si el `O3'` de
un residuo está más cerca del `P` siguiente que su `O5'` (5'→3') o al revés
(3'→5'). Si no hay suficientes átomos, el k-mer se calcula en el orden del
archivo y se marca `kmer_orientation=file_order_unknown`. Cuando se infiere
3'→5', la lista se invierte para expresar el k-mer en 5'→3' y se marca
`inferred_3to5_reversed`.

### 5. Firma de interfaz

Por cada cadena proteica con contactos:

- composición de residuos en contacto, por ejemplo `ARG:1|LYS:1`;
- `interface_base_contacts`, `interface_phosphate_contacts`,
  `interface_sugar_contacts`.

La firma es la misma para todas las filas de esa cadena en el archivo. No es un
descriptor aprendido ni un score; es un resumen contable.

### 6. Agregados

- **Diccionario**: dos tipos de entrada en un solo TSV:
  - `entry_type=residue`: aminoácido → k-mer → tipo de contacto;
  - `entry_type=chain_signature`: firma → k-mer → tipo de contacto.
  La frecuencia es la fracción de contactos de esa clave que cae en ese k-mer y
  tipo. No hay clustering.
- **Preferencias por residuo**: para los 20 aminoácidos estándar y variantes
  observadas, cuenta contactos a base/fosfato/azúcar, bases A/C/G/T/U (solo
  contactos de tipo `base`), base más frecuente y una etiqueta descriptiva
  `base_majority`/`phosphate_majority`/`sugar_majority`/`mixed`. Las filas sin
  contactos quedan `status=not_checked`.

## Salidas

En `out/dna_interface_dictionary/`:

| Archivo | Contenido |
|---|---|
| `contacts.tsv` | una fila por par de átomos proteína–ADN bajo el corte, con contexto k-mer y firma |
| `interface_kmer_dictionary.tsv` | firma/aminoácido → k-mer → tipo de contacto, con frecuencias |
| `residue_base_preferences.tsv` | preferencias descriptivas por residuo proteico |
| `summary.json` | conteos, parámetros, benchmark, límites y errores |

### `contacts.tsv`

Campos obligatorios (en este orden):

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

`distance` está truncada a 4 decimales para que un contacto válido de 3.99995 Å
nunca se muestre como `4.000`; `status=observed` en toda fila de contacto y
`claim_level=structural_contact`.

### `interface_kmer_dictionary.tsv`

```text
entry_type  protein_resname  interface_signature  kmer  kmer_len
contact_type  n_contacts  n_residues  n_pdb  n_chains  frequency
claim_level  status
```

- `entry_type` ∈ {`residue`, `chain_signature`}.
- `n_contacts`: pares de átomos.
- `n_residues`: residuos proteicos únicos que sostienen esos contactos.
- `n_pdb`, `n_chains`: soporte en archivos/cadenas.
- `frequency`: fracción dentro de la clave (`protein_resname` o
  `interface_signature`); se escribe con 6 decimales y las frecuencias por
  clave suman 1 salvo redondeo.

### `residue_base_preferences.tsv`

```text
protein_resname  n_contacts  n_base  n_phosphate  n_sugar
base_fraction  phosphate_fraction  sugar_fraction
n_contacting_residues  n_pdb  n_chains
a_contacts  c_contacts  g_contacts  t_contacts  u_contacts
top_base  top_base_fraction  preference  claim_level  status
```

`preference` describe el grupo de átomos del ADN mayoritario, **no** una
preferencia de secuencia. `top_base` solo se calcula sobre contactos de tipo
`base`.

### `summary.json`

Incluye, entre otros:

- `claim_level=structural_contact`, `status=observed|not_checked`;
- `parameters` (corte, k-mer, ARN, prefiltro, workers);
- `counts` (PDB descubiertos/escaneados/prefiltrados/parseados, con ADN, con
  ARN, con ADN ambiguo, sin ADN, con contactos, cadenas, contactos por tipo,
  k-mers válidos, firmas);
- `contact_types`, `dna_bases`, `protein_residues`, `top_kmers`,
  `top_signatures`, `pdb_ids_observed`;
- `benchmark` (`status=no_gold`, `reference_status=partial`, `gold=false`);
- `limits` y `warnings`;
- `errors` (máximo 20 ejemplos, con conteo total en `counts`);
- `outputs` y `output_rows`.

## Estados y nivel de afirmación

| Estado | Significado |
|---|---|
| `observed` | hay al menos un contacto proteína–ADN bajo el corte |
| `not_checked` | se recorrieron PDB pero no hay ADN, no hay contactos o no se pudo comprobar |

`claim_level=structural_contact` en todas las filas y en el resumen. No se
emiten `specificity`, `affinity`, `in_vivo_binding` ni `canonical_sequence`.
Las etiquetas `base_majority`/`phosphate_majority`/`sugar_majority` son
descriptivas del contacto, no una predicción.

## Opciones

| Opción | Tipo | Defecto | Efecto |
|---|---|---|---|
| `distance_cutoff` | float | `4.0` | corte estricto en Å (1–10) |
| `kmer` | int | `3` | longitud del contexto (1–7) |
| `include_rna` | bool | `false` | incluir cadenas con `U` |
| `include_ambiguous` | bool | `true` | incluir `A/C/G/T` sin ADN explícito |
| `exclude_hydrogen` | bool | `true` | excluir H/D de los contactos |
| `prefilter` | bool | `true` | saltar PDB sin líneas de ácido nucleico |
| `max_files` | int | `0` | 0 = todos; recorta la lista ordenada |
| `workers` | int | `1` | procesos de lectura/parseo (1–16) |

## API

```python
from pathlib import Path

from modules.base import RunContext
from modules.dna_interface_dictionary import (
    find_contacts,
    parse_pdb,
    run_fn,
)

# Ejecución completa: escribe las cuatro salidas.
ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out"),
    config={"distance_cutoff": 4.0, "kmer": 3, "workers": 4},
)
result = run_fn(ctx)
print(result.metrics["counts"])

# Uso de bajo nivel sobre un PDB concreto.
structure = parse_pdb("data/structures/pdb_contacts/1CJG.pdb")
contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
```

Autoprueba del contrato (sin red, sin datos):

```bash
python -m modules --selftest dna_interface_dictionary
```

## Herramientas

- Python 3.10+ y biblioteca estándar: `pathlib`, `csv`, `json`, `re`,
  `dataclasses`, `concurrent.futures`.
- `numpy` **opcional** para vectorizar distancias; si falta, hay *fallback* en
  Python puro.
- Parser PDB propio de columnas fijas; no requiere Biopython.
- `pytest` para las pruebas sintéticas.
- Sin red, sin descargas, sin servicios externos, sin GPU.

## Benchmark

**`partial` / `no_gold`.**

- No existe un gold de interfaces proteína–ADN en este repositorio.
- Los PDB locales son una **referencia parcial y heterogénea**: cristalografía,
  modelos AlphaFold y estructuras preparadas para otros análisis.
- No se calcula F1, accuracy, AUROC ni ninguna métrica supervisada.
- No se declara especificidad ni secuencia canónica.
- Cualquier evaluación futura necesitaría un conjunto curado de interfaces
  positivas/negativas y una definición explícita de contacto; hoy no está.

El `summary.json` lo declara así:

```json
{
  "benchmark": {
    "status": "no_gold",
    "reference_status": "partial",
    "gold": false
  }
}
```

## Corrida local (2026-11-30)

Corrida real sobre `data/**/*.pdb` con `distance_cutoff=4.0`, `kmer=3`,
`include_rna=false`, `include_ambiguous=true`, `exclude_hydrogen=true` y
`workers=8`:

| Métrica | Valor |
|---|---:|
| PDB descubiertos / escaneados | 12.497 |
| PDB prefiltrados sin ácido nucleico | 12.468 |
| PDB parseados con ácido nucleico | 29 |
| PDB con ADN + proteína | 23 |
| PDB con ARN (cualquier cadena) | 6 |
| PDB con ADN ambiguo (`A/C/G/T`) | 1 |
| PDB sin ADN (solo ARN) | 6 |
| PDB con contactos proteína–ADN | 23 |
| PDB fallidos | 0 |
| Instancias de cadena de ácido nucleico | 64 |
| Instancias de cadena de ADN seleccionadas | 53 |
| Instancias de cadena de ARN | 11 |
| Instancias de cadena `ambiguous_dna` | 1 |
| Instancias de cadena proteica en archivos con ADN | 61 |
| Contactos totales | 7.047 |
| Contactos a base | 2.337 |
| Contactos a fosfato | 2.851 |
| Contactos a azúcar | 1.859 |
| Contactos con k-mer completo y válido | 6.914 |
| Cadenas de interfaz (proteína–ADN) | 54 |
| Firmas de interfaz únicas | 41 |
| k-mers únicos (válidos) | 62 |
| Residuos proteicos en contacto | 1.073 |
| Filas del diccionario firma/aminoácido | 1.732 |
| Filas de preferencias por residuo | 35 |
| `pdb_id` distintos observados | 21 |
| Estado | `observed` |
| `claim_level` | `structural_contact` |

Los 29 archivos con ácido nucleico incluyen 23 con ADN y 6 sin ADN (solo
ARN). `8REA` contiene ADN y una cadena ambigua C/G (`dna_polymer=ambiguous_dna`),
no ARN. Las cadenas de ARN no se tabulan por defecto; por eso el conteo de
contactos es de ADN. Los `pdb_id`
incluyen valores de `HEADER` y, cuando el archivo no declara ID, el *stem* del
nombre (`RECEPTOR`, `RECEPTOR_LOCAL`, `RECEPTOR_PREPARADO`), señalado por
`pdb_id_source=filename`. Hay variantes locales de una misma estructura; se
cuentan como archivos distintos y `pdb_path` permite auditarlas. No se declara
especificidad, unión *in vivo* ni secuencia canónica.

## Límites

- Un contacto es una relación geométrica entre átomos, no un enlace ni una
  energía de unión.
- El parser usa el primer modelo y una sola *alternate location* por átomo.
- La orientación 5'→3' es una inferencia geométrica; si falta `O3'`/`O5'`/`P`,
  queda `file_order_unknown`.
- Los k-mers de borde llevan `N` y no entran al diccionario agregado.
- Las cadenas `A/C/G/T` sin `DA/DC/DG/DT` son ambiguas; no se equiparan a ADN
  canónico.
- Las cadenas con `U` son ARN y solo entran con `include_rna=true`.
- Estructuras duplicadas o variantes locales se cuentan como instancias; el
  `pdb_path` permite auditarlas.
- El módulo no corrige numeración, no reconstruye secuencias faltantes y no
  valida la química del PDB.

## Créditos

Los créditos del proyecto, las fuentes de datos y las licencias están en
[`CREDITOS.md`](../../CREDITOS.md). Este módulo **no** modifica ese archivo ni
añade datos: solo lee PDB locales ya presentes. Las estructuras PDB y los
modelos AlphaFold conservan sus créditos y licencias originales.

## Reproducir

```bash
cd dna_poc
python -m modules --selftest dna_interface_dictionary
python -m pytest tests/test_dna_interface_dictionary.py -q
```

Para una corrida completa:

```python
from pathlib import Path
from modules.base import RunContext
from modules.dna_interface_dictionary import run_fn

ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out"),
    config={"workers": 8},
)
result = run_fn(ctx)
print(result.metrics["counts"])
```

No hay commit en esta entrega.

## Herramientas y bases de datos

PDB locales; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_interface_dictionary` |
| `name` | Diccionario de interfaces proteína–ADN |
| `version` | `0.1.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `dna_interface_contacts` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structures` | `data/metabolism/targets/structures` | Directorio de estructuras seleccionadas/descargadas. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `dna_interface_contacts` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `dna_interface_kmer_dictionary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `dna_interface_contacts`.
- **Carpeta de ejecución**: `out/dna_interface_dictionary/<genoma>/` (o `out/dna_interface_dictionary/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `dna_interface_contacts`, `dna_interface_kmer_dictionary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **PDB / wwPDB** (`SRC:pdb`) — estructuras PDB locales (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | PDB local | contactos proteína–ADN | 23 complejos; 7047 contactos; no gold | `docs/DNA_INTERFACE_DICTIONARY.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **8 opciones**: `distance_cutoff`, `kmer`, `include_rna`, `include_ambiguous`, `exclude_hydrogen`, `prefilter`, `max_files`, `workers`.
- Botón de ejecución: «Construir diccionario proteína–ADN»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
