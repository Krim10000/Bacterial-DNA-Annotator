# Recuperación de datos de interfaces proteína–ADN

> **Última modificación:** 2026-11-30
> **Módulo consumidor:** [`dna_interface_dictionary`](../modules/dna_interface_dictionary/README.md)
> **Estado:** completado · datos descargados de RCSB PDB · esta entrega no ejecuta *commit*
> **Nivel de afirmación:** `structural_contact`

## 1. Resumen ejecutivo

El objetivo fue ampliar la cobertura de `dna_interface_dictionary` sin tocar el
módulo ni sus salidas originales. Se hicieron tres cosas:

1. **Inventario local** de todos los archivos de estructura bajo `data/`
   (PDB, `.pdb.gz`, mmCIF/CIF y modelos AlphaFold), con detección de cadenas
   proteicas y de ácido nucleico y deduplicación por PDB ID.
2. **Recuperación desde RCSB PDB** de complejos proteína–ADN de origen
   bacteriano, priorizando sigma factors, factores de transcripción y proteínas
   asociadas al nucleoide (NAP).
3. **Corrida del módulo** sobre la carpeta ampliada, con
   `RunContext.out_root` separado, y comparación con la corrida original.

Resultados principales:

| Métrica | Original (`out/dna_interface_dictionary`) | Ampliado (solo nuevos) | Combinado |
|---|---:|---:|---:|
| Archivos PDB con contactos | 23 | 3.394 | 3.417 |
| PDB ID distintos observados | 21 | 3.394 | 3.415 |
| Contactos proteína–ADN | 7.047 | 1.313.403 | 1.320.450 |
| k-mers válidos únicos | 62 | 100 | 100 |
| Firmas de interfaz únicas | 41 | 7.528 | 7.566 |
| Cadenas de interfaz | 54 | 9.669 | 9.723 |
| Filas del diccionario | 1.732 | 156.082 | no recalculado |

El conjunto ampliado cubre **3.404 archivos PDB nuevos** (4,5 GB) de
**3.281 entradas con al menos una proteína bacteriana** y **481 organismos
bacterianos** distintos a nivel de nombre científico. No se sobrescribió ningún
archivo de `data/structures/pdb_contacts/` ni de `out/dna_interface_dictionary/`.

## 2. Alcance y restricciones respetadas

| Restricción | Cumplimiento |
|---|---|
| No modificar `modules/dna_interface_dictionary` | Sí; checksums SHA-256 verificados antes/después |
| No tocar `out/dna_interface_dictionary` | Sí; checksums SHA-256 verificados |
| No sobrescribir `data/structures/pdb_contacts` | Sí; la descarga fue a `data/structures/pdb_contacts_expanded/` |
| No inventar PDB IDs ni contactos | Sí; todos los IDs vienen de la API RCSB y todos los contactos del parser |
| No hacer *commit* | Sí; no se ejecutó `git commit` |

El módulo se usó como caja negra: no se editó su código, su README ni su
`__init__.py`. La única intervención sobre la salida fue **normalizar el
layout** que impone el módulo (`<out_root>/dna_interface_dictionary/`) a
`<out_root>/`, para espejar `out/dna_interface_dictionary/`; el `summary.json`
ampliado registra esa normalización en `layout_note`.

## 3. Inventario local

Comando:

```bash
cd dna_poc
python tools/structures/fetch_dna_complexes.py inventory \
  --data-root data \
  --out-dir out/dna_interface_data_recovery \
  --workers 16
```

Artefactos:

- `out/dna_interface_data_recovery/local_structure_inventory.tsv` (17.406 filas)
- `out/dna_interface_data_recovery/local_structure_inventory.json`

### 3.1 Formatos y detección

| Formato | Archivos | Con proteína | Con ADN | Proteína + ADN | AlphaFold |
|---|---:|---:|---:|---:|---:|
| `.pdb` | 12.497 | 12.487 | 23 | 23 | 5.447 |
| `.pdb.gz` | 4.909 | 0 | 0 | 0 | 0 |
| mmCIF/CIF | 0 | 0 | 0 | 0 | 0 |
| **Total** | **17.406** | **12.487** | **23** | **23** | **5.447** |

Los 4.909 `.pdb.gz` son nubes de puntos de P2Rank
(`*.pdb_points.pdb.gz`): se inventariaron para no sesgar el conteo de archivos,
pero **no son estructuras completas** y no aportan cadenas. El corpus
estructural real es de 12.497 PDB, el mismo que usa la corrida original.

La detección se hizo por residuos presentes en `ATOM`/`HETATM` (primer modelo):

- proteína: residuos de `AA_RESIDUES` del módulo;
- ADN: `DA/DC/DG/DT` (`dna`);
- ADN ambiguo: `A/C/G/T` sin `DA/DC/DG/DT` (`ambiguous_dna`);
- ARN: cadenas con `U` (`rna`).

### 3.2 Deduplicación y AlphaFold

- 190 archivos tienen un PDB ID inferido (nombre o `HEADER`); 126 IDs únicos.
- 32 IDs aparecen en más de un archivo (64 archivos duplicados), sobre todo
  variantes de benchmark (`101M`, `102L`, …).
- 5.447 archivos son AlphaFold (`afdb/`, prefijo `AF-` o cabecera
  `ALPHAFOLD`); **ninguno** contiene ADN. Son modelos de proteína sola y no
  aportan al diccionario de interfaces.
- No hay mmCIF/CIF locales.

### 3.3 Complejos proteína–ADN locales

Hay **23 archivos** con proteína + ADN, que corresponden a **18 PDB ID únicos**:

```text
1CJG 1EFA 1JWL 1KFV 1KU7 1L1M 1LBG 1LCD 1OSL
1PNR 1TRO 2BJC 2PE5 4MTD 4MTE 6N4C 6TC9 8REA
```

Distribución por carpeta:

| Carpeta | Archivos |
|---|---:|
| `data/structures/pdb_contacts` | 11 |
| `data/allostery/pilot/PurR_hipoxantina` | 4 |
| `data/sigma/complexes/pdb` | 3 |
| `data/allostery/pilot/TrpR_Trp` | 2 |
| `data/sigma/mapping/pdb` | 2 |
| `data/allostery/p2r_test/PurR/visualizations/data` | 1 |

Cinco archivos son variantes locales de las mismas estructuras
(`1PNR`, `1TRO` y receptores preparados). La corrida original los cuenta como
instancias distintas; el inventario conserva ese criterio y añade el PDB ID
para poder deduplicar contra RCSB. Además hay 6 archivos con ARN (sin ADN).

## 4. Recuperación desde RCSB PDB

### 4.1 Fuente y licencia

| Campo | Valor |
|---|---|
| Fuente | RCSB PDB |
| URL | <https://www.rcsb.org/> |
| Búsqueda | <https://search.rcsb.org/rcsbsearch/v2/query> |
| Metadatos | <https://data.rcsb.org/graphql> |
| Descarga | `https://files.rcsb.org/download/{PDB_ID}.pdb` |
| Licencia de los datos | CC0 1.0 Universal (dominio público) |
| Texto CC0 | <https://creativecommons.org/publicdomain/zero/1.0/> |
| Política RCSB | <https://www.rcsb.org/pages/policies> |
| Fecha de descarga | 2026-11-30 (UTC 21:42 primera pasada; 22:08 reintento) |

RCSB distribuye las coordenadas y metadatos de PDB bajo CC0 1.0. Los archivos
conservan su cabecera `HEADER`, `TITLE`, `COMPND`, `REMARK` y demás registros
originales; no se modificaron. La cita recomendada de wwPDB está en
[`CREDITOS.md`](../CREDITOS.md).

### 4.2 Consulta

La consulta combina tres atributos de la API de búsqueda:

```json
{
  "query": {
    "type": "group",
    "logical_operator": "and",
    "nodes": [
      {"attribute": "rcsb_entry_info.polymer_composition",
       "operator": "exact_match", "value": "protein/na"},
      {"attribute": "entity_poly.rcsb_entity_polymer_type",
       "operator": "exact_match", "value": "DNA"},
      {"attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
       "operator": "exact_match", "value": "Bacteria"}
    ]
  },
  "return_type": "entry"
}
```

RCSB devolvió **3.669 entradas**. El filtro es a nivel de entrada: exige al
menos una entidad proteica, al menos una entidad DNA y al menos una fuente
taxonómica dentro de `Bacteria`. Puede haber otras entidades (ARN, proteínas
humanas, ligandos) en la misma entrada.

### 4.3 Deduplicación y descarga

- Se escanearon 17.406 archivos locales y se extrajeron 126 PDB ID.
- **18 IDs** de la consulta ya existían localmente con ADN; se excluyeron para
  no duplicar archivos.
- Quedaron **3.651 candidatos**.
- Se descargaron **3.404 archivos** en
  `data/structures/pdb_contacts_expanded/` (4,5 GB).
- **247 entradas no tienen formato `.pdb`** (`HTTP 404`). Se comprobó en una
  muestra (`10ML`, `6UTV`, `30LF`) que el `.cif` sí existe (`HTTP 200`); son
  estructuras grandes que RCSB no sirve en formato PDB antiguo. No se
  convirtieron porque el módulo solo parsea PDB y la conversión de mmCIF a PDB
  puede perder cadenas/átomos.

Nota de auditoría: en la primera pasada, 11 PDB grandes fueron rechazados por
un validador que solo miraba los primeros 200 KB en busca de `ATOM`; en esos
archivos el primer `ATOM` aparece después de ~290 KB de `REMARK`. Se corrigió
el validador y se recuperaron los 11. El manifest inicial
(`rcsb_protein_dna_bacteria_manifest.initial.tsv`) registra 3.393 descargas y
11 fallos; el manifest final registra 3.404 archivos presentes y 247 no
disponibles.

### 4.4 Priorización

El orden de descarga priorizó, por título/descripción:

| Bucket | Archivos |
|---|---:|
| sigma factor | 307 |
| proteína asociada al nucleoide (NAP) | 56 |
| factor de transcripción | 304 |
| otros | 2.737 |

Los buckets no son excluyentes con las familias: una entrada sigma también
puede ser `polymerase` si el complejo incluye ARN polimerasa.

### 4.5 Metadatos, organismos y familias

Se consultaron metadatos GraphQL para las 3.651 candidatas (0 errores de red).
Para el conjunto presente:

- **3.281 entradas** tienen al menos una proteína con linaje `Bacteria`
  (131 con más de un organismo bacteriano).
- **481 nombres científicos** bacterianos distintos, **169 géneros**.
- 3.368 entradas tienen resolución reportada; mediana 2,8 Å (rango 1,0–19,8 Å).
- Métodos: X-ray 2.153; EM 1.215; NMR 35; múltiple 1.

Géneros bacterianos más frecuentes (conteo de entradas; una entrada puede
aportar varios organismos):

| Género | Entradas |
|---|---:|
| Escherichia | 1.099 |
| Thermus | 244 |
| Bacillus | 227 |
| Streptococcus | 209 |
| Geobacillus | 179 |
| Mycobacterium | 163 |
| Staphylococcus | 94 |
| Streptomyces | 86 |
| Pseudomonas | 80 |
| Haemophilus | 69 |
| Vibrio | 54 |
| Klebsiella | 46 |
| Xanthomonas | 39 |
| Lactococcus | 32 |
| Francisella | 29 |
| Neisseria | 27 |
| Deinococcus | 25 |
| Clostridioides | 25 |
| Mycolicibacterium | 21 |
| Helicobacter | 21 |

Familias descriptivas derivadas de título/descripción (multietiqueta; la suma
supera 3.404):

| Etiqueta | Archivos |
|---|---:|
| other | 977 |
| nuclease_repair | 806 |
| polymerase | 798 |
| restriction_modification | 606 |
| crispr_cas | 372 |
| transcription_factor | 367 |
| sigma_factor | 307 |
| helicase_topoisomerase | 214 |
| recombinase_integrase | 91 |
| nucleoid_associated | 56 |

`other` significa que el texto no activó ninguna regla; **no** significa
“sin función”. Las etiquetas son heurísticas textuales, no Pfam/CATH ni una
curaduría manual.

## 5. Corrida del módulo sobre la carpeta ampliada

### 5.1 Entrada y configuración

```python
from pathlib import Path
from modules.base import RunContext
from modules.dna_interface_dictionary import run_fn

ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out/dna_interface_dictionary_expanded"),
    config={
        "distance_cutoff": 4.0,
        "kmer": 3,
        "include_rna": False,
        "include_ambiguous": True,
        "exclude_hydrogen": True,
        "prefilter": True,
        "workers": 8,
    },
)
result = run_fn(ctx, inputs=Path("data/structures/pdb_contacts_expanded"))
```

La corrida completa está en
`out/dna_interface_data_recovery/interface_expanded_run_final.log`
(969 s en la pasada de 3.393; la pasada final de 3.404 terminó en
1.246,3 s). El módulo escribe en
`<out_root>/dna_interface_dictionary/`; los cuatro archivos se movieron a
`<out_root>/` y se actualizaron las rutas en `summary.json`.

### 5.2 Conteos

| Métrica | Valor |
|---|---:|
| PDB escaneados | 3.404 |
| PDB prefiltrados sin ácido nucleico | 6 |
| PDB parseados con ácido nucleico | 3.398 |
| PDB con ADN + proteína | 3.398 |
| PDB con contactos | 3.394 |
| PDB fallidos | 0 |
| Cadenas de ácido nucleico | 9.941 |
| Cadenas de ADN | 8.850 |
| Cadenas de ARN (no tabuladas) | 1.091 |
| Cadenas `ambiguous_dna` | 131 |
| Cadenas proteicas en archivos con ADN | 12.576 |
| Contactos totales | 1.313.403 |
| Contactos a base | 421.808 |
| Contactos a fosfato | 482.267 |
| Contactos a azúcar | 409.328 |
| Contactos con k-mer válido | 1.186.452 |
| Cadenas de interfaz | 9.669 |
| Firmas únicas | 7.528 |
| k-mers válidos únicos | 100 |
| Residuos proteicos en contacto | 212.193 |
| Filas del diccionario | 156.082 |
| Filas de preferencias | 35 |
| PDB ID distintos observados | 3.394 |

El resumen completo, incluida la lista de los 3.394 archivos con contactos,
está en `out/dna_interface_dictionary_expanded/summary.json`.

### 5.3 Diez archivos sin contactos

De los 3.404 archivos, 10 no produjeron contactos con corte 4,0 Å:

- **6 archivos** usan nucleótidos modificados que el módulo no reconoce:
  `7DA`, `7GU` y `DN` (`7Z5Y`, `7Z6A`, `7Z6K`, `8SV3`, `8SV4`, `9OJ0`).
  El prefiltro los descarta porque no contienen `DA/DC/DG/DT/A/C/G/T/U`.
- **4 archivos** sí tienen ADN canónico y proteína, pero la distancia mínima
  es mayor que 4,0 Å: `6TUP` (4,54 Å), `9N8L` (4,79 Å), `9N8T` (5,68 Å) y
  `9N8V` (4,15 Å). No hay contacto bajo el corte, no es un error de parseo.

## 6. Cobertura combinada

La carpeta ampliada es **aditiva**: los 18 PDB ID locales se excluyeron de la
descarga. Por tanto, los contactos originales y los ampliados no se solapan.

| Métrica | Original | Ampliado | Combinado |
|---|---:|---:|---:|
| Archivos con contactos | 23 | 3.394 | 3.417 |
| PDB ID distintos | 21 | 3.394 | 3.415 |
| Contactos | 7.047 | 1.313.403 | 1.320.450 |
| Contactos a base | 2.337 | 421.808 | 424.145 |
| Contactos a fosfato | 2.851 | 482.267 | 485.118 |
| Contactos a azúcar | 1.859 | 409.328 | 411.187 |
| Firmas únicas | 41 | 7.528 | 7.566 |
| k-mers válidos únicos | 62 | 100 | 100 |

Los k-mers combinados son 100 porque el conjunto ampliado ya contiene los 62
originales (los 3-mers posibles sobre A/C/G/T/U son 125; el corpus observa 100).
Las firmas combinadas no son una suma: se calculó la unión de las cadenas de
firma de ambos `contacts.tsv`; 3 firmas aparecen en los dos conjuntos.

No se recalculó un diccionario agregado combinado: las frecuencias por clave
requieren re-agregar todos los contactos. Los dos diccionarios separados
(`out/dna_interface_dictionary/interface_kmer_dictionary.tsv` y
`out/dna_interface_dictionary_expanded/interface_kmer_dictionary.tsv`) son
válidos por separado. El conteo combinado de contactos y la unión de firmas
están en `out/dna_interface_data_recovery/combined_stats.json`.

### 6.1 Uso previsto y no permitido

El diccionario ampliado es un **canal estructural** que puede apoyar tareas
posteriores de asignación motivo–TF y de consenso vectorial, porque aporta
pares residuo–k-mer observados en complejos reales. No permite por sí solo:

- decidir qué ORF del genoma es el factor de transcripción;
- cerrar un lazo regulatorio;
- demostrar especificidad, afinidad o unión *in vivo*;
- declarar una secuencia canónica de unión.


## 7. Archivos y comandos

### 7.1 Archivos creados

| Ruta | Contenido |
|---|---|
| `tools/structures/fetch_dna_complexes.py` | inventario local + búsqueda, metadatos y descarga RCSB |
| `docs/DNA_INTERFACE_DATA_RECOVERY.md` | este documento |
| `data/structures/pdb_contacts_expanded/*.pdb` | 3.404 PDB nuevos |
| `out/dna_interface_dictionary_expanded/contacts.tsv` | contactos de los nuevos complejos |
| `out/dna_interface_dictionary_expanded/interface_kmer_dictionary.tsv` | diccionario ampliado |
| `out/dna_interface_dictionary_expanded/residue_base_preferences.tsv` | preferencias por residuo |
| `out/dna_interface_dictionary_expanded/summary.json` | conteos, límites y lista de PDB |
| `out/dna_interface_data_recovery/local_structure_inventory.tsv` | inventario de 17.406 archivos |
| `out/dna_interface_data_recovery/local_structure_inventory.json` | resumen del inventario |
| `out/dna_interface_data_recovery/rcsb_protein_dna_bacteria_manifest.tsv` | manifest final (3.404 presentes + 247 no disponibles) |
| `out/dna_interface_data_recovery/rcsb_protein_dna_bacteria_manifest.initial.tsv` | primera pasada (3.393 descargas) |
| `out/dna_interface_data_recovery/rcsb_protein_dna_bacteria_metadata.tsv` | metadatos de las 3.651 candidatas |
| `out/dna_interface_data_recovery/rcsb_fetch_provenance.json` | fuente, consulta, fecha, licencia y conteos |
| `out/dna_interface_data_recovery/bacterial_organisms.json` | organismos bacterianos y géneros |
| `out/dna_interface_data_recovery/downloaded_breakdown.json` | métodos, familias, resolución |
| `out/dna_interface_data_recovery/combined_stats.json` | métricas original + ampliado |

### 7.2 Reproducir

```bash
cd dna_poc

# 1) Inventario local (sin red).
python tools/structures/fetch_dna_complexes.py inventory \
  --data-root data \
  --out-dir out/dna_interface_data_recovery \
  --workers 16

# 2) Búsqueda + metadatos + descarga (red).
python tools/structures/fetch_dna_complexes.py fetch \
  --data-root data \
  --out-dir data/structures/pdb_contacts_expanded \
  --meta-dir out/dna_interface_data_recovery \
  --workers 12
```

La descarga es idempotente: si el `.pdb` ya existe, no lo reescribe; el manifest
lo marca `skipped_existing`. La carpeta de destino se excluye del escaneo de
IDs locales para que una re-ejecución no confunda lo descargado con datos
previos.

## 8. Límites

- Un **contacto** es un par de átomos proteína–ADN a distancia euclídea
  estrictamente menor que 4,0 Å. No es un enlace, una energía ni una prueba de
  especificidad, afinidad o unión *in vivo*.
- El corpus es estructural y heterogéneo: cristalografía, criomicroscopía,
  NMR, modelos y complejos grandes. No hay gold ni métricas supervisadas.
- Solo se procesó formato **PDB**. 247 entradas solo tienen mmCIF/CIF y no se
  convirtieron; el módulo no parsea mmCIF.
- Los nucleótidos modificados (`7DA`, `7GU`, `DN`, …) no se reconocen como ADN;
  seis entradas quedan fuera por esta razón.
- El parser usa el **primer modelo** y una sola *alternate location* por átomo.
  Estructuras con varios modelos (NMR) pierden los restantes.
- La orientación 5'→3' del k-mer es una inferencia geométrica (`O3'`/`O5'`/`P`);
  si falta, queda `file_order_unknown`.
- El k-mer es de 3 residuos y no se reconstruyen secuencias faltantes ni se
  corrigen numeraciones.
- Los organismos provienen de `rcsb_entity_source_organism` por entidad
  proteica. Una entrada puede mezclar proteína bacteriana con proteína
  eucariota, ARN o ADN sintético; el filtro Bacteria es a nivel de entrada, no
  de cadena.
- Las familias son etiquetas textuales heurísticas (título/descripción), no
  Pfam/CATH.
- Los datos descargados están bajo `data/**` y `out/**`, rutas ignoradas por
  `.gitignore`; no se hicieron *commits*.
- La corrida ampliada no reemplaza ni modifica la salida original; para usar
  ambas hay que leer los dos directorios o re-agregar los contactos.

## 9. Verificación

Se registraron checksums SHA-256 antes de empezar y se comprobaron al final:

```bash
sha256sum -c .scratch/interface_baseline.sha256
# modules/dna_interface_dictionary/module.py: OK
# modules/dna_interface_dictionary/__init__.py: OK
# modules/dna_interface_dictionary/README.md: OK
# out/dna_interface_dictionary/contacts.tsv: OK
# out/dna_interface_dictionary/interface_kmer_dictionary.tsv: OK
# out/dna_interface_dictionary/residue_base_preferences.tsv: OK
# out/dna_interface_dictionary/summary.json: OK
```

Los checksums están en `.scratch/interface_baseline.sha256` (archivo local de
trabajo, ignorado por git). La carpeta `out/dna_interface_dictionary/` conserva
las cuatro salidas originales; la carpeta ampliada es independiente.

## 10. Créditos y licencias

- **RCSB PDB / wwPDB**: estructuras y metadatos, CC0 1.0.
  <https://www.rcsb.org/> · <https://www.wwpdb.org/>.
- **AlphaFold DB**: los 5.447 modelos locales de `data/structures/afdb` no se
  usaron para el diccionario (no contienen ADN); conservan la licencia CC BY 4.0
  de AlphaFold DB y sus créditos originales.
- **P2Rank**: los `.pdb_points.pdb.gz` son artefactos de P2Rank y no se usaron
  como estructuras.
- El resto de fuentes, licencias y citas del proyecto está en
  [`CREDITOS.md`](../CREDITOS.md). Este trabajo no modifica ese archivo.

## 11. Estado final

- Inventario local: **17.406** archivos clasificados; **23** complejos
  proteína–ADN locales (**18** PDB ID).
- RCSB: **3.669** entradas bacterianas proteína–ADN; **18** excluidas por
  duplicado local; **3.404** PDB nuevos descargados; **247** solo en mmCIF.
- Módulo: **3.394** archivos con contactos, **1.313.403**
  contactos, **100** k-mers válidos, **7.528** firmas.
- Combinado: **1.320.450** contactos y **7.566** firmas.
- Sin cambios en el módulo ni en la salida original; esta entrega no ejecuta *commit*.
