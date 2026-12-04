# Clustering estructural y templates con Foldseek

Script: [`scripts/sigma/111_foldseek_clusters.py`](../scripts/sigma/111_foldseek_clusters.py)
Tests: [`tests/test_foldseek_clusters.py`](../tests/test_foldseek_clusters.py)
Muestra: [`data/sigma/foldseek_clusters/sample_10/`](../data/sigma/foldseek_clusters/sample_10/)

## Objetivo

Agrupar las estructuras Kaggler/ESMFold por **fold** y buscar templates
estructurales PDB/AlphaFold. El resultado es evidencia estructural para
revisión; **no asigna función** ni anota dominios, ligandos o sitios activos.

## Qué hace

1. Selecciona PDBs de `data/sigma/structures/pdb/*.pdb`.
2. Si una accesión del catálogo
   (`data/sigma/structures/kaggler_catalog.tsv`, 2.223 entradas) todavía no
   está extraída, la lee del zip de `data/Kaggler` con `StructureStore` y la
   escribe en un directorio temporal. No modifica las estructuras ni el
   catálogo de entrada.
3. Crea una base Foldseek (`createdb`) y agrupa con `cluster`
   (`-c 0.8`, `--cov-mode 0`, `--min-seq-id 0`, `--cluster-mode 0`).
4. Extrae representantes (`createsubdb`) y puntúa cada miembro contra su
   representante (`search` + `convertalis`): TM-score aproximado, lDDT,
   identidad y longitud alineada.
5. Busca hasta 5 templates por estructura contra
   `data/db/foldseek_swissprot` y escribe `templates.tsv`.

Todos los comandos pesados se ejecutan con `nice -n 19`, `--threads 2` y sin
GPU. El script corre en foreground; no lanza procesos en background.

## Uso

```bash
# Validación de lógica pura (no requiere Foldseek)
python scripts/sigma/111_foldseek_clusters.py --selftest

# Muestra de 10 estructuras + templates (la que se documenta abajo)
python scripts/sigma/111_foldseek_clusters.py \
  --limit 10 --threads 2 \
  --out data/sigma/foldseek_clusters/sample_10

# Solo clustering, sin templates (mucho más rápido)
python scripts/sigma/111_foldseek_clusters.py \
  --limit 20 --threads 2 --skip-templates \
  --out data/sigma/foldseek_clusters/sample_20_clusters

# Lote independiente por offset (cada lote se clusteriza por separado)
python scripts/sigma/111_foldseek_clusters.py \
  --offset 200 --limit 200 --threads 2 --skip-templates \
  --out data/sigma/foldseek_clusters/batch_200

# Corrida completa: 2.223 estructuras (NO ejecutada; ver coste)
python scripts/sigma/111_foldseek_clusters.py \
  --threads 2 --out data/sigma/foldseek_clusters/full
```

Flags útiles:

| Flag | Default | Uso |
|---|---|---|
| `--limit N` | `0` (todas) | primeras N accesiones ordenadas |
| `--offset N` | `0` | saltar N accesiones (lotes) |
| `--threads N` | `2` | threads de Foldseek |
| `--no-catalog` | catálogo activo | usar solo PDBs ya extraídos |
| `--skip-templates` | templates activos | clustering solamente |
| `--template-db` | `data/db/foldseek_swissprot` | base Foldseek de templates |
| `--max-templates` | `5` | hits por query |
| `--coverage` | `0.8` | cobertura mínima (`-c`) |
| `--min-seq-id` | `0.0` | `0` agrupa por fold; subirlo exige más identidad |
| `--timeout` | `0` | timeout por comando en segundos |
| `--keep-work` | off | conserva DBs temporales (debug) |

## Salidas

### `clusters.tsv`

| Columna | Significado |
|---|---|
| `accession` | accesión de la estructura |
| `cluster` | `C0001`, `C0002`, … ordenado por tamaño y representante |
| `representative` | accesión representante del cluster |
| `cluster_size` | número de miembros |
| `tm_score` | `alntmscore` de Foldseek (aproximado) |
| `lddt` | lDDT estructural del alineamiento |
| `fident` | identidad de secuencia del alineamiento |
| `alnlen` | longitud alineada |
| `prob` | probabilidad de Foldseek |

Los singletons reciben scores de auto-alineamiento definicionales
(TM = 1, lDDT = 1, identidad = 1) y `alnlen` = número de CAs. No son evidencia
externa: solo indican que el cluster tiene un único miembro.

### `templates.tsv`

`query, target, prob, fident, alnlen, evalue, bits`.

Los `target` de la base local son modelos **AlphaFold** (`AF-...`). Para usar
PDB100 u otra base, crear una DB Foldseek y pasarla con `--template-db`.

### `summary.json`

Incluye `status`, `inputs` (disponibles/seleccionadas/desde zip/omitidas),
`parameters`, `resources` (`threads`, `nice`, `gpu`), `foldseek.version`,
`timings_seconds`, `outputs` (conteos de clusters, singletons, templates) y
`limits`.

### `foldseek.log`

Comandos exactos ejecutados y stderr de Foldseek. Sirve para auditar que todos
los pasos pesados llevan `nice -n 19` y `--threads 2`.

## Muestra ejecutada (10 estructuras)

Comando:

```bash
python scripts/sigma/111_foldseek_clusters.py \
  --limit 10 --threads 2 \
  --out data/sigma/foldseek_clusters/sample_10
```

Entorno: 8 cores, `nice -n 19`, 2 threads, sin GPU, load average ≈ 28 durante
la corrida. Los tiempos son **cota superior** de este entorno cargado.

Resultado (2026-11-26):

| Métrica | Valor |
|---|---|
| estructuras seleccionadas | 10 de 2.223 |
| leídas desde zip | 1 |
| omitidas | 0 |
| clusters | 9 |
| singletons | 8 |
| clusters multi-miembro | 1 (2 estructuras) |
| filas de templates | 33 |
| queries con al menos un template | 8 / 10 |
| tiempo total | **400,6 s** (≈ 6,7 min) |

Tiempos por etapa:

| Etapa | Segundos |
|---|---:|
| `createdb` | 0,16 |
| `cluster` | 50,61 |
| `createtsv` | 0,22 |
| `createsubdb` (representantes) | 0,05 |
| `search` miembros vs representantes | 12,53 |
| `convertalis` miembros | 0,08 |
| `search` templates vs SwissProt | **335,47** |
| `convertalis` templates | 1,18 |
| **total** | **400,61** |

El 84 % del tiempo se fue en la búsqueda de templates. Sin templates, la misma
muestra tarda del orden de un minuto en este entorno.

Cluster multi-miembro encontrado:

```text
A0PMY7  C0001  A0QMC8  size=2  tm=0.707  lddt=0.625  fident=0.228  alnlen=254
A0QMC8  C0001  A0QMC8  size=2  tm=1.004  lddt=1.000  fident=1.000  alnlen=252
```

Es el caso buscado: dos estructuras con solo 22,8 % de identidad de secuencia
quedan en el mismo fold por similitud estructural.

Mejor template de la muestra:

```text
A0PV26 -> AF-B8ZUB0-F1-model_v6  prob=1.000  fident=0.434
       alnlen=246  evalue=3.176e-30  bits=1001
```

## Coste y límites

- **No se corrió completo.** 2.223 estructuras con 2 threads y `nice -n 19`
  exceden una sesión razonable.
- Extrapolación cruda de templates: 335,47 s / 10 queries ≈ 33,5 s/query;
  2.223 queries ≈ **20,7 h** en este entorno cargado. Una máquina descargada
  y más threads baja el costo, pero el requisito de esta tarea es 2 threads.
- El clustering completo no se midió; crece con el número de estructuras y
  puede sumar varias horas. Conviene correr primero `--skip-templates` para
  validar clusters y después templates por lotes.
- Cada lote con `--offset/--limit` se clusteriza de forma **independiente**;
  los IDs `C####` no son globales entre lotes. Para clusters globales hace
  falta una sola corrida sobre todas las estructuras.
- La base de templates actual (`data/db/foldseek_swissprot`, ~2,4 GB,
  ~590.183 estructuras) contiene modelos AlphaFold, no PDB100.
- Disco temporal estimado para la corrida completa: ~0,5 GB de DB de consulta
  más temporales de Foldseek. La muestra deja solo ~20 KB en `--out` y borra
  el workdir.
- `tm_score` es `alntmscore` aproximado de Foldseek; puede superar 1,00
  (p. ej. 1,019). No es un TM-score global exacto.
- `--min-seq-id 0` prioriza fold; subirlo produce clusters más estrictos.
  `-c 0.8 --cov-mode 0` exige cobertura de query y target.
- Si la DB de templates no existe o falla, el script conserva los clusters y
  deja `templates.tsv` solo con encabezado; el estado queda en
  `summary.json.parameters.templates_status`.
- La muestra son las **primeras 10 accesiones** ordenadas, no una muestra
  aleatoria estratificada. No usar sus proporciones como estimación del
  dataset completo.
- No asigna función. Un template estructural es una hipótesis de fold, no una
  anotación funcional.

## Tests

```bash
python -m pytest tests/test_foldseek_clusters.py -q
```

Cobertura:

- selftest y prefijo `nice -n 19`;
- asignación determinista de clusters y deduplicación;
- parseo de `createtsv`, `convertalis` y templates;
- selección de PDBs, `--offset`/`--limit` y descarte de PDBs sin CAs;
- end-to-end con 2 PDBs reales y `--skip-templates` (se salta si `foldseek` o
  `nice` no están instalados).

La prueba end-to-end tardó ~73 s en el entorno cargado; en una máquina
descargada debería ser bastante más rápida. Las 12 pruebas puras pasan en
menos de un segundo (13 tests en total).

---

_Última modificación: 2026-11-26._
