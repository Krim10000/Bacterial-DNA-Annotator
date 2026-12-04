# Dominios HMMER/Pfam para proteínas desconocidas

## Qué hace

`scripts/sigma/110_hmmer_domains.py` es un escaneo reusable: recibe **cualquier
FASTA de proteínas** y **cualquier panel HMM**, corre `hmmsearch` con
`nice -n 19` y como máximo `--jobs` hilos (2 por defecto), y devuelve una fila
por dominio que pasa el umbral:

```text
accession   dominio Pfam   e-value   bitscore   from-to
```

Si una secuencia no tiene hit **no se le asigna familia**. No hay heurística
por nombre, por similitud ni por descripción: `domains.tsv` solo contiene
modelos Pfam que HMMER reportó, y las accesiones sin hit quedan listadas en
`summary.json:sequences_without_hits`.

No usa GPU, no usa red y no requiere `hmmpress`: `hmmsearch` acepta el panel
multimodelo tal como está (motivo por el que no se usa `hmmscan`, que sí
necesitaría una base presionada).

## Requisitos

- HMMER 3.x con `hmmsearch` en `PATH` (probado con HMMER 3.3.2, Nov 2020).
- `nice` en `PATH`.
- Python >= 3.10 (sin dependencias extra).
- Paneles: `data/db/pfam/panel_focus.hmm` (18 modelos, 1,6 MB) y
  `data/allostery/work/tf_domains.hmm` (299 modelos, 13 MB). Los dos tienen
  línea `GA` en todos sus modelos.

## Uso

```bash
# Prueba corta: primeras 20 proteínas de K-12 contra el panel de foco
python scripts/sigma/110_hmmer_domains.py \
  --fasta data/regulation/ecoli_k12/proteins.faa \
  --panel data/db/pfam/panel_focus.hmm \
  --out data/sigma/hmmer_domains/k12_focus_limit20 \
  --limit 20 --jobs 2

# Panel de dominios de factores de transcripción
python scripts/sigma/110_hmmer_domains.py \
  --fasta data/regulation/ecoli_k12/proteins.faa \
  --panel data/allostery/work/tf_domains.hmm \
  --out data/sigma/hmmer_domains/k12_tf_limit20 \
  --limit 20 --jobs 2

# Proteoma completo (K-12 son 4.300 secuencias; ver coste abajo)
python scripts/sigma/110_hmmer_domains.py \
  --fasta data/regulation/ecoli_k12/proteins.faa \
  --panel data/db/pfam/panel_focus.hmm \
  --out data/sigma/hmmer_domains/k12_focus_full \
  --jobs 2

# Sin HMMER: chequeos internos de parser, umbral y comando
python scripts/sigma/110_hmmer_domains.py --selftest
```

| Opción | Efecto |
|---|---|
| `--fasta RUTA` | FASTA de proteínas; acepta `.gz`. Obligatorio salvo `--selftest`. |
| `--panel RUTA` | Panel HMM descomprimido (def: `data/db/pfam/panel_focus.hmm`). |
| `--out DIR` | Directorio donde se escriben `domains.tsv` y `summary.json`. |
| `--jobs N` | Hilos de `hmmsearch --cpu` (def: `2`). No es paralelismo por modelo. |
| `--limit N` | Escanea solo las **primeras N** secuencias (def: `0` = todas). |
| `--cut` | `auto` (def), `ga`, `evalue` o `none`. |
| `--evalue X` | Corte para `--cut evalue` (def: `1e-5`). |
| `--timeout S` | Segundos antes de matar el grupo de procesos (def: `1800`; `0` = sin límite). |
| `--selftest` | Chequeos sin ejecutar HMMER. |

`--limit` no es un muestreo aleatorio: toma el orden del FASTA. Para un
inventario completo hay que omitirlo.

## Salidas

### `domains.tsv`

Una fila por dominio reportado. Si no hay ningún hit, el archivo tiene solo la
cabecera (no se rellena con filas vacías ni familias inventadas).

| Columna | Significado |
|---|---|
| `accession` | primer token de la cabecera FASTA (lo que HMMER usa como `target name`) |
| `domain` | nombre del modelo Pfam; es la familia/dominio reportado |
| `pfam_acc` | accesión Pfam con versión (p. ej. `PF00303.26`) |
| `evalue` | `i-Evalue` del dominio (significancia de ese dominio) |
| `bitscore` | score del dominio |
| `from`, `to` | coordenadas `ali_from`/`ali_to` en la proteína, 1-based e inclusivas |
| `hmm_from`, `hmm_to` | coordenadas en el modelo HMM |
| `env_from`, `env_to` | coordenadas del envelope |
| `full_evalue`, `full_bitscore` | e-value y score de la secuencia completa |
| `seq_len`, `hmm_len` | longitud de la proteína y del modelo |
| `domain_index`, `n_domains` | índice del dominio y total de dominios de ese modelo en esa proteína |
| `accuracy` | precisión media de la alineación (columna `acc` de HMMER) |

`evalue` **no** es el e-value de la secuencia completa: para eso están
`full_evalue`/`full_bitscore`. Los bitscores no son comparables entre familias
distintas.

### `summary.json`

Metadatos de la corrida y, sobre todo, la separación explícita entre hits y
no-hits:

- `status`, `version`, `generated_at`, `elapsed_seconds`.
- `tool`: `hmmsearch`, versión, `nice: 19`, `cpu`, `timeout_seconds`.
- `inputs`: rutas, SHA-256, secuencias de origen y escaneadas, `limit`,
  modelos del panel, modelos con GA, duplicados y secuencias vacías.
  Cuando se recorta o se descomprime, el subconjunto escaneado es temporal:
  `scanned_fasta` queda en `null` y `scanned_sha256` identifica su contenido.
- `thresholds`: modo efectivo (`ga`, `evalue` o `none`), razón y descripción.
- `counts`: dominios, secuencias con hit, secuencias sin hit, familias.
- `families`: por familia, `pfam_acc`, `n_hits`, `n_sequences`,
  `best_evalue`, `best_bitscore`.
- `sequences_without_hits`: accesiones sin ningún hit, en el orden escaneado.
- `no_hit_policy`: recordatorio de que sin hit no se asigna familia.
- `run.command`: invocación exacta. El `domtblout` vive en un temporal que se
  borra al terminar; para repetir se usa la misma línea de CLI.

## Umbrales

`--cut auto` (por defecto) usa `--cut_ga` cuando **todos** los modelos del
panel tienen línea `GA` (los dos paneles locales la tienen). Si el panel no
tiene GA completo, cae a `-E 1e-5 --domE 1e-5` y lo deja escrito en
`summary.json:thresholds.reason`; no cambia de umbral en silencio.

- `--cut ga`: GA curado por Pfam. Si falta GA en algún modelo, falla con error
  en vez de aplicar GA parcial.
- `--cut evalue`: usa `--evalue` tanto para secuencia (`-E`) como para dominio
  (`--domE`).
- `--cut none`: deja los defaults de HMMER (E <= 10); útil para explorar, no
  para informar un catálogo.

Un hit es presencia de dominio según el panel y el umbral. **No** es una
anotación funcional ni una predicción de mecanismo.

## Resultados reales

Máquina de la sesión: 8 CPUs, Python 3.10.12, HMMER 3.3.2, `nice -n 19`,
`--cpu 2`. La carga del host llegó a ~22 durante las mediciones; como el
proceso corre con nice 19, los tiempos bajo contención son bastante peores y
no son comparables entre corridas. Los conteos sí son estables.

| Corrida | Panel (modelos) | `--limit` | Secuencias escaneadas | Dominios | Secuencias con hit | Sin hit | Tiempo observado |
|---|---|---:|---:|---:|---:|---:|---:|
| K-12 foco | `panel_focus` (18) | 20 | 20 de 4.300 | 0 | 0 | 20 | 0,25–0,49 s |
| K-12 TF | `tf_domains` (299) | 20 | 20 de 4.300 | 2 | 1 | 19 | 3,9–24,8 s |
| K-12 foco completo | `panel_focus` (18) | 0 | 4.300 de 4.300 | 12 | 12 | 4.288 | 2,7–8,8 s |

La corrida completa de K-12 con el panel de foco se hizo porque tardó pocos
segundos; el panel TF completo **no** se corrió (299 modelos × 4.300
secuencias es un orden de magnitud mayor y no era necesario para esta tarea).

### Prueba pedida: K-12 `--limit 20` con el panel de foco

`data/sigma/hmmer_domains/k12_focus_limit20/`:

- 20 secuencias escaneadas de 4.300; 18 modelos; umbral GA.
- **0 dominios**, 0 secuencias con hit, **20 sin hit**.
- `domains.tsv` contiene solo la cabecera.
- `summary.json` lista las 20 accesiones en `sequences_without_hits`.

No es un fallo: las primeras 20 proteínas del FASTA (thrA, thrB, thrC, …) no
pertenecen a las 18 familias del panel de foco. El resultado correcto es
"sin hit", no una familia inventada. De hecho, las primeras 400 secuencias
tampoco dieron hit con este panel; los aciertos aparecen más adelante en el
orden genómico (ver corrida completa).

### Control con hits: K-12 `--limit 20` con `tf_domains`

`data/sigma/hmmer_domains/k12_tf_limit20/`: 2 dominios en una sola proteína
(NP_414561.1, un regulador LysR), 19 secuencias sin hit.

| accession | dominio | Pfam | i-Evalue | bitscore | from–to |
|---|---|---|---:|---:|---:|
| NP_414561.1 | HTH_1 | PF00126.35 | 5e-20 | 61,8 | 9–67 |
| NP_414561.1 | LysR_substrate | PF03466.26 | 4e-13 | 39,5 | 98–286 |

### Proteoma completo K-12 con el panel de foco

`data/sigma/hmmer_domains/k12_focus_full/`: 4.300 secuencias, 12 dominios en
12 secuencias, 4.288 sin hit, 3 familias.

| Familia | Pfam | Dominios | Secuencias | Mejor e-value | Mejor bitscore |
|---|---|---:|---:|---:|---:|
| Sulfatase | PF00884.30 | 10 | 10 | 2,1e-77 | 258,5 |
| Thymidylat_synt | PF00303.26 | 1 | 1 | 1,7e-132 | 438,4 |
| Thymidylate_kin | PF02223.24 | 1 | 1 | 2,1e-61 | 204,8 |

Control puntual: NP_417304.1 (thyA) da `Thymidylat_synt` con
`from–to = 2–264`, e-value `1,7e-132` y bitscore `438,4`; la secuencia tiene
264 residuos, así que las coordenadas cubren el dominio completo.

## Pruebas

`tests/test_hmmer_domains.py` no necesita HMMER para importarse. Cubre parser
de `domtblout`, política de no inventar familia, construcción del comando
(`nice -n 19`, `--cpu 2`, umbral), detección de GA, `--limit`, gzip, FASTA
vacío y panel inválido. Los dos tests de integración usan HMMER real y se
saltan si faltan `hmmsearch`, `nice`, el panel o el FASTA.

```bash
python -m pytest tests/test_hmmer_domains.py -q
# 18 passed (≈1 s con carga baja; hasta ≈8 s con carga alta)

# Sin HMMER/nice en PATH: se saltan los tres de integración y el de timeout
# 14 passed, 4 skipped
```

## Límites

- **Cobertura del panel**: el universo es el panel, no Pfam completo. Los
  paneles locales tienen 18 y 299 modelos; un no-hit solo significa "no está
  en este panel". No usar el resultado como ausencia de función.
- **Umbral**: GA es el corte curado de Pfam y es el modo por defecto. Con
  `--cut evalue` el corte lo elige el usuario; con `--cut none` HMMER reporta
  hasta E <= 10 y hay que filtrar aguas abajo.
- **Coordenadas**: `from`/`to` son de la alineación (`ali`), 1-based e
  inclusivas. Para recortar la región de un dominio suele convenir el
  envelope (`env_from`/`env_to`), también incluido.
- **Paralelismo**: `hmmsearch --cpu N` reparte las **secuencias target**, no
  los modelos. Un panel de 299 modelos sigue procesando los modelos en
  serie; por eso 20 secuencias con `tf_domains` cuestan segundos de arranque
  aunque sean pocas. `--jobs 2` no acelera 299 modelos entre sí.
- **`--limit`**: primeras N del FASTA, no aleatorio. El orden genómico
  sesga: con el panel de foco, las primeras 20 (y 400) no tienen hit y el
  proteoma completo sí.
- **Coste**: K-12 foco completo 2,7–8,8 s; `tf_domains` completo no se corrió.
  Para un panel grande y un proteoma completo conviene lanzarlo aparte con
  `--timeout` y verificarlo; no encadenar muchas corridas con `--jobs > 2`.
- **Recursos**: `nice -n 19`, 2 hilos por defecto, sin GPU y sin red. El
  timeout (30 min) mata el grupo de procesos para no dejar `hmmsearch`
  colgado. Los temporales (subconjunto FASTA y `domtblout`) se borran al
  terminar.
- **Accesiones Kaggler**: `data/sigma/structures/kaggler_catalog.tsv` tiene
  2.223 accesiones con longitud y metadatos, pero **no hay un FASTA de todas
  ellas**. El catálogo no es una base de secuencias y este script no extrae
  SEQRES ni descarga UniProt: el FASTA de consulta lo tiene que aportar quien
  lo use. Hay 1.735 PDB locales en `data/sigma/structures/pdb/`, pero no un
  FASTA unificado.
- **Proteomas**: solo `data/regulation/ecoli_k12/proteins.faa` está en
  `data/regulation/` (4.300 secuencias). El script acepta cualquier FASTA;
  otros genomas con `proteins.faa` están en otras rutas del proyecto.
- **Duplicados y vacíos**: si el FASTA tiene accesiones repetidas, HMMER
  reporta el mismo `target name` para todas y la tabla no las distingue;
  `summary.json` lo cuenta y avisa por stderr. Las secuencias vacías se
  cuentan y se pasan a HMMER (no generan hit).
- **Panel comprimido**: se acepta FASTA `.gz`, pero el panel HMM debe estar
  descomprimido.

## Archivos

- [`scripts/sigma/110_hmmer_domains.py`](../scripts/sigma/110_hmmer_domains.py)
- [`tests/test_hmmer_domains.py`](../tests/test_hmmer_domains.py)
- Salidas de ejemplo (ignoradas por git, `data/**`):
  - `data/sigma/hmmer_domains/k12_focus_limit20/`
  - `data/sigma/hmmer_domains/k12_tf_limit20/`
  - `data/sigma/hmmer_domains/k12_focus_full/`

---

_Última modificación: 2026-11-26._
