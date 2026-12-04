# `sigma_general`: promotor-primero + TF-primero

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI/CLI · **Orden:** 36 · **Categoría:** regulación
> **Estado:** experimental (v1.3.0) · CPU · TREEMM/FIMO opcionales
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/SIGMA_GENERAL_IMPLEMENTATION.md`](../../docs/SIGMA_GENERAL_IMPLEMENTATION.md).

## Qué hace

Para cada operón:

1. **Rama A — promotor.** Carga el **inventario de sigmas de la especie**
   (`data/sigma/<genoma>/sigma_factors.tsv`) y obtiene qué `sigma_type` existen
   realmente. Extrae una ventana upstream (~300 nt) y la puntúa con las 6 PWMs
   de referencia de RegulonDB y con el enriquecimiento de 6-mers frente a
   shuffles + regiones codificantes. Las PWMs de referencia son **prior y
   discriminador**, no verdad de la especie: solo un `sigma_type` presente en
   el inventario puede llamarse `known_sigma` con
   `sigma_source=species_inventory`. Un sigma ausente del inventario no se
   nombra; si no hay inventario, la evidencia se marca
   `sigma_source=reference_only`. Si hay TREEMM, descubre clases de motivo y las
   asigna al promotor (`treemm_motif`). Sin PWM de la especie, el promotor puede
   quedar `novel_learned`, `novel_kmer`, `novel_treemm` o `unresolved`;
   **nunca se inventa un nombre de sigma**.
2. **Rama B — TFBS.** Construye el inventario de TF desde
   `tf_candidates/<genoma>/tf_candidates.tsv` y/o `regulon.json`. Si hay PWM,
   escanea ambas hebras, calcula p-valor empírico y FDR por promotor. Si no hay
   PWM, emite `no_pwm`.
3. **Rama C — PWMs aprendidas (`novel_learned`).** Si existe
   `out/sigma_pwm_learning/<genoma>/learned_pwms.tsv`, carga las filas
   `status=learned`, escanea las mismas ventanas en ambas orientaciones y
   calcula p-valor empírico contra shuffles + FDR por promotor. Un hit
   significativo produce `motif_type=novel_learned`,
   `motif_id=learned:<motif_class>` y `pwm_source=learned`. Es una rama
   **adicional**: no reemplaza `known_sigma` y **no asigna `sigma_type`**.
   Si el archivo no existe, solo se emite una advertencia.
4. **Convergencia.** Cruza promotor y TFBS a <= 200 pb del TSS y asigna
   categorías A/B/C/D/E.

Todas las filas son candidatos. No se declara unión TF–ADN demostrada.

## Referencia ≠ especie

- `data/sigma/<genoma>/sigma_factors.tsv` es la fuente de verdad de los
  `sigma_type` de la especie.
- `data/regulondb/gt/promoter_pwms.tsv` aporta **6 PWMs de referencia**
  (sigma24, sigma28, sigma32, sigma38, sigma54, sigma70). No afirma que la
  especie tenga esos sigma.
- `data/sigma/<genoma>/sigma_promoters.tsv`, si existe, es un **prior de
  especie** (`species_sigma_prior`), no gold: puede venir de una corrida previa
  con PWMs de referencia o estar incompleto.
- El prior solo desempata hits que ya pasan FDR; nunca convierte un hit no
  significativo en un sigma llamado.

Ejemplo real: el inventario de `ecoli_k12` tiene
`sigma28/sigma32/sigma38/sigma54/sigma70/sigmaE` (no `sigma24`). La PWM de
referencia `sigma24` se sigue puntuando, pero no se asigna como sigma de la
especie.

## Aprendido ≠ sigma

`out/sigma_pwm_learning/<genoma>/learned_pwms.tsv` lo produce el módulo
[`sigma_pwm_learning`](../sigma_pwm_learning/README.md), que aprende PWMs de
novo por clase TREEMM o k-mer. Esas PWMs:

- **no son** `sigma_type`, TF ni motivos nombrados;
- se importan como evidencia adicional (`novel_learned`) sin tocar la rama
  `known_sigma`;
- se aprendieron de los **mismos promotores** de `sigma_general`, así que un
  hit `novel_learned` reutiliza la clase y **no** es validación independiente;
- no demuestran unión TF–ADN ni función.

La columna `learned_pwm_qvalue` es el FDR por promotor entre PWMs aprendidas.
`pwm_source` vale `learned` en esta rama y `reference_sigma` en `known_sigma`.

## Herramientas y bases de datos

| Recurso | Uso | Estado |
|---|---|---|
| Inventario de sigmas | `sigma_type` presentes en la especie | requerido para asignar |
| RegulonDB GT | 6 PWMs de sigma (prior/discriminador) y PWMs de TF | referencia |
| `sigma_promoters.tsv` | prior de especie (`species_sigma_prior`) | opcional, no gold |
| `sigma_pwm_learning` | PWMs aprendidas (`novel_learned`) | opcional (`use_learned_pwms`) |
| TREEMM | clases de motivo por promotor | opcional (`use_treemm`) |
| FIMO 5.5.9 | escaneo TFBS alternativo | opcional (`use_fimo`) |
| NumPy | escaneo PWM, shuffles | requerido |
| MEME/STREME | no usados | no requeridos |

`run.json` declara las herramientas detectadas. TREEMM/FIMO no son
equivalentes a una validación biológica.

## Entradas

| Entrada | Ruta |
|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` |
| Operones | `data/regulation/<genoma>/operons.tsv` |
| Genes del operón | `data/regulation/<genoma>/operon_genes.tsv` |
| Secuencia | `genes_meta.json` → FASTA/GBFF, `reference_genomes/`, `annotations/`, `raw/` |
| Inventario de sigmas | `data/sigma/<genoma>/sigma_factors.tsv` |
| Prior de sigma | `data/sigma/<genoma>/sigma_promoters.tsv` (opcional) |
| PWMs sigma | `data/regulondb/gt/promoter_pwms.tsv` o `sigma_pwm_path` |
| PWMs TF | `data/regulondb/gt/tf_pwms.tsv` |
| Inventario TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` o `regulon.json` |
| PWMs aprendidas | `out/sigma_pwm_learning/<genoma>/learned_pwms.tsv` (opcional) |

## Salidas

En `out/sigma_general/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `promoter_candidates.tsv` | sigma conocido, `novel_learned`, `novel_kmer`, `novel_treemm` o `unresolved`; PWM, 6-mer, TREEMM, p/q |
| `tfbs_candidates.tsv` | TFBS PWM/FIMO y filas `no_pwm` |
| `convergence.tsv` | categorías A–E, TF, distancia, orientación |
| `run.json` | parámetros, entradas, conteos, herramientas, límites |

Campos nuevos (v1.3.0):

```text
motif_type                     known_sigma | novel_learned | novel_kmer | novel_treemm | unresolved
motif_id                       sigma:sigma70 | learned:treemm:2 | novel_kmer:TTTCAG | treemm:1
pwm_source                     learned | reference_sigma | ""
learned_pwm_best               clase de la mejor PWM aprendida (aunque no se asigne)
learned_pwm_width              ancho de esa PWM
learned_pwm_n_sites            sitios con que se aprendió
learned_pwm_score / _z         score y z del mejor sitio
learned_pwm_pvalue / _qvalue   p empírico y FDR por promotor
learned_claim_level            de_novo_pwm
```

Campos previos (v1.2.0):

```text
treemm_motif                   clase TREEMM
sigma_species_present          yes/no: el sigma asignado está en el inventario
sigma_source                   species_inventory | reference_only | ""
sigma_evidence                 mismo vocabulario que sigma_source
pwm_sigma_best                 mejor PWM de referencia (aunque no se asigne)
pwm_sigma_species_present      yes/no para pwm_sigma_best
species_sigma_prior            prior de sigma_promoters.tsv (no gold)
species_sigma_prior_status     consensus/novel/anomalous/... del prior
species_sigma_prior_supported  yes/no: ese sigma_type está en el inventario
tfbs_source                    fimo | pwm_internal
```

## API

```python
from modules.sigma_general.module import MODULE, run_pipeline

run_pipeline(data_root, "ecoli_k12", out_dir,
             window=300, max_fdr=0.05, seed=17,
             max_tfbs=5000, min_kmer_count=3,
             use_fimo=True, use_treemm=True,
             use_species_inventory=True,
             sigma_pwm_path="",
             use_learned_pwms=True,
             learned_pwm_path="")
```

## Opciones

| Opción | Default | Uso |
|---|---|---|
| `window` | 300 | ventana upstream |
| `max_fdr` | 0.05 | q máximo |
| `seed` | 17 | shuffles |
| `max_tfbs` | 5000 | sitios PWM escritos |
| `min_kmer_count` | 3 | 6-mer mínimo |
| `use_fimo` | True | FIMO si está disponible |
| `use_treemm` | True | TREEMM por promotor |
| `use_species_inventory` | True | solo asigna `sigma_type` del inventario |
| `sigma_pwm_path` | vacío | PWM sigma específica del genoma |
| `use_learned_pwms` | True | rama adicional `novel_learned` |
| `learned_pwm_path` | vacío | `learned_pwms.tsv`; vacío = `out/sigma_pwm_learning/<genoma>/` |

Con `use_species_inventory=False` se permite que las PWMs de referencia
produzcan `known_sigma`, pero la fila queda `sigma_source=reference_only` y
`sigma_species_present=no` si el sigma no está en el inventario. Es una opción
de diagnóstico, no el modo recomendado.

Con `use_learned_pwms=True` (por defecto) se leen solo las filas
`status=learned`; una fila `not_checked` o sin PWM válida se ignora. Si el
archivo no existe, el pipeline **no falla**: agrega una advertencia y sigue con
las ramas A/B. `use_learned_pwms=False` desactiva la rama por completo.

## Resultados K-12

Comparación de humo v1.3.0 del 2026-11-30 con
`out/sigma_pwm_learning/ecoli_k12/learned_pwms.tsv` (4 PWMs `status=learned`),
`use_fimo=False` y `use_treemm=False`, misma semilla:

```text
                     sin learned     con learned
known_sigma                186             186   (no se reemplaza)
novel_learned                0             220
novel_kmer                 711             643
unresolved               1.647           1.495
```

`n_promoters_learned_pass_fdr = 240`: 220 filas se marcaron `novel_learned` y
20 ya eran `known_sigma`, que conservaron su sigma y solo registraron la
evidencia `learned_*`. Las 4 PWMs se evaluaron; los 220 hits cubren las 4 clases.
Tiempo: ~121 s por corrida (misma máquina, CPU). Con FIMO/TREEMM apagados, la
convergencia no es comparable con la corrida v1.2.0:

```text
convergencia sin learned: A=94, B=746, C=34, D=1.407, E=263
convergencia con learned: A=114, B=861, C=46, D=1.297, E=226
```

Corrida local v1.2.0 del 2026-11-30 (`use_species_inventory=True`, FIMO/TREEMM
disponibles):

```text
2.544 operones
inventario de especie: 6 tipos (sigma28, sigma32, sigma38, sigma54, sigma70, sigmaE)
PWMs de referencia: 6; presentes en la especie: 5; solo referencia: 1 (sigma24)
known_sigma:    186  (186 species_inventory, 0 reference_only)
novel_treemm:   711
novel_kmer:       0
unresolved:    1.647
prior de especie: 1.614 operones; 232 con sigma_type no presente en inventario
TREEMM: 8 clases, 5 asignadas
FIMO: 82 motivos, 265.352 pares
convergencia: A=234, B=536, C=69, D=1.093, E=612
```

`sigma24` no aparece en el inventario de K-12, así que su PWM de referencia se
puntúa pero no se asigna. Los 232 prior(es) con un sigma ausente se conservan
como `species_sigma_prior` con `species_sigma_prior_supported=no`; no se
convierten en llamados.

## Batch 442 especies

La siguiente corrida corresponde a **v1.1.0**, antes del inventario de especie;
no es comparable con v1.2.0 y se conserva solo como referencia histórica:

```text
442/442 procesados
known_sigma: 75.232
novel_treemm: 207.790
unresolved: 462.010
162 genomas con TREEMM=0
FIMO apagado
```

## Límites

- Las **6 PWMs de referencia** no son el inventario de sigmas de la especie:
  solo discriminan. Un `sigma_type` ausente del inventario no se nombra.
- Si falta `sigma_factors.tsv`, el pipeline sigue funcionando pero marca todo
  sigma llamado como `sigma_source=reference_only`.
- `sigma_promoters.tsv` es un prior de especie, **no gold**; puede estar
  incompleto, desactualizado o venir de PWMs de referencia.
- El prior solo desempata hits que ya pasan FDR; no rescata hits no
  significativos.
- No transfiere PWMs por ortología.
- No asigna AlgU σ22 ni TcdR σT.
- `novel_learned` no es un `sigma_type`: la PWM aprendida es un motivo de novo
  y no demuestra unión. Además se aprendió de los mismos promotores de
  `sigma_general`, así que el hit no es validación independiente.
- TREEMM agrupa motivos, no los nombra.
- FIMO no demuestra unión.
- Una categoría A no es una unión demostrada.
- No hay gold multi-especie.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

La autoprueba sintética cubre A–E; no es validación biológica.

## Documentación

- [Implementación](../../docs/SIGMA_GENERAL_IMPLEMENTATION.md)
- [PWMs de novo](../../docs/SIGMA_PWM_LEARNING.md)
- [Resultados](../../docs/SIGMA_GENERAL_RESULTS.md)
- [Herramientas](../../docs/SIGMA_TOOLS.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `sigma_general` |
| `name` | Promotores sigma y sitios TF |
| `version` | `1.3.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `convergence` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `regulondb_pwms` | `data/regulondb/gt/promoter_pwms.tsv` | PWMs curadas de RegulonDB usadas como prior por sigma. |
| `tf_panel` | `data/tf_external` | Panel externo de candidatos/arquitecturas de TF; opcional. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `promoter_candidates` | `data/sigma/general/{genome}/promoter_candidates.tsv` | Candidatos promotor-primero (PWM o k-mer enriquecido). |
| `tfbs_candidates` | `data/sigma/general/{genome}/tfbs_candidates.tsv` | TFBS candidatos con FDR y procedencia. |
| `convergence` | `data/sigma/general/{genome}/convergence.tsv` | Convergencia promotor × TFBS con categorías A-E. |

- **Principal** (`deliverable`): `convergence`.
- **Carpeta de ejecución**: `out/sigma_general/<genoma>/` (o `out/sigma_general/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **MEME Suite / FIMO** (`SRC:meme_suite`) — motivos de promotor (decorador `@credit`) · [https://meme-suite.org/](https://meme-suite.org/)
- **RegulonDB** (`SRC:regulondb`) — PWMs curadas (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **TREEMM** (`SRC:treemm`) — motivos de promotor (decorador `@credit`) · [http://genome.jouy.inra.fr/~pnicolas/treemm/](http://genome.jouy.inra.fr/~pnicolas/treemm/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 + motivos sintéticos; FIMO 5.5.9 | descubrimiento promotor/TFBS y convergencia | FIMO sintético P 0,971/R 1,000; sin gold de sitios | `docs/SIGMA_TOOLS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **11 opciones**: `window`, `max_fdr`, `seed`, `max_tfbs`, `min_kmer_count`, `use_fimo`, `use_treemm`, `use_species_inventory`, `sigma_pwm_path`, `use_learned_pwms`, `learned_pwm_path`.
- Botón de ejecución: «Anotar sigma general»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
