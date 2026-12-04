# Implementación de `sigma_general`

> **Última modificación:** 2026-11-30
> **Estado:** implementación experimental v1.3.0 · CPU · sin GPU · sin red
> **Alcance:** pipeline nueva y separada de `modules/sigma/`; no modifica
> módulos, webapp, docs existentes, créditos ni datos.

## 1. Archivos creados

| Archivo | Rol |
|---|---|
| `modules/sigma_general/module.py` | pipeline, API del módulo, autoprueba y dataset sintético |
| `modules/sigma_general/__init__.py` | docstring del paquete |
| `modules/sigma_general/README.md` | uso, entradas/salidas, opciones, créditos y benchmark |
| `tests/test_sigma_general.py` | 19 pruebas con FASTA/TSV temporales, sin red ni datos reales |
| `docs/SIGMA_GENERAL_IMPLEMENTATION.md` | este documento |

No se editó `modules/sigma/`, `scripts/sigma/sigma_annotator.py`, la webapp, los
docs previos, `CREDITOS.md` ni ningún dato.

## 2. Decisiones de diseño

### 2.1 Separación del módulo `sigma`

`sigma_general` es un módulo nuevo con id propio (`sigma_general`, orden 36).
Su única dependencia del módulo anterior es el **import** de dos funciones
públicas de `scripts/sigma/sigma_annotator.py`:

```python
from scripts.sigma.sigma_annotator import load_pwm_library, score_sigma
```

Se importan de forma perezosa; si el import falla, el módulo sigue siendo
descubrible y la rama A queda sin PWM conocido con una advertencia. No se
escriben archivos dentro de `data/sigma/` ni de `out/sigma/`.

### 2.2 Secuencia sin Biopython

`load_genome_sequence` resuelve, en orden:

1. `seq_source` de `regulation/<genoma>/genes_meta.json` (FASTA o GBFF,
   comprimido o no);
2. `data/reference_genomes/<genoma>/*.fna[.gz]` o `*.gbff[.gz]`;
3. `data/annotations/<genoma>_genomic.{fna,gbff}[.gz]`;
4. `data/raw/<genoma>_genomic.fna[.gz]`.

El parser GBFF propio lee `LOCUS` y el bloque `ORIGIN`; el FASTA lee la primera
palabra de la cabecera. Si el contig de `genes.tsv` no coincide exactamente, se
prueban alias por versión (`NC_000913` ↔ `NC_000913.3`), mayúsculas y prefijo.
No se descarga nada.

### 2.3 Ventanas

Para cada operón se toma el primer gen (posición mínima de `operon_genes.tsv`,
con fallback a `genes.tsv`/`operons.tsv`). La ventana se extrae en orientación
de transcripción:

- hebra `+`: `[start - window, start - 1]`;
- hebra `-`: `[end + 1, end + window]` y reverse-complemento;
- si faltan pb al inicio/fin del contig se usa lo disponible (no se envuelve el
  origen).

Se registran `window_start`, `window_end`, `window_len` y `tss`.

### 2.4 Inventario de sigmas de la especie y prior

`load_sigma_inventory(data_root, genome)` lee
`data/sigma/<genoma>/sigma_factors.tsv` y construye el conjunto de
`sigma_type` presentes. La normalización admite `sigma70`, `σ70`, `sigma_70`,
`Sigma 70`; `sigma_unresolved`, `unresolved`, `unknown` y vacíos no cuentan como
tipos asignables. El resultado incluye `types`, `types_display`, conteos por
tipo, clase y estados; `run.json` lo registra en `inputs.sigma_inventory`.

`load_species_sigma_prior(data_root, genome)` lee, si existe,
`data/sigma/<genoma>/sigma_promoters.tsv`. Conserva **una fila por operón**
priorizando `status=consensus`, luego `novel`, `anomalous` y `ambiguous`; las
filas `unresolved` o sin sigma no son prior. Devuelve
`species_sigma_prior`, `species_sigma_prior_status` y
`species_sigma_prior_supported` (si ese tipo está en el inventario), además de
`is_gold=False` en los metadatos. **No es gold**: puede ser el resultado de una
corrida previa con PWMs de referencia.

Reglas de uso:

- con `use_species_inventory=True` (por defecto), solo los `sigma_type`
  presentes en el inventario pueden generar `known_sigma`;
- las 6 PWMs de referencia se siguen puntuando para todas las filas
  (`pwm_sigma_best`, `pwm_*`), pero un sigma ausente no se nombra;
- si falta el inventario o queda vacío, se permite el llamado de referencia pero
  se marca `sigma_source=reference_only` y `sigma_species_present=no`;
- el prior solo desempata hits que ya pasan FDR (q dentro de 20 % del mejor);
  no puede convertir un hit no significativo en un sigma llamado.

## 3. Rama promotora: sigma, 6-mers y PWMs aprendidas

### 3.1 PWM de referencia como prior/discriminador

Se cargan las 6 PWMs de `data/regulondb/gt/promoter_pwms.tsv` con
`load_pwm_library` y se puntúa cada ventana con `score_sigma` (arquitectura
−35/−10, −24/−12 para σ54, espaciadores de la fuente). Para cada sigma:

```text
p_empírico = (1 + #shuffles con score >= score_ventana) / (n_shuffles + 1)
z          = (score - media_fondo) / sd_fondo
```

El fondo de sigma tiene 400 ventanas: mezcla de promotores shuffled y
regiones codificantes muestreadas de `genes.tsv`. Dentro de cada promotor se
aplica Benjamini-Hochberg entre los sigma evaluados.

Con `use_species_inventory=True`, el conjunto elegible se restringe a los
`sigma_type` presentes en `sigma_factors.tsv`. Si el mejor elegible tiene
q <= `max_fdr`, la fila es `known_sigma` con
`sigma_source=species_inventory`. Si ninguna PWM de la especie pasa FDR, la
fila no se nombra: queda `unresolved` (o pasa a `novel_kmer`) y se registra la
mejor referencia en `pwm_sigma_best`. Si el inventario falta o está vacío, se
permite el llamado de referencia con `sigma_source=reference_only` y
`sigma_species_present=no`.

Columnas de procedencia:

| Columna | Valores | Significado |
|---|---|---|
| `sigma_species_present` | `yes`/`no` | el sigma asignado está en el inventario |
| `sigma_source` | `species_inventory`/`reference_only`/`""` | base del llamado |
| `sigma_evidence` | mismo vocabulario | copia explícita de `sigma_source` |
| `pwm_sigma_best` | nombre de PWM | mejor PWM de referencia, aunque no se asigne |
| `pwm_sigma_species_present` | `yes`/`no` | ese mejor PWM está en el inventario |
| `species_sigma_prior` | `sigmaXX`/`""` | prior de `sigma_promoters.tsv` (no gold) |
| `species_sigma_prior_status` | `consensus`/... | estado del prior |
| `species_sigma_prior_supported` | `yes`/`no`/`""` | el prior está en el inventario |

El prior se usa solo como desempate entre hits que ya pasan FDR. `_pick_sigma_hit`
elige por `(q, p, -z, -score)` y, si el prior está entre los que pasan y su q
está dentro del 20 % del mejor, lo prefiere. Nunca asigna un sigma con q >
`max_fdr`.

Si no hay `known_sigma`, se intenta la rama de 6-mers.

### 3.2 Enriquecimiento explícito de 6-mers

No se usa MEME/STREME/TREEMM. El descubrimiento es literal:

1. contar los 6-mers de todas las ventanas de promotor;
2. contar el fondo: una versión shuffled de cada ventana (misma composición) +
   regiones codificantes muestreadas del genoma;
3. para cada 6-mer con `count >= min_kmer_count`, calcular
   `p = P(X >= count)` con `X ~ Poisson(expected)`, donde
   `expected = target_total * (bg_count + alpha) / (bg_total + alpha * 4^6)`
   y `alpha = 1e-6`;
4. BH entre todos los 6-mers probados (`q`).

Un promotor sin PWM conocido puede llamarse `novel_kmer` si contiene un 6-mer
con q <= `max_fdr`. Se excluyen 6-mers de baja complejidad (entropía de Shannon < 1,5
bits) para no llamar homopolímeros y se exige `fold >= 2,0` para no llamar
mera composición AT-rica. La columna `kmer` contiene la
secuencia observada; **no** se convierte en un nombre de sigma.

**Advertencia explícita:** este procedimiento no es equivalente a MEME, STREME
ni TREEMM. No infiere motivos de longitud variable, no modela dos cajas, no
hace alineamiento múltiple ni bootstrap de motivos.

### 3.3 PWMs aprendidas (`novel_learned`, rama C)

Se documenta junto a la rama promotora porque escanea las mismas ventanas; en
el flujo del README es la **rama C**, después de TFBS.

`sigma_pwm_learning` aprende PWMs de novo desde los promotores de
`sigma_general` y escribe
`out/sigma_pwm_learning/<genoma>/learned_pwms.tsv` con las columnas
`genome, motif_class, width, consensus, pwm, n_sites, info_bits, source,
evidence, claim_level, status`.

`resolve_learned_pwm_path(data_root, genome, out_dir, learned_pwm_path)`:

1. si `learned_pwm_path` no está vacío, usa esa ruta (relativa resuelta como
   las demás entradas);
2. si está vacío y `out_dir` es `out/sigma_general/<genoma>`, usa
   `out/sigma_pwm_learning/<genoma>/learned_pwms.tsv`;
3. si no, prueba `out_dir/../sigma_pwm_learning/<genoma>/...` y
   `<data_root>/../out/sigma_pwm_learning/<genoma>/...`.

`load_learned_pwms` acepta solo filas `status=learned` con una matriz JSON
`width × 4` finita y la convierte a la misma representación que las PWMs de TF
(columna extra para `N` con penalización −6 y reverse-complemento). Las filas
`not_checked`, sin matriz o con ancho inconsistente se descartan: no se
inventan PWMs.

El escaneo (`_scan_learned_pwms`) usa las mismas ventanas del pipeline en
ambas orientaciones y calcula:

- mejor score y sitio por PWM aprendida;
- p-valor empírico contra `LEARNED_NULL_WINDOWS = 1000` shuffles de ventanas
  de promotor (fondo propio con `rng(seed + 101)`, para no alterar los
  shuffles de sigma, 6-mers ni TF);
- BH **por promotor** entre las PWMs aprendidas evaluables.

`_apply_learned_hits` solo actúa sobre filas que siguen `unresolved` después
de la rama sigma: si el mejor q <= `max_fdr`, escribe

```text
motif_type      = novel_learned
motif_id        = learned:<motif_class>
pwm_source      = learned
sigma           = ""
sigma_source    = ""
sigma_evidence  = ""
sigma_species_present = no
learned_pwm_best / _width / _n_sites / _score / _z / _pvalue / _qvalue
learned_claim_level = de_novo_pwm
```

Una fila `known_sigma` **no se reemplaza**: conserva su `motif_type`, `sigma`
y `pwm_source=reference_sigma`, y solo registra las columnas `learned_*` como
evidencia adicional. La rama se ejecuta antes del 6-mer, de modo que un hit con
PWM no se degrada a `novel_kmer`.

Si el archivo no existe, el pipeline no falla: agrega
`Sin PWMs aprendidas en <ruta>: rama novel_learned desactivada; no se inventan
motivos.` Si existe pero no tiene filas `learned`, también advierte. Con
`use_learned_pwms=False` la rama se omite por completo.

**Límite:** las PWMs se aprendieron de los mismos promotores que luego se
escanean. Un `novel_learned` reutiliza la clase descubierta y no es una
validación independiente, ni demuestra unión.

## 4. Rama B: TFBS

### 4.1 Inventario

Se une, por nombre normalizado (minúsculas, sin espacios):

- filas de `tf_candidates/<genoma>/tf_candidates.tsv` con
  `tf_candidate in {yes,true,1,si,sí}` o `status == candidate`;
- `tfs_modeled`, `tfs_present` y `edges[].tf` de
  `regulation/<genoma>/regulon.json`.

No se agregan TF que solo existan en `tf_pwms.tsv`: el inventario manda. Para
cada TF se busca una PWM por nombre exacto normalizado (p. ej. `araC` →
`AraC`). Si no hay PWM, la fila es `no_pwm` y no tiene sitio, score ni p-valor.

### 4.2 Escaneo y estadística

`tf_pwms.tsv` se carga con matrices log-odds A/C/G/T (columna extra para `N`
con penalización −6). Se escanea la ventana en orientación forward y reverse
(matrix reverse-complementada). Para cada TF y promotor:

- mejor score en cada orientación;
- p-valor empírico contra 2.000 shuffles de las ventanas de promotor;
- z contra media/sd del fondo;
- BH **por promotor** entre los TF con PWM (alcance declarado en `run.json`).

`pass_fdr = q <= max_fdr`. `max_tfbs` limita los sitios PWM escritos (los
`no_pwm` no cuentan); la convergencia usa los sitios escritos. Los sitios no
demuestran unión: `status = candidate`.

## 5. Convergencia

Se usa distancia al TSS: `|centro_sitio - TSS| <= 200 pb`. La orientación se
compara solo si el promotor tiene una orientación asignable (sigma conocido →
`+`; `novel_kmer` → `+` porque se lee en la ventana orientada).

| Categoría | Regla operativa |
|---|---|
| A | promotor fuerte + TFBS con q<=`max_fdr` a <=200 pb y misma orientación |
| B | promotor fuerte sin TFBS que pase FDR a <=200 pb |
| C | promotor fuerte + TFBS a <=200 pb en orientación opuesta, o promotor débil + TFBS |
| D | sin evidencia suficiente: promotor fuerte solo, TFBS solo, >200 pb o `no_pwm` |
| E | sin promotor candidato + TFBS con q<=`max_fdr` |

`strong` = `known_sigma`, `novel_kmer`, `novel_treemm` o `novel_learned` con
q <= `max_fdr`. Para `novel_learned`, `promoter_qvalue` toma
`learned_pwm_qvalue`. La evidencia textual incluye q, distancia y orientación.
Ninguna categoría se etiqueta como unión demostrada; A-D son `candidate`, E es
`no_convergence`.

## 6. Salidas

### `promoter_candidates.tsv`

Columnas principales: `operon_id`, `strand`, `first_gene`, `tss`,
`window_*`, `motif_type`
(`known_sigma|novel_learned|novel_kmer|novel_treemm|unresolved`), `motif_id`,
`pwm_source`, `sigma`, `kmer`, `sigma_species_present`, `sigma_source`,
`sigma_evidence`, `species_sigma_prior`, `species_sigma_prior_status`,
`species_sigma_prior_supported`, `pwm_sigma_best`,
`pwm_sigma_species_present`, `motif_orientation`, `pwm_*`, `learned_pwm_best`,
`learned_pwm_width`, `learned_pwm_n_sites`, `learned_pwm_score`,
`learned_pwm_z`, `learned_pwm_pvalue`, `learned_pwm_qvalue`,
`learned_claim_level`, `kmer_*`, `site_*`, `dist_to_tss`, `status` y
`evidence`.

### `tfbs_candidates.tsv`

`tf`, `tf_source`, `pwm_status` (`pwm|no_pwm`), `operon_id`, `site_seq`,
`orientation`, `score`, `z`, `pvalue`, `qvalue`, `pass_fdr`, `rank`,
`status` (`candidate|no_pwm`) y `evidence`.

### `convergence.tsv`

Una fila por operón con `promoter_motif_type`, `promoter_sigma`,
`promoter_kmer`, `promoter_qvalue`, `tf`, `tf_pwm_status`, `tf_qvalue`,
`tf_site_seq`, `tf_orientation`, `dist_to_tss`, `same_orientation`, `category`
(A-E), `category_label`, `status` y `evidence`.

### `run.json`

Incluye `module`, `version`, `genome`, `generated_at`, `parameters`, `inputs`,
`sequence`, `counts`, `fdr_scopes`, `tools`, `limitations`, `warnings` y
`outputs`. `inputs` incorpora `sigma_factors`, `sigma_promoters_prior`,
`sigma_inventory` (tipos y conteos), `sigma_prior` (con `is_gold=false`) y
`learned_pwms` (`available`, `source`, `n_pwms`, `motif_classes`,
`claim_level=de_novo_pwm`, `used_for_naming=false`). `fdr_scopes` declara
`promoter_learned` (BH entre PWMs aprendidas por promotor). `counts` incorpora
`n_sigma_inventory_types`, `sigma_inventory_types`,
`n_sigma_species_present_pwms`, `n_sigma_reference_only_pwms`,
`n_promoter_known_species_inventory`, `n_promoter_known_reference_only`,
`n_promoter_with_species_prior`, `n_sigma_prior_agrees`,
`n_promoter_novel_learned`, `n_novel_learned_classes`, `n_learned_pwms`,
`n_promoters_learned_evaluated` y `n_promoters_learned_pass_fdr`.

`tools` comprueba con `shutil.which`:

```text
meme, fimo, treemm, streme, meme-chip, homer, btssfinder
```

En la verificación local del 2026-11-30, `meme` no se detectó; `fimo` y
`treemm` sí están en `tools/bin/`. `run.json` reporta el estado real de cada
corrida.

## 7. API y registro

`module.py` expone:

```python
status_fn(data_root: Path) -> ModuleStatus
run_fn(ctx: RunContext, genome: str) -> ModuleResult
selftest_fn() -> str
run_pipeline(data_root, genome, out_dir, *, window=300, max_fdr=0.05,
             seed=17, max_tfbs=5000, min_kmer_count=3,
             use_fimo=True, use_treemm=True,
             use_species_inventory=True, sigma_pwm_path="",
             use_learned_pwms=True, learned_pwm_path="", log=print)
```

`MODULE` declara `id="sigma_general"`, `order=36`, categoría `regulación`,
`input_kind="genome"` y las opciones `window`, `max_fdr`, `seed`, `max_tfbs`,
`min_kmer_count`, `use_fimo`, `use_treemm`, `use_species_inventory`,
`sigma_pwm_path`, `use_learned_pwms` y `learned_pwm_path`. El registro de
módulos lo descubre automáticamente por la presencia de `module.py`.

## 8. Pruebas

`tests/test_sigma_general.py` usa exclusivamente un genoma sintético y TSV
temporales; no lee `data/` real ni usa red. El dataset sintético incluye
`sigma_factors.tsv` con `sigma70`/`sigma54`, sin `sigma32`, y un
`sigma_promoters.tsv` con prior (incluido un prior discrepante):

- contrato de API y opciones (incluidas `use_species_inventory=True`,
  `use_learned_pwms=True` y `learned_pwm_path=""`);
- `status_fn` disponible/ausente;
- `selftest_fn` sin datos reales (incluye una PWM aprendida sintética y
  verifica `novel_learned` sin sigma);
- carga del inventario: `sigma70`/`sigma54`, ausencia de `sigma32`;
- prior cargado con `is_gold=False`; filas `unresolved` no son prior;
- extremo a extremo: `known_sigma`, `novel_kmer`, `unresolved`, `pwm`,
  `no_pwm` sin sitio;
- una PWM de referencia `sigma32` (ausente del inventario) se puntúa pero no
  se asigna; la fila queda `sigma_source=reference_only`;
- `use_species_inventory=False` permite el llamado de referencia, marcado
  `reference_only`;
- inventario ausente: fallback a `reference_only`;
- **PWM aprendida que coincide con un promotor**: produce `novel_learned`,
  `motif_id=learned:<clase>`, `pwm_source=learned` y q <= `max_fdr`;
- **sin `learned_pwms.tsv`**: el pipeline sigue, advierte y no emite
  `novel_learned`;
- **sin nombre de sigma**: `novel_learned` deja `sigma`/`sigma_source` vacíos,
  no reemplaza `known_sigma` y registra la PWM solo como evidencia;
- convergencia A/B/C/D/E y orientación;
- `run.json` con herramientas, inventario, PWMs aprendidas y parámetros;
- determinismo con la misma semilla;
- BH-FDR y entropía de 6-mers.

Comando:

```bash
python -m pytest tests/test_sigma_general.py -q
python -m modules --selftest sigma_general
```

Resultado local: **19 passed**.

## 9. Límites y benchmark

- No demuestra unión TF-ADN, signo, effector ni función.
- El 6-mer no equivale a MEME/TREEMM; se documenta en README, código y
  `run.json`.
- FDR por promotor para sigma/TF/PWMs aprendidas y global para 6-mers; no es
  un FDR genómico total.
- Las 6 PWMs de referencia no son el inventario de la especie y no se
  transfieren por ortología. Un `sigma_type` ausente no se nombra; si falta el
  inventario, el llamado se marca `reference_only`.
- `sigma_promoters.tsv` es un prior de especie, no gold, y puede estar
  incompleto o desactualizado.
- `novel_learned` no es un `sigma_type` ni una validación independiente: la PWM
  se aprendió de los mismos promotores de `sigma_general` y solo reutiliza la
  clase TREEMM/k-mer. Un hit no demuestra unión.
- Sin secuencia no se inventan ventanas ni sitios.
- El fondo codificante se muestrea de `genes.tsv`; si no hay coordenadas
  utilizables, queda solo el fondo shuffled y se advierte.

**Benchmark:** `partial` · **Gold:** `no_gold`. No hay gold independiente
multi-especie. La autoprueba sintética verifica el contrato, no biología; los
números de K-12 son una comparación parcial con RegulonDB, no una validación
de 400+ especies.

Comparación local de humo sobre K-12 (v1.3.0, 2026-11-30, no es benchmark),
con las 4 PWMs `status=learned` de
`out/sigma_pwm_learning/ecoli_k12/learned_pwms.tsv`, `use_fimo=False`,
`use_treemm=False` y la misma semilla:

| Conteo | Sin `learned` | Con `learned` |
|---|---|---|
| `known_sigma` | 186 | 186 |
| `novel_learned` | 0 | 220 |
| `novel_kmer` | 711 | 643 |
| `unresolved` | 1.647 | 1.495 |
| convergencia | A=94, B=746, C=34, D=1.407, E=263 | A=114, B=861, C=46, D=1.297, E=226 |
| tiempo | ~121 s | ~121 s |

`n_promoters_learned_pass_fdr=240`; 220 promotores quedaron `novel_learned` y
20 ya eran `known_sigma` (no se reemplazaron, solo registraron `learned_*`).
Las 4 PWMs se evaluaron y las 220 filas cubren las 4 clases. `known_sigma` no
cambió entre ambas corridas. Como FIMO/TREEMM están apagados, la convergencia
no es comparable con la corrida v1.2.0.

Corrida local de humo sobre K-12 (v1.2.0, 2026-11-30, no es benchmark):
2.544 operones; inventario de 6 tipos (`sigma28`, `sigma32`, `sigma38`,
`sigma54`, `sigma70`, `sigmaE`; sin `sigma24`); 5 PWMs de referencia presentes
y 1 solo de referencia (`sigma24`); 186 `known_sigma` (186
`species_inventory`, 0 `reference_only`), 711 `novel_treemm`, 0 `novel_kmer`,
1.647 `unresolved`; 1.614 operones con prior, 232 con un sigma no presente en
el inventario; TREEMM 8 clases / 5 asignadas; FIMO 82 motivos y 265.352 pares;
convergencia A=234, B=536, C=69, D=1.093, E=612. Los conteos son sensiblemente
distintos de un gold porque el 6-mer y el FDR por promotor son heurísticas
declaradas.

Créditos y licencias: [`CREDITOS.md`](../CREDITOS.md).
