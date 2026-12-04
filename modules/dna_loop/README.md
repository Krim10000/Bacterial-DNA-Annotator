# `dna_loop`: loops físicos de ADN (geometría)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI/CLI · **Orden:** 53 · **Categoría:** regulación
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin datos nuevos
> **Fuente de verdad:** [`module.py`](module.py), [`geometry.py`](geometry.py)
> y [`docs/DNA_TOPOLOGY_COMPONENTS.md`](../../docs/DNA_TOPOLOGY_COMPONENTS.md).

Componente 4 de los cinco. Calcula **geometría** de pares de sitios de ADN:
distancia, orientación relativa, disposición y fase helicoidal. Un par
compatible es un **loop candidato** (`claim_level=geometry_only`), nunca un
loop demostrado (`loop_demonstrated=no`).

LacI O1/O2/O3 es un **caso de estudio**, no un set de entrenamiento. Ver
[`case_laci.json`](case_laci.json).

## Qué hace

- recibe sitios por coordenadas (`dna_sites.tsv`) o PWMs
  (`dna_pwms.json`);
- agrupa pares por región (o por contig si no hay región);
- calcula distancia entre centros, giros (`distancia / 10.5`), fase en grados,
  misma cara/cara opuesta y desviación en pb;
- calcula orientación relativa (`same`/`inverted`) y disposición
  (`tandem`/`convergent`/`divergent`);
- emite `candidate` solo si la distancia está en rango, la orientación
  requerida se cumple y la fase es compatible;
- declara `no_evidence` o `not_checked` cuando corresponde.

## Qué NO hace

- **No** afirma un loop físico; como máximo, geometría compatible.
- **No** mide ocupación de operadores ni energía de looping.
- **No** modela 3C/4C, concentración de proteína ni torsión del loop.
- **No** usa LacI para entrenar ni para reportar F1.
- **No** convierte un hit PWM en un sitio unido.
- **No** descarga datos ni usa red.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Regiones | `data/regulation/<genoma>/operons.tsv` o `genes.tsv` | no | agrupa pares; si faltan y hay sitios, se sintetizan |
| Sitios | `data/regulation/<genoma>/dna_sites.tsv` | no | coordenadas y orientación |
| PWMs | `data/regulation/<genoma>/dna_pwms.json` | no | sitios candidatos por escaneo |
| Secuencia | `genes_meta.json` → FASTA/GBFF, `reference_genomes/`, `annotations/`, `raw/` | solo para PWM | ventana de escaneo |

### `dna_sites.tsv`

```text
site_id  region_id  contig  start  end  strand  motif  family  source  evidence
```

Coordenadas 1-based inclusive. `strand` ∈ {`+`, `-`}. `evidence` puede ser
`curated`, `pwm_candidate`, etc. Sin `region_id`, el par se agrupa por contig.

### `dna_pwms.json`

```json
{"pwms": [{"name": "lacO", "matrix": [{"A": 0.7, "C": 0.1, "G": 0.1, "T": 0.1}]}]}
```

Cada fila es un diccionario A/C/G/T o una lista de cuatro valores. El hit es
`pwm_candidate`; no es un sitio unido. `pwm_min_score` es un umbral de
log-odds en bits, no una probabilidad de unión.

Para crear cabeceras vacías de `dna_sites.tsv` y un JSON de PWMs vacío:

```bash
python -m modules.dna_topology.templates data <genoma>
```

No se generan sitios ni coordenadas: la plantilla solo declara el formato. Un
`dna_sites.tsv` con solo cabecera produce `not_checked` por región.

## Salidas

En `out/dna_loop/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `loop_sites.tsv` | sitios normalizados; `candidate` si las coordenadas son válidas, `not_checked` si no |
| `loop_geometry.tsv` | un par por fila: distancia, giros, fase, misma cara/cara opuesta, orientación, disposición, estado y `claim_level` |
| `loop_evidence.tsv` | estado por región: `candidate`/`no_evidence`/`not_checked` |
| `benchmark.json` | `no_gold`, resumen de estados y nulidad de fase |
| `component_contract.json` | declaración legible de inputs, outputs, estados, límites, gold e integración |

## Fase y estados

```text
turns = distancia_pb / 10.5
phase_deg = 360 * frac(turns)
same_face = |distancia - giro_entero * 10.5| <= phase_tolerance
opposite_face = |distancia - giro_medio * 10.5| <= phase_tolerance
geometry_compatible = same_face or opposite_face
```

| Caso | Estado | `claim_level` |
|---|---|---|
| Distancia en rango, orientación requerida y fase compatible | `candidate` | `geometry_only` |
| Distancia fuera de rango, orientación incompatible o fase intermedia | `no_evidence` | `geometry_only` |
| Contigs distintos, coordenadas o hebra faltantes | `not_checked` | `geometry_only` |

`loop_demonstrated` es siempre `no`. La evidencia textual repite que la
compatibilidad geométrica no demuestra loop.

## API

```python
from modules.dna_loop.module import MODULE, run_fn, selftest_fn, status_fn
from modules.dna_loop.geometry import (
    Site,
    helical_phase,
    pair_geometry,
    loop_pairs,
    pwm_sites,
    pwm_sites_from_regions,
    read_sites,
    read_pwms,
)
from modules.dna_loop.case import load_case, case_sites, case_report
```

- `helical_phase(distance_bp, period=10.5, tolerance_bp=1.5)`.
- `pair_geometry(site_a, site_b, ...)`: una fila de geometría.
- `loop_pairs(sites, ...)`: pares por región/contig.
- `pwm_sites(pwm, seq, ...)`: hits PWM en ambas hebras.
- `read_sites` / `read_pwms`: lectores TSV/JSON.
- `load_case`, `case_sites`, `case_report`: caso LacI de estudio.

Opciones: `max_distance`, `min_distance`, `period`, `phase_tolerance`,
`required_orientation` (`any`/`same`/`inverted`), `max_pairs`,
`pwm_min_score`, `window`, `max_regions`.

## Caso LacI

`case_laci.json` declara `role=case_study_not_training` y `training=false`.
O1 tiene coordenada verificada en este repositorio (366323–366343, hebra `-`,
PDB 1JWL). O2 y O3 quedan `not_located` para no inventar coordenadas; el
reporte los marca `not_checked`. El caso sirve para ejercitar la interfaz, no
para ajustar umbrales ni para reportar desempeño.

## Integración

| Módulo | Interfaz | Regla |
|---|---|---|
| `control_loops` | puede leer `loop_geometry.tsv` como contexto | no convertir un loop físico en un ciclo regulatorio ni crear aristas |
| `sigma_general` | comparte `operon_id`/ventana | no filtrar promotores por geometría |
| `tf_candidates` | los sitios PWM pueden venir de un motivo TF | un hit PWM no es unión |

No se modificó ninguno de esos módulos.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python estándar** (`csv`, `json`, `math`, `itertools`, `pathlib`, `re`) | geometría, PWM y lectura local | PSF-2.0 | [Python](https://www.python.org/) |
| **RegulonDB / DBTBS** | referencia parcial declarada; **no usadas** para puntuar | — | No aplica |
| **MEME / FIMO / TREEMM** | **no usados** | — | No aplica |
| **Biopython** | **no usado** | — | No aplica |
| **PDB 1JWL** | referencia de la coordenada O1 del caso; no se descarga | — | Ver `CREDITOS.md` |

Créditos completos: [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado actual: `no_gold`.** No hay gold de loops físicos. El módulo no
inventa F1 ni accuracy.

- `no_gold`: fase, orientación, distancia y estados correctos.
- Control descriptivo: fracción de compatibilidad observada frente a una
  nulidad de distancias uniformes en el mismo rango. No es un p-valor.
- K-12/DBTBS son referencia parcial de operadores, no gold de loops; no se
  descargan.
- El caso LacI no se usa para evaluar ni para entrenar.

Métricas verificables: `regions`, `sites`, `coordinate_sites`, `pwm_sites`,
`pairs`, `candidate`, `no_evidence`, `not_checked`, `pairs_truncated`,
`benchmark_status`.

## Límites

- Geometría compatible ≠ loop demostrado.
- Sin sitios/coordenadas no se calcula nada: `not_checked`.
- Una fase compatible no implica ocupación, estabilidad ni efecto
  regulatorio.
- Un hit PWM es un candidato de secuencia, no un sitio unido.
- La distancia se mide entre centros de sitios; no modela el camino físico del
  ADN ni la energía del loop.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_loop` |
| `name` | Loops físicos de ADN (geometría) |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `dna_loop_sites` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `dna_sites` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `dna_loop_sites` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `dna_loop_geometry` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `dna_loop_evidence` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `dna_loop_sites`.
- **Carpeta de ejecución**: `out/dna_loop/<genoma>/` (o `out/dna_loop/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `dna_loop_sites`, `dna_loop_geometry`, `dna_loop_evidence` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | geometría sintética/regiones | fase/orientación/distancia | LacI caso de estudio; no gold de loops | `docs/DNA_TOPOLOGY_PLAN.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **9 opciones**: `max_distance`, `min_distance`, `period`, `phase_tolerance`, `required_orientation`, `max_pairs`, `pwm_min_score`, `window`, `max_regions`.
- Botón de ejecución: «Calcular geometría de loops»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
