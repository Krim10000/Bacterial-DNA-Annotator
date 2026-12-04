# `dna_topology`: arquitectura y topología del ADN (features)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI/CLI · **Orden:** 49 · **Categoría:** regulación
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin datos nuevos
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/DNA_TOPOLOGY_PLAN.md`](../../docs/DNA_TOPOLOGY_PLAN.md).

Módulo **descriptivo y conservador** para separar cinco problemas que no son el
mismo algoritmo:

1. **arquitectura del ADN** — A-tracts, AT-richness, curvatura intrínseca,
   bendability y GC skew;
2. **proteínas arquitectónicas** — H-NS, Fis, IHF, HU y StpA, que no son
   operadores discretos;
3. **supercoiling/torsión** — ΔLk, topoisomerasas y susceptibilidad;
4. **loops de ADN** — O1/O2/O3, distancia, orientación y fase;
5. **represión por ocupación/roadblock** — ARN polimerasa, nucleoide y
   competencia.

Este módulo implementa **solo la capa 1** (features de secuencia). Las capas 2–5
quedan explícitamente `not_checked` y se describen como interfaces en el plan.
No se presenta una feature de secuencia como medición de supercoiling.

## Qué hace

Para cada región regulatoria de un genoma:

1. lee `operons.tsv`; si no existe, cae a `genes.tsv`;
2. corta una ventana aguas arriba del ancla (`window`, por defecto 200 pb),
   en orientación de transcripción y truncada en los bordes del contig;
3. calcula features de composición y arquitectura;
4. emite candidatos con umbrales declarados y estados explícitos;
5. escribe dos TSV y declara los casos que no pudo evaluar.

## Qué NO hace

- **No mide supercoiling** ni estima ΔLk, densidad de superenrollamiento,
  torsión local o energía de deformación.
- **No mide topoisomerasas** ni infiere su actividad o susceptibilidad.
- **No demuestra unión** de H-NS/Fis/IHF/HU/StpA. La presencia de una proteína
  arquitectónica no es evidencia de ocupación.
- **No modela loops LacI** ni O1/O2/O3, ni distancia, orientación o fase de
  loops. LacI es un caso de estudio, no un set de entrenamiento.
- **No infiere represión por roadblock** (RNAP, nucleoide, competencia).
- **No emite probabilidades** ni scores calibrados contra un gold.
- **No usa redes, bases externas ni datos reales** en la autoprueba.

## Las cinco capas

| # | Caso | Estado en este módulo | Salida |
|---|---|---|---|
| 1 | Arquitectura del ADN | implementado (features) | `architectural_features.tsv`, filas de `topology_candidates.tsv` |
| 2 | Proteínas arquitectónicas | interfaz, no implementado | `architectural_protein_binding` = `not_checked` |
| 3 | Supercoiling/torsión | no implementado | `supercoiling_delta_lk` y `topoisomerase_context` = `not_checked` |
| 4 | Loops de ADN | interfaz futura `dna_loop` | `dna_loop` = `not_checked` |
| 5 | Ocupación/roadblock | no implementado | `roadblock_occupancy` = `not_checked` |

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Regiones | `data/regulation/<genoma>/operons.tsv` | preferido: una región por operón |
| Regiones (fallback) | `data/regulation/<genoma>/genes.tsv` | si no hay operones |
| Secuencia | `genes_meta.json` → FASTA/GBFF, `reference_genomes/`, `annotations/`, `raw/` | ventana regulatoria |

La secuencia se lee con un parser FASTA/GBFF propio (sin Biopython). Si no hay
secuencia, el módulo **no falla**: escribe filas `not_checked` y lo advierte.

## Salidas

En `out/dna_topology/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `architectural_features.tsv` | una fila por región: ventana, composición, A-tracts, fase, bendability, GC skew y estado |
| `topology_candidates.tsv` | una fila por región y mecanismo: `candidate`, `no_evidence` o `not_checked`, con métrica, umbral, evidencia y límite |

### Features (`architectural_features.tsv`)

| Columna | Definición |
|---|---|
| `at_frac`, `gc_frac` | fracción sobre bases A/C/G/T válidas |
| `gc_skew` | `(G-C)/(G+C)`, con signo |
| `a_tract_count`, `a_tract_bp`, `a_tract_max` | tractos homopoliméricos A o T de longitud `>= min_a_tract` |
| `a_tract_frac` | pb en A-tracts / bases válidas |
| `curvature_proxy` | coherencia circular de los centros de A-tracts con período 10.5 pb; requiere `>= 3` A-tracts |
| `a_tract_phase_bp` | fase dominante módulo 10.5 pb (solo si hay `>= 3` A-tracts) |
| `bendability_proxy` | fracción de pasos YR (`CA`, `CG`, `TA`, `TG`) |
| `status`, `reason` | estado de la región y motivo si no se evaluó |

`curvature_proxy` y `bendability_proxy` son **proxies declarados**, no ángulos,
energías ni valores medidos. `at_rich` solo indica si se superó `min_at`.

### Candidatos (`topology_candidates.tsv`)

La columna `case` separa los cinco problemas: `dna_architecture`,
`architectural_proteins`, `supercoiling`, `dna_loops` y `roadblock`.

Mecanismos evaluados: `at_richness`, `a_tract`, `intrinsic_curvature`,
`bendability`, `gc_skew`. Mecanismos que siempre quedan `not_checked`:
`architectural_protein_binding`, `supercoiling_delta_lk`,
`topoisomerase_context`, `dna_loop`, `roadblock_occupancy`.

Umbrales (constantes del módulo): coherencia de curvatura `>= 0.50` con al menos
3 A-tracts; bendability YR `>= 0.35`; `|GC skew| >= 0.10`; `AT >= min_at`;
al menos un A-tract de `>= min_a_tract` pb. Cambiar un umbral cambia
`candidate`/`no_evidence`, no la interpretación biológica.

## Estados

| Estado | Significado |
|---|---|
| `candidate` | La feature de secuencia superó el umbral declarado. **No** implica supercoiling, unión ni represión. |
| `no_evidence` | Se evaluó y no superó el umbral. No es “ausencia demostrada”. |
| `not_checked` | Faltó la entrada o el mecanismo no está implementado. No es un cero. |

No hay probabilidades. La métrica y el umbral permiten recalcular el estado.

## API

```python
from modules.dna_topology.module import (
    MODULE,
    extract_regions,
    load_genome_sequence,
    run_fn,
    selftest_fn,
    sequence_features,
    status_fn,
    topology_candidates,
)
```

- `status_fn(data_root) -> ModuleStatus`: disponible solo si hay al menos un
  `regulation/<genoma>/operons.tsv` o `genes.tsv`.
- `run_fn(ctx, genome) -> ModuleResult`: escribe los dos TSV.
- `selftest_fn() -> str`: secuencia sintética, sin red ni datos reales.
- `extract_regions(data_root, genome, max_regions=200)`.
- `sequence_features(seq, min_at=0.60, min_a_tract=4)`.
- `topology_candidates(genome, region_id, features, checked=True, ...)`.

Opciones: `window` (200 pb), `min_at` (0.60), `min_a_tract` (4 pb) y
`max_regions` (200). No priorizan por score.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python estándar** (`csv`, `math`, `pathlib`, `gzip`, `json`) | TSV, FASTA/GBFF, aritmética y lectura local | PSF-2.0 | [Python](https://www.python.org/) |
| **RegulonDB / DBTBS** | **no usados** en este cálculo; no se descargan | — | No aplica |
| **MEME / FIMO / TREEMM** | **no usados**; no se invocan | — | No aplica |
| **Biopython** | **no usado**; el parser es propio | — | No aplica |

El módulo no incorpora una base de datos nueva ni redistribuye secuencias.
Créditos completos y reglas de atribución: [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado actual: `no_gold`.** No existe un gold de supercoiling, ΔLk, curvatura
o unión de proteínas arquitectónicas para estas regiones, y este módulo no
genera uno. La serie de pruebas es sintética y solo comprueba el contrato.

- `no_gold`: features deterministas, estados correctos y ausencia de
  probabilidades; no se reporta accuracy.
- `partial` (futuro, no ejecutado): cobertura de regiones con secuencia,
  sensibilidad a `window` y comparación descriptiva con anotaciones curadas de
  promotores. No sería validación de topología.

Métricas verificables hoy: `regions`, `features`, `candidate`, `no_evidence`,
`not_checked`, `sequence_available`. No se publica “precisión” de un mecanismo
sin gold.

## Límites

- Una ventana AT-rich no es un A-tract; un A-tract no es una curvatura.
- Un `candidate` de curvatura es una hipótesis de arquitectura, no una
  medición de bend.
- La ausencia de secuencia o de ocupación produce `not_checked`, nunca
  `no_evidence`.
- El módulo no reemplaza a `control_loops`, `sigma_general`, `tf_candidates` ni
  a un futuro `dna_loop`; solo deja una tabla de contexto verificable.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_topology` |
| `name` | Topología y arquitectura del ADN (features) |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `dna_topology_features` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `dna_topology_features` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `dna_topology_candidates` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `dna_topology_features`.
- **Carpeta de ejecución**: `out/dna_topology/<genoma>/` (o `out/dna_topology/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `dna_topology_features`, `dna_topology_candidates` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | regiones regulatorias sintéticas/descritas | features de arquitectura y candidatos | proxies; sin gold de torsión ni loop | `docs/DNA_TOPOLOGY_PLAN.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `window`, `min_at`, `min_a_tract`, `max_regions`.
- Botón de ejecución: «Calcular arquitectura del ADN»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
