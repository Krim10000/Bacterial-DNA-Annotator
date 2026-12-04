# Candidatos de loops de ADN mediados por proteínas

> **Última modificación:** 2026-11-30

> **Módulo:** `dna_loop_abinitio` · **Alcance:** especie activa · **Estado:** experimental
> **Qué produce:** pares de sitios candidatos a un loop de ADN, no loops demostrados.

## Qué es y qué no es

Este módulo busca **pares de sitios de unión compatibles con un puente proteico**
en bacterias, usando solo datos locales:

- genoma;
- genes y operones;
- proteoma/TF candidatos;
- secuencia.

No descarga datos, no lee PRODORIC/RegulonDB/CollecTF y no usa operadores ni
PWM curadas en runtime.

**No es un demostrador de loops.** Un par candidato significa:

```text
motivo de novo + dos sitios + distancia + contexto
```

No significa unión, no significa loop físico y no reemplaza 3C/4C, ChIP-exo,
footprinting ni genética de fase.

## Entradas

| Dato | Ruta local |
|---|---|
| genoma | `annotations_ab_initio/<genoma>/annotation.gbk`, `raw/`, `reference_genomes/` o `allostery/work/` |
| genes | `regulation/<genoma>/genes.tsv` |
| operones | `regulation/<genoma>/operons.tsv` |
| TF candidatos | `tf_candidates/<genoma>/tf_candidates.tsv` |
| comparación | `regulation/<genoma>/dna_sites.tsv` y `out/dna_loop/<genoma>/loop_geometry.tsv` (opcional) |

## Rutas de motivos

| Ruta | Uso |
|---|---|
| **TREEMM** | primaria: descubre `box1 + spacer + box2`, sin PWM curada |
| **k-mer** | complemento de recall |
| **half-site** | nicho: repeticiones locales con Hamming ≤1 |
| **ensemble** | unión; **no recomendada** sin reranking |

Resultado del benchmark K-12 (7 casos):

| Ruta | Media Δ | ≤50 pb |
|---|---:|---:|
| TREEMM | 46.1 pb | 6/7 |
| k-mer | 133.0 pb | 5/7 |
| ensemble | 111.6 pb | 3/7 |
| half-site | 107.1 pb | 2/7 |

TREEMM es la ruta primaria; k-mer complementa; half-site gana casos aislados
(`deoCABD`, `galETKM`). El ensemble ingenuo diluye el ranking.

## Salidas

En `out/dna_loop_abinitio/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `motifs.tsv` | ruta, semilla, consenso, PWM, información, enriquecimiento |
| `sites.tsv` | sitios por motivo, hebra, score, operón, distancia al TSS |
| `loop_candidates.tsv` | pares globales |
| `loop_candidates_by_operon.tsv` | **mejor par por operón**; tabla recomendada |
| `summary.json` | parámetros, conteos, comparación y límites |

Campos clave de un candidato:

- `route`: `treemm`, `kmer`, `halfsite`;
- `candidate_tf`, `tf_source`, `tf_distance`: TF en el mismo operón o ≤10 kb;
- `distance_bp`, `orientation`;
- `phase_class`, `phase_score_ensemble`, `phase_classes`;
- `tier`: `A_tf_context` o `B_motif_pair`;
- `curated_site_overlap`, `previous_loop_overlap`;
- `status=candidate`, `claim_level=...`, `loop_demonstrated=no`.

## Cómo interpretarlo

- `candidate` = hipótesis geométrica/motivo-par; **no loop demostrado**.
- `tier=A_tf_context` = hay un TF candidato cerca; **no** que ese TF una los sitios.
- `phase_class=intermediate` no se descarta: la fase es una capa blanda.
- `curated_site_overlap=0` no significa “no hay loop”; solo que no hay archivo
  previo con el que comparar.
- Usar `loop_candidates_by_operon.tsv`, no el top global, para revisar un operón.

## Uso

Como módulo del proyecto:

```python
from modules import get
from modules.base import RunContext

mod = get("dna_loop_abinitio")
ctx = RunContext(data_root=..., out_root=..., config={"route": "treemm"})
result = mod.run(ctx, "ecoli_k12")
```

Como CLI:

```bash
python -m modules.dna_loop_abinitio --genome ecoli_k12 --route treemm
python -m modules.dna_loop_abinitio --genome ecoli_k12 --route kmer
python -m modules.dna_loop_abinitio --genome ecoli_k12 --route halfsite
```

Opciones principales: `route`, `max_operons`, `top_motifs`, `min_pwm_score`,
`scan_radius`, `min_loop_distance`, `max_loop_distance`, `phase_weight`,
`max_pairs_per_operon`, `max_total_pairs`, `operon_filter`.

## Límites

- Motivo de novo ≠ TF nombrado.
- Par de sitios ≠ loop demostrado.
- TREEMM usa una aproximación `box1 + spacer + box2`, no el modelo exacto.
- El benchmark es K-12, 7 casos; no es multi-especie.
- No hay validación experimental.
- La fase es una capa blanda; `intermediate` no se filtra.
- No usa fuentes curadas en runtime.

## Benchmark y métodos

- [Comparación de rutas](../../docs/DNA_LOOP_ABINITIO_ROUTES.md)
- [Pipeline y límites](../../docs/DNA_LOOP_ABINITIO_PIPELINE.md)
- [Protocolo ciego](../../docs/DNA_LOOP_ABINITIO_PROTOCOL.md)
- [Casos de literatura](../../docs/DNA_LOOP_LITERATURE_CASES.md)

## Créditos

- **TREEMM** para descubrimiento de motivos.
- **`tf_candidates`** del proyecto para el prior de proteoma.
- **`dna_loop`** del proyecto para geometría/fase.
- Benchmark: casos publicados en `docs/DNA_LOOP_LITERATURE_CASES.md`.

## Herramientas y bases de datos

TREEMM, genoma/genes/operones y `tf_candidates`; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_loop_abinitio` |
| `name` | Candidatos de loops de ADN |
| `version` | `0.2.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `dna_loop_candidates` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `dna_loop_candidates` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `dna_loop_candidates`.
- **Carpeta de ejecución**: `out/dna_loop_abinitio/<genoma>/` (o `out/dna_loop_abinitio/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `dna_loop_candidates` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **TREEMM** (`SRC:treemm`) — motivos de promotor (decorador `@credit`) · [http://genome.jouy.inra.fr/~pnicolas/treemm/](http://genome.jouy.inra.fr/~pnicolas/treemm/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 7 casos / TREEMM | pares de sitios | no es loop demostrado; benchmark 46 pb | `docs/DNA_LOOP_LITERATURE_CASES.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **11 opciones**: `route`, `max_operons`, `top_motifs`, `min_pwm_score`, `scan_radius`, `min_loop_distance`, `max_loop_distance`, `phase_weight`, `max_pairs_per_operon`, `max_total_pairs`, `operon_filter`.
- Botón de ejecución: «Generar candidatos de loops»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
