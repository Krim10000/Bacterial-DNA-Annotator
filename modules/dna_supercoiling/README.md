# Supercoiling y torsión del ADN

> **Módulo:** `dna_supercoiling` · **Alcance:** especie activa · **Estado:** experimental
> **Qué produce:** contexto de torsión por región; **no estima ΔLk desde secuencia**.

## Qué es y qué no es

Este módulo reúne, por región regulatoria:

- **ΔLk/Lk/σ medidos**, si existe una tabla declarada;
- **presencia génica de topoisomerasas** (no actividad);
- **contexto de NAPs** (presencia/ocupación; no unión funcional);
- **features descriptivas de secuencia** (A-tracts, GC skew, G4, repeticiones);
- **candidatos intergénicos** que cruzan genes flanqueantes, orientación,
  topoisomerasas/NAPs cercanas y features.

No mide supercoiling, no infiere ΔLk desde la secuencia y no convierte la
presencia de una topoisomerasa en actividad.

```text
ΔLk medido ≠ ΔLk estimado
presencia de topoisomerasa ≠ actividad
presencia/ocupación de NAP ≠ unión funcional
feature de secuencia ≠ supercoiling
```

## Qué reutiliza

No reinventa la geometría:

| Componente | Origen |
|---|---|
| ΔLk, Lk, σ y tabla de topoisomerasas | [`dna_topology/torsion.py`](../dna_topology/torsion.py) |
| A-tracts, G4, repeticiones | [`dna_topology/shape.py`](../dna_topology/shape.py) |
| regiones y secuencia | [`dna_topology/module.py`](../dna_topology/module.py) |
| presencia/ocupación de NAPs | [`dna_architectural/nap.py`](../dna_architectural/nap.py) |

## Entradas locales

| Entrada | Ruta | Uso |
|---|---|---|
| regiones | `regulation/<genoma>/operons.tsv` o `genes.tsv` | una fila por región |
| genes | `regulation/<genoma>/genes.tsv` | detectar topoisomerasas por nombre/producto |
| genoma | `annotations_ab_initio/<genoma>/annotation.gbk`, `raw/`, etc. | features de secuencia |
| TF/NAPs | `tf_candidates/<genoma>/tf_candidates.tsv` | presencia de H-NS/Fis/IHF/HU/StpA |
| `out/catalog_protein_classifier/<genoma>/predictions.tsv` | clase de proteína por gen (opcional) |
| ΔLk | `regulation/<genoma>/torsion_measurements.tsv` | opcional; medición declarada |
| topoisomerasas | `regulation/<genoma>/topoisomerases.tsv` | opcional; actividad/susceptibilidad |
| ocupación NAP | `regulation/<genoma>/nap_occupancy.tsv` | opcional; ChIP/EMSA/footprint |

### `torsion_measurements.tsv` (opcional)

```text
region_id  measure  value  bp  method  source  citation
```

`measure` ∈ {`delta_lk`, `linking_number`, `superhelical_density`}. Sin método
declarado, la fila se reporta como `not_checked`; no se inventa el valor.

### `topoisomerases.tsv` (opcional)

```text
region_id  gene  evidence_kind  method  source  citation
```

Solo `activity`/`susceptibility` cuentan como medida. `gene_presence` no es
actividad.

## Salidas

En `out/dna_supercoiling/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `supercoiling_context.tsv` | una fila por región: ΔLk, topoisomerasas, NAPs, features |
| `supercoiling_candidates.tsv` | mecanismos separados: `delta_lk`, `topoisomerase_context`, `nap_context` |
| `supercoiling_intergenic_candidates.tsv` | **candidatos de región intergénica** con genes flanqueantes, orientación y features |
| `summary.json` | conteos, tablas presentes, límites |

Campos clave:

- `delta_lk`, `delta_lk_method`, `delta_lk_status`;
- `topoisomerase_genes`, `topoisomerase_nearby`, `topo_status`;
- `protein_class`, `class_confidence` (si hay classifier);
- `nap_factors`, `nap_presence_status`, `nap_binding_status`;
- `a_tract_phase_coherence`, `g4_proxy_per_kb`, `repeat_density_proxy`;
- `status`, `claim_level`, `evidence`, `limits`.

`claim_level` posibles:

```text
measured_delta_lk
topoisomerase_activity
not_checked
```

Las features de secuencia **no** cambian el `claim_level` a supercoiling.

## Uso

```python
from modules import get
from modules.base import RunContext

mod = get("dna_supercoiling")
ctx = RunContext(data_root=..., out_root=..., config={"max_regions": 200})
result = mod.run(ctx, "ecoli_k12")
```

Opciones:

| Opción | Default | Uso |
|---|---|---|
| `window` | 300 | ventana aguas arriba |
| `max_regions` | 200 | límite de regiones |
| `nearby_bp` | 10000 | radio de topoisomerasas cercanas |

## Interpretación

- `status=candidate` solo si hay **ΔLk medido** o **actividad/susceptibilidad**
  de topoisomerasa declarada.
- Sin medición, `delta_lk_status=not_checked`; no es un cero.
- `topo_status=not_checked` con solo presencia génica: correcto.
- `nap_binding_status=not_checked` sin tabla de ocupación.
- `gc_skew`, `a_tract_phase_coherence`, `g4_proxy_per_kb` son contexto, no
  supercoiling.
- En `supercoiling_intergenic_candidates.tsv`:
  - `orientation=divergent/convergent` es contexto de twin-domain, no prueba
    de supercoiling;
  - `topoisomerase_nearby` es cercanía génica, no actividad;
  - `promoter_overlap` es proximidad a un TSS aproximado;
  - `status=candidate` es una hipótesis de región sensible, no una medición.

## Límites

- No hay gold de supercoiling por región en el proyecto.
- No se calcula F1, accuracy ni probabilidades.
- La secuencia no reemplaza una medición de ΔLk.
- La presencia de una topoisomerasa no demuestra actividad ni diana.
- La ocupación de una NAP no demuestra unión funcional.
- No descarga datos ni usa red.

## Benchmark de casos documentados

El módulo no inventa casos. Para evaluar si detecta regiones documentadas:

```bash
python -m modules.dna_supercoiling.benchmark \
  --cases docs/examples/dna_supercoiling/cases.tsv \
  --candidates out/dna_supercoiling/ecoli_k12/supercoiling_intergenic_candidates.tsv \
  --out out/dna_supercoiling/ecoli_k12/benchmark.tsv
```

Plantilla de casos:

```text
case_id  genome  gene  operon  region_id  condition  direction
measure  value  method  pmid  doi  evidence
```

El benchmark cruza por `region_id`, gen flanqueante u operón, y reporta
`hit` dentro de `top_k`. Es evaluación, no entrenamiento.

Resultado actual: **10/22 en top-50**, con **1 control negativo** marcado como
candidato. No es un detector validado. Detalle:
[`DNA_SUPERCOILING_BENCHMARK.md`](../../docs/DNA_SUPERCOILING_BENCHMARK.md).

## Pruebas

```bash
python -m pytest tests/test_dna_supercoiling.py -q
```

## Créditos

- `dna_topology` del proyecto para torsión y shape.
- `dna_architectural` del proyecto para NAPs.
- Sin herramientas externas nuevas.

---

_Última modificación: 2026-11-30._

## Herramientas y bases de datos

En desarrollo; ver [`CREDITOS.md`](../../CREDITOS.md).

---

_Última modificación: 2026-11-30._

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_supercoiling` |
| `name` | Supercoiling y torsión del ADN |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `supercoiling_context` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `supercoiling_context` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `supercoiling_context`.
- **Carpeta de ejecución**: `out/dna_supercoiling/<genoma>/` (o `out/dna_supercoiling/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `supercoiling_context` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | desarrollo | topología | módulo en desarrollo; no usar como gold | `docs/DNA_TOPOLOGY_PLAN.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `window`, `max_regions`, `nearby_bp`.
- Botón de ejecución: «Analizar contexto de supercoiling»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->

---

_Última modificación: 2026-12-01._
