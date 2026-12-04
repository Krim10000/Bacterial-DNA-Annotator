# `dna_architectural`: proteínas arquitectónicas (NAPs)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI/CLI · **Orden:** 52 · **Categoría:** regulación
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin datos nuevos
> **Fuente de verdad:** [`module.py`](module.py), [`nap.py`](nap.py) y
> [`docs/DNA_TOPOLOGY_COMPONENTS.md`](../../docs/DNA_TOPOLOGY_COMPONENTS.md).

Componente 2 de los cinco componentes de arquitectura/topología. Separa tres
cosas que suelen confundirse:

1. **presencia** candidata de H-NS/Fis/IHF/HU/StpA en `tf_candidates.tsv`;
2. **ocupación** medida en una tabla opcional (ChIP, ChIP-exo, footprint,
   EMSA);
3. **unión** próxima, solo cuando la evidencia es footprint/EMSA/ChIP-exo.

La presencia de una proteína **no** es unión. H-NS/Fis/IHF/HU/StpA **no** se
modelan como operadores discretos: no se emite un mecanismo `nap_operator` y
todas las filas llevan `operator_model=not_discrete`.

## Qué hace

Para cada región regulatoria de un genoma:

1. lee regiones (`operons.tsv`, o `genes.tsv` como fallback);
2. busca H-NS/Fis/IHF/HU/StpA en `tf_candidates.tsv` por gen/alias; no exige
   `tf_candidate=yes` porque una NAP no es un TF clásico;
3. lee, si existe, `regulation/<genoma>/nap_occupancy.tsv`;
4. calcula features de arquitectura local (AT, A-tracts, curvatura proxy,
   bendability, GC skew, G4 proxy, repeticiones);
5. escribe tablas con estados `candidate`/`no_evidence`/`not_checked`.

## Qué NO hace

- **No** demuestra unión de NAPs; sin ocupación, `binding_status=not_checked`.
- **No** trata H-NS/Fis/IHF/HU/StpA como operadores discretos.
- **No** convierte ChIP en unión sitio-específica.
- **No** infiere función regulatoria ni crea aristas para `control_loops`.
- **No** emite probabilidades ni scores calibrados.
- **No** descarga datos ni usa red.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Regiones | `data/regulation/<genoma>/operons.tsv` | sí (o `genes.tsv`) | una fila por región |
| Regiones (fallback) | `data/regulation/<genoma>/genes.tsv` | si no hay operones | una fila por gen |
| Candidatos | `out/tf_candidates/<genoma>/tf_candidates.tsv` o `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | presencia candidata |
| Ocupación | `data/regulation/<genoma>/nap_occupancy.tsv` | no | ChIP/ChIP-exo/footprint/EMSA |
| Secuencia | `genes_meta.json` → FASTA/GBFF, `reference_genomes/`, `annotations/`, `raw/` | no | features de arquitectura |

### `nap_occupancy.tsv` (opcional)

```text
region_id  factor  factor_class  evidence_kind  value  method  source  citation
```

`factor_class` ∈ {`nucleoid`, `rnap`, `competition`}. `evidence_kind` ∈
{`chip`, `chip_exo`, `footprint`, `emsa`, `competition`}. Solo
`footprint`/`emsa`/`chip_exo` se consideran próximos a unión; `chip` es
ocupación poblacional. `competition` se reporta como ocupación, no como unión
de la NAP.

Para crear una cabecera vacía sin inventar valores:

```bash
python -m modules.dna_topology.templates data <genoma>
```

El comando crea `nap_occupancy.tsv` y las demás tablas de interfaz bajo
`data/regulation/<genoma>/`. Una tabla solo con cabecera deja
`binding_status=not_checked` o `no_evidence`, nunca `candidate`.

## Salidas

En `out/dna_architectural/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `nap_presence.tsv` | una fila por NAP detectada: `factor`, `protein_id`, `gene`, `presence_status`, `operator_model`, `mode` |
| `nap_context.tsv` | una fila por región: features + `presence_status`, `occupancy_status`, `binding_status` |
| `nap_candidates.tsv` | tres mecanismos por factor: `nap_presence`, `nap_occupancy`, `nap_binding`; `operator_model=not_discrete` |
| `benchmark.json` | contrato `no_gold` y referencias parciales |
| `component_contract.json` | declaración legible de inputs, outputs, estados, límites, gold e integración |

## Estados

| Estado | Significado |
|---|---|
| `candidate` | presencia candidata, ocupación medida o unión próxima según el mecanismo. **No** es función demostrada. |
| `no_evidence` | se consultó la tabla y no hay fila o el método no alcanza el criterio. |
| `not_checked` | falta la tabla o el dato. No es un cero. |

`binding_status` se mantiene en `not_checked` si no hay tabla de ocupación; no
se rellena por presencia.

## API

```python
from modules.dna_architectural.module import (
    MODULE,
    run_fn,
    selftest_fn,
    status_fn,
)
from modules.dna_architectural.nap import (
    NAP_FACTORS,
    NAP_MODES,
    classify_occupancy,
    detect_nap_presence,
)
```

- `detect_nap_presence(rows) -> list[dict]`: filtra H-NS/Fis/IHF/HU/StpA.
- `classify_occupancy(rows, table_present, region_id, factor) -> dict`:
  devuelve `occupancy_status` y `binding_status` separados.
- `run_fn(ctx, genome) -> ModuleResult`: escribe las tablas.
- `selftest_fn() -> str`: sintético, sin red.

Opciones: `window` (200 pb) y `max_regions` (200). No priorizan por score.

## Integración

| Módulo | Interfaz | Regla |
|---|---|---|
| `tf_candidates` | lee `tf_candidates.tsv` y reconoce `component=architectural` | presencia ≠ unión |
| `control_loops` | puede leer `nap_context.tsv`/`nap_candidates.tsv` como contexto | no crear aristas ni signos |
| `sigma_general` | comparte `operon_id`/ventana | no filtrar promotores ni usar NAPs como PWM |

No se modificó ninguno de esos módulos.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python estándar** (`csv`, `json`, `pathlib`, `re`) | TSV/JSON y lectura local | PSF-2.0 | [Python](https://www.python.org/) |
| **RegulonDB / DBTBS** | referencia parcial declarada; **no usadas** para puntuar | — | No aplica |
| **MEME / FIMO / TREEMM** | **no usados** | — | No aplica |
| **Biopython** | **no usado**; parser propio | — | No aplica |

Créditos completos: [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado actual: `no_gold`.** No hay gold de unión de NAPs para estas
regiones. El módulo no inventa F1 ni accuracy.

- `no_gold`: estados correctos, presencia/ocupación/unión separadas,
  `operator_model=not_discrete`.
- Controles negativos disponibles (descriptivos): secuencias *shuffled* y
  regiones codificantes. No se reporta F1, accuracy, precision, recall ni AUC.
- K-12/DBTBS son referencia parcial, no gold; no se descargan en los tests.

Métricas verificables: `regions`, `nap_factors_present`,
`presence_candidate`, `candidate`, `no_evidence`, `not_checked`,
`occupancy_table_present`, `sequence_available`.

## Límites

- Presencia de proteína ≠ unión.
- ChIP ≠ unión sitio-específica; footprint/EMSA/ChIP-exo se acercan, pero no
  demuestran función.
- H-NS/Fis/IHF/HU/StpA no son operadores discretos.
- Una feature de secuencia (AT, curvatura, G4, repeticiones) es un proxy de
  preferencia, no una medición de ocupación.
- Sin tabla de ocupación, `binding_status` es `not_checked`; nunca `candidate`.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_architectural` |
| `name` | Proteínas arquitectónicas (NAPs) |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `nap_presence` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `nap_presence` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `nap_context` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `dna_architectural_candidates` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `nap_presence`.
- **Carpeta de ejecución**: `out/dna_architectural/<genoma>/` (o `out/dna_architectural/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `nap_presence`, `nap_context`, `dna_architectural_candidates` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | regiones/NAPs descritas | presencia/ocupación/uníón separadas | no gold de unión; H-NS/Fis/IHF/HU no operadores discretos | `docs/DNA_TOPOLOGY_PLAN.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `window`, `max_regions`.
- Botón de ejecución: «Anotar contexto de NAPs»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
