# control_loops

> **Última modificación:** 2026-11-28

Construye un grafo causal tipado y genera frases con evidencia para siete
casos de K-12: **lac**, **trp**, **SOS**, **Fur**, **CRP/glucosa**,
**FNR/anaerobiosis** y **regulón Fur completo**.

## Qué hace

- lee operones, sigma, regulón y, si existe, RegulonDB GT;
- crea nodos `operon`, `tf`, `sigma`, `metabolite`, `condition`, `protein`;
- crea aristas `tf_regulon`, `sigma_promoter`, `metabolite_modulates`,
  `protein_modulates`, `operon_encodes`, `enzyme_produces`;
- genera una frase por caso;
- declara `missing` y estado del lazo.

## Salida

```text
control_loops/<genoma>/
  control_nodes.tsv
  control_edges.tsv
  control_loops.tsv
  control_statements.md
  control_summary.json
  control_validation.tsv
```

## Regla

```text
tf=true no basta.
Sin sitio/efector no se afirma regulación.
Sin enzima/efector no se cierra un lazo metabólico.
```

## Herramientas y bases de datos

RegulonDB GT, sigma_promoters, regulón, operones y anotaciones internas.
Ver [`CREDITOS.md`](../../CREDITOS.md). No usa una fuente nueva.

## Benchmark

`no_gold`: cuatro casos K-12 curados, no una validación de precisión.

```text
lac:             signed_loop_candidate
trp:             signed_loop_candidate
sos:             incomplete
fur:             incomplete
crp_glucose:     incomplete
fnr_anaerobiosis: incomplete
fur_regulon:     incompleto (85 targets GT)
```

Validación K-12 contra RegulonDB GT: **134/227 aristas apoyadas**; 93 no
coinciden (61 PWM, 30 IHF, 2 mapeo).

Esquema: [`docs/CONTROL_LOOPS_SCHEMA.md`](../../docs/CONTROL_LOOPS_SCHEMA.md).
Caso sigma lac: [`docs/SIGMA_LAC_CASE.md`](../../docs/SIGMA_LAC_CASE.md).
Validación K-12: [`docs/CONTROL_LOOPS_K12_VALIDATION.md`](../../docs/CONTROL_LOOPS_K12_VALIDATION.md).
PWM: [`docs/PWM_EXPANSION.md`](../../docs/PWM_EXPANSION.md).
Resumen 401: [`docs/CONTROL_LOOPS_401.md`](../../docs/CONTROL_LOOPS_401.md).
Visualizaciones: [`docs/CONTROL_LOOPS_VISUALS.md`](../../docs/CONTROL_LOOPS_VISUALS.md).
Herramientas externas: [`docs/EXTERNAL_CONTROL_RESCUE_TOOLS.md`](../../docs/EXTERNAL_CONTROL_RESCUE_TOOLS.md).

## Límite

Una frase con aristas documentadas no demuestra el lazo en este organismo.
El operón es una hipótesis de transcripción; el efector es curado.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `control_loops` |
| `name` | Ciclos regulatorios (no loops de ADN) |
| `version` | `1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `control_loops` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `sigma_promoters` | `data/sigma/{genome}/sigma_promoters.tsv` | Promotores sigma-dependientes y factor asignado. |
| `external_edges` | `data/regulation/{genome}/external_edges.tsv` | Aristas regulatorias externas/curadas opcionales. |
| `regulondb_gt` | `data/regulondb/gt/gt_operons.tsv` | Verdad curada de operones de RegulonDB (K-12). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `control_loops` | `?` | **falta registrar o declarar la deuda**. |
| `control_edges` | `?` | **falta registrar o declarar la deuda**. |

- **Principal** (`deliverable`): `control_loops`.
- **Carpeta de ejecución**: `out/control_loops/<genoma>/` (o `out/control_loops/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `control_loops`, `control_edges` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | K-12: 7 casos; 401 genomas con resumen | frases con evidencia; cobertura 401 | 401/401 con aristas; 376 con TF; 1 con lazos (K-12); 134/227 GT; operón F1 0,808; sin F1 de lazos | `docs/CONTROL_LOOPS_401.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `case_set`.
- Botón de ejecución: «Construir lazos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
