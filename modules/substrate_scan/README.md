# Sustratos candidatos (`substrate_scan`)

> **Última modificación:** 2026-11-29
> **Estado:** experimental; exploratory.

Envuelve 141/142/143 para un candidato del catálogo y la especie activa.

## Flujo

```text
candidato del catálogo
  → 144 tarjeta de identidad
  → 141 PWM M16 sobre el proteoma
  → 142 dominio/localización/exposición
  → cola de docking (sin ejecutar)
```

## Reglas

- Si `identity_class=none`, el resultado es **exploratory**; no se presenta
  como función transferida.
- El candidato y la especie activa deben coincidir; si no, `allow_cross`.
- Sin PWM o sin proteoma, bloquea.
- 143 es benchmark, no se ejecuta por caso.
- No hay docking ni peptidómica.

## Uso

```bash
python -m modules --selftest substrate_scan
```

En la GUI: **Módulos → Alcance Catálogo × especie → Sustratos candidatos**.

## Créditos

M16/PWM y proteoma local. Sin docking ni peptidómica. Ver [`CREDITOS.md`](../../CREDITOS.md).

## Benchmark

**Estado:** `no_gold` · **Dataset:** M16 + proteoma · **Métrica:** cobertura de candidatos · **Valor:** exploratory; sin docking ni peptidómica.

## Herramientas y bases de datos

P2Rank/fpocket y tablas locales; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `substrate_scan` |
| `name` | Sustratos candidatos de proteasas |
| `version` | `1.0.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `substrate_scan` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pocket_catalysis` | `data/sigma/structures/pocket_catalytic_cross.tsv` | Cruce catalítico M-CSA/EnzyMM por bolsillo. |
| `candidate_decision_matrix` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `substrate_scan` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `substrate_scan`.
- **Carpeta de ejecución**: `out/substrate_scan/<genoma>/` (o `out/substrate_scan/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `substrate_scan` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

Sin fuentes externas verificables para este módulo. No se inventan créditos: la deuda está documentada en `docs/CREDITS_MODULES.md`.

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | M16 + proteoma | sustratos candidatos | exploratory; sin docking ni peptidómica | `docs/SUBSTRATE_SCAN.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **8 opciones**: `accession`, `pwm`, `pocket_rank`, `top`, `skip_motif`, `run_refine`, `allow_remote`, `allow_cross`.
- Botón de ejecución: «Buscar sustratos candidatos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
