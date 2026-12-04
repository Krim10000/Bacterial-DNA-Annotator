# Membrana y transporte (`membrane`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 80 · **Categoría:** genómica
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> `webapp/membrane_layer.py` y `scripts/membrane/`.

## Qué hace

Clasifica proteínas de membrana y transporte: hélices transmembrana, señal
péptido, lipoproteínas, transportadores y sustrato cuando es explícito. Usa un
panel Pfam curado (transporte, secreción, membrana, lipoproteína, señal) y
heurísticas declaradas de hidrofobicidad, señal péptido y lipobox.

**No sustituye** TMHMM, SignalP ni PSORTb. Son heurísticas CPU, sin GPU y sin
descarga de modelos grandes.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Tabla por genoma | `data/membrane/<genoma>.tsv` | clasificación |
| Panel Pfam | `data/membrane/pfam_panel/membrane_panel.hmm` | hmmscan |
| GFF/proteínas | `data/annotations_ab_initio/` | CDS de partida |
| `functional.tsv` | salida de anotación | nombre/función |

## Salidas

`out/membrane/<genoma>_summary.json`:

```text
genome, source, rows, by_type, by_confidence
```

La tabla completa se genera con
`python scripts/membrane/06_run_full.py`.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **HMMER** | hmmscan del panel | BSD-3-Clause | [Eddy 2011](https://doi.org/10.1371/journal.pcbi.1002195) |
| **Pfam** | panel curado membrana/transporte/secreción | CC0 | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **UniProt** | anotación funcional de partida | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |

No se usan SignalP, TMHMM, Phobius, PSORTb ni TCDB como dependencias del
módulo. Si se incorporan, deben añadirse a [`CREDITOS.md`](../../CREDITOS.md).

## Cómo se ejecuta

```bash
python scripts/membrane/06_run_full.py
python -m modules --selftest membrane
```

La GUI solo resume `data/membrane/<genoma>.tsv`; no ejecuta hmmscan.

## Opciones

| Opción | Default | Qué documenta |
|---|---|---|
| `tm` | `true` | hélices transmembrana (Kyte-Doolittle) |
| `signal` | `true` | señal péptido (heurística) |
| `lipoprotein` | `true` | lipobox y procesamiento |
| `transporters` | `true` | transportadores y sustrato explícito |

## Límites

- Cobertura actual: **22 genomas piloto**, no los 400.
- La hidrofobicidad y el señal péptido son heurísticas; no son predicciones
  entrenadas como TMHMM/SignalP.
- Un transportador identificado no prueba qué sustrato transporta in vivo.
- La clasificación depende del panel Pfam; familias nuevas pueden faltar.
- No se modela topología ni número exacto de hélices por estructura.

## Benchmark

**Estado:** `partial` · **Dataset:** 22 genomas piloto · **Métrica:** validación de contrato · **Valor:** pass.

Fuente: [`scripts/membrane/05_validate_outputs.py`](../../scripts/membrane/05_validate_outputs.py). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Constructor de membrana](../../docs/AGENT_MEMBRANE_BUILDER.md)
- [Integraciones](../../docs/INTEGRATIONS.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `membrane` |
| `name` | Membrana y transporte |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `membrane` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `membrane` | `data/membrane/{genome}.tsv` | Clasificación de membrana, señal péptido y transporte. |

- **Principal** (`deliverable`): `membrane`.
- **Carpeta de ejecución**: `out/membrane/<genoma>/` (o `out/membrane/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **HMMER** (`SRC:hmmer`) — dominios (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 22 genomas piloto | validación de contrato | pass | `scripts/membrane/05_validate_outputs.py` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `tm`, `signal`, `lipoprotein`, `transporters`.
- Botón de ejecución: «Resumir membrana»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
