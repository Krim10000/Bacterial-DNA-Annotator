# Móviles y defensa (`mobile`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 50 · **Categoría:** genómica
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `scripts/mobile/`.

## Qué hace

Tipa elementos móviles y de defensa: transposones/IS, sistemas CRISPR-Cas,
arrays y espaciadores, resistencia a antimicrobianos (AMR), profagos, sistemas
de restricción-modificación y toxina-antitoxina. Combina tres evidencias:
nombre del producto, dominio Pfam del panel curado y detección previa
(coordenadas ya resueltas).

No es un AMRFinderPlus ni un CRISPRCasFinder: es un tipado propio, declarado y
reproducible sobre un panel Pfam curado.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Tipado por genoma | `data/mobile_typing/<genoma>.tsv` | tabla de elementos |
| CRISPR/espaciadores | `data/mobile_typing/crispr_spacers/` | arrays |
| Panel Pfam | `scripts/mobile/pfam_panel_spec.json` | categorías curadas |
| GFF/proteínas | `data/annotations_ab_initio/` | CDS y productos |

## Salidas

`out/mobile/<genoma>_summary.json`:

```text
genome, source, rows, by_element, by_subtype, by_confidence
```

La tabla completa vive en `data/mobile_typing/<genoma>.tsv` y se genera con
`bash scripts/mobile/run_all.sh`.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **HMMER** | búsqueda de dominios Pfam | BSD-3-Clause | [Eddy 2011](https://doi.org/10.1371/journal.pcbi.1002195) |
| **Pfam** | panel curado de mobiloma/defensa/AMR | CC0 | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **NCBI RefSeq** | genomas y anotaciones de partida | datos públicos; políticas NCBI | [NCBI](https://www.ncbi.nlm.nih.gov/) |

El detector de arrays CRISPR es propio (tipo CRT), no CRT/CRISPRCasFinder
externo. La lista de AMR se apoya en familias Pfam y nombres de producto; no se
usa ResFinder ni AMRFinderPlus.

## Cómo se ejecuta

```bash
bash scripts/mobile/run_all.sh
SKIP_SCAN=1 bash scripts/mobile/run_all.sh   # reutiliza pfam_hits.tsv
python -m modules --selftest mobile
```

## Opciones

| Opción | Default | Qué documenta |
|---|---|---|
| `cas` | `true` | sistemas CRISPR-Cas |
| `crispr` | `true` | arrays y espaciadores |
| `amr` | `true` | resistencia a antimicrobianos |
| `prophage` | `true` | profagos |

Las opciones describen la etapa; el módulo GUI solo resume la tabla ya
calculada.

## Límites

- Cobertura actual: **23 genomas piloto**, no los 400. Si el genoma no tiene
  `data/mobile_typing/<genoma>.tsv`, el módulo devuelve error explícito.
- Un dominio Pfam compartido no prueba movilidad ni resistencia funcional.
- Las llamadas genéricas ("methyltransferase", "ABC transporter") se degradan
  o se descartan.
- Profagos: se clasifican como intact/partial/remnant por marcadores y
  contexto; no es una predicción de viabilidad.
- AMR es genotípica: no mide CMI ni expresión.

## Benchmark

**Estado:** `partial` · **Dataset:** 400 genomas / 44.832 filas · **Métrica:** validación de contrato · **Valor:** pass, 0 errores.

Fuente: [`docs/MOBILE_COVERAGE.md`](../../docs/MOBILE_COVERAGE.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Capa móvil (detalle)](../../scripts/mobile/README.md)
- [Cobertura móvil](../../docs/MOBILE_COVERAGE.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `mobile` |
| `name` | Móviles y defensa |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `mobile_summary` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `mobile_typing` | `data/mobile_typing/{genome}.tsv` | Tipado móvil (IS, CRISPR, AMR, profagos). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `mobile_summary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `mobile_summary`.
- **Carpeta de ejecución**: `out/mobile/<genoma>/` (o `out/mobile/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `mobile_summary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **HMMER** (`SRC:hmmer`) — dominios y genomas (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — dominios y genomas (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y genomas (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 400 genomas / 44.832 filas | validación de contrato | pass, 0 errores | `docs/MOBILE_COVERAGE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `cas`, `crispr`, `amr`, `prophage`.
- Botón de ejecución: «Resumir móviles»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
