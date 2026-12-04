# Metales en bolsillos (`pocket_metals`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 42 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Clasifica cada bolsillo por **evidencia de ion metálico**, integrando:

- metales **curados** de MetalPDB, BioLiP3 y UniProt (con solapamiento de
  residuos y control de identidad estructura↔UniProt);
- predicciones **geométricas** de BioMetAll (y LMetalSite cuando exista);
- metadatos del bolsillo (tipo, score, proteína, genoma).

Etiquetas:

| Etiqueta | Significado |
|---|---|
| `metal` | metal curado con solapamiento y fuentes suficientes |
| `metal_weak` | predicción geométrica; hipótesis, no confirmación |
| `no_metal` | el bolsillo existe pero no tiene evidencia de metal |
| `no_data` | no hay fila curada ni predicción |

No ejecuta MetalPDB/BioMetAll/LMetalSite: lee las tablas ya calculadas. Así el
módulo es pequeño y el agente de metales puede seguir produciendo evidencia sin
duplicar código.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Metales curados | `data/sigma/structures/pocket_metal_curated.tsv` | iones, residuos, fuentes, confianza |
| Predicciones por bolsillo | `data/sigma/structures/pocket_metal_predictions_by_pocket.tsv` | BioMetAll/LMetalSite |
| Bolsillos | `data/sigma/structures/pocket_candidates_enriched.tsv` | genoma, proteína, score |

## Salidas

`out/pocket_metals/pocket_metal_labels.tsv`:

```text
accession  pocket_rank  genome  protein_id  pocket_type  score  residues
metal_label  ions  metal_residues  curated_sources  curated_confidence
curated_overlap  predicted_sites  predicted_tools  notes
```

`out/pocket_metals/pocket_metals_summary.json`: conteos por etiqueta y rutas.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **MetalPDB** | sitios metálicos curados | paper CC BY-NC; sitio sin licencia | [Putignano et al. 2018](https://doi.org/10.1093/nar/gkx922) |
| **BioLiP3** | ligandos/iones a nivel de residuo | “freely available”; sin texto de licencia | [BioLiP3](https://zhanggroup.org/BioLiP/) |
| **UniProt** | sitios de unión a metal | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **BioMetAll** | predicción geométrica | LGPL-3.0 (verificar PyPI) | [Sánchez-Aparicio et al. 2021](https://doi.org/10.1021/acs.jcim.0c00827) |
| **LMetalSite** | predicción sequence-based | CC BY-NC-ND 4.0 | [Yuan et al. 2022](https://doi.org/10.1093/bib/bbac444) |
| **P2Rank** | geometría de bolsillos | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |

Detalle legal: [`CREDITOS.md`](../../CREDITOS.md).

## Cómo se ejecuta

```bash
# GUI: Módulos → Metales en bolsillos → Clasificar metales
python -m modules --selftest pocket_metals
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_weak` | `true` | mantiene `metal_weak` como etiqueta |
| `only_metal` | `false` | filtra solo `metal` y `metal_weak` |
| `min_sources` | `1` | fuentes curadas mínimas para `metal` |
| `pockets_tsv` | vacío | tabla curada alternativa (mismas columnas) |

## Límites

- Cobertura actual: **423 bolsillos** con predicción, no los 12.371 del
  proyecto. La mayoría quedan `no_metal`/`no_data`, no “sin metal confirmado”.
- El join estructura↔UniProt es posicional y solo funciona en pocas
  estructuras; los ceros son dato faltante, no ausencia.
- `metal_weak` no sube el score ni confirma el ion; BioMetAll detecta
  preorganización de backbone, no especificidad metálica.
- LMetalSite tiene licencia **CC BY-NC-ND**: no se redistribuye ni se usa
  comercialmente.
- La decisión científica de cerrar o ampliar la línea metal es del agente de
  metales y del autor; este módulo solo expone la evidencia.

## Benchmark

**Estado:** `partial` · **Dataset:** BioMetAll 72 estructuras + curado · **Métrica:** discriminación metal vs control · **Valor:** 45,0 % vs 42,9 % (nula).

Fuente: [`docs/POCKET_METAL_STATUS.md`](../../docs/POCKET_METAL_STATUS.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Estado de metales](../../docs/POCKET_METAL_STATUS.md)
- [Metales curados](../../docs/POCKET_METAL_CURATED.md)
- [Herramientas de metales](../../literatura/literatura_bolsillos_herramientas.md)
- [Bolsillos](../pockets/README.md)
- [Créditos](../../CREDITOS.md)

## Modos

- `catalog`: etiqueta todos los pockets del catálogo.
- `species`: filtra los pockets/metales del genoma activo.
  - Si el genoma está en el catálogo: reutiliza (cache-first).
  - Si no está y `allow_denovo=True` (opt-in, por defecto `False`): corre **LMetalSite** solo para sus
    proteínas con pockets (límite `max_proteins`).
  - Si no hay pockets o LMetalSite no está: bloquea; no inventa.
  - BioMetAll no está instalado; no se usa de novo.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `pocket_metals` |
| `name` | Metales en bolsillos |
| `version` | `1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `catalog` (Catálogo) · `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `pocket_metal_labels` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |
| `metal_evidence` | `data/sigma/structures/pocket_metal_curated.tsv` | Evidencia curada de metales por bolsillo (MetalPDB/BioLiP/UniProt). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pocket_metal_labels` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `pocket_metal_labels`.
- **Carpeta de ejecución**: `out/pocket_metals/<genoma>/` (o `out/pocket_metals/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `pocket_metal_labels` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **BioLiP3** (`SRC:biolip3`) — sitios metálicos curados (decorador `@credit`) · [https://zhanggroup.org/BioLiP/](https://zhanggroup.org/BioLiP/)
- **BioMetAll** (`SRC:biometall`) — predicción geométrica (decorador `@credit`) · [https://github.com/insilichem/biometall](https://github.com/insilichem/biometall)
- **LMetalSite** (`SRC:lmetalsite`) — predicción geométrica (decorador `@credit`) · [http://bio-web1.nscc-gz.cn/app/lmetalsite](http://bio-web1.nscc-gz.cn/app/lmetalsite)
- **MetalPDB** (`SRC:metalpdb`) — sitios metálicos curados (decorador `@credit`) · [https://metalpdb.cerm.unifi.it/](https://metalpdb.cerm.unifi.it/)
- **MIB2** (`SRC:mib2`) — predicción geométrica (decorador `@credit`) · [https://combio.life.nctu.edu.tw/MIB2/](https://combio.life.nctu.edu.tw/MIB2/)
- **P2Rank** (`SRC:p2rank`) — bolsillos (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — sitios metálicos curados (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)
- **M-CSA** (`SRC:m-csa`) (registro de procedencia) · [https://www.ebi.ac.uk/thornton-srv/m-csa/](https://www.ebi.ac.uk/thornton-srv/m-csa/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | BioMetAll 72 estructuras + curado | discriminación metal vs control | 45,0 % vs 42,9 % (nula) | `docs/POCKET_METAL_STATUS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **7 opciones**: `mode`, `include_weak`, `allow_denovo`, `max_proteins`, `only_metal`, `min_sources`, `pockets_tsv`.
- Botón de ejecución: «Clasificar metales»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
