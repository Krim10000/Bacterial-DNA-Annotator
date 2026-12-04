# Clases de proteína (`protein_class`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 28 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> `webapp/protein_class_router.py` y `docs/CLASSIFIER_REDESIGN.md`.

## Qué hace

Clasifica cada proteína en una de **siete clases** y elige la rama de análisis
(F1–F5). Es la capa que evita tratar un sigma como enzima fallida o un
transportador como enzima sin plantilla.

```text
secuencia + dominio/Pfam + estructura + contexto/operón
        ↓
clase probable
        ↓
rama: enzyme | sigma_regulator | regulator | transporter
      | ribosomal | structural | unknown
```

Clases: `enzyme_like`, `sigma_regulator`, `other_regulator`, `transporter`,
`ribosomal`, `structural_accessory`, `unknown`.

No es una anotación funcional: una clase no dice reacción, sustrato ni GO. No
emite probabilidades calibradas.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Evidencia por gen | `data/labels/gene_evidence.tsv` | secuencia, dominio, estructura |
| Contexto (opcional) | `data/labels/context/gene_context.tsv` | operón/vecindad |
| Clases por genoma | `data/labels/protein_class/<genoma>.tsv` | tabla ya calculada |

## Salidas

```text
out/protein_class/<genoma>_protein_class.tsv
out/protein_class/<genoma>_protein_class_summary.json
```

Resumen: genes, clases, rutas, confianza y cobertura (`full`, `partial`,
`no_data`).

## Capas y evidencia

| Capa | Qué aporta | Fuente |
|---|---|---|
| Secuencia | longitud, composición, señales | proteoma |
| Dominio/Pfam | familia, HTH, TM, dominios catalíticos | Pfam/InterPro |
| Estructura | pLDDT, bolsillo, plantilla | PDB/AFDB, P2Rank |
| Contexto | operón, vecinos, proceso | `labels`/`regulation` |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Router de clases** | heurística conservadora | código del proyecto (MIT) | `webapp/protein_class_router.py` |
| **Pfam / InterPro** | dominios y familias | CC0 / términos EBI | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **Gene Ontology / GOA** | proceso y función de contexto | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |
| **UniProt** | descripción y features | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Clases de proteína → elegir genoma
python -m modules --selftest protein_class
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `only_known` | `false` | excluye `unknown` de la salida; no lo convierte en negativo |

## Benchmark

**Estado:** `partial` — piloto 12 enzimas + 12 no enzimas, emparejado por
longitud; no es calibración ni mide generalización. El benchmark 30+30 anterior
fue retractado porque los negativos no eran sigma. Ver
[`benchmarks/registry.tsv`](../../benchmarks/registry.tsv) y
[`docs/BENCHMARK_V2.md`](../../docs/BENCHMARK_V2.md).

## Límites

- `unknown` no significa “no enzima”: significa que la evidencia no alcanza.
- `no_data` no es un negativo.
- La clase no es una probabilidad calibrada.
- El router es heurístico y conservador; no usa aprendizaje profundo.
- No reanota GO/EC/ortología/dominios.
- La cobertura actual es 442 genomas / 1.524.918 genes, pero la mayoría queda
  `unknown` o `no_data`.

## Documentación relacionada

- [Rediseño del clasificador](../../docs/CLASSIFIER_REDESIGN.md)
- [Interfaz del clasificador](../../docs/CLASSIFIER_INTERFACE.md)
- [Clasificador completo](../../docs/PROTEIN_CLASS_FULL.md)
- [Evidencia de proteína](../../docs/PROTEIN_EVIDENCE.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `protein_class` |
| `name` | Clases de proteína |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `protein_class_table` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `protein_class_table` | `data/labels/protein_class/{genome}.tsv` | Clases de proteína precalculadas por el clasificador del proyecto. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `protein_class_table` | `data/labels/protein_class/{genome}.tsv` | Clases de proteína precalculadas por el clasificador del proyecto. |

- **Principal** (`deliverable`): `protein_class_table`.
- **Carpeta de ejecución**: `out/protein_class/<genoma>/` (o `out/protein_class/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **Gene Ontology** (`SRC:go`) — dominios y ontología (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — dominios y ontología (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y ontología (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | 12 enzimas + 12 no enzimas | piloto emparejado por longitud | no es calibración | `docs/BENCHMARK_V2.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **1 opciones**: `only_known`.
- Botón de ejecución: «Resumir clases»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
