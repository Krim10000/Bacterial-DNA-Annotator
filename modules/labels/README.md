# Etiquetas de proceso (`labels`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 32 · **Categoría:** anotación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> `webapp/labels_engine.py`.

## Qué hace

Construye una red de **etiquetas de proceso** por gen y por operón, cruzando
GO, KEGG, EC/Rhea, el léxico del proyecto y las tablas de regulación. Es un
insumo para `sigma`: el contexto funcional del operón (flagelo, chaperonas,
nitrógeno, envelope…) ayuda a priorizar qué sigma explica su promotor.

No reanota genes ni reemplaza GO/KEGG: consume lo que ya existe y declara la
procedencia de cada etiqueta.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | identificadores y producto |
| Operones | `data/regulation/<genoma>/operons.tsv` | agrupación |
| Genes del operón | `data/regulation/<genoma>/operon_genes.tsv` | pertenencia |
| GO/GOA | `data/labels/external/goa/` | etiquetas GO |
| KEGG | `data/labels/external/kegg/` | gen → ruta (si está descargado) |
| Reacciones/EC | salidas de `metabolism` | etiquetas enzimáticas |
| Léxico | `webapp/labels.py` | patrones de texto curados |

## Salidas

```text
out/labels/<genoma>/gene_labels.tsv
out/labels/<genoma>/operon_labels.tsv
out/labels/<genoma>/label_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Gene Ontology / GOA** | etiquetas funcionales y de proceso | CC BY 4.0 | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |
| **KEGG** | gen → ruta | suscripción; **no redistribuir** | [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **UniProt** | nombres y funciones | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **ExplorEnz / EC** | normalización de números EC | uso académico; verificar | [ExplorEnz](https://www.enzyme-database.org/) |
| **Rhea** | reacciones asociadas | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |

KEGG se descarga aparte y **no se versiona** en el repositorio.

## Cómo se ejecuta

```bash
# GUI: Módulos → Etiquetas de proceso → Construir etiquetas
python -m modules --selftest labels
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `use_lexicon` | `true` | léxico de procesos del proyecto |
| `use_go` | `true` | etiquetas GO/GOA |
| `use_kegg` | `true` | KEGG gen→ruta (solo si está descargado) |
| `allow_iea` | `false` | incluye evidencia GO IEA (más cobertura, más ruido) |

## Límites

- Las etiquetas son evidencia contextual; no prueban función ni sigma.
- KEGG no se puede redistribuir; si falta, se declara `no_data`.
- GO/KEGG pueden compartir curación y códigos ECO; no son fuentes
  independientes.
- `allow_iea` aumenta cobertura a costa de ruido; queda declarado en el
  resumen.

## Benchmark

**Estado:** `partial` · **Dataset:** auditoría de etiquetas · **Métrica:** cobertura y precisión de muestra · **Valor:** sin gold completo.

Fuente: [`docs/LABEL_AUDIT.md`](../../docs/LABEL_AUDIT.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Módulo de etiquetas (detalle)](../../docs/LABELS_MODULE.md)
- [Citas de etiquetas](../../docs/LABELS_CITATIONS.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `labels` |
| `name` | Etiquetas de proceso |
| `version` | `1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `labels` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `labels_external` | `data/labels/external` | Catálogos externos de GO/KEGG para etiquetas; opcional. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `labels` | `data/labels/{genome}/operon_labels.tsv` | Etiquetas de proceso por gen/operón. |

- **Principal** (`deliverable`): `labels`.
- **Carpeta de ejecución**: `out/labels/<genoma>/` (o `out/labels/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **Gene Ontology** (`SRC:go`) — términos y rutas (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **GOA / UniProt-GOA** (`SRC:goa`) — términos y rutas (decorador `@credit`) · [https://www.ebi.ac.uk/GOA/](https://www.ebi.ac.uk/GOA/)
- **KEGG** (`SRC:kegg`) — términos y rutas (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **Rhea** (`SRC:rhea`) — reacciones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)
- **Pfam / InterPro** (`SRC:pfam`) (registro de procedencia) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | auditoría de etiquetas | cobertura y precisión de muestra | sin gold completo | `docs/LABEL_AUDIT.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `use_lexicon`, `use_go`, `use_kegg`, `allow_iea`.
- Botón de ejecución: «Construir etiquetas»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
