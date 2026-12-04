# Complejos proteicos (`complexes`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 45 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> `webapp/complexes.py` y `scripts/complexes/`.

## Qué hace

Resume los candidatos a complejo de un genoma: subunidades, estado de
completitud (`complex_complete`, parcial, subcomplejo), evidencia, confianza y
limitación. La construcción combina vecindad génica, operón, STRING y
homología estructural; el módulo no la recalcula.

No predice interfaz, estequiometría ni confirma interacción física.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Candidatos | `data/complexes/<genoma>.complexes.tsv` | tabla por genoma |
| Gold/validación | `data/complexes/*k12*` | referencia de K-12 |

## Salidas

```text
out/complexes/<genoma>_complexes_summary.json
```

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **ComplexPortal** | complejos curados (gold) | CC BY 4.0 | [ComplexPortal](https://www.ebi.ac.uk/complexportal/) |
| **STRING** | evidencia de interacción | acuerdo académico | [Szklarczyk et al. 2023](https://doi.org/10.1093/nar/gkac1000) |
| **Foldseek** | homología estructural | GPL-3.0 | [van Kempen et al. 2024](https://doi.org/10.1038/s41587-023-01773-8) |
| **PDB** | estructuras de complejos | CC0 | [wwPDB](https://www.wwpdb.org/) |

## Cómo se ejecuta

```bash
# GUI: Módulos → Complejos proteicos → elegir genoma
python -m modules --selftest complexes
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `min_confidence` | `low` | filtro de presentación |
| `only_complete` | `false` | solo `complex_complete` |

## Límites

- Cobertura actual: tablas de complejos del proyecto (~1.210 archivos), no un
  cálculo nuevo por genoma.
- La vecindad génica es condición necesaria, no prueba de interacción.
- Un complejo incompleto puede deberse a anotación, no a ausencia biológica.
- No hay estructura cuaternaria predicha para la mayoría de especies.

## Benchmark

**Estado:** `partial` · **Dataset:** K-12 / ComplexPortal · **Métrica:** holdout por complejo · **Valor:** no independiente por genoma.

Fuente: [`docs/COMPLEX_HOLDOUT.md`](../../docs/COMPLEX_HOLDOUT.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Componente complejos](../../scripts/complexes/README.md)
- [Catálogos de complejos](../../docs/COMPLEX_CATALOGS.md)
- [Créditos](../../CREDITOS.md)

## Modos

- `species`: lee `complexes/<genome>.complexes.tsv` del cache. No recalcula.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `complexes` |
| `name` | Complejos proteicos |
| `version` | `1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `complexes` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genome` | `data/genomes/{genome}.fna` | FASTA de entrada; lo aporta el usuario y puede no estar en data_root. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `complexes` | `data/complexes/{genome}.complexes.tsv` | Candidatos a complejo por genoma. |

- **Principal** (`deliverable`): `complexes`.
- **Carpeta de ejecución**: `out/complexes/<genoma>/` (o `out/complexes/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ComplexPortal** (`SRC:complexportal`) — complejos y homología estructural (decorador `@credit`) · [https://www.ebi.ac.uk/complexportal/](https://www.ebi.ac.uk/complexportal/)
- **Foldseek** (`SRC:foldseek`) — complejos y homología estructural (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **PDB / wwPDB** (`SRC:pdb`) — estructuras y anotación (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **STRING** (`SRC:string`) — complejos y homología estructural (decorador `@credit`) · [https://string-db.org/](https://string-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — estructuras y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 / ComplexPortal | holdout por complejo | no independiente por genoma | `docs/COMPLEX_HOLDOUT.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `min_confidence`, `only_complete`.
- Botón de ejecución: «Resumir complejos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
