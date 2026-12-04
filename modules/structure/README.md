# Estructura y filtros (`structure`)

> **Última modificación:** 2026-11-27
> **Tipo:** módulo GUI · **Orden:** 40 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> `webapp/structural_filters.py` y `scripts/structure/`.

## Qué hace

Prioriza candidatos proteicos con cinco filtros estructurales independientes y
un módulo opcional de plegado:

1. **F1 · Foldseek** — homología estructural contra PDB100/AFDB.
2. **F2 · EnzyMM/PyJess + M-CSA** — plantillas geométricas de residuos
   catalíticos.
3. **F3 · P2Rank** — bolsillos de unión.
4. **F4 · AlphaFill** — ligandos/cofactores transplantados desde PDB.
5. **F5 · Sitio activo local** — residuos catalíticos de UniProt/M-CSA.
6. **ESMFold** (opcional) — pliega el ORF exacto; GPU/API, no es CPU pura.

No cierra brechas ni confirma función: reduce la lista de candidatos y deja
evidencia para que un humano o un experimento decida.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Candidatos priorizados | `data/metabolism/targets/STRUCTURAL_CANDIDATES.tsv` | lista de entrada |
| Revisión de filtros | `data/metabolism/targets/FIVE_FILTERS_1000_REVIEW.tsv` | resultados F1–F5 |
| AlphaFill | `data/metabolism/targets/ALPHAFILL_HITS.tsv` | ligandos transferidos |
| Sitios activos | `data/metabolism/targets/ACTIVE_SITE_STRUCTURAL_MAP.tsv` | residuos catalíticos |
| Estructuras | `data/metabolism/targets/structures/*.pdb` | PDB/AFDB locales |

## Salidas

`out/structure/structure_summary.json`:

```text
source, rows{revision, alpha_fill, sitios_activos, candidatos}, pdb_files
```

El módulo no reejecuta los filtros; resume lo ya calculado y declara la ruta de
origen. La ejecución completa está en `scripts/structure/`.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Foldseek** | homología estructural | GPL-3.0 | [van Kempen et al. 2024](https://doi.org/10.1038/s41587-023-01773-8) |
| **EnzyMM / PyJess** | plantillas catalíticas | MIT | [EnzyMM](https://github.com/rdk/enzymm) |
| **M-CSA** | residuos catalíticos curados | CC BY 4.0 | [Ribeiro et al. 2018](https://doi.org/10.1093/nar/gkx1012) |
| **P2Rank** | predicción de bolsillos | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **AlphaFill** | trasplante de ligandos/cofactores | uso académico | [Hekkelman et al. 2023](https://doi.org/10.1038/s41592-022-01685-y) |
| **UniProt** | sitios activos y de unión | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **PDB / wwPDB** | estructuras experimentales | CC0 | [wwPDB](https://www.wwpdb.org/) |
| **AlphaFold DB** | modelos AF2 | CC BY 4.0 | [Varadi et al. 2024](https://doi.org/10.1093/nar/gkad1011) |
| **ESMFold / fair-esm** | plegado opcional | MIT (código); pesos: verificar | [Lin et al. 2023](https://doi.org/10.1126/science.ade2574) |

## Cómo se ejecuta

```bash
python -m modules --selftest structure
python scripts/structure/29_pocket_features_batch.py --help
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `foldseek` | `true` | F1 |
| `enzymm` | `true` | F2 |
| `p2rank` | `true` | F3 |
| `alphafill` | `true` | F4 |
| `active_site` | `true` | F5 |
| `esmfold` | `false` | ESMFold (GPU o API; coste) |

## Límites

- Bolsillo ≠ sitio activo. Un pocket de P2Rank puede ser interfaz, cavidad
  cristalográfica o artefacto.
- AlphaFill transfiere ligandos por homología; no identifica el sustrato
  fisiológico.
- `no_template` en EnzyMM no significa ausencia de actividad.
- Foldseek encuentra parecido 3D, no función.
- ESMFold requiere GPU o API; no forma parte del pipeline CPU obligatorio.
- La calidad de AFDB varía por proteína; pLDDT/PAE no son evidencia de función.

## Benchmark

**Estado:** `partial` · **Dataset:** V4 AFDB 92+/97- · **Métrica:** F1 Foldseek / consenso · **Valor:** 0,644 / 0,650.

Fuente: [`docs/BENCHMARK_V4_RESULTS.md`](../../docs/BENCHMARK_V4_RESULTS.md). Registro: [`benchmarks/registry.tsv`](../../benchmarks/registry.tsv).

## Documentación relacionada

- [Cinco filtros estructurales](../../docs/FIVE_STRUCTURAL_FILTERS.md)
- [Bolsillos y tipos](../../docs/POCKET_DICTIONARY.md)
- [Criterio de identidad estructural](../../docs/STRUCTURE_IDENTITY_CRITERION.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `structure` |
| `name` | Estructura y filtros |
| `version` | `1.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `structure_summary` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `target_map` | `data/metabolism/targets/target_candidates.tsv` | Candidatos de target por genoma/proyecto. |
| `structure_filters` | `data/metabolism/targets/FIVE_FILTERS_1000_REVIEW.tsv` | Revisión de los cinco filtros estructurales del proyecto. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `structure_summary` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `structure_summary`.
- **Carpeta de ejecución**: `out/structure/<genoma>/` (o `out/structure/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `structure_summary` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — anotación y estructuras (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **AlphaFill** (`SRC:alphafill`) — estructura y catálisis (decorador `@credit`) · [https://github.com/PDB-REDO/alphafill](https://github.com/PDB-REDO/alphafill)
- **EnzyMM / PyJess** (`SRC:enzymm`) — estructura y catálisis (decorador `@credit`) · [https://github.com/rdk/enzymm](https://github.com/rdk/enzymm)
- **ESMFold** (`SRC:esmfold`) — anotación y estructuras (decorador `@credit`) · [https://github.com/facebookresearch/esm](https://github.com/facebookresearch/esm)
- **Foldseek** (`SRC:foldseek`) — estructura y catálisis (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **M-CSA** (`SRC:m-csa`) — estructura y catálisis (decorador `@credit`) · [https://www.ebi.ac.uk/thornton-srv/m-csa/](https://www.ebi.ac.uk/thornton-srv/m-csa/)
- **P2Rank** (`SRC:p2rank`) — estructura y catálisis (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **PDB / wwPDB** (`SRC:pdb`) — anotación y estructuras (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación y estructuras (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)
- **HMMER** (`SRC:hmmer`) (registro de procedencia) · [http://hmmer.org/](http://hmmer.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | V4 AFDB 92+/97- | F1 Foldseek / consenso | 0,644 / 0,650 | `docs/BENCHMARK_V4_RESULTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **6 opciones**: `foldseek`, `enzymm`, `p2rank`, `alphafill`, `active_site`, `esmfold`.
- Botón de ejecución: «Resumir estructura»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
