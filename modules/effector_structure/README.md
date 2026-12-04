# Estructura de efectores (`effector_structure`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 45 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/EFFECTOR_STRUCTURE.md`](../../docs/EFFECTOR_STRUCTURE.md).

## Qué hace

Propone **efectores metálicos o ligandos** para los factores de transcripción
locales a partir de bolsillos ya calculados y de la evidencia estructural ya
publicada. No mide unión, no hace docking y no ejecuta predictores.

```text
out/pocket_catalog/<genoma>/pockets.tsv                (preferente, si existe)
out/pocket_catalog/<genoma>/structure_identity.tsv
        │  cache-first: solo lee; no recalcula pockets
        │
        ├─ si no existe: data/sigma/structures/pocket_candidates_enriched.tsv
        │
data/tf_candidates/<genoma>/tf_candidates.tsv
data/sigma/structures/pocket_metal_curated.tsv
data/sigma/structures/pocket_metal_predictions_by_pocket.tsv
data/sigma/structures/pocket_lmetalsite.tsv            (opcional)
data/sigma/structures/structure_identity.tsv           (fallback)
        │
        ▼
modules/effector_structure
        │
        ├─ out/effector_structure/<genoma>/tf_effector_structure.tsv
        └─ out/effector_structure/<genoma>/summary.json
```

## Prioridad

```text
metal curado con identidad
> BioMetAll / LMetalSite
> AlphaFill (ligando estructural)
> geometría del bolsillo (`pocket_only`, no metal)
```

La prioridad decide **qué evidencia se presenta** cuando un mismo bolsillo tiene
varias fuentes. No borra las demás: se conservan en `evidence`. Un bolsillo con
geometría y un ligando trasplantado no es una unión demostrada.

## Catálogo de bolsillos (`pocket_catalog`, cache-first)

Con `use_pocket_catalog=true` (default), el módulo busca primero:

```text
out/pocket_catalog/<genoma>/pockets.tsv
out/pocket_catalog/<genoma>/structure_identity.tsv
```

Si `pockets.tsv` existe, **es la única fuente de candidatos para ese genoma**:
no se mezclan las filas del catálogo antiguo. La identidad, la cobertura y
`curated_join_allowed` se leen del `structure_identity.tsv` hermano; si ese
archivo falta, se cae al `data/sigma/structures/structure_identity.tsv` y se
declara en `summary.json`.

Reglas del catálogo nuevo:

- **Cache-first:** solo se leen TSV ya calculados. El módulo no ejecuta P2Rank,
  fpocket, BioMetAll, LMetalSite ni AlphaFill, y no escribe en `data/`.
- **No se inventan metales ni ligandos.** Una fila con `status=pocket_only` y
  `ligand=not_available` produce `status=pocket_only` con `metal=""` y
  `ligand=""`; nunca `predicted_metal`.
- Cada fila con bolsillo declara `pocket_catalog` en `evidence`, junto con
  `probability`, número de residuos y el `status` del catálogo.
- Si el archivo existe pero no tiene filas para el genoma, sus TF quedan
  `no_data` (se comprobó), **no** `not_checked`.
- Si `pockets.tsv` no existe, se usa el catálogo antiguo
  `data/sigma/structures/pocket_candidates_enriched.tsv` y el comportamiento
  previo (`not_checked` cuando el genoma no tiene bolsillos).
- En `summary.json`, `catalog.available` indica que el archivo existe y
  `catalog.present` que además se usó (`use_pocket_catalog=true`).

## Contrato de salida

Exactamente 14 columnas, en este orden:

```text
genome, tf, protein_id, pocket_id, ligand, metal, metal_evidence_level,
pocket_score, identity, coverage, structure_source, evidence, claim_level,
status
```

| Campo | Semántica |
|---|---|
| `genome` | genoma local consultado |
| `tf` | nombre del TF (`gene`); si falta, `protein_id` |
| `protein_id` | proteína local de `tf_candidates.tsv` |
| `pocket_id` | `<accession>:p<rank>`; vacío en `no_data`/`not_checked` |
| `ligand` | efector/ligando propuesto: ion curado, ion predicho o códigos AlphaFill. Vacío si la fuente no declara el ion; **no se inventa** |
| `metal` | ion(es) reconocido(s), normalizados (`Zn`, `Mn`, `Ca`); vacío si no hay ion declarado |
| `metal_evidence_level` | `curated`, `predicted`, `alphafill`, `ligand` o `geometry`; la herramienta concreta (BioMetAll/LMetalSite/AlphaFill) queda en `evidence` |
| `pocket_score` | score P2Rank del bolsillo, tal como está en la tabla |
| `identity`, `coverage` | copiados de `structure_identity.tsv` en escala 0–1; vacío = sin dato, no cero |
| `structure_source` | origen de la estructura: `self_folded_kaggle`, `afdb_local`, `p2rank_local`, `catalog_structure` o el `source` de la identidad del catálogo (p. ej. `afdb_k12`) |
| `evidence` | detalle verificable de todas las fuentes; termina con «no demuestra union in vivo» |
| `claim_level` | nivel de la fila; vacío en `no_data`/`not_checked` |
| `status` | estado de la fila |

### Estados

| Estado | Significado |
|---|---|
| `curated_pocket` | metal curado + identidad estructura↔secuencia utilizable (y `curated_join_allowed` si la tabla lo declara) |
| `predicted_metal` | BioMetAll/LMetalSite, **o** metal curado sin identidad suficiente (degradado y explicado en `evidence`) |
| `structural_candidate` | bolsillo con ligando AlphaFill/estructural; no afirma metal |
| `pocket_only` | solo geometría de bolsillo (P2Rank/fpocket), sin metal ni ligando declarados; **no es `predicted_metal`** |
| `no_data` | se comprobó la proteína y no tiene bolsillo, o ninguno con metal/ligando cuando la geometría está excluida |
| `not_checked` | el genoma no está en el catálogo de bolsillos; **no es ausencia** |

`claim_level` repite el estado cuando hay evidencia estructural y queda vacío en
`no_data`/`not_checked`, igual que en `effector_consensus`.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| TF locales | `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | lista de TF (`tf_candidate=yes`; `unknown` es opt-in) |
| Bolsillos nuevos | `out/pocket_catalog/<genoma>/pockets.tsv` | no, preferente | candidatos del genoma (`accession`, `genome`, `protein_id`, `pocket_rank`, `score`, `probability`, `residues`, `status`, …) |
| Identidad nueva | `out/pocket_catalog/<genoma>/structure_identity.tsv` | no | identidad, cobertura y `curated_join_allowed` del catálogo |
| Bolsillos antiguos | `data/sigma/structures/pocket_candidates_enriched.tsv` | sí si no hay catálogo nuevo | genoma, proteína, `pocket_rank`, score, ligando AlphaFill |
| Metal curado | `data/sigma/structures/pocket_metal_curated.tsv` | no | iones, residuos, fuentes, solapamiento |
| Predicciones | `data/sigma/structures/pocket_metal_predictions_by_pocket.tsv` | no | BioMetAll/LMetalSite por bolsillo |
| LMetalSite | `data/sigma/structures/pocket_lmetalsite.tsv` | no | residuos, metales y probabilidad |
| Identidad antigua | `data/sigma/structures/structure_identity.tsv` | no | fallback de identidad, cobertura, `identity_class`, `curated_join_allowed` |
| Estructuras | `data/structures/` | no | solo para declarar `structure_source` |
| Consenso | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | **solo procedencia**; no se usa como evidencia ni cambia el claim |

El join principal es `(genoma, protein_id)` entre `tf_candidates.tsv` y el
catálogo de bolsillos elegido; después `(accession, pocket_rank)` con las tablas
de metal y `accession` (+ `genoma`, `protein_id` si están) con
`structure_identity.tsv`. El lector acepta `protein_id` o `sequence_id` en la
tabla de identidad. Una proteína que no es TF nunca se convierte en fila.

## Deduplicación y conflicto

- Una fila por **TF × bolsillo**. Si un bolsillo tiene metal curado, predicción
  y AlphaFill, se emite una sola fila con el mejor nivel y **todas** las fuentes
  en `evidence`.
- Un TF con varios bolsillos produce varias filas, ordenadas por prioridad de
  estado y luego por score.
- Un TF sin bolsillo produce una fila `no_data`; un genoma sin bolsillos produce
  `not_checked` para todos sus TF **solo cuando se usa el catálogo antiguo**.
  Con `pocket_catalog` presente, el genoma está cubierto y sus TF sin bolsillo
  quedan `no_data`.
- No hay voto ni promedio: la prioridad es una regla explícita del proyecto, no
  una probabilidad calibrada. `pocket_only` no se eleva a `predicted_metal` por
  tener score o `probability`.

## API

```python
from modules.effector_structure.module import build, CONTRACT_COLUMNS

result = build(
    data_root="data",
    genome="GCF_001611795.1_ASM161179v1",
    out_root="out",              # catálogo nuevo + consenso
    use_pocket_catalog=True,     # preferir out/pocket_catalog/<genoma>/
    include_no_data=True,
    include_geometry=True,
    include_alphafill=True,
    require_identity=True,
)
result["rows"]       # list[dict] con las 14 columnas
result["summary"]    # dict serializable; incluye catalog e inputs.pocket_catalog
```

`build()` no escribe archivos. Si `out_root` es `None` no hay catálogo nuevo
posible y se usa el antiguo. La ejecución GUI/CLI usa `MODULE.run(ctx, genome)`
y escribe la tabla y el `summary.json`. La autoprueba es sintética:

```bash
python -m modules --selftest effector_structure
python -m modules --describe effector_structure
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `use_pocket_catalog` | `true` | prefiere `out/pocket_catalog/<genoma>/pockets.tsv`; si falta, usa el catálogo antiguo |
| `include_no_data` | `true` | emite `no_data`/`not_checked` para TF sin bolsillo o sin cobertura |
| `include_unknown_tf` | `false` | incluye `tf_candidate=unknown` además de `yes` |
| `include_geometry` | `true` | emite `pocket_only` por geometría sin ligando |
| `include_alphafill` | `true` | usa ligandos AlphaFill como `structural_candidate` |
| `require_identity` | `true` | sin identidad, un metal curado se degrada a `predicted_metal` |
| `require_curated_join` | `true` | si `curated_join_allowed=False`, no se eleva a `curated_pocket` |
| `min_identity` | `0.0` | umbral 0–1 para la identidad curada; `0` lo desactiva |

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **P2Rank** | geometría y score de bolsillos | MIT · [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **fpocket** | bolsillos alternativos del catálogo | MIT · [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **MetalPDB** | sitios metálicos curados | paper CC BY-NC; sitio sin licencia · [Putignano et al. 2018](https://doi.org/10.1093/nar/gkx922) |
| **BioLiP3** | ligandos/iones curados | «freely available»; sin texto de licencia · [BioLiP3](https://zhanggroup.org/BioLiP/) |
| **UniProt** | sitios de unión a metal | CC BY 4.0 · [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **BioMetAll** | predicción geométrica de metal | LGPL-3.0 (verificar PyPI) · [Sánchez-Aparicio et al. 2021](https://doi.org/10.1021/acs.jcim.0c00827) |
| **LMetalSite** | predicción de metal por secuencia | CC BY-NC-ND 4.0 · [Yuan et al. 2022](https://doi.org/10.1093/bib/bbac444) |
| **AlphaFill** | trasplante de ligandos | uso académico · [Hekkelman et al. 2023](https://doi.org/10.1038/s41592-022-01685-y) |
| **Foldseek / EnzyMM** | procedencia de plantillas en el catálogo | GPL-3.0 / MIT · ver [`CREDITOS.md`](../../CREDITOS.md) |

El detalle legal y las restricciones de redistribución están en
[`CREDITOS.md`](../../CREDITOS.md). LMetalSite y AlphaFill no se redistribuyen
como modelos; solo se leen sus tablas derivadas.

## Benchmark

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura por estado y
procedencia, sin F1.

No existe un gold universal de unión TF–ligando in vivo para bacterias. El
`summary.json` reporta cuántos TF tienen bolsillo, metal, ligando y qué nivel de
evidencia; no convierte la cobertura en accuracy. Los estados `predicted_metal`,
`structural_candidate` y `pocket_only` son hipótesis, no positivos de benchmark.

Ejemplo K-12 (2026-11-29): con `out/pocket_catalog/ecoli_k12/pockets.tsv`
(71 pockets P2Rank de 17 estructuras), `effector_structure` produce
`pocket_only` para los TF con bolsillo y `no_data` para los demás; ninguna fila
queda `not_checked` y ninguna es `predicted_metal`.

## Límites

- La cobertura es de los **bolsillos del catálogo**, no de todos los genomas.
  Con el catálogo antiguo, un genoma ausente queda `not_checked`, no `no_data`.
  Con `pocket_catalog`, un genoma con archivo pero sin pockets queda `no_data`.
- `pocket_catalog` solo cubre las estructuras ya calculadas en `out/`; no
  demuestra cobertura del proteoma ni sustituye un gold de unión.
- El metal curado con identidad es escaso; la mayoría de las filas son
  predicción geométrica, geometría (`pocket_only`) o ligandos trasplantados.
- AlphaFill propone ligandos trasplantados de estructuras homólogas; no mide
  afinidad, estequiometría ni unión en la célula.
- BioMetAll/LMetalSite detectan preorganización o propensión; no confirman el
  ion ni su estado redox.
- `identity`/`coverage` son globales y pueden ser bajos aunque el bolsillo sea
  localmente plausible; no se usan para “subir” el claim.
- No se ejecutan P2Rank, fpocket, BioMetAll, LMetalSite, AlphaFill ni docking:
  el módulo es una capa de integración sobre tablas precalculadas.
- Un bolsillo puede ser interfaz, cavidad, sitio catalítico o artefacto.

## Documentación relacionada

- [Diseño y contrato detallado](../../docs/EFFECTOR_STRUCTURE.md)
- [Cierre de prioridad K-12](../../docs/K12_PRIORITY_CLOSURE.md)
- [Pockets en K-12](../../docs/K12_POCKETS.md)
- [Fase 1 de efectores](../../docs/EFFECTOR_PHASE1.md)
- [Consenso de efectores](../effector_consensus/README.md)
- [Metales en bolsillos](../pocket_metals/README.md)
- [Evidencia de bolsillos](../pocket_evidence/README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_structure` |
| `name` | Estructura de efectores |
| `version` | `0.2.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `tf_effector_structure` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |
| `metal_evidence` | `data/sigma/structures/pocket_metal_curated.tsv` | Evidencia curada de metales por bolsillo (MetalPDB/BioLiP/UniProt). |
| `structure_identity` | `data/sigma/structures/structure_identity.tsv` | Identidad estructura↔UniProt por alineamiento global. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_effector_structure` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `tf_effector_structure`.
- **Carpeta de ejecución**: `out/effector_structure/<genoma>/` (o `out/effector_structure/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `tf_effector_structure` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **AlphaFill** (`SRC:alphafill`) — ligandos, homología y catálisis (decorador `@credit`) · [https://github.com/PDB-REDO/alphafill](https://github.com/PDB-REDO/alphafill)
- **BioLiP3** (`SRC:biolip3`) — bolsillos y evidencia (decorador `@credit`) · [https://zhanggroup.org/BioLiP/](https://zhanggroup.org/BioLiP/)
- **BioMetAll** (`SRC:biometall`) — bolsillos y evidencia (decorador `@credit`) · [https://github.com/insilichem/biometall](https://github.com/insilichem/biometall)
- **EnzyMM / PyJess** (`SRC:enzymm`) — ligandos, homología y catálisis (decorador `@credit`) · [https://github.com/rdk/enzymm](https://github.com/rdk/enzymm)
- **Foldseek** (`SRC:foldseek`) — ligandos, homología y catálisis (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **fpocket** (`SRC:fpocket`) — bolsillos y evidencia (decorador `@credit`) · [https://github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- **LMetalSite** (`SRC:lmetalsite`) — bolsillos y evidencia (decorador `@credit`) · [http://bio-web1.nscc-gz.cn/app/lmetalsite](http://bio-web1.nscc-gz.cn/app/lmetalsite)
- **MetalPDB** (`SRC:metalpdb`) — bolsillos y evidencia (decorador `@credit`) · [https://metalpdb.cerm.unifi.it/](https://metalpdb.cerm.unifi.it/)
- **P2Rank** (`SRC:p2rank`) — bolsillos y evidencia (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — bolsillos y evidencia (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | pocket_metals/estructuras | prioridad metal/ligando | K-12 298 TF sin pockets; catálogo limitado | `docs/EFFECTOR_STRUCTURE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **8 opciones**: `use_pocket_catalog`, `include_no_data`, `include_unknown_tf`, `include_geometry`, `include_alphafill`, `require_identity`, `require_curated_join`, `min_identity`.
- Botón de ejecución: «Proponer efectores estructurales»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
