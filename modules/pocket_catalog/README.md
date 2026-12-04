# Catálogo de pockets K-12 (`pocket_catalog`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 39 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Indexa los **pockets P2Rank que ya se calcularon** en `results/` y los publica
con el esquema de `pocket_candidates_enriched.tsv`, para que la capa de
`effector_structure` pueda consumirlos sin rehacer P2Rank ni fpocket.

También construye una tabla de identidad para las estructuras AFDB K-12. La
identidad solo se considera válida cuando la accesión del PDB coincide
exactamente con una fila de `data/regulation/<genoma>/genes.tsv` y el PDB
existe con al menos un CA.

El módulo es **cache-first y no destructivo**:

```text
lee:  results/, data/structures/afdb/ecoli_k12/, data/regulation/ecoli_k12/
escribe: out/pocket_catalog/
nunca: data/, red, P2Rank, fpocket
```

## Qué no hace

- No mide unión, afinidad, catálisis ni alostería.
- No asigna metales ni ligandos: `ligand`, `foldseek_top` y
  `uniprot_feature_types` quedan en `not_available`.
- No reejecuta P2Rank/fpocket ni busca estructuras nuevas.
- No fusiona automáticamente la salida con
  `data/sigma/structures/pocket_candidates_enriched.tsv`; la integración es un
  paso manual sobre una copia (ver §6).
- No escribe en `data/`: si `out_root` cae dentro de `data/`, falla.

## Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Pockets prioritarios | `results/pockets_k12_priority/pockets/pockets.tsv` | 71 filas P2Rank; fuente principal |
| Pockets base K-12 | `results/pockets_k12/pockets/pockets.tsv` | 20 filas; completa huecos |
| genes K-12 | `data/regulation/ecoli_k12/genes.tsv` | `acc -> gene_id` (protein_id) |
| Estructuras AFDB | `data/structures/afdb/ecoli_k12/*.pdb` | B-factor para pLDDT local e identidad |

La primera fuente (`priority`) gana si hay duplicados `(accession, rank)`. Los
duplicados se cuentan; si además discrepan en `score`, `probability` o
`residues`, se cuentan como conflicto y se conserva la primera fuente.

## Salidas

```text
out/pocket_catalog/ecoli_k12/pockets.tsv
out/pocket_catalog/ecoli_k12/structure_identity.tsv
out/pocket_catalog/summary.json
```

### `pockets.tsv`

Contrato exacto, compatible con `pocket_candidates_enriched.tsv`:

```text
accession  tier  genome  protein_id  pocket_rank  score  probability
residues  ligand  foldseek_top  uniprot_feature_types  evidence  confidence
status  local_plddt_mean  local_plddt_min  local_plddt_max  local_class
local_n_found
```

Reglas de normalización:

| Columna | Regla |
|---|---|
| `pocket_rank` | desde `p2rank_rank`; `" 1.0 "` → `"1"` |
| `score` | numérico obligatorio; una fila con score no numérico se descarta |
| `probability` | numérico si existe; si no, `not_available` |
| `evidence` | siempre `p2rank` |
| `status` | siempre `pocket_only` |
| `ligand` | siempre `not_available` |
| `foldseek_top` | siempre `not_available` |
| `uniprot_feature_types` | siempre `not_available` |
| `confidence` | `low` (sin ligando ni sitio UniProt que solape) |
| `tier` | panel de origen: `priority` o `k12`; **no** es el tier A/B/C |
| `local_plddt_*` | desde el B-factor del CA del PDB AFDB K-12 |
| `local_class` | `high` ≥ 80, `medium` ≥ 70, `low` < 70, o `not_available` |

`local_plddt_mean/min/max` conservan la escala del PDB (0-100 en AFDB; 0-1 en
ESMFold). La clasificación sí normaliza 0-1 a 0-100. Si no se encuentra ningún
residuo del pocket en el PDB, los tres valores y `local_class` quedan en
`not_available` y `local_n_found = 0`.

### `structure_identity.tsv`

```text
accession  genome  protein_id  identity  coverage  curated_join_allowed
source  evidence
```

Regla estricta:

```text
identity = 1.0 y coverage = 1.0 y curated_join_allowed = yes
solo si:
  accession del PDB AFDB K-12
  == acc de genes.tsv
  -> gene_id único y no vacío (protein_id)
  y el PDB existe con al menos un CA
```

Si no se cumple: `identity` y `coverage` vacíos, `curated_join_allowed = no` y
`evidence` explica el motivo (`accession_ausente_en_genes`,
`genoma_no_coincide`, `protein_id_ambiguo`, `sin_protein_id`,
`sin_pdb_afdb_k12`, `pdb_sin_ca`). La tabla incluye todos los PDB AFDB K-12 y
cualquier accesión con pocket, aunque no tenga PDB.

`identity = 1.0` significa **correspondencia exacta de accesión**, no un
alineamiento ni una medida de identidad de secuencia.

### `summary.json`

Resumen determinista: conteos por tier, duplicados/conflictos, filas inválidas,
cobertura de pLDDT local, identidad verificada/negada, fuentes, rutas y
advertencias. No incluye timestamps para que dos corridas idénticas produzcan
bytes idénticos.

## API

```python
from modules.pocket_catalog import module as pc

result = pc.build(
    "data",                 # data_root
    "out",                  # out_root (nunca dentro de data/)
    "ecoli_k12",
    project_root=".",       # raíz que contiene results/
    write=True,             # False = solo memoria
    include_local_plddt=True,
)
result["pockets"]   # lista de dicts con el contrato
result["identity"]  # lista de dicts con el contrato
result["summary"]   # dict que se escribe en summary.json
result["paths"]     # {"pockets": Path, "identity": Path, "summary": Path}
```

Funciones puras reutilizables: `normalize_rank`, `parse_residues`,
`parse_ca_bfactors`, `classify_local`, `local_plddt`, `load_genes`,
`resolve_gene`, `parse_pocket_row`.

Para pruebas sintéticas, `sources=` acepta `PocketSource`, `Path` o
`{"key", "tier", "path"}` y `genes_path=`/`afdb_dir=` permiten inyectar un
proyecto mínimo sin tocar los datos reales.

## Cómo se ejecuta

```bash
# GUI: Módulos → Catálogo de pockets K-12
python -m modules --selftest pocket_catalog
```

Desde código o CI:

```bash
python - <<'PY'
from modules.pocket_catalog import module as pc
r = pc.build("data", "out", "ecoli_k12")
print(r["summary"]["n_pockets"], r["summary"]["identity"]["n_verified"])
PY
```

## Integración con `effector_structure`

`effector_structure` busca sus pockets por `protein_id` y su identidad por
`accession`/`genome`. Esta capa usa `protein_id = genes.tsv:gene_id`
(`NP_...`), la misma clave de `data/tf_candidates/ecoli_k12/tf_candidates.tsv`.

La tabla de pockets ya tiene las columnas del catálogo enriquecido; la de
identidad usa `protein_id` (no `sequence_id`). Para integrarla en una copia:

1. Revisar `out/pocket_catalog/ecoli_k12/pockets.tsv`.
2. Anexar sus filas a una **copia** de `pocket_candidates_enriched.tsv`
   respetando la cabecera.
3. Anexar la identidad a una **copia** de `structure_identity.tsv`; si el
   consumidor exige `sequence_id`, renombrar `protein_id` solo en esa copia.
4. No sobrescribir los originales de `data/` sin revisión y backup.

El módulo no hace ese merge: publica la capa normalizada y deja la decisión de
instalación fuera de `data/`.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `local_plddt` | `true` | lee B-factor de AFDB; no ejecuta P2Rank/fpocket |
| `dry_run` | `false` | calcula todo pero no escribe `out/` |

## Corrida actual (2026-11-29)

```text
pockets:                 71
estructuras con pocket:  16
identidad verificada:    17 / 17 AFDB K-12
duplicados descartados:  20 (k12 ya cubierto por priority)
conflictos:              0
pLDDT local:             62 high · 6 medium · 3 low · 0 sin dato
```

`A7ZVT5` (trpR) tiene estructura AFDB e identidad verificada, pero no tiene
pocket P2Rank en estas tablas; no se le inventa una fila de pocket.

## Límites

- Un pocket P2Rank es geometría: no demuestra unión, metal ni función.
- `tier=priority/k12` es procedencia, no calidad global A/B/C.
- `identity=1.0` es correspondencia de accesión AFDB↔gen; no sustituye un
  alineamiento PDB↔UniProt.
- La cobertura es solo K-12: las tablas de `results/` corresponden a 16-17
  estructuras prioritarias, no al panel completo de 4.534 proteínas.
- No hay gold de unión ni de metal para estos pockets; el benchmark es
  `no_gold` para función.
- La integración con el catálogo de `effector_structure` es manual y no forma
  parte de la corrida.

## Documentación relacionada

- [Diseño del catálogo](../../docs/POCKET_CATALOG.md)
- [Diccionario de pockets](../../docs/POCKET_DICTIONARY.md)
- [Identidad estructura↔secuencia↔UniProt](../../docs/STRUCTURE_IDENTITY_CRITERION.md)
- [Cierre K-12](../../docs/K12_PRIORITY_CLOSURE.md)
- [Módulo de bolsillos](../pockets/README.md)
- [Efectores estructurales](../effector_structure/README.md)
- [Créditos](../../CREDITOS.md)

## Benchmarks y créditos

**Estado:** `no_gold` · **Dataset:** 71 pockets P2Rank K-12 · **Métrica:**
contrato/cobertura · **Valor:** integración de pockets ya calculados, sin
verdad biológica.

Herramientas de origen de los datos: **P2Rank** (MIT, Krivák & Hoksza 2018) y
**fpocket** (MIT, Le Guilloux et al. 2009). Este módulo solo lee sus salidas;
los créditos y licencias se conservan en [`CREDITOS.md`](../../CREDITOS.md) y
[`THIRD_PARTY_LICENSES.md`](../../THIRD_PARTY_LICENSES.md).

## Créditos

P2Rank y fpocket; ver [`CREDITOS.md`](../../CREDITOS.md).

## Herramientas y bases de datos

P2Rank/fpocket y tablas locales; ver [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `pocket_catalog` |
| `name` | Catálogo de pockets K-12 |
| `version` | `1.0.0` |
| `scope` | `catalog` — solo catálogo precalculado; no usa especie activa. |
| `modes` | `catalog` (Catálogo) |
| `input_kind` | `None` — sin entrada de archivo: lee catálogo/proyecto o recibe `None`. |
| `deliverable` | `pocket_catalog` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pocket_catalog` | `out/pocket_catalog/<genoma>/pockets.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `pocket_catalog`.
- **Carpeta de ejecución**: `out/pocket_catalog/<genoma>/` (o `out/pocket_catalog/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **fpocket** (`SRC:fpocket`) — bolsillos ya calculados (decorador `@credit`) · [https://github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- **P2Rank** (`SRC:p2rank`) — bolsillos ya calculados (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | 71 P2Rank K-12 | contrato/cobertura | pockets ya calculados; sin gold | `docs/POCKET_CATALOG.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **2 opciones**: `local_plddt`, `dry_run`.
- Botón de ejecución: «Indexar pockets»; `input_kind=None`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
