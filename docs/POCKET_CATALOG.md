# Catálogo de pockets K-12 (`pocket_catalog`)

> **Fecha:** 2026-11-29 · **Versión:** `pocket_catalog/1.0.0`
> **Módulo:** `modules/pocket_catalog/` · **Salida:** `out/pocket_catalog/`
> **Tests:** `tests/test_pocket_catalog.py`
>
> **Regla de oro:** esta capa **indexa** pockets ya calculados y **no toca**
> `data/`, `results/`, P2Rank, fpocket, webapp, créditos ni documentación
> existente.

---

## 1. Problema

`docs/K12_PRIORITY_CLOSURE.md` dejó el cierre a medias en el punto exacto:

```text
pocket_catalog / merge al catálogo
identidad estructura ↔ UniProt
metal/BioMetAll/LMetalSite
effector_structure
```

Los pockets de las 17 estructuras prioritarias ya estaban calculados en
`results/pockets_k12_priority/`, pero no existían en
`data/sigma/structures/pocket_candidates_enriched.tsv` ni en
`structure_identity.tsv`. Por eso `effector_structure` seguía leyendo el
catálogo antiguo y no veía estos pockets.

Este módulo resuelve solo la primera parte: **indexar y normalizar** esos
pockets, y verificar la identidad AFDB K-12 ↔ gen. No reejecuta predictores y
no afirma metal ni ligando. La integración final en el catálogo de
`effector_structure` es un paso de instalación separado, sobre una copia.

---

## 2. Alcance

### Hace

- Lee los TSV P2Rank de `results/pockets_k12_priority/` y
  `results/pockets_k12/`.
- Normaliza `p2rank_rank → pocket_rank` y valida `score` numérico.
- Resuelve `accession → protein_id` con `genes.tsv`.
- Calcula pLDDT local desde el B-factor de los PDB AFDB K-12.
- Publica tablas con el esquema de `pocket_candidates_enriched` y una tabla de
  identidad con permisos de join.
- Escribe un `summary.json` determinista con procedencia, conteos y avisos.

### No hace

- No ejecuta P2Rank ni fpocket; no descarga estructuras.
- No consulta AlphaFill, Foldseek, UniProt, MetalPDB, BioLiP, BioMetAll ni
  LMetalSite.
- No asigna metales ni ligandos: `ligand`, `foldseek_top` y
  `uniprot_feature_types` quedan en `not_available`.
- No fusiona ni sobrescribe `data/`; si `out_root` está dentro de `data/`,
  aborta.
- No modifica `effector_structure`, la webapp, los docs existentes ni los
  créditos.

---

## 3. Entradas y cobertura real

| Entrada | Filas / archivos | Uso |
|---|---:|---|
| `results/pockets_k12_priority/pockets/pockets.tsv` | 71 filas · 16 estructuras | fuente principal |
| `results/pockets_k12/pockets/pockets.tsv` | 20 filas · 6 estructuras | completa huecos |
| `data/regulation/ecoli_k12/genes.tsv` | 4.534 filas · 4.212 accesiones | `acc → gene_id` |
| `data/structures/afdb/ecoli_k12/*.pdb` | 17 PDB | B-factor e identidad |

Las 20 filas de `pockets_k12` ya están cubiertas por `pockets_k12_priority`.
En la corrida real no hay conflictos de `score`/`probability`/`residues`; solo
difiere el descriptor `volume` de fpocket, que esta capa no publica. Por eso el
resultado son **71 pockets de 16 estructuras**, no 91.

`A7ZVT5` (trpR) está en las 17 estructuras AFDB y tiene identidad verificada,
pero no tiene ningún pocket P2Rank en estas tablas. No se le inventa una fila
`pocket_only`: solo aparece en `structure_identity.tsv`.

### Política de duplicados

Clave: `(accession, pocket_rank)` normalizada.

```text
priority (primera) gana
k12 solo aporta claves nuevas
duplicado idéntico       -> se descarta y se cuenta
duplicado con conflicto  -> se descarta, se cuenta y se avisa
```

Un conflicto es una discrepancia en `score`, `probability` o `residues`; no se
promedia ni se elige el mayor. La primera fuente es la declarada como prioridad.

---

## 4. Salidas

```text
out/pocket_catalog/ecoli_k12/pockets.tsv
out/pocket_catalog/ecoli_k12/structure_identity.tsv
out/pocket_catalog/summary.json
```

No se escribe nada más. `out/` es la raíz de salida del módulo
(`ctx.out_root`); nunca se usa `data/`.

### 4.1 `pockets.tsv`

Cabecera exacta:

```text
accession	tier	genome	protein_id	pocket_rank	score	probability	residues	ligand	foldseek_top	uniprot_feature_types	evidence	confidence	status	local_plddt_mean	local_plddt_min	local_plddt_max	local_class	local_n_found
```

| Columna | Valor / regla |
|---|---|
| `accession` | `structure` de P2Rank, en mayúsculas |
| `tier` | panel de origen (`priority`/`k12`); **no** es A/B/C |
| `genome` | `ecoli_k12` |
| `protein_id` | `genes.tsv:gene_id` (`NP_...`); vacío si no hay match |
| `pocket_rank` | `p2rank_rank` normalizado (`" 1.0 "` → `"1"`) |
| `score` | numérico; fila descartada si no parsea |
| `probability` | numérico o `not_available` |
| `residues` | lista `A_109 A_110 ...` tal como la produce P2Rank |
| `ligand` | `not_available` |
| `foldseek_top` | `not_available` |
| `uniprot_feature_types` | `not_available` |
| `evidence` | `p2rank` |
| `confidence` | `low` (sin ligando/sitio) |
| `status` | `pocket_only` |
| `local_plddt_mean/min/max` | B-factor local; escala original del PDB |
| `local_class` | `high`/`medium`/`low`/`not_available` |
| `local_n_found` | residuos del pocket encontrados en el PDB |

Ejemplo real (recortado):

```text
A7ZL79  priority  ecoli_k12  NP_415777.1  1  25.61  0.908  A_109 A_110 ...
not_available  not_available  not_available  p2rank  low  pocket_only
94.02  84.88  98.75  high  26
```

### 4.2 `structure_identity.tsv`

Cabecera exacta:

```text
accession	genome	protein_id	identity	coverage	curated_join_allowed	source	evidence
```

Criterio:

```text
identity = coverage = 1.0  y  curated_join_allowed = yes
solo si:
  PDB AFDB K-12 existe con CA
  y accesión == genes.tsv:acc
  y hay un único gene_id no vacío para el genoma pedido
```

En cualquier otro caso:

```text
identity = ""   coverage = ""   curated_join_allowed = no
evidence = motivo
```

Motivos posibles: `accession_ausente_en_genes`, `genoma_no_coincide`,
`sin_protein_id`, `protein_id_ambiguo`, `sin_pdb_afdb_k12`, `pdb_sin_ca`.

`source` es `afdb_k12`. La tabla incluye **todos** los PDB AFDB K-12 y cualquier
accesión con pocket, aunque no tenga PDB.

Esto es una correspondencia de **accesión**, no un alineamiento: no mide
identidad de secuencia. Es suficiente para habilitar un join por accesión
cuando AFDB y gen apuntan a la misma proteína, y deliberadamente conservador
cuando no.

### 4.3 `summary.json`

Incluye, entre otros:

```text
module, version, genome, written
n_pockets, n_structures_with_pockets, n_tiers
n_duplicates_skipped, n_conflicting_duplicates, n_invalid_rows,
invalid_reasons, n_unmapped_pockets
local_plddt: {enabled, n_with_values, n_without_values, by_class}
identity: {n_structures, n_verified, n_not_allowed, by_evidence}
sources: [{key, tier, path, present, n_rows, n_used, n_duplicates, n_invalid}]
inputs: {genes, afdb}
outputs: {pockets, identity, summary}
warnings
```

No se incluyen timestamps: dos corridas con las mismas entradas producen los
mismos bytes.

---

## 5. pLDDT local

Implementación alineada con `scripts/sigma/108_local_plddt.py`:

```text
por residuo: CA y B-factor
pocket:      parsea A_109 A_110 ...
mean/min/max: redondeo a 2 decimales
clase:       media >= 80 high; >= 70 medium; < 70 low
             (si la media <= 1.5 se interpreta escala 0-1 y se multiplica por 100)
sin átomos:  tres valores y clase = not_available; local_n_found = 0
```

No se rellena con la media global de la proteína ni con el pLDDT de otro
pocket. Un residuo ausente del PDB simplemente no cuenta.

---

## 6. Integración con `effector_structure`

`effector_structure` consume hoy:

```text
data/sigma/structures/pocket_candidates_enriched.tsv
data/sigma/structures/structure_identity.tsv
```

y busca pockets por `protein_id` (contra
`data/tf_candidates/ecoli_k12/tf_candidates.tsv`) e identidad por
`accession`/`genome`.

Esta capa produce:

```text
protein_id = genes.tsv:gene_id = NP_...
genome     = ecoli_k12
```

que es la misma clave de `tf_candidates.tsv`.

La tabla de pockets ya usa las 19 columnas del catálogo enriquecido. La tabla
de identidad usa `protein_id` (no `sequence_id`), tal como se pidió; un
consumidor que espere `sequence_id` puede:

- resolver la identidad por la clave `(accession, genome)` —el lector actual de
  `effector_structure` ya tiene ese fallback—, o
- renombrar `protein_id → sequence_id` en la copia que instale.

Instalación recomendada (fuera de este módulo, sobre copia):

```text
1. revisar out/pocket_catalog/ecoli_k12/pockets.tsv
2. anexar a una copia de pocket_candidates_enriched.tsv
3. anexar la identidad a una copia de structure_identity.tsv
4. conservar los originales; no sobrescribir sin backup
```

Este módulo **no** hace el merge ni modifica `effector_structure`. Publica la
capa normalizada para que el merge sea una decisión explícita y auditable.

---

## 7. API

```python
from modules.pocket_catalog import module as pc

result = pc.build(
    data_root="data",
    out_root="out",
    genome="ecoli_k12",
    project_root=".",          # raíz que contiene results/
    include_local_plddt=True,
    write=True,                # False = solo memoria
)
```

Devuelve:

```python
{
  "genome": "ecoli_k12",
  "pockets": [...],            # dicts con POCKET_COLUMNS
  "identity": [...],           # dicts con IDENTITY_COLUMNS
  "summary": {...},            # lo que se escribe en summary.json
  "paths": {"pockets": Path, "identity": Path, "summary": Path},
}
```

Para tests sintéticos:

```python
pc.build(
    tmp_path / "data", tmp_path / "out", "ecoli_k12",
    project_root=tmp_path,
    sources=[pc.PocketSource("priority", "priority", Path("pockets.tsv"))],
    genes_path=tmp_path / "genes.tsv",
    afdb_dir=tmp_path / "afdb",
)
```

Funciones puras: `normalize_rank`, `parse_residues`, `parse_ca_bfactors`,
`classify_local`, `local_plddt`, `load_genes`, `resolve_gene`,
`parse_pocket_row`.

---

## 8. Cómo reproducir

```bash
cd dna_poc

# autoprueba sin red
python -m modules --selftest pocket_catalog

# catálogo real
python - <<'PY'
from modules.pocket_catalog import module as pc
r = pc.build("data", "out", "ecoli_k12")
print(r["summary"]["n_pockets"])
PY

# tests sintéticos
python -m pytest tests/test_pocket_catalog.py -q
```

---

## 9. Resultado de la corrida real (2026-11-29)

```text
pockets publicados:        71
estructuras con pocket:    16
identidad verificada:      17 / 17 AFDB K-12
duplicados descartados:    20 (todas las filas de k12)
conflictos:                0
filas inválidas:           0
pLDDT local:               62 high · 6 medium · 3 low · 0 sin dato
```

`summary.json` de la corrida coincide con estos números.

---

## 10. Tests

`tests/test_pocket_catalog.py` es sintético y sin red. Cubre:

- contrato exacto de columnas y módulo descubrible;
- normalización de rank/score y descarte de score no numérico;
- prioridad de `priority` sobre `k12` y conteo de duplicados/conflictos;
- pLDDT local con PDB sintético, escala 0-1 y residuos ausentes;
- identidad exacta, sin PDB, sin gen, otro genoma y protein_id ambiguo;
- accesión AFDB sin pocket incluida en identidad;
- `dry_run`, idempotencia byte a byte y `data/` intacto;
- rechazo de `out_root` dentro de `data/`;
- `run_fn`, `status_fn`, `selftest_fn` y ausencia de red.

Comando:

```bash
python -m pytest tests/test_pocket_catalog.py -q
```

---

## 11. Decisiones y límites

1. **`tier` es procedencia, no calidad.** Las entradas no traen tier A/B/C;
   inventarlo desde el pLDDT global requeriría pTM y otro criterio. Se usa
   `priority`/`k12` y se documenta.
2. **`confidence=low`.** Sin ligando ni feature UniProt que solape, la
   heurística de `105_build_pocket_dictionary.py` daría `low`. No se sube por
   score de P2Rank.
3. **`identity=1.0` es correspondencia de accesión.** No se calcula alineación
   PDB↔UniProt; el criterio se limita a AFDB K-12 y genes.tsv.
4. **No se inventa metal ni ligando.** El esquema tiene un lugar para
   `ligand`; se deja `not_available` hasta que una capa con AlphaFill/BioLiP/
   MetalPDB lo justifique.
5. **Cobertura K-12 prioritaria.** Son 16-17 estructuras, no las 4.534
   proteínas del genoma. El catálogo no debe leerse como cobertura completa.
6. **Un pocket no es una unión.** `pocket_only` y `p2rank` son geometría. El
   benchmark de función es `no_gold`.
7. **La integración no es automática.** El módulo no escribe `data/`; el merge
   con el catálogo que consume `effector_structure` queda como paso manual.

---

## 12. Archivos nuevos

```text
modules/pocket_catalog/__init__.py
modules/pocket_catalog/module.py
modules/pocket_catalog/README.md
tests/test_pocket_catalog.py
docs/POCKET_CATALOG.md
```

Salidas de corrida (no versionadas necesariamente):

```text
out/pocket_catalog/ecoli_k12/pockets.tsv
out/pocket_catalog/ecoli_k12/structure_identity.tsv
out/pocket_catalog/summary.json
```

---

## 13. Documentación y créditos

- [`K12_PRIORITY_CLOSURE.md`](K12_PRIORITY_CLOSURE.md): contexto del cierre.
- [`POCKET_DICTIONARY.md`](POCKET_DICTIONARY.md): esquema del catálogo.
- [`POCKET_LOCAL_JOIN.md`](POCKET_LOCAL_JOIN.md): join de pLDDT local.
- [`STRUCTURE_IDENTITY_CRITERION.md`](STRUCTURE_IDENTITY_CRITERION.md): criterio
  de identidad estructura↔secuencia.
- [`../CREDITOS.md`](../CREDITOS.md) y
  [`../THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md): créditos y
  licencias de P2Rank (MIT) y fpocket (MIT).

Este documento describe una capa de integración; no cambia los créditos ni las
licencias de las herramientas que produjeron los datos.

---

_Última modificación: 2026-11-29._
