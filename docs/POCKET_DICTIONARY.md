# Diccionario de bolsillos: evidencia por pocket, no función inventada

> **Pregunta:** ¿podemos pasar de “hay un pocket” a “este pocket tiene esta
> evidencia” sin decir “este pocket es peroxidasa”?
>
> **Respuesta corta:** sí para la evidencia; no para la función. La capa cruza
> P2Rank + AlphaFill/PDB + UniProt + Foldseek y deja `not_available` donde falta
> algo. No asigna actividad, familia ni EC.

Esta capa nace del paso pendiente de `docs/P2RANK_BATCH.md`: ya hay pockets
geométricos reutilizables, pero faltaba cruzarlos con ligando, sitio y template.

---

## 1. Qué construye

`scripts/sigma/105_build_pocket_dictionary.py`:

1. lee una fila por pocket P2Rank;
2. busca identidad en `kaggler_catalog.tsv` (y `structure_features.tsv` como
   respaldo);
3. cruza ligandos AlphaFill/PDB desde `FIVE_FILTERS_1000_REVIEW.tsv`,
   `ALPHAFILL_HITS.tsv` y HETATM del PDB cacheado;
4. cruza features UniProt de `uniprot_sites.json` contra los residuos del
   pocket;
5. agrega `foldseek_top` y `enzymm_templates`;
6. escribe la tabla, un resumen y un reporte.

Salidas:

```text
data/sigma/structures/pocket_candidates.tsv
data/sigma/structures/pocket_candidates_summary.json
data/sigma/structures/pocket_candidates_report.md
```

No toca GUI, `run_pipeline.sh`, `sigma_annotator.py` ni tablas existentes.
Solo lee las fuentes y escribe estos tres archivos nuevos.

> **Capa siguiente:** `docs/POCKET_LOCAL_JOIN.md` une este diccionario con
> `pocket_local_plddt.tsv` y escribe
> `data/sigma/structures/pocket_candidates_enriched.tsv` con `tier`,
> `local_plddt_mean/min/max` y `local_class`. No modifica
> `pocket_candidates.tsv`.
>
> **Capa catalítica:** `docs/POCKET_CATALYTIC_CROSS.md`
> (`scripts/sigma/117_pocket_catalytic_cross.py`) cruza los residuos de cada
> pocket con los `matched_residues` de EnzyMM/M-CSA y escribe
> `pocket_catalytic_cross.tsv` + `pocket_catalytic_candidates.tsv`. Marca
> `catalytic` por solapamiento; no confirma función ni evalúa alostería.

---

## 2. Esquema

Una fila por pocket:

| columna | significado | si falta |
|---|---|---|
| `accession` | accesión UniProt/Kaggler | `not_available` |
| `genome` | genoma de origen | `not_available` |
| `protein_id` | ID de proteína | `not_available` |
| `pocket_rank` | ranking P2Rank | `not_available` |
| `score` | score P2Rank | `not_available` |
| `probability` | probabilidad P2Rank (no calibrada) | `not_available` |
| `residues` | residuos del pocket (`A_107 A_108 ...`) | `not_available` |
| `ligand` | ligandos AlphaFill/PDB a nivel proteína | `not_available` |
| `foldseek_top` | template Foldseek superior | `not_available` |
| `uniprot_feature_types` | tipos UniProt que solapan residuos del pocket | `not_available` |
| `evidence` | procedencia de la evidencia | nunca vacío |
| `confidence` | `high` / `medium` / `low` | nunca vacío |
| `status` | estado del pocket | nunca vacío |

Reglas:

- **`not_available` es literal.** No se rellena con 0, “unknown” ni una
  suposición.
- **No hay columna de función.** El diccionario no traduce pocket → enzima.
- **`ligand` es a nivel proteína.** AlphaFill/PDB dan el ligando de la
  proteína, no su asignación a un pocket concreto.
- **`uniprot_feature_types` es a nivel pocket.** Solo lista features cuyos
  rangos `[start, end]` tocan algún residuo del pocket.
- **El mapeo UniProt es posicional.** Asume que el número de residuo del PDB
  coincide con la posición UniProt. No hay alineamiento local en esta capa.

### 2.1 `evidence`

Cadena estable separada por `;`:

| token | significado |
|---|---|
| `p2rank` | siempre; geometría del pocket |
| `ligand:alphafill` | ligando AlphaFill/FIVE_FILTERS |
| `ligand:pdb_hetatm` | heteroátomo del PDB local |
| `foldseek_template` | `foldseek_top` disponible |
| `enzymm_template` | `enzymm_templates` disponible |
| `uniprot_site_pocket` | feature UniProt que solapa el pocket |
| `uniprot_site_protein_no_overlap` | la proteína tiene features, pero no tocan el pocket |
| `catalog_missing` | no hay fila de identidad para la accesión |

### 2.2 `status`

| status | condición |
|---|---|
| `pocket_ligand_and_site` | ligando + feature UniProt solapada |
| `pocket_ligand` | solo ligando (nivel proteína) |
| `pocket_site` | solo feature UniProt solapada |
| `pocket_only` | solo geometría P2Rank |

### 2.3 `confidence`

Es una heurística de **evidencia**, no una probabilidad ni una confirmación:

| confidence | regla |
|---|---|
| `high` | `Binding site`/`Site` solapado **y** ligando |
| `medium` | `Binding site`/`Site` solapado, o `Region` solapada + ligando |
| `low` | resto: pocket solo, ligando solo o Foldseek solo |

`high` no significa función confirmada. Es la combinación de dos tipos de
evidencia independientes, una de ellas todavía a nivel proteína.

---

## 3. Números reales del corte actual

Corte: `p2rank_tier_a/pockets.tsv` con **48 pockets / 8 estructuras**.

| fuente | filas | estructuras de los 8 pockets |
|---|---:|---:|
| `p2rank_tier_a/pockets.tsv` | 48 | 8 |
| `kaggler_catalog.tsv` | 1.713 | 8 |
| `structure_features.tsv` | 1.713 | 8 |
| `FIVE_FILTERS_1000_REVIEW.tsv` | 157 | 0 |
| `ALPHAFILL_HITS.tsv` | 59 | 0 |
| `uniprot_sites.json` | 35 | 0 |
| PDB cache (`pdb/*.pdb`) | 8 leídos | 0 con HETATM |

Resultado:

| métrica | n |
|---|---:|
| Pockets | **48** |
| Estructuras | **8** |
| Pockets con ligando | **0** |
| Pockets con Foldseek | **0** |
| Pockets con feature UniProt solapada | **0** |
| `pocket_only` | **48** |
| `confidence=low` | **48** |
| `ligand=not_available` | **48** |
| `foldseek_top=not_available` | **48** |
| `uniprot_feature_types=not_available` | **48** |

O sea: la capa funciona y es reusable, pero el piloto de 8 estructuras **no
tiene ninguna evidencia de ligando, template o sitio**. Eso no es un fallo del
cruce: es el estado real de esos 8 blancos.

### 3.1 Por qué 0 ligandos si `structure_features.tsv` dice 14

Porque miden universos distintos:

- `structure_features.tsv` tiene **14 accesiones con ligando AlphaFill** y
  **14 con un conteo `p2rank_pockets`**. Ese conteo viene de FIVE_FILTERS
  (`StructureStore.features`), no de la tabla geométrica de P2Rank.
- Las 14 accesiones son `O05220`, `O07575`, `O34662`, `O35045`, `P0AAW3`,
  `P38423`, `P95937`, `P9WLC6`, `P9WLN8`, `Q57584`, `Q60344`, `Q6GDV6`,
  `Q8Z4M8`, `Q99342`.
- Ninguna de esas 14 está entre las 8 estructuras de
  `p2rank_tier_a/pockets.tsv` (`A0PMY7`, `A0PV26`, `A0QMC8`, `A0QRX8`,
  `A0QVX6`, `A1RRA5`, `A1T1P0`, `A4T5L0`).

Por eso el join da 0. Cuando la tabla consolidada de P2Rank crezca e incluya
esas accesiones, el mismo script las cruzará sin cambiar el esquema.

También hay salidas P2Rank en `data/sigma/structures/p2rank/` para más
estructuras que las 8 consolidadas. Esta capa **no** consume las salidas crudas:
consume la tabla consolidada `pockets.tsv` para que el contrato sea estable.

---

## 4. Cómo se reutiliza

### 4.1 CLI

```bash
# corte actual
python scripts/sigma/105_build_pocket_dictionary.py

# cuando pockets.tsv crezca (mismo esquema, más filas)
python scripts/sigma/105_build_pocket_dictionary.py \
  --pockets data/sigma/structures/p2rank_tier_a/pockets.tsv

# fuentes alternativas / pruebas
python scripts/sigma/105_build_pocket_dictionary.py \
  --pockets /ruta/pockets.tsv --out /ruta/salida
```

### 4.2 API Python

El archivo empieza con `105_`, así que no se importa con
`import scripts.sigma.105_...`. Se carga por ruta (como en los tests) o se usa
el CLI:

```python
import importlib.util
from pathlib import Path

path = Path("scripts/sigma/105_build_pocket_dictionary.py")
spec = importlib.util.spec_from_file_location("pocket_dictionary", path)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)

result = mod.build_dictionary()
rows = result["rows"]          # lista de dicts, una por pocket
summary = result["summary"]    # cobertura y conteos
```

Las funciones puras (`parse_residue_ids`, `feature_overlaps`,
`parse_ligand_field`, `parse_alphafill_hits`, `parse_pdb_hetatm`,
`classify_pocket`, `build_evidence`) no leen archivos y se testean con datos
sintéticos.

### 4.3 Contrato para consumidores

- Leer `pocket_candidates.tsv` por nombre de columna, no por posición.
- Tratar `not_available` como ausencia de evidencia, no como negativo.
- No usar `confidence` como probabilidad.
- No convertir `status` en función.
- Si se necesita función, cruzar aparte Pfam/EC/UniProt y mantener la
  procedencia; este diccionario no la aporta.

---

## 5. Límites

1. **P2Rank da cavidades, no función.** Score alto no es sitio activo.
2. **Ligando a nivel proteína.** No hay coordenadas de ligando asignadas al
   pocket en AlphaFill/PDB local. Un `pocket_ligand` no prueba que el ligando
   esté en ese pocket.
3. **UniProt posicional.** Sin alineamiento, un PDB renumerado puede producir
   solapamientos falsos. El campo `evidence` no distingue “mapeo verificado” de
   “posicional”: hoy todos son posicionales.
4. **Cobertura mínima.** 0/48 pockets con ligando, Foldseek o sitio en este
   corte. La señal llegará cuando la tabla consolidada incluya los blancos
   enriquecidos.
5. **HETATM incluye iones/aditivos.** Se excluye agua, pero no se curada la
   lista de aditivos cristalográficos.
6. **Sin gold negativo ni validación experimental.** No hay forma de medir
   precisión pocket→ligando todavía.
7. **Tier C no sirve para residuos catalíticos.** Esta capa no cambia esa
   regla de `docs/STRUCTURAL_PIPELINE_STATUS.md`.
8. **No hay AlphaFold/Boltz local.** No se pliega nada aquí; solo se usan PDB y
   features existentes.

---

## 6. Tests

```bash
python -m pytest tests/test_pocket_dictionary.py -q
# 16 passed
python scripts/sigma/105_build_pocket_dictionary.py --selftest
# pocket dictionary OK
```

Cubren:

- parseo de residuos y features;
- filtro AlphaFill por `clash > 20`;
- HETATM sin agua;
- estados y confianza;
- join sintético con ligando + sitio + Foldseek;
- join real con FIVE_FILTERS (ligando + Foldseek) y con uniprot_sites.json;
- caso “proteína con feature, pocket sin solapamiento”;
- build real sobre las fuentes actuales;
- escritura TSV con `not_available`.

---

## 7. Frase

**El diccionario ya existe como capa de evidencia: 48 pockets, 8 estructuras,
una fila por pocket, `not_available` donde falta y cero función inventada. Hoy
la evidencia es 0 ligandos, 0 Foldseek y 0 sitios para esos 8 blancos; el valor
está en que el cruce es reusable y se llenará cuando crezca `pockets.tsv`, no
en llamar “peroxidasa” a una cavidad.**

---

_Última modificación: 2026-11-26._
