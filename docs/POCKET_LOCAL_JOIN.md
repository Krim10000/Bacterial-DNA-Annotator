# pLDDT local en el diccionario de pockets y en la GUI

> **Pregunta:** ¿podemos separar “modelo global tier C” de “pocket localmente
> bien definido” sin volver a correr P2Rank ni HMMER?
>
> **Respuesta corta:** sí. El join por `(accession, pocket_rank)` agrega
> `local_plddt_mean/min/max` y `local_class` al diccionario de pockets, y la
> pestaña Pockets muestra y filtra esa clase sin tocar el visor 3D ni las
> descargas. **No asigna función.**

Esta capa es la integración de `docs/LOCAL_PLDDT.md` (cálculo por pocket) con
`docs/POCKET_DICTIONARY.md` (diccionario de evidencia) y `docs/POCKETS_GUI.md`
(tabla de P2Rank en Streamlit).

---

## 1. Qué se agregó

`scripts/sigma/109_join_local_plddt.py`:

1. lee `data/sigma/structures/pocket_candidates.tsv` (6.738 filas);
2. lee `data/sigma/structures/pocket_local_plddt.tsv` (6.738 filas);
3. une por `(accession, pocket_rank)` normalizados (accesión en mayúsculas,
   rank `1` = `1.0`);
4. agrega `tier`, `local_plddt_mean`, `local_plddt_min`,
   `local_plddt_max`, `local_class` y `local_n_found`;
5. escribe tres archivos nuevos **sin modificar el diccionario original**.

```bash
python scripts/sigma/109_join_local_plddt.py
```

Salidas:

```text
data/sigma/structures/pocket_candidates_enriched.tsv
data/sigma/structures/pocket_candidates_enriched_summary.json
data/sigma/structures/pocket_candidates_enriched_report.md
```

`pocket_candidates.tsv` se abre solo para lectura: el script no lo sobrescribe
ni lo reescribe. Tampoco ejecuta P2Rank, HMMER, Foldseek ni AlphaFold; solo une
dos TSV ya calculados.

### 1.1 Una diferencia con el contexto de la tarea

El `pocket_candidates.tsv` real **no** trae columna `tier`; su esquema es
`accession, genome, protein_id, pocket_rank, score, probability, residues,
ligand, foldseek_top, uniprot_feature_types, evidence, confidence, status`.
La columna `tier` que agrega el join se toma de `pocket_local_plddt.tsv`, que
la hereda de `p2rank_tier_all/pockets.tsv`. Así el enriquecido permite
distinguir el tier global de la clase local en una sola tabla.

---

## 2. Resultados reales del corte actual

Corte verificado: **6.738 pockets / 1.468 estructuras**. El join matchea las
6.738 filas (0 sin contraparte, 0 claves duplicadas).

### 2.1 Clase local

| `local_class` | Pockets |
|---|---:|
| `high` (≥0,80) | **4.880** |
| `medium` (0,70–0,80) | 769 |
| `low` (<0,70) | 1.089 |
| `not_available` | 0 |
| **Total** | **6.738** |

### 2.2 Tier global × clase local

| Tier | high | medium | low | `not_available` |
|---|---:|---:|---:|---:|
| A | 3.269 | 126 | 35 | 0 |
| B | 1.358 | 387 | 207 | 0 |
| C | **253** | 256 | 847 | 0 |

**C_local_alto:** **253** pockets de tier C tienen `local_class=high`
(18,7 % de los 1.356 pockets C). Además hay **35** pockets de tier A con
pLDDT local bajo: el tier global no garantiza residuo fino.

El pLDDT medio de los pockets con valor va de **0,26** a **0,99**, con mediana
**0,89** (n = 6.738), en escala 0–1.

---

## 3. GUI (`webapp/pockets_view.py`)

La pestaña **🕳️ Pockets (P2Rank)** carga primero
`pocket_candidates_enriched.tsv`; si no existe, cae a
`pocket_local_plddt.tsv`. El cruce es por `(accession, pocket_rank)` y no
depende de que la accesión esté en el catálogo.

### 3.1 Columnas nuevas

- **`pLDDT local`**: `high` / `medium` / `low` / `not_available`.
- **`pLDDT local (media)`**: `local_plddt_mean` en escala 0–1.

Ambas conviven con **`Tier`** (global). La tabla mantiene el resto de columnas
y el desplegable de residuos completos.

### 3.2 Filtro nuevo

- **Clase de pLDDT local** (multiselección: alto / medio / bajo / sin dato),
  combinable con tier, probabilidad, score y texto.
- El texto buscado también cubre `local_class`.
- Si falta la tabla local, el filtro no aparece, la tabla sigue funcionando y
  las columnas locales quedan vacías. No se inventa `not_available` para todas
  las filas.

### 3.3 Lo que no cambió

- El **visor 3D** (`py3Dmol`/`stmol`) sigue usando la accesión y el
  `pocket_rank` elegidos.
- Las **descargas** `.pml`, `.cxc`, `points.pdb.gz` y el ZIP conservan su
  lógica. El **TSV filtrado** ahora incluye además las columnas locales.
- La vista sigue sin ejecutar P2Rank, sin red y sin escribir en `data/`.

### 3.4 Métricas

Además de estructuras, pockets, residuos, probabilidad ≥ 0,5 y score máximo,
la vista muestra un pie con el desglose de pLDDT local de la selección
(p. ej. `4.880 alto · 769 medio · 1.089 bajo`). Son recuentos, no validación.

---

## 4. Esquema del enriquecido

| columna | origen | significado |
|---|---|---|
| `accession` … `status` | `pocket_candidates.tsv` | sin cambios |
| `tier` | `pocket_local_plddt.tsv` | confianza global de la estructura (A/B/C) |
| `local_plddt_mean` | `pocket_local_plddt.tsv` | media de los residuos del pocket (0–1) |
| `local_plddt_min` | `pocket_local_plddt.tsv` | mínimo local |
| `local_plddt_max` | `pocket_local_plddt.tsv` | máximo local |
| `local_class` | `pocket_local_plddt.tsv` | `high` ≥0,80; `medium` 0,70–0,80; `low` <0,70 |
| `local_n_found` | `n_found` de la tabla local | residuos del pocket con B-factor en el PDB |

Reglas:

- **`not_available` es literal.** Un pocket sin contraparte local queda con
  `local_class=not_available`, medias vacías y `local_n_found=0`.
- **No se duplican filas.** Si la tabla local tuviera claves repetidas, gana la
  primera y el resumen cuenta las duplicadas.
- **El join es posicional por rank.** Si se regenera P2Rank con otro orden de
  pockets, hay que regenerar también la tabla local antes de volver a unir.

---

## 5. Cómo verificarlo

```bash
# Join (liviano: solo lee dos TSV)
python scripts/sigma/109_join_local_plddt.py --selftest
python scripts/sigma/109_join_local_plddt.py

# Números del corte
python - <<'PY'
import json
s = json.load(open(
    "data/sigma/structures/pocket_candidates_enriched_summary.json"))
print(s["local_class_counts"])
print(s["by_tier_local_class"]["C"])
print(s["c_local_alto"])
PY

# Pruebas
python -m pytest tests/test_pocket_local_join.py tests/test_pockets_view.py -q
```

Resultado esperado del resumen:

```text
{'high': 4880, 'medium': 769, 'low': 1089, 'not_available': 0}
{'high': 253, 'medium': 256, 'low': 847, 'not_available': 0}
253
```

---

## 6. Límites

- **pLDDT local alto ≠ función, ligando, sitio catalítico ni validación.**
  Solo indica que la geometría local está mejor definida.
- `local_class` describe los residuos del pocket, no la proteína completa.
- El pLDDT sale del B-factor del PDB (CA o primer átomo); no corrige el modelo.
- El join no agrega evidencia experimental ni gold negativo.
- Un pocket C con pLDDT local alto es una **hipótesis acotada**: sirve para
  priorizar residuos, no para afirmar actividad.
- Un pocket A con pLDDT local bajo no debe usarse para residuo fino.
- La GUI no reejecuta el join: si se regenera la tabla local, hay que correr
  `109_join_local_plddt.py` para refrescar el enriquecido.

---

## 7. Frase

**El tier dice cómo está el modelo global; el pLDDT local dice cómo está la
región del pocket. Hay 253 pockets C con pLDDT local alto y 35 A con pLDDT
local bajo: ninguno de los dos extremos es una función.**

---

_Última modificación: 2026-11-26._
