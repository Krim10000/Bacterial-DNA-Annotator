# Pockets de P2Rank en la GUI

> **Qué es.** Una pestaña que lista los pockets de P2Rank ya calculados,
> permite filtrarlos por tier, clase de pLDDT local, probabilidad, score,
> accesión, genoma o texto, muestra sus residuos y descarga el TSV y las
> visualizaciones para abrirlas en **PyMOL** o **ChimeraX**. No ejecuta P2Rank,
> no usa red y no inventa imágenes: P2Rank no genera PNG.

![Captura real de la pestaña Pockets con datos tier A](mocks/pockets_gui.png)

*Captura de la tabla/descargas; el visor 3D se añadió después.*
*Captura real de `pockets_view.render` (Streamlit 1.65, genoma
`GCF_038400315.1_ASM3840031v1`, datos `p2rank_tier_a`). No es una imagen
generada por P2Rank: es una captura de la GUI con la tabla, los filtros y los
botones de descarga.*

---

## 1. Dónde está en la aplicación

No se agregó un modo nuevo al menú: la vista vive como **pestaña** dentro de
**🧪 Sigmas** (`?modo=sigmas`), en el bloque **Explorar genoma**.

```text
🧪 Sigma y promotores | 🕳️ Pockets (P2Rank)
```

La pestaña Pockets usa el **genoma activo** de la barra superior. La asociación
accesión → genoma se toma de `data/sigma/structures/kaggler_catalog.tsv`
(respaldo: `structure_features.tsv`). Si el genoma activo no tiene pockets, la
pestaña avisa y ofrece el interruptor **«Ver todas las accesiones
disponibles»**; no mezcla genomas a escondidas.

La integración concreta está en `webapp/app.py`:

```python
tabs_sigma = st.tabs([
    "🧪 Sigma y promotores",
    "🕳️ Pockets (P2Rank)",
])
with tabs_sigma[0]:
    sigma_view.render(DATA_ROOT, elegido)
with tabs_sigma[1]:
    pockets_view.render(DATA_ROOT, elegido)
```

`webapp/pockets_view.py` no depende de `scripts/sigma/*.py` ni modifica
`data/`: solo lee archivos ya existentes.

---

## 2. Qué muestra

La tabla tiene una fila por pocket, con `pocket_rank` dentro de cada
estructura. Un ejemplo real de la captura:

| Accesión | Tier | Pocket | Score | Probabilidad | Residuos (n) | Genoma |
|---|---|---:|---:|---:|---:|---|
| A0PMY7 | A | 1 | 85.89 | 0.995 | 53 | GCF_038400315.1_ASM3840031v1 |
| A0PMY7 | A | 2 | 3.32 | 0.117 | 13 | GCF_038400315.1_ASM3840031v1 |
| A0PMY7 | A | 3 | 2.08 | 0.047 | 4 | GCF_038400315.1_ASM3840031v1 |
| A0PMY7 | A | 4 | 1.36 | 0.016 | 9 | GCF_038400315.1_ASM3840031v1 |
| A0PMY7 | A | 5 | 1.33 | 0.015 | 7 | GCF_038400315.1_ASM3840031v1 |

También se muestran `sas_points`, `surf_atoms`, el genoma, la proteína y la
lista completa de residuos en el desplegable **«Ver residuos completos»**.
Los residuos se abrevian solo en pantalla (`A_1 A_107 … (+41)`); el TSV
descargado conserva la lista completa.

Desde la integración de `docs/POCKET_LOCAL_JOIN.md`, cada fila agrega
**`pLDDT local`** (`high`/`medium`/`low`/`not_available`) y
**`pLDDT local (media)`**. No reemplazan al **Tier** global: un tier C puede
tener un pocket con pLDDT local alto. Si faltan
`pocket_candidates_enriched.tsv` y `pocket_local_plddt.tsv`, esas columnas
quedan vacías y la vista sigue funcionando.

Desde la integración de `docs/POCKET_CATALYTIC_CROSS.md`, cada fila agrega
**`Tipo`** (`catalytic` / `unknown` / `not_available`) y **`Solape M-CSA`**
(número de residuos catalíticos que caen en el pocket). El cruce es por
`(accession, pocket_rank)` contra `pocket_catalytic_cross.tsv`:

- `catalytic`: solapa ≥1 residuo catalítico de plantilla M-CSA (vía EnzyMM);
- `unknown`: la estructura se barrió y no hay solapamiento;
- `not_available`: la accesión no está en el cruce (o falta la tabla).

`catalytic` es una **hipótesis de sitio catalítico**, no función confirmada. El
cruce **no evalúa alostería**. Si falta `pocket_catalytic_cross.tsv`, las
columnas quedan vacías y la vista sigue funcionando.

### Filtros

- **Tier de estructura** (A/B/C, multiselección).
- **Clase de pLDDT local** (alto / medio / bajo / sin dato), si la tabla
  local está disponible.
- **Tipo de pocket** (catalítico / sin solapamiento / sin cruce), si el cruce
  catalítico está disponible.
- **Probabilidad mínima** (0–1, paso 0,01).
- **Score mínimo** (0 = sin filtro).
- **Texto**: accesión, proteína, descripción, residuo (`A_107`), genoma, clase
  local o tipo de pocket.
- **Solo el genoma activo** / **Ver todas las accesiones** cuando no hay
  coincidencias para la especie activa.

### Métricas

Estructuras, pockets, catalíticos, residuos totales, pockets con probabilidad
≥ 0,5 y score máximo. Debajo se muestra el desglose de pLDDT local y de tipo de
la selección. Son recuentos de la selección filtrada, no una validación
biológica.

---

## 3. Descargas

- **TSV filtrado**: una fila por pocket con las columnas canónicas
  (`accession`, `tier`, `pocket_rank`, `score`, `probability`, `sas_points`,
  `surf_atoms`, `residue_ids`, `status`, `genome`, `protein_id`,
  `description`, `n_residues`) más las locales (`local_plddt_mean`,
  `local_plddt_min`, `local_plddt_max`, `local_class`, `local_n_found`) y las
  del cruce catalítico (`pocket_type`, `catalytic_overlap`,
  `evidence_strength`). Se descarga exactamente la selección visible.
- **`.pml`**: script de PyMOL de la accesión elegida, si existe.
- **`.cxc`**: script de ChimeraX, si existe.
- **`points.pdb.gz`**: nube de puntos del pocket, si existe.
- **ZIP con estructura**: paquete cómodo con los scripts y la carpeta `data/`
  que necesitan (estructura PDB + puntos). Es la opción recomendada si no
  querés copiar rutas a mano.

Los botones aparecen solo cuando el archivo existe en:

```text
data/sigma/structures/p2rank/<acc>/visualizations/
  <acc>.pdb_pymol.pml
  <acc>.pdb_chimerax.cxc
  data/<acc>.pdb
  data/<acc>.pdb_points.pdb.gz
```

---

## 4. Cómo abrir en PyMOL o ChimeraX

### Opción A: ZIP descargado desde la GUI (recomendada)

El ZIP ya trae `data/<acc>.pdb` y `data/<acc>.pdb_points.pdb.gz`, que es lo
que esperan los scripts.

```bash
unzip A0PMY7_p2rank_visualizacion.zip -d A0PMY7_p2rank
cd A0PMY7_p2rank

# PyMOL
pymol A0PMY7.pdb_pymol.pml

# ChimeraX
chimerax A0PMY7.pdb_chimerax.cxc
```

### Opción B: desde el repositorio, sin descargar

```bash
cd data/sigma/structures/p2rank/A0PMY7/visualizations

# PyMOL
pymol A0PMY7.pdb_pymol.pml

# ChimeraX
chimerax A0PMY7.pdb_chimerax.cxc
```

**Por qué importa la carpeta actual:** los scripts cargan rutas relativas,
igual que las generó P2Rank:

```text
# A0PMY7.pdb_pymol.pml
load "data/A0PMY7.pdb", protein
load "data/A0PMY7.pdb_points.pdb.gz", points

# A0PMY7.pdb_chimerax.cxc
open data/A0PMY7.pdb
```

Si ejecutás `pymol /ruta/A0PMY7.pdb_pymol.pml` desde otra carpeta, PyMOL
buscará `./data/A0PMY7.pdb` y no lo encontrará. Ejecutá el comando desde la
carpeta que contiene `data/` (la que crea el ZIP) o desde
`.../visualizations/`.

### Opción C: descargar los archivos sueltos

Si descargás `.pml`, `.cxc` y `points.pdb.gz` por separado, prepará la carpeta
antes de abrir:

```bash
mkdir -p A0PMY7_p2rank/data
cd A0PMY7_p2rank

# Colocá aquí los archivos descargados:
#   A0PMY7.pdb_pymol.pml
#   A0PMY7.pdb_chimerax.cxc
#   data/A0PMY7.pdb
#   data/A0PMY7.pdb_points.pdb.gz

pymol A0PMY7.pdb_pymol.pml
# o
chimerax A0PMY7.pdb_chimerax.cxc
```

### Si no hay PyMOL/ChimeraX en este equipo

No están instalados en este entorno y la tarea no instala nada. Los archivos
se pueden descargar y abrir en otra máquina con PyMOL o ChimeraX. También se
puede leer el `.pml`/`.cxc` como texto: son scripts, no imágenes.

---

## 5. Qué significa cada columna

| Columna | Origen | Lectura correcta |
|---|---|---|
| `pocket_rank` | P2Rank | Orden del pocket **dentro de esa estructura**; 1 es el mejor puntuado. No se compara entre estructuras. |
| `score` | P2Rank | Score geométrico del modelo. Más alto = mejor cavidad según P2Rank, no función. |
| `probability` | P2Rank | Probabilidad del modelo para ese pocket; **no** es una probabilidad biológica calibrada. |
| `sas_points` | P2Rank | Puntos de solvente accesible usados para describir el pocket. |
| `surf_atoms` | P2Rank | Átomos de superficie asociados. |
| `residue_ids` | P2Rank | Residuos del pocket en formato `cadena_residuo` (p. ej. `A_107`). |
| `tier` | Catálogo Kaggler | Calidad de la estructura de partida (A/B/C), no del pocket. |
| `genome` | `kaggler_catalog.tsv` | Genoma al que pertenece la accesión; permite filtrar por especie activa. |
| `n_residues` | Derivada | Número de residuos en `residue_ids`; se calcula al cargar. |

---

## 6. Límites (importante)

- **Pocket ≠ función.** P2Rank detecta cavidades geométricas; no demuestra
  ligando, cofactor, sitio catalítico, actividad enzimática ni fenotipo.
- **`catalytic` ≠ enzima confirmada.** El tipo viene de un solapamiento
  posicional con residuos catalíticos de plantilla M-CSA (EnzyMM). Un `weak`
  (1 residuo) es ruido probable; `catalytic` no confirma reacción ni sustrato.
- **La alostería no está evaluada.** No hay predictor de sitio alostérico en el
  pipeline; ningún pocket lleva etiqueta alostérica. Un pocket catalítico puede
  ser además alostérico, pero esta vista no lo dice.
- **Score alto ≠ ligando correcto.** No hay validación experimental ni gold
  negativo de pockets.
- **`probability` es del modelo P2Rank**, no una probabilidad biológica
  calibrada.
- **`tier` describe la estructura de partida**, no la calidad del pocket. Tier
  B/C puede tener peor geometría y no sirve para residuos catalíticos.
- **La estructura de partida es una predicción o un modelo**: un pocket puede
  ser un artefacto de la geometría predicha.
- **Visor 3D opcional.** `py3Dmol`/`stmol` están instalados; la GUI muestra
  la estructura y resalta los residuos del pocket. También se puede abrir en
  PyMOL/ChimeraX. El visor no asigna función.
- **P2Rank no genera PNG.** Las visualizaciones son scripts `.pml`/`.cxc` y
  una nube de puntos; la captura de esta documentación es de la GUI, no de
  P2Rank.
- **Cobertura actual de la tabla**: `p2rank_tier_a/pockets.tsv` contiene los
  pockets calculados por el lote. A la fecha de la captura: 8 estructuras
  tier A y 48 pockets. Si no hay archivo, la pestaña lo dice y no se rompe.
- **La asociación por genoma depende del catálogo.** Si
  `kaggler_catalog.tsv` falta, los pockets se muestran igual, pero sin
  atribución a un genoma.
- **Residuos por cadena.** `A_107` es cadena A, residuo 107 de **esa**
  estructura; no es una coordenada genómica ni un residuo de UniProt sin
  mapeo adicional.

---

## 7. Generar o actualizar los pockets

La GUI no ejecuta P2Rank. Para generar la tabla:

```bash
# Prueba corta
python scripts/sigma/102_p2rank_batch.py --tier A --limit 10

# Lote tier A completo
python scripts/sigma/102_p2rank_batch.py --tier A --jobs 4

# Tier B, cuando corresponda
python scripts/sigma/102_p2rank_batch.py --tier B --jobs 4
```

Salidas:

```text
data/sigma/structures/p2rank_tier_a/pockets.tsv
data/sigma/structures/p2rank_tier_a/summary.json
data/sigma/structures/p2rank/<acc>/visualizations/
```

`pockets_view.load_pockets` descubre automáticamente
`p2rank_tier_*/pockets.tsv`; si en el futuro aparece
`p2rank_tier_b/pockets.tsv`, no hace falta cambiar la GUI.

---

## 8. Cómo extenderlo (sin inventar función)

1. Cruzar `residue_ids` con AlphaFill/PDB templates y sitios UniProt.
2. Priorizar pockets con ligando + dominio + ruta metabólica.
3. Separar “pocket geométrico” de “pocket con evidencia funcional” en dos
   columnas, sin convertir el score en una etiqueta de función.
4. El visor 3D ya está integrado como ayuda; no lo conviertas en una
   validación funcional.

---

## 9. Pruebas

Las funciones puras se prueban sin arrancar Streamlit:

```bash
.venv/bin/python -m pytest tests/test_pockets_view.py -q
```

Cubren carga defensiva (archivo ausente/vacío), cruce con catálogo, filtros,
resumen, tabla, formato de residuos, descubrimiento de `.pml`/`.cxc`/points,
ZIP de descarga y el cableado de la pestaña en `app.py`. También se ejecutaron
las regresiones de menú y de la vista Sigma:

```bash
.venv/bin/python -m pytest tests/test_menu_nav.py tests/test_sigma_browser.py -q
```

---

_Última modificación: 2026-11-26._
