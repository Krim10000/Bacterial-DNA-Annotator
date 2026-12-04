# StructureStore: acceso reutilizable a estructuras y features

> **Problema:** Kaggler está en zips, crece por bloques y no queremos extraer
> todo ni atar cada script a un formato.
>
> **Solución:** `StructureStore` lee catálogo + zip/member y expone una API
> estable.

---

## 1. API

```python
from scripts.sigma.structure_store import StructureStore

store = StructureStore()

store.get("A0A089QKZ7")       # metadata
store.tier("A0A089QKZ7")      # A/B/C
store.read_pdb("A0A089QKZ7")  # texto PDB desde el zip
store.extract("A0A089QKZ7")   # cache en data/sigma/structures/pdb/
store.features("A0A089QKZ7")  # + AlphaFill/P2Rank/UniProt
```

`features()` devuelve:

- identidad: `accession`, `genome`, `protein_id`, `description`;
- calidad: `plddt`, `ptm`, `length`, `tier`;
- estructura: `block`, `pdb_member`, `afdb_exists`;
- evidencia: `alpha_fill_ligands`, `p2rank_pockets`, `foldseek_top`,
  `enzymm_templates`, `uniprot_feature_count/types`.

---

## 2. Catálogo enriquecido

`100_enrich_structures.py`:

```bash
python scripts/sigma/100_enrich_structures.py
python scripts/sigma/100_enrich_structures.py --extract-tier A
```

Salidas:

```text
data/sigma/structures/structure_features.tsv
data/sigma/structures/structure_features_summary.json
data/sigma/structures/structure_features_report.md
```

Resultado actual:

| Métrica | Valor |
|---|---:|
| Estructuras | 1.713 |
| Tier A | 616 |
| Tier B | 597 |
| Tier C | 500 |
| Con ligando AlphaFill | **14** |
| Con pockets P2Rank | **14** |
| Con sitios UniProt | **0** |

**Lectura:** el catálogo de secuencias/estructuras es amplio, pero la evidencia
de ligando/pocket/sitio es **muy escasa** para blancos desconocidos. Eso es
esperable: AlphaFill/P2Rank/UniProt no cubren esos blancos.

---

## 3. Cómo se reutiliza

### En loop assembly

```python
store = StructureStore()
if store.tier(acc) in {"A", "B"}:
    pdb = store.read_pdb(acc)
    # mapear residuos de interfaz/sitio
```

### En módulos/GUI

```python
f = store.features(acc)
st.markdown(f"pLDDT {f['plddt']} · tier {f['tier']}")
```

### En nuevos bloques Kaggler

1. copiar zip a `data/Kaggler/`;
2. correr `99_ingest_kaggler.py`;
3. correr `100_enrich_structures.py`;
4. no cambiar el código de los consumidores.

---

## 4. Qué funciona

- Acceso a PDB sin extraer todo.
- Cache opcional por accesión.
- Metadatos y features en un solo dict.
- Reutilizable en scripts, módulos y GUI.
- Idempotente: rerun reconstruye catálogo.

---

## 5. Qué no funciona

- **Cobertura de features baja:** 14 ligandos, 14 pockets, 0 sitios.
- `AlphaFill`/`P2Rank` son evidencia, no función.
- `pLDDT` no prueba residuo catalítico.
- `uniprot_sites.json` cubre 35 TF, no blancos desconocidos.
- No hay mapeo de residuos a ruta/lazo todavía.
- No hay validación experimental.

---

## 6. Frase

**El StructureStore resuelve el acceso reusable: un solo objeto lee Kaggler,
devuelve PDB/features y crece por bloques. Lo que falta no es acceso, es
evidencia de sitio: solo 14 ligandos/pockets y 0 sitios UniProt en 1.713
estructuras. Ese es el próximo cuello.**

---

_Última modificación: 2026-11-26._
