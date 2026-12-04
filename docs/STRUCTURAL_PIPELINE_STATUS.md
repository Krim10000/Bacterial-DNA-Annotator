# Pipeline estructural: qué funciona, qué no y qué sigue

> **Contexto:** las proteínas no documentadas se están plegando y guardando en
> `data/Kaggler/` (ESMFold, ZIP por lote). Eso cambia el estado del pipeline:
> ya no es solo “tenemos secuencias”, también tenemos estructuras.

---

## 1. Inventario actual

### Kaggler

| Métrica | Valor |
|---|---:|
| Zips | 17 |
| Estructuras PDB | **1.713** |
| `status=done` | 1.713 |
| pLDDT mediano | **0,76** |
| pTM mediano | 0,801 |
| pLDDT ≥ 0,70 | **1.213** |
| pLDDT ≥ 0,80 | 646 |
| Longitud mediana | 175 aa |

### Blancos desconocidos

| Métrica | Valor |
|---|---:|
| Proteínas desconocidas únicas | **3.931** |
| Genomas | 381 |
| AFDB existente | 1.196 |
| Kaggler | 1.713 |
| Unión AFDB ∪ Kaggler | **2.907 (74,0 %)** |
| Sin estructura | **1.024** |
| Genomas con Kaggler | 314 |

**Lectura:** el 74 % de los blancos tiene alguna estructura; el 26 % sigue sin
estructura. Kaggler cubre 43,6 % por sí solo.

---

## 2. Qué funciona

1. **Plegado masivo:** 1.713 ESMFold, todos `done`.
2. **Calidad medible:** pLDDT/pTM por estructura.
3. **Catálogo parcial:** `esmfold_catalog.tsv` + `structure_catalog.tsv`.
4. **Filtros estructurales:** Foldseek, EnzyMM, P2Rank, AlphaFill.
5. **Priorización:** `FIVE_FILTERS_1000_REVIEW.tsv` con folds/ligandos/pockets.
6. **Mapeo a blancos:** `UNCHAR_UNIQUE_3931.tsv` (genoma, proteína, cluster).

---

## 3. Qué no funciona

- **1.024 blancos sin estructura.**
- **Kaggler no está totalmente integrado:** 69 estructuras nuevas respecto al
  catálogo ESMFold; hay zips sueltos.
- **pLDDT < 0,70** en ~500 estructuras: baja confianza; se pliegan/mejoran, no se usan para sitio fino.
- **No hay diccionario bolsillo→función.** AlphaFill/P2Rank dan ligandos y
  cavidades, no “esto es peroxidasa”.
- **Docking ciego débil:** F2 top-1 0,308 vs azar 0,250.
- **Los filtros no cierran función:** `cierre=no` en el mapa de sitios activos.
- **No hay mapeo directo Kaggler → ruta/CASE/lazo.**
- **No hay condición/expresión.**

---

## 4. Propuesta para seguir

### Paso 1 — Integrar Kaggler

- Extraer `metrics.tsv` y PDB de los 17 zips.
- Unir con `esmfold_catalog.tsv` y `structure_catalog.tsv`.
- Mapear accesión → `UNCHAR_UNIQUE_3931` → genoma/proteína.
- Reportar cobertura por genoma y por prioridad.

**Salida:** `kaggler_catalog.tsv` con `accession, pdb, plddt, ptm, length, genome, protein_id, status`.

### Paso 2 — Calidad por tiers

| Tier | Criterio | Uso |
|---|---|---|
| A | pLDDT ≥ 0,80 y pTM ≥ 0,70 | sitio/interfaz |
| B | pLDDT 0,70–0,80 | hipótesis |
| C | pLDDT < 0,70 | solo presencia/fold grueso |

No usar tier C para “este residuo es catalítico” hasta que el replegado suba pLDDT/pTM.

### Paso 3 — Sitios y bolsillos

- Mapear features UniProt a estructura por alineamiento.
- AlphaFill: ligandos transferidos.
- P2Rank: cavidades.
- PDB/Foldseek: template con ligando.
- Crear `protein_features.tsv` y `pocket_candidates.tsv`.

No decir “peroxidasa” sin EC/dominio/ligando. Decir “cavidad compatible con
hemo” si hay evidencia.

### Paso 4 — Integrar a rutas/CASE

- Usar estructura solo si hay dominio/EC/ruta/operón.
- Un `unknown_piece` puede entrar al rompecabezas como `candidate_piece`, no
  como enzima confirmada.
- Cruzar con `loop_specs.json` y `pathway_loops`.

### Paso 5 — Cerrar los 1.024 faltantes

Priorizar por:

1. genoma con ruta incompleta;
2. proteína cerca de sigma/TF/operón;
3. cluster desconocido con homólogo estructural;
4. tamaño ≤600 aa (ESMFold/Kaggler);
5. pLDDT esperado.

---

## 5. Qué medir

- Cobertura estructural: 2.907/3.931 → subir a >90 %.
- Fracción tier A/B.
- Recuperación de sitios activos conocidos (held-out).
- Precisión de pocket candidates contra PDB/UniProt.
- Impacto en loop assembly: piezas resueltas vs faltantes.

---

## 6. Frase

**El pipeline estructural ya produce 1.713 folds y cubre el 74 % de los blancos
junto con AFDB. Lo que falta no es plegar más: es integrar Kaggler, separar
calidad A/B/C, mapear sitios/bolsillos y conectar esas estructuras a rutas y
lazos. Sin esa integración, hay PDBs, no evidencia utilizable.**

---

_Última modificación: 2026-11-26._
