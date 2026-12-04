# Representación gráfica de P2Rank

> **Respuesta:** sí, pero **no genera PNG**. P2Rank produce scripts de
> visualización para PyMOL/ChimeraX y una nube de puntos del bolsillo.

---

## 1. Archivos que genera

Por cada estructura:

```text
data/sigma/structures/p2rank/<acc>/visualizations/
  <acc>.pdb_pymol.pml
  <acc>.pdb_chimerax.cxc
  data/<acc>.pdb_points.pdb.gz
```

- `.pml`: script PyMOL con pockets coloreados.
- `.cxc`: script ChimeraX.
- `_points.pdb.gz`: puntos del bolsillo.

---

## 2. Cómo abrirlo

```bash
pymol A0PMY7.pdb_pymol.pml
chimerax A0PMY7.pdb_chimerax.cxc
```

Si no tenés PyMOL/ChimeraX, el archivo se puede descargar y abrir en otra
máquina.

---

## 3. Qué se puede mostrar en la GUI

`py3Dmol`/`stmol` están instalados y **3Dmol.js se sirve localmente** desde
`webapp/vendor/` (no depende de CDN): la pestaña Pockets muestra un visor 3D
opcional con los residuos del pocket resaltados.

También se puede:

- tabla de pockets por accesión;
- score, probability, residuos;
- descarga de `.pml`, `.cxc`, `_points.pdb.gz`;
- enlace a la estructura Kaggler;
- caption de límites.

No se puede:

- generar PNG sin PyMOL/ChimeraX headless;
- decir que un pocket es una función;
- asumir que el visor prueba ligando o actividad.

---

## 4. Alternativa 2D

Si se necesita una imagen rápida sin PyMOL:

- heatmap/barra de scores por pocket;
- tabla de residuos;
- mapa de posición en la secuencia.

Eso no reemplaza la vista 3D, pero es honesto y funciona offline.

---

## 5. Frase

**P2Rank sí tiene representación gráfica: scripts PyMOL/ChimeraX y nube de
puntos. No genera imágenes por sí solo. La GUI ahora incluye un visor 3D
opcional con py3Dmol/stmol y también descargas para PyMOL/ChimeraX.**

---

_Última modificación: 2026-11-26._
