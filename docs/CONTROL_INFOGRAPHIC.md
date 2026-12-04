# Infografía interactiva de lazos de control

> **Fecha:** 2026-11-28
> **Archivo principal:** `webapp/control_infographic.py`
> **Integración:** `webapp/control_view._infographic`
> **Estado:** componente local, sin CDN ni peticiones de red; sin commit.

## 1. Qué reemplaza

La pestaña **Infografía** de `control_view` ya no dibuja una tarjeta de texto
estática. Ahora muestra una figura SVG clicable con:

```text
ADN (genes del operón, hebra, promotor σ, sitios TF)
   → regulador TF (represor/activador, signo, estado)
   → enzima(s) del operón
   → metabolito / efector / condición
   → vuelta al TF
```

La figura se deriva de `modules.control_loops.module.build(data_root, genome)`
y de la tabla `df` que ya construye `control_view._data`. No se modifica la
pipeline ni los 27 módulos.

## 2. Integración mínima

En `webapp/control_view.py`:

```python
def _infographic(data_root: Path, genome: str, res: dict, df: pd.DataFrame) -> None:
    from control_infographic import render as _render_infographic
    _render_infographic(data_root, genome, res=res, df=df)
```

Se pasan `res` y `df` para no repetir la construcción. Si el componente falla,
la pestaña muestra un aviso; las demás pestañas (mapa, sigma × ruta, lazos,
aristas) siguen funcionando.

## 3. Selectores, búsqueda y filtros

- **Especie/genoma:** selector local de genomas con `regulation/<genoma>/operons.tsv`.
  Cambiarlo reinicia búsqueda, filtros y selección. No modifica el selector
  global de la app ni las otras pestañas.
- **Lazo/operón/regulón:** un solo sujeto a la vez (evita el “hairball”).
  Para K-12 aparecen primero los 7 casos curados (`lac`, `trp`, `sos`, `fur`,
  `crp_glucose`, `fnr_anaerobiosis`, `fur_regulon`). Para los demás genomas se
  ofrece un operón con evidencia; no se inventa un lazo.
- **Buscador:** por gen, operón, TF, ruta/función, condición o estado. Acepta
  varios términos separados por espacios.
- **Filtros:** sigma, ruta/función y estado (`fuerte`, `débil`, `incompleto`).
- **Límite:** se muestran hasta 300 coincidencias; el texto de búsqueda acota
  el resto.

## 4. Estados y honestidad

| Estado | Cuándo se usa |
|---|---|
| `fuerte` | lazo con sospecha fuerte y sin piezas faltantes en el modelo |
| `débil` | evidencia parcial: motivo/PWM/candidato, o TF documentado sin lazo curado |
| `incompleto` | falta TF, sigma, enzima, efector, condición o dirección |

Reglas visibles:

- `documented`/`curated_case` se muestran en verde; `motif` en ámbar;
  `candidate`/`unknown` en gris; `falta` en rojo.
- Un `motif` nunca se etiqueta como `documented`.
- La ruta metabólica se marca como **inferida por EC/producto** si no hay
  aristas curadas.
- Un TF sin sitio de unión local muestra “sitio no registrado”; el sitio no se
  inventa.
- El lazo es una **hipótesis causal**, no una confirmación experimental.
- El estado y la lista “Qué falta” se calculan en el modelo y también se
  incluyen en la exportación TSV.

## 5. Clic y panel de detalle

Cada nodo del SVG lleva `data-kind="node"` y `data-id`:

```text
tf:LacI
sigma:sigma70
gene:NP_414878.1
metabolite:allolactose
condition:DNA-damage
protein:RecA
operon:ecoli_k12:NC_000913.3:361249:-
```

El clic usa el componente local ya existente
`webapp/components/genome_track/index.html` (Streamlit `declare_component`,
sin build ni npm). Como respaldo accesible hay un `st.radio` con los mismos
nodos. El panel de detalle muestra:

- nombre, tipo, familia, rol, signo, estado y confianza;
- evidencia por arista (fuente, `source_ref`, citación, condición, sitio);
- coordenadas del gen/operón y procedencia;
- estructura 3D local si existe;
- en modo investigador, tabla de genes/aristas y validación K-12.

## 6. Estructuras 3D locales

Se buscan solamente archivos locales, en este orden:

```text
data/structures/afdb/<genoma>/<accesión>.pdb
data/structures/afdb/<accesión>.pdb
data/sigma/structures/sigma_afdb/<accesión>.pdb
data/sigma/structures/pdb/<accesión>.pdb
data/sigma/mapping/pdb/<accesión>.pdb
data/metabolism/targets/{afdb25k,esmfold_kaggle,structures}/<accesión>.pdb
```

- Si no hay archivo, se informa “sin estructura 3D local” y no se dibuja nada.
- Si hay `.pdb`/`.pdb.gz`, se incrusta un visor **Cα** mínimo en canvas + JS
  inline (rotar, zoom, reset, auto-rotar), sin CDN.
- Se reutiliza el lector `structure_viewer._read_pdb` cuando está disponible.
  El visor py3Dmol/stmol de `structure_viewer` no se usa aquí porque en este
  entorno no está instalado y su HTML puede depender de JavaScript externo.
- Un PDB citado en ENTRAF sin archivo local se muestra solo como metadato,
  nunca como estructura dibujada.

## 7. Modos

- **Aprender:** leyenda visible, textos cortos, estado resumido, explicación
  “¿Cómo leer este dibujo?” y ficha con lectura sencilla. Oculta tablas densas
  y procedencia.
- **Investigar:** coordenadas, procedencia, tabla completa de nodos/aristas,
  sitios, validación K-12 y exportaciones.

## 8. Exportación

Desde la misma vista:

- **TSV:** metadatos del sujeto, genes, reguladores, efectores, aristas,
  faltantes y estructura/procedencia.
- **SVG:** figura vectorial autocontenida, sin fuentes ni recursos externos.
- **PDB:** si hay estructura local, botón de descarga de coordenadas.

## 9. Cómo probarlo

```bash
cd dna_poc
python -m py_compile webapp/control_infographic.py webapp/control_view.py
python -c "from webapp.control_infographic import _selftest; print(_selftest())"
python -m pytest -q tests/test_control_infographic.py tests/test_control_view.py
```

Resultado esperado del `selftest`:

```text
OK: K-12 lac strong, búsqueda, SVGs, TSV, estructuras y regulón Fur
```

También se probó con `streamlit.testing.v1.AppTest`:
`control_infographic.render(..., "ecoli_k12")` y
`control_view.render(..., "ecoli_k12")` sin excepciones; cambio de especie,
búsqueda, filtros, modo y los 9 nodos del caso `lac`.

## 10. Límites conocidos

- No hay lazos curados fuera de K-12; para esos genomas se muestra un operón
  con la evidencia disponible y el estado suele ser `débil`/`incompleto`.
- El visor Cα es una traza de coordenadas, no un visor de ligandos, ADN,
  interfaz ni dinámica.
- La ruta se infiere por EC/producto cuando no hay aristas curadas; eso se
  indica en la figura y en el TSV.
- El selector de especie de la infografía es local a esta pestaña; el selector
  global de la app no se modifica.
- `st.components.v1.html` se usa para aislar el CSS/JS del visor Cα; Streamlit
  lo marca como obsoleto a futuro, pero sigue funcionando en 1.57.
- El componente de clic es el `genome_track` existente; si no está disponible,
  la vista cae al `st.radio` de nodos.

---

_Última modificación: 2026-11-28._
