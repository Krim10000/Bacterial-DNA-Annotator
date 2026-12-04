# Diseño de la figura LacI (`view2d_design`)

Figura esquemática de la **represión del operón lac por looping de LacI**.
Reemplaza la lectura de “diagrama de cajas” por una composición de biología
molecular: cinta de ADN bicatenaria, genes como flechas, elementos reguladores
sobre la cinta, proteínas cartoon, dos estados funcionales y notas de límites.

- Renderer: [`modules/dna_topology/view2d_design.py`](../modules/dna_topology/view2d_design.py)
- Pruebas: [`tests/test_dna_view2d_design.py`](../tests/test_dna_view2d_design.py)
- Ejemplo generado: [`laci_design.svg`](examples/dna_topology_view/laci_design.svg)
  y [`laci_design.html`](examples/dna_topology_view/laci_design.html)
- Datos del caso: `laci_loop_case()` de
  [`modules/dna_topology/view2d.py`](../modules/dna_topology/view2d.py)
  (no se modifica ese archivo).

Para **otros loops** (no solo LacI), usar el motor declarativo:
[`view2d_loop_generic.py`](../modules/dna_topology/view2d_loop_generic.py) y
[`docs/DNA_LOOP_VISUALIZATION_GENERIC.md`](DNA_LOOP_VISUALIZATION_GENERIC.md).
Ese motor recibe genes, promotor, operadores, represor, inductor, distancias y
fase, y dibuja dos estados + inset a escala.

## Cómo se genera

```bash
python -m modules.dna_topology.view2d_design \
  --demo docs/examples/dna_topology_view
python -m pytest tests/test_dna_view2d_design.py -q
```

El CLI escribe `laci_design.svg` y `laci_design.html`. El HTML es
autocontenido: incrusta el SVG, usa CSS inline y solo enlaza a los dos archivos
nuevos (`laci_design.svg` y este documento). Sin fuentes, imágenes ni scripts
externos.

## Decisiones de diseño

### Composición

- Lienzo horizontal de **1200 × 870** con fondo blanco y dos paneles
  horizontales apilados. El estado A (represión) va arriba; el estado B
  (inductor) abajo. La comparación es directa porque ambos paneles comparten
  el mismo esqueleto génico.
- Tarjetas redondeadas con sombra suave, acento superior y barra lateral:
  rojo/naranja para A, verde/teal para B.
- Badges de estado: **A · REPRIMIDO / sin transcripción** y
  **B · ACTIVO / transcripción**.
- Cabecera editorial con título, subtítulo, metadatos de la cepa y “FIG. 1”.
  Las notas científicas van en un pie con leyenda de colores y datos del caso.

### ADN como cinta, no como línea

- La cinta se dibuja como **dos hebras sinusoidales con peldaños (rungs)** y
  una banda clara de fondo; se usa tanto en los tramos lineales como en el
  loop. En las zonas de genes la cinta queda parcialmente cubierta por las
  flechas, pero sigue visible en los espaciadores y, sobre todo, en el loop.
- El loop O1–O3 es una **cinta de ADN cerrada y suave**: un anillo ovalado
  ligeramente estrechado arriba, con dos cuellos que se cruzan en la base. El
  cuello de salida se dibuja por encima del de entrada con un halo blanco para
  que el cruce/entrada sea legible. No es un simple arco.
- El puente de LacI cierra el loop por debajo de la cinta, de modo que el
  conjunto se lee como “ADN + proteína”, no como un lazo decorativo.

### Genes y elementos reguladores

- Genes como **flechas redondeadas** con gradiente, borde blanco, sombra y
  nombre: `lacA`, `lacY`, `lacZ`, `lacI`. Están en orden genómico creciente y
  apuntan a la izquierda (hebra −), con una nota de dirección de transcripción.
- Elementos reguladores como **segmentos coloreados sobre la cinta**:
  promotor `P_lac` en verde, operadores `O1/O2/O3` en violeta, `TSS` en rojo
  discontinuo. En el estado A, `P_lac` y `TSS` se ubican sobre la cinta del
  loop; en el estado B, sobre la cinta lineal, bajo la RNAP.
- `O2` se dibuja dentro de `lacZ`, en su posición relativa; `O1` y `O3` flanquean
  la región del promotor. El dibujo no está a escala: la región reguladora se
  expande para que el loop y las etiquetas sean legibles.

### Proteínas y ARN

- **LacI**: dos dímeros (dos lóbulos cada uno) unidos por un puente proteico.
  En A forma el puente O1–O3; en B aparece liberado, con alolactosa, y una
  flecha punteada indica la salida. No es un óvalo genérico.
- **RNAP**: blob ámbar grande con surco/cleft, brillo y sombra. En A lleva
  contorno rojo discontinuo, una “X” y un badge “RNAP bloqueada”. En B se
  apoya sobre el promotor, con un halo verde y la etiqueta “RNAP activa”.
- **mRNA**: hebra ondulada verde con peldaños, etiqueta `5′` y `mRNA`.
- **Transcripción**: flecha verde larga sobre el operón `lacZYA` en el estado
  B. En A no hay flecha activa; el badge y el bloqueo de RNAP lo indican.
- **Inductor**: hexágonos ámbar sobre el LacI liberado, con la etiqueta
  “inductor” y “LacI + alolactosa”.

### Lenguaje visual

- Paleta: ADN azul tinta/azul medio; genes ámbar (`lacZ`), teal (`lacY`), rosa
  (`lacA`) y violeta (`lacI`); operadores violeta; promotor verde; TSS rojo;
  LacI violeta; RNAP ámbar; mRNA verde; inductor naranja.
- Gradientes lineales en genes, badges, LacI, RNAP y mRNA; sombras suaves para
  tarjetas, genes y proteínas; bordes redondeados en todos los contenedores.
- Etiquetas con líneas guía punteadas para `O1/O2/O3`, `P_lac`, `TSS`, RNAP,
  mRNA y LacI. Nada de texto cortado: los paneles tienen margen inferior y el
  pie se dimensionó para tres líneas de notas.
- Tipografía `system-ui`/sans-serif, con jerarquía de 27 px (título), 13,5 px
  (estado), 11–12,5 px (genes), 9–10 px (etiquetas) y 8,8 px (pie).
- Accesibilidad: `<title>` y `<desc>`, `role="img"` y `aria-labelledby`.

## Qué se tomó de las referencias (solo estilo)

Las dos imágenes de `.scratch/design_refs/` se usaron **únicamente como
referencia de lenguaje visual**:

- `ref_loop.png`: ADN como trazo oscuro, genes/elementos como segmentos de
  colores, proteínas como lóbulos/coils, loop con cruce, etiquetas y flechas.
- `ref_tf.png`: ADN como cinta de doble hélice con segmentos coloreados,
  RNAP como blob ámbar, mRNA, contraste de estados “LOW/NO TRANSCRIPTION” vs
  “ACTIVE TRANSCRIPTION”, flechas y leyenda.

**No se copiaron assets, trazos, composiciones ni marcas de agua.** No se
incrustaron las referencias ni se usó el estilo exacto de Dreamstime. La figura
es un dibujo SVG original, generado por código, con paleta y composición
propias.

## Límites científicos

- **Puente proteico, no loop extrusion.** La figura muestra el tetrámero LacI
  uniendo O1 y O3. No hay cohesina, CTCF ni TAD, y “loop extrusion” solo
  aparece como negación explícita en las notas.
- **O1 verificado**: 366323–366343, PDB 1JWL.
- **O2/O3 derivados**: se obtienen de los offsets documentados O1–O2 ~401 pb y
  O1–O3 ~92 pb. No están verificados base a base; por eso llevan `*` y la nota
  “derivados de O1 + offsets documentados”.
- **Promotor/RNAP aproximado**: derivado de O1 +11; TSS ≈ 366344. Se marca
  `P_lac (aprox.)` y `TSS ≈ 366344`; no se presenta como coordenada curada.
- **La geometría no demuestra el loop.** El modelo geométrico simple da
  `no_evidence`; el loop es evidencia de literatura (Oehler et al. 1990;
  Schleif 1992). La nota del pie lo dice explícitamente.
- **Sin bending calculado ni simulación 3D.** La fase helicoidal mostrada
  (38,19 / 8,76 giros; 68,6° / 274,3°) es fase módulo 10,5 pb, no un ángulo de
  bending. La figura es un esquema estático.
- **Sin unión de NAPs.** No se dibujan NAPs ni se afirma su unión; el caso no
  los incluye.
- **Enfoque en LacI, no en todo el regulón.** La figura no modela CRP-cAMP,
  factores sigma ni la cinética de inducción. El estado B representa
  desrepresión por inductor; no afirma que sea la activación máxima del
  operón.
- **Estados conceptuales.** “Sin transcripción” representa represión fuerte,
  no un cero absoluto; no se modela la transcripción basal.
- **Escala esquemática.** Las posiciones y longitudes de los genes no están a
  escala; la región reguladora está expandida para que el loop se vea. Se
  respeta el orden relativo O2–O1–O3 y la ubicación de O2 dentro de `lacZ`.
- **Loop dibujado**: O1–O3. O1–O2 se reporta como dato alternativo (401 pb,
  38,19 giros, 68,6°) pero no se dibuja.

## Créditos y fuentes

- Coordenada O1 y contexto: `docs/INTERGENIC_MOTIF_SCAN.md` (PDB 1JWL) y
  `modules/dna_loop/case_laci.json`.
- Offsets O1–O2/O1–O3 y lectura de literatura: caso `laci_loop_case()` y
  Oehler et al. 1990; Schleif 1992.
- Referencias visuales: imágenes aportadas por el usuario en
  `.scratch/design_refs/`; solo inspiración de estilo, sin copia de assets.
- Código: solo stdlib de Python; sin dependencias nuevas, sin red, sin código
  de terceros. No hay marcas de agua ni material de Dreamstime.

---

_Última modificación: 2026-11-29._
