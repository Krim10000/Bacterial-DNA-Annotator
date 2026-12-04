# Evaluación del visor 2D y de las herramientas

> **Última modificación:** 2026-11-29
> **Estado:** prototipo de visualización 2D + evaluación `contract-level`.
> **No es un benchmark biológico.** No hay gold de loops, torsión, unión de
> NAPs ni roadblock. Los TP/FP/TN/FN se calculan sobre casos sintéticos
> etiquetados y sobre el caso documentado LacI O1 (un solo sitio localizado).

## 1. Qué se construyó

| Archivo | Contenido |
|---|---|
| [`modules/dna_topology/view2d.py`](../modules/dna_topology/view2d.py) | generador SVG/HTML 2D por capas; CLI `--demo` y `--from-modules` |
| [`modules/dna_topology/view_eval.py`](../modules/dna_topology/view_eval.py) | evaluación de geometría, presencia de NAPs, interfaces sin gold y claims del visor |
| [`docs/examples/dna_topology_view/index.html`](examples/dna_topology_view/index.html) | ejemplo con tres casos: sintético, LacI de un sitio y LacI con loop documentado |
| [`docs/examples/dna_topology_view/demo_case.svg`](examples/dna_topology_view/demo_case.svg) | caso sintético renderizado |
| [`docs/examples/dna_topology_view/cases.json`](examples/dna_topology_view/cases.json) | datos del ejemplo |
| [`docs/examples/dna_topology_view/laci_states.svg`](examples/dna_topology_view/laci_states.svg) | tres estados: unión, loop y liberación |
| [`docs/examples/dna_topology_view/loop_geometry_scale.svg`](examples/dna_topology_view/loop_geometry_scale.svg) | geometría a escala: distancia, giros y fase de O1–O2 vs O1–O3 |
| [`docs/examples/dna_topology_view/loop_fold_lacO1_lacO2.svg`](examples/dna_topology_view/loop_fold_lacO1_lacO2.svg) | sub-ventana que pliega O1–O2 |
| [`docs/examples/dna_topology_view/loop_fold_lacO1_lacO3.svg`](examples/dna_topology_view/loop_fold_lacO1_lacO3.svg) | sub-ventana que pliega O1–O3 |
| [`tests/test_dna_view2d.py`](../tests/test_dna_view2d.py) | pruebas del visor y de la evaluación |

El visor es **2D por capas**: eje de coordenadas, genes, arquitectura, NAPs,
torsión, ocupación/roadblock y arcos de loops. No es un modelo físico de
bending/twisting; los arcos representan distancia genómica, no una trayectoria
3D.

## 2. Casos evaluados

### 2.1 Geometría de pares (sintético etiquetado)

10 casos controlados. Las distancias de 10.5/21/26.5 pb usan el período
helicoidal documentado de ~10.5 pb ([Rhodes & Klug, 1980](https://doi.org/10.1038/286573a0)).
No son casos biológicos: son pruebas del contrato.

| Caso | Esperado | Obtenido | Resultado |
|---|---|---|---|
| 21 pb = 2 giros; misma cara | `candidate` | `candidate` | TP |
| 10.5 pb = 1 giro; misma cara | `candidate` | `candidate` | TP |
| 26.5 pb ≈ 2.5 giros; cara opuesta | `candidate` | `candidate` | TP |
| Distancia en el mínimo (20 pb) | `candidate` | `candidate` | TP |
| Fase intermedia | `no_evidence` | `no_evidence` | TN |
| Distancia fuera de rango | `no_evidence` | `no_evidence` | TN |
| Orientación requerida no cumplida | `no_evidence` | `no_evidence` | TN |
| Contigs distintos | `not_checked` | `not_checked` | TN |
| Hebra desconocida | `not_checked` | `not_checked` | TN |
| Coordenadas inválidas | `not_checked` | `not_checked` | TN |

**Resultado:** TP=4, FP=0, TN=6, FN=0; accuracy/precisión/recall de contrato =
1.0.

**Baselines comparativos:**

| Estrategia | TP | FP | TN | FN | Precisión | Recall |
|---|---:|---:|---:|---:|---:|---:|
| Propia | 4 | 0 | 6 | 0 | 1.0 | 1.0 |
| “Siempre candidate” | 4 | 6 | 0 | 0 | 0.40 | 1.0 |
| “Siempre not_checked” | 0 | 0 | 6 | 4 | — | 0.0 |

Esto muestra el valor de los estados: “siempre candidate” evita FN pero produce
6 FP; “siempre not_checked” evita FP pero produce 4 FN. La herramienta propia
acierta el contrato en este set, **pero el set fue diseñado para probar las
reglas**, no para estimar precisión biológica.

### 2.2 Presencia de NAPs (sintético)

8 filas: 5 NAPs esperadas (H-NS, Fis, IHF, HU, StpA) y 3 no-NAPs (LexA, RpoS,
RecA).

- TP=5, FP=0, TN=3, FN=0.
- Sin tabla de ocupación, `binding_status=not_checked`.
- **Límite:** evalúa alias/gen de presencia, no unión. No se convierte
  presencia en binding.

### 2.3 Interfaces sin gold

| Componente | Filas | Falsos candidatos | Estado |
|---|---:|---:|---|
| Torsión | 2 | 0 | `no_gold` |
| Roadblock | 1 | 0 | `no_gold` |

Sin mediciones, ambos quedan `not_checked`. No hay FP/FN biológico que
calcular.

### 2.4 Caso documentado LacI

- O1: coordenada verificada (366323–366343, hebra `-`, PDB 1JWL).
- O2/O3: `not_located`; no se inventan coordenadas.
- No hay par **verificado base a base** con coordenadas O2/O3 en este
  repositorio, así que **no se calcula FP/FN de looping biológico**.
  El caso derivado de §2.4.1 se usa solo para visualización y se marca como
  `derived`.
- El visor muestra O1 y deja O2/O3 como `not_checked`; no dibuja un loop.

### 2.4.1 LacI O1–O2/O1–O3 (loop documentado, derivado)

Además del caso de un solo sitio, el ejemplo incluye un caso de loop
documentado:

- O1: 366323–366343, coordenada verificada (PDB 1JWL).
- O2: derivado de O1 con el desplazamiento documentado O1–O2 ≈ 401 pb.
- O3: derivado de O1 con el desplazamiento documentado O1–O3 ≈ 92 pb.
- O2/O3 quedan marcados `derived_from_documented_offsets`; **no** se
  verificaron base a base.
- Los loops se marcan `literature_documented`: la evidencia es literatura, no
  geometría.

Con el modelo geométrico simple (período 10.5 pb, tolerancia 1.5 pb), ambos
loops dan `no_evidence` (fase intermedia). Eso **no refuta** el loop: solo dice
que el modelo de fase no es suficiente para demostrarlo. El visor los pinta en
azul y los etiqueta “literatura”.

La sub-ventana de plegado (`loop_fold_*.svg`) muestra el segmento entre los
sitios plegado en un loop e incluye:

- caja de **promotor/RNAP** (aproximada, derivada de O1 +11; TSS ~366344);
- **TSS** y flecha de transcripción;
- **LacI** como represor unido a O1/O2/O3;
- bloqueo esquemático a RNAP;
- genes lacZ/lacI cuando caen en la ventana.

La distancia horizontal es genómica; la escala vertical es arbitraria, no se
calcula la longitud física del loop y no hay simulación 3D. El promotor es
aproximado y no se verificó base a base.

Referencias: Oehler et al. 1990 ([doi](https://doi.org/10.1002/j.1460-2075.1990.tb08199.x));
Schleif 1992 ([doi](https://doi.org/10.1146/annurev.bi.61.070192.001215)).

### 2.4.2 Esquema de estados de LacI

`laci_states.svg` muestra tres estados en el estilo de un diagrama de
mecanismo:

1. **LacI se une a O1**: RNAP en el promotor, transcripción activa.
2. **Puente O1–O3**: LacI une dos operadores, se forma el loop, RNAP queda
   bloqueado.
3. **Inductor**: el inductor se une a LacI, el loop se libera y la
   transcripción vuelve.

Incluye ADN, operadores O1/O2/O3, promotor, RNAP, TSS, LacI, inductor y
leyenda. Está inspirado en el **estilo** de los diagramas de loop extrusion,
pero el mecanismo es distinto: LacI hace un **puente proteico**, no una
extrusión por cohesina/CTCF. No se copió la figura de referencia ni se
incluyeron TAD, cohesina o CTCF.

Límite: es un esquema conceptual; no simula cinética, concentraciones ni 3D.

### 2.4.3 Geometría a escala: distancia, giros y fase

`loop_geometry_scale.svg` compara O1–O2 (401 pb) y O1–O3 (92 pb) con la **misma
escala horizontal**:

- la longitud lineal de cada segmento es proporcional a su distancia;
- el círculo idealizado tiene **circunferencia = distancia**;
- se marca un giro cada 10.5 pb;
- se indican giros totales (38.19 y 8.76) y fase helicoidal (68.6° y 274.3°);
- el dial de fase muestra el ángulo;
- el loop de 92 pb se ve ~4.36× más pequeño que el de 401 pb, porque así es.

**Lo que respeta:** distancia lineal, tamaño relativo del loop, número de giros
y ángulo de fase.

**Lo que no calcula:** distribución local de ángulos de bending, energía de
deformación, forma 3D real, cinética o afinidad. El círculo es una
**idealización geométrica** con 360° de bending total; un loop real requiere un
modelo mecánico (oxDNA/cgDNA/3SPN2) o datos 3D.

### 2.5 Claims del visor

Comprobaciones automáticas sobre el SVG:

- contiene `candidate`, `no_evidence`, `not_checked`;
- dice “no es bending/twisting físico” y “no una trayectoria 3D”;
- dice “Presencia ≠ unión”;
- dice “Loop candidato ≠ loop demostrado”;
- usa `geometry_only`;
- incluye créditos.

Todas pasan. No sustituye una revisión visual.

### 2.6 Vista circular y torsión esquemática

El ejemplo incluye dos vistas adicionales:

| Vista | Qué es | Qué no es |
|---|---|---|
| `demo_case_circular.svg` | mapa circular del contig: posición angular = coordenada genómica; arco de región, NAPs, torsión, ocupación y cuerdas de loops | no es un cromosoma físico doblado ni una simulación 3D |
| `demo_case_twist.svg` | ilustración de un loop superenrollado (plectonema) | no es una simulación de bending/twisting ni una trayectoria calculada |
| `scale_ladder.svg` | escala logarítmica: loop 21 pb, región 200 pb, cromosoma 4,641,652 pb | no es una escala lineal; no se puede ver todo al mismo tamaño |
| `loop_fold_lacO1_lacO2.svg` | sub-ventana que pliega el segmento O1–O2 (~401 pb) | no es una simulación 3D; la escala vertical es arbitraria |
| `loop_fold_lacO1_lacO3.svg` | sub-ventana que pliega el segmento O1–O3 (~92 pb) | igual |

La vista circular sirve para **visión general**: dónde está la región, qué
estados la rodean y qué pares de sitios se podrían cruzar. El plectonema sirve
para explicar el concepto de torsión, no para medirla. La escalera logarítmica
recuerda que un loop de decenas de pb y un cromosoma de Mb no caben a la misma
escala lineal: para verlos juntos hace falta **multi-escala**, no un solo zoom.

Para un cromosoma realmente doblado/torcido haría falta:

1. datos de contacto (3C/Hi-C) y un modelo 3D (p. ej. Pastis/TADbit/3D-DNA);
2. o un modelo mecánico (oxDNA/cgDNA/3SPN2);
3. visualización con NGL/Mol*/PyMOL/ChimeraX.

Nada de eso está implementado aquí. El SVG no debe presentarse como una
reconstrucción 3D.

## 3. Evaluación de herramientas

**Alcance de la comparación:** no se ejecutaron JBrowse 2, IGV, Circos, NGL ni
Mol* en este entorno. La comparación es de **capacidades y contrato**, no de
rendimiento ni de calidad de figura. Si se integra una herramienta, se debe
medir con su propio benchmark y registrar versión/licencia.

### 3.1 Matriz de capacidades del visor 2D

| Capacidad | Prototipo propio | `webapp/browser.py` | JBrowse 2 / IGV | Circos / pyCirclize |
|---|---|---|---|---|
| Eje lineal | sí | sí | sí | no (circular) |
| Vista circular | sí (esquemática) | sí | plugin | sí |
| Elementos clicables | no (estático) | sí | sí | limitado |
| Pistas múltiples | sí (fijas) | sí | sí | sí |
| Estados de topología | sí | no | vía track custom | vía track custom |
| Arcos de loops | sí | no | plugin | sí (links) |
| BAM/bigWig | no | parcial | sí | no |
| 3D | no | no | no | no |
| Dependencias | ninguna | Streamlit | JS/build | Perl/R/Python |
| Decisión | prototipo | combinar | browser completo | figuras |

El prototipo propio es deliberadamente mínimo: no compite con un genome browser;
aporta la capa de estados y límites que los visores genéricos no conocen.

### 3.2 Comparación de herramientas

| Herramienta | Categoría | Fortalezas | Límites | Decisión |
|---|---|---|---|---|
| Visor 2D propio | overlay de estados | lee el contrato, muestra estados/límites, sin dependencias | no es genome browser; sin pan/zoom/BAM | **mantener como prototipo** |
| `webapp/browser.py` | navegador 2D | integrado en Streamlit; lineal + circular; clics | no lee topología; pistas fijas | **combinar**: añadir capa |
| JBrowse 2 / IGV | genome browser | BAM/BED/bigWig, zoom, plugins | integración JS/build; arcos personalizados requieren plugin | usar si se necesita browser completo |
| Circos / pyCirclize / CGView | vista circular | figuras publication-ready | estático; no reemplaza interacción | usar para figuras |
| py3Dmol / NGL / Mol* | 3D molecular | hélices/proteínas, PDB/mmCIF | requiere coordenadas 3D; no cruza efectos 2D | usar para 3D; no ahora |
| DNAshapeR / Curves+ / 3DNA / DSSR | forma del ADN | parámetros calibrados | dependencia externa; otra definición | usar si se necesita precisión; mantener proxies etiquetados |
| MACS2 / HOMER / deepTools / IDR | picos ChIP | peak calling estándar | requiere BAM/controles/metadatos | usar como importador; no reimplementar |
| HiC-Pro / cooler / Juicer / Mustache | contactos 3C/Hi-C | procesamiento y callers | datos/normalización complejos | usar como importador; aquí solo geometría |
| oxDNA / cgDNA / 3SPN2 | mecánica del ADN | bending/twisting/supercoiling simulados | otro alcance, cómputo, validación | módulo aparte; no reimplementar |

## 4. Decisión

- **Propio:** mantener el contrato (estados, evidencia, límites) y el prototipo
  2D. Es pequeño, auditable y codifica cosas que un visor genérico no conoce.
- **Existente:** usar JBrowse 2/IGV para browser completo; Circos/pyCirclize
  para figuras circulares; py3Dmol/NGL/Mol* para 3D; DNAshapeR/Curves+ para
  forma calibrada; MACS2/HOMER/deepTools/IDR para picos; HiC-Pro/cooler/
  Juicer/Mustache para contactos; oxDNA/cgDNA/3SPN2 para mecánica.
- **Combinar:** navegador 2D existente + capa de topología propia; herramientas
  externas como productores de tablas, no como reemplazos.
- **Vista circular:** el prototipo propio sirve para el mapa genómico y los
  estados; para una figura circular publication-ready usar Circos/pyCirclize.
- **Loop documentado:** se pinta como evidencia de literatura, separado del
  estado geométrico. No se fuerza `candidate` para que la geometría coincida
  con la literatura.
- **Cromosoma doblado/torcido:** no se implementa; requiere Hi-C/modelo 3D o
  mecánica, y se visualiza con NGL/Mol*/ChimeraX.
- **No reemplazar** JBrowse/IGV, Circos, NGL/Mol*, MACS2/HOMER, HiC-Pro ni
  oxDNA con código propio.

## 5. Créditos

- Prototipo inspirado en el navegador 2D del proyecto
  [`webapp/browser.py`](../webapp/browser.py), **sin copiar su código**.
- LacI O1: [`docs/INTERGENIC_MOTIF_SCAN.md`](INTERGENIC_MOTIF_SCAN.md) y PDB
  1JWL; O2/O3 no se inventan.
- **Sin código de terceros** en este prototipo. Herramientas evaluadas:
  JBrowse 2, IGV, Circos, pyCirclize, py3Dmol/stmol, NGL, Mol*, DNAshapeR,
  Curves+/3DNA/DSSR, MACS2/HOMER/deepTools/IDR, HiC-Pro/cooler/Juicer/Mustache,
  oxDNA/cgDNA/3SPN2.
- Si en el futuro se integra una herramienta, se debe registrar versión,
  licencia, parámetros y cita en `CREDITOS.md` y en la documentación del
  importador.

## 6. Reproducir

```bash
python -m modules.dna_topology.view2d --demo docs/examples/dna_topology_view
python -m modules.dna_topology.view_eval
python -m pytest tests/test_dna_view2d.py -q
```

El primer comando regenera el ejemplo. El segundo imprime el JSON de
evaluación. El tercero ejecuta las pruebas sintéticas.

## 7. Protocolo para una evaluación biológica futura

La evaluación actual es de contrato. Para calcular FP/FN biológicos haría falta
un gold independiente:

| Componente | Set positivo | Set negativo | Métrica |
|---|---|---|---|
| Loops | pares con contacto 3C/4C y coordenadas verificadas | pares distancia/composición comparables sin contacto; shuffled; regiones codificantes | TP/FP/TN/FN, precisión, recall |
| NAPs | ChIP-exo/footprint con réplicas y control | regiones sin pico, matched por composición | TP/FP/TN/FN por factor |
| Torsión | Lk/ΔLk medido con método y condiciones | regiones sin medición (no son negativos) | no aplica hasta tener gold |
| Roadblock | competencia/oclusión medida | regiones sin evidencia funcional | no aplica hasta tener gold |
| Arquitectura | medición de curvatura/bend | ventanas shuffled/CDS | solo descriptivo hasta tener gold |

Reglas:

1. El gold no puede salir del mismo candidato ni de la misma feature.
2. Los negativos deben estar pareados por distancia/composición; si no, la
   precisión es artificial.
3. No se reporta F1 sin gold; con gold, se reporta junto con el set y el
   protocolo.
4. Cualquier herramienta externa usada como productor debe registrar versión,
   parámetros, licencia y cita.

## 8. Límites

- **No** es un benchmark biológico: el set sintético prueba el contrato, no la
  biología.
- **No** hay gold de loops, torsión, unión de NAPs ni roadblock.
- **No** se puede inferir bending/twisting físico del SVG; los arcos son
  distancia genómica.
- **No** se puede concluir que O2/O3 formen un loop: sus coordenadas no están
  localizadas.
- **No** se debe presentar `accuracy_contract=1.0` como accuracy biológica.
