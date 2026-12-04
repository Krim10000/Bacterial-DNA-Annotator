# Plan: `dna_topology` — arquitectura, torsión, loops y ocupación

> **Última modificación:** 2026-11-29
> **Estado:** plan + módulo mínimo ejecutable `v0.1.0` (solo capa de secuencia).
> **Archivos:** [`modules/dna_topology/module.py`](../modules/dna_topology/module.py),
> [`modules/dna_topology/README.md`](../modules/dna_topology/README.md) y
> [`tests/test_dna_topology.py`](../tests/test_dna_topology.py).
> **Regla:** no se finge medir supercoiling; no se modifican módulos, webapp,
> docs, créditos ni datos existentes.

## 1. Resumen y veredicto

El pedido mezcla cinco problemas con datos, escalas y gold distintos. No son un
solo algoritmo y no deben compartir un score único:

1. **arquitectura del ADN** (secuencia): A-tracts, AT-richness, curvatura
   intrínseca, bendability y GC skew;
2. **proteínas arquitectónicas** (ocupación): H-NS, Fis, IHF, HU y StpA;
3. **supercoiling/torsión** (topología global): ΔLk, topoisomerasas y
   susceptibilidad;
4. **loops de ADN** (geometría): O1/O2/O3, distancia, orientación y fase;
5. **represión por ocupación/roadblock** (competencia): ARN polimerasa,
   nucleoide y promotores.

La decisión de partición es: **cinco componentes independientes** con contratos
propios, y una **pipeline opcional** que solo compone las capas que tengan
entrada. La `v0.1.0` implementa la capa 1 con features de secuencia verificables.
Las capas 2–5 se declaran como interfaces y quedan `not_checked`; no se
aproximan con heurísticas disfrazadas de medición.

**Veredicto:** es viable como generador de hipótesis de arquitectura y como
tabla de contexto para otros módulos. **No** es viable hoy como predictor de
supercoiling, unión de proteínas arquitectónicas, formación de loops o
represión por roadblock: faltan gold y, en varios casos, faltan datos de
ocupación que no se pueden sustituir por la secuencia.

## 2. Principio de separación

| Capa | Pregunta | Dato mínimo | ¿Se puede medir con secuencia? |
|---|---|---|---|
| 1. Arquitectura | ¿La ventana tiene rasgos de curvatura/flexibilidad/composición? | FASTA + regiones | **Parcial**: proxies declarados |
| 2. Proteínas arquitectónicas | ¿H-NS/Fis/IHF/HU/StpA ocupan esta región? | ChIP-seq, footprinting, mutantes | **No** |
| 3. Supercoiling | ¿Cuál es el ΔLk local/global y quién lo cambia? | topoisomerasas, gyrase assays, gold | **No** |
| 4. Loops | ¿O1/O2/O3 forman un loop, con qué distancia/fase? | operadores, geometría, ensayos | **No** solo con una ventana |
| 5. Ocupación/roadblock | ¿La RNAP/nucleoide impide la transcripción? | RNAP, nucleoide, competencia | **No** |

Una feature de la capa 1 puede ser **entrada** de las capas 2–5, pero no es
evidencia de ellas. Esa es la regla que evita el salto “AT-rich ⇒ supercoiling”.

## 3. Componentes independientes vs pipeline

### 3.1 Componentes

| Componente | Implementación | Entrada | Salida | Estado |
|---|---|---|---|---|
| A. `region_windows` | `extract_regions`, `_cut_window` | `operons.tsv` o `genes.tsv`; FASTA/GBFF | ventanas en orientación de transcripción | implementado |
| B. `sequence_architecture` | `sequence_features` | ventana | A-tracts, AT, GC skew, curvatura proxy, bendability | implementado |
| C. `architectural_protein_context` | interfaz, no implementada | `tf_candidates.tsv` con `component=architectural`; ocupación externa | presencia/contexto, nunca unión | `not_checked` |
| D. `supercoiling_context` | interfaz, no implementada | ΔLk medido, topoisomerasas, expresión | susceptibilidad solo con gold | `not_checked` |
| E. `dna_loop` | contrato futuro, no implementado | features + operadores O1/O2/O3 | geometría de loop | `not_checked` |
| F. `roadblock_occupancy` | interfaz, no implementada | RNAP/nucleoide/competencia | ocupación y competencia | `not_checked` |

Cada componente puede correr solo. C y F pueden consumir B; D puede consumir B
como contexto, pero **no** como medición de ΔLk; E consume B y un catálogo de
operadores.

### 3.2 Pipeline mínima (lo que existe)

```text
genoma + regulation/<genoma>/{operons,genes}.tsv
        │
        ▼
A. region_windows ──► B. sequence_architecture
        │                       │
        └──────────┬────────────┘
                   ▼
        architectural_features.tsv
        topology_candidates.tsv
                   │
                   ├─ C/F/D: not_checked (sin datos de ocupación/gold)
                   └─ E:    not_checked (interfaz dna_loop futura)
```

La pipeline **no** encadena las capas 2–5 para “completar” la salida. Un
`not_checked` es un resultado válido y visible.

## 4. Interfaces con módulos existentes

No se modifica ningún módulo. Las interfaces son contratos de tabla y de
vocabulario; hoy solo la capa B está implementada.

### 4.1 `regulation` (productor de regiones)

- **Consume:** `regulation/<genoma>/operons.tsv` y, si falta, `genes.tsv`.
- **Clave de unión:** `operon_id` (o `gene_id` en el fallback).
- **Supuesto:** un operón es una hipótesis de transcripción ya construida por
  `regulation`; `dna_topology` no la revalida.
- **Límite:** las coordenadas son 1-based inclusive; la ventana se trunca en
  los bordes del contig y no envuelve genomas circulares.

### 4.2 `sigma_general`

- **Interfaz propuesta:** compartir `operon_id` y la ventana regulatoria; una
  futura columna `topology_context` puede anotar el promotor.
- **Regla:** `sigma_general` no debe filtrar promotores por estas features ni
  convertirlas en PWM, sigma o fuerza de promotor.
- **Estado:** no hay integración de código en `v0.1.0`; solo coincidencia de
  claves y ventanas.

### 4.3 `control_loops`

- **Interfaz propuesta:** `control_loops` puede leer
  `topology_candidates.tsv` como **contexto opcional** de un operón y añadir una
  columna/evidencia `topology_context`, sin cambiar sus aristas, signos,
  condiciones ni estados.
- **Prohibido:** crear una arista TF→operón o un signo `+/-` a partir de una
  feature de arquitectura. La ausencia de contexto no es evidencia negativa.
- **Estado:** `control_loops` no consume hoy esta tabla; no se modificó su
  código, sus salidas ni sus créditos.

### 4.4 `tf_candidates`

- **Interfaz propuesta:** leer `tf_candidates/<genoma>/tf_candidates.tsv` y
  reconocer `component=architectural` (H-NS/Fis/IHF/HU/StpA).
- **Regla:** la presencia de una proteína arquitectónica candidata **no** es
  unión. La salida de `dna_topology` debe seguir `not_checked` para
  `architectural_protein_binding` hasta tener ocupación.
- **Límite:** no se detectan operadores discretos de estas proteínas; su modo
  de acción es nucleoide/oligómero/competencia, no un sitio único.

### 4.5 `dna_loop` (futuro)

- **Contrato propuesto:** `dna_loop` consume `architectural_features.tsv`,
  `topology_candidates.tsv` y un catálogo curado de operadores
  (`O1`, `O2`, `O3` con coordenadas y orientación).
- **Salida propuesta:** `loop_geometry.tsv` con distancia entre operadores,
  orientación relativa, fase helicoidal y estado `candidate`/`no_evidence`/
  `not_checked`.
- **Regla:** un loop no se deduce de una ventana AT-rich. LacI es un **caso de
  estudio** para validar la interfaz, no un set de entrenamiento.
- **Estado:** no implementado; todas las filas `dna_loop` quedan
  `not_checked`.

## 5. Esquema de datos

### 5.1 `architectural_features.tsv`

Una fila por región. Columnas principales:

```text
genome region_id region_kind region_label source contig start end strand
window_bp window_start window_end window_len valid_bp status reason
gc_frac at_frac gc_skew a_tract_count a_tract_bp a_tract_max a_tract_frac
curvature_proxy a_tract_phase_bp bendability_proxy yr_steps total_steps at_rich
```

Definiciones:

- **A-tract:** corrida homopolimérica A o T de longitud `>= min_a_tract`.
  No todo AT-rich es A-tract.
- **AT-richness:** `(A+T)/bases válidas`; umbral `min_at`.
- **curvature_proxy:** coherencia circular (`0–1`) de los centros de A-tracts
  con período 10.5 pb; requiere `>= 3` A-tracts. No es un ángulo ni una
  energía.
- **bendability_proxy:** fracción de pasos YR (`CA`, `CG`, `TA`, `TG`); proxy
  grueso, no una escala medida.
- **GC skew:** `(G-C)/(G+C)` con signo; no es torsión.

### 5.2 `topology_candidates.tsv`

Una fila por región y mecanismo:

```text
genome region_id case mechanism status metric_value metric_kind threshold evidence limits
```

- `case` separa los cinco problemas: `dna_architecture`,
  `architectural_proteins`, `supercoiling`, `dna_loops` y `roadblock`.
- Mecanismos evaluados: `at_richness`, `a_tract`, `intrinsic_curvature`,
  `bendability`, `gc_skew`.
- Mecanismos no implementados: `architectural_protein_binding`,
  `supercoiling_delta_lk`, `topoisomerase_context`, `dna_loop`,
  `roadblock_occupancy`.
- `metric_value` es la métrica cruda (fracción, conteo, coherencia, skew), no
  una probabilidad. `threshold` deja explícito el corte.

## 6. Estados y ausencia de probabilidades

| Estado | Cuándo | Qué significa |
|---|---|---|
| `candidate` | la feature superó el umbral declarado | hipótesis de arquitectura; no medición |
| `no_evidence` | se evaluó y no superó el umbral | no es “ausencia demostrada” |
| `not_checked` | faltó entrada o el mecanismo no está implementado | no es un cero |

Reglas:

1. No se emiten `p`, `q`, `confidence` ni “probabilidad de supercoiling”.
2. Si falta la secuencia, las features de secuencia son `not_checked`, no
   `no_evidence`.
3. Si falta ocupación/ΔLk/operadores, el mecanismo es `not_checked`.
4. Cambiar un umbral cambia `candidate`/`no_evidence`, no la interpretación.
5. La tabla debe poder auditarse sin el módulo: métrica + umbral + evidencia.

## 7. Benchmarks

### 7.1 Estado actual: `no_gold`

No hay gold de supercoiling, ΔLk, curvatura o unión de proteínas
arquitectónicas para estas regiones. El módulo **no** crea ese gold ni usa un
proxy como si lo fuera.

- **Serie sintética:** cinco regiones con A-tracts, GC skew, hebra `-`,
  ventana sin señales y ausencia de secuencia. Verifica contrato, estados,
  orientación y robustez; no es benchmark biológico.
- **Métricas:** `regions`, `features`, `candidate`, `no_evidence`,
  `not_checked`, `sequence_available`; determinismo del TSV.
- **No se reporta accuracy.**

### 7.2 `partial` (futuro, no ejecutado)

Solo cuando exista una anotación curada y **parcial** que no sea gold de
topología:

| Evaluación `partial` | Qué mediría | Qué no mediría |
|---|---|---|
| Cobertura de regiones | regiones con ventana y secuencia | topología |
| Sensibilidad a `window` | cambio de features al variar 100/200/400 pb | mecanismo |
| Contra anotaciones de promotores | solapamiento descriptivo con TSS/promotores curados | supercoiling |
| Caso LacI O1/O2/O3 | distancia/orientación observadas como caso de estudio | entrenamiento o predicción |

Criterio de aceptación `partial`: los TSV son reproducibles, los estados son
correctos, y cualquier comparación se publica como descriptiva, con el sesgo y
la fuente explícitos.

## 8. Qué NO se puede afirmar

- **No** se puede afirmar que una región tenga supercoiling, ΔLk o torsión
  local a partir de estas features.
- **No** se puede afirmar actividad o susceptibilidad de topoisomerasas.
- **No** se puede afirmar que H-NS/Fis/IHF/HU/StpA se unan a la región; ni
  siquiera que un candidato de `tf_candidates` esté ocupando el promotor.
- **No** se puede afirmar que exista un loop O1/O2/O3, ni su distancia, fase u
  orientación, sin operadores y geometría.
- **No** se puede afirmar represión por roadblock, competencia con RNAP o
  efecto del nucleoide.
- **No** se puede afirmar que `candidate` sea una probabilidad, un score
  calibrado o una validación experimental.
- **No** se puede usar LacI como set de entrenamiento: es un caso de estudio
  para la interfaz `dna_loop`.

## 9. Hoja de ruta

| Fase | Alcance | Estado |
|---|---|---|
| 0 | Features de secuencia + estados + TSV | **hecho** (`v0.1.0`) |
| 1 | Tests sintéticos, contrato de documentación | **hecho** |
| 2 | `partial`: cobertura y sensibilidad a `window` | pendiente |
| 3 | Contexto de proteínas arquitectónicas desde `tf_candidates` (presencia, no unión) | pendiente |
| 4 | Contexto de topoisomerasas y ΔLk **solo con datos medidos** | pendiente, requiere gold |
| 5 | `dna_loop` con O1/O2/O3, distancia, orientación y fase | pendiente, interfaz definida |
| 6 | Roadblock/competencia con RNAP/nucleoide | pendiente, requiere datos |

## 10. Decisiones de partición

1. **Un módulo, cinco mecanismos separados por tabla**, no cinco scores
   sumados. Un score compuesto ocultaría que cuatro capas no se midieron.
2. **La capa 1 no se presenta como topología.** Los nombres `curvature_proxy`
   y `bendability_proxy` incluyen “proxy” a propósito.
3. **Los mecanismos sin datos se emiten como `not_checked` por región.** Así la
   ausencia es visible y no se convierte en un cero.
4. **La interfaz con `control_loops` es de contexto, no de aristas.** No se
   inventan signos ni condiciones.
5. **La interfaz con `sigma_general` es de ventana/clave, no de filtro.** No se
   reescribe un promotor.
6. **La interfaz con `tf_candidates` es de presencia, no de unión.** No se
   detectan operadores discretos de proteínas arquitectónicas.
7. **`dna_loop` es un módulo futuro.** No se implementan loops LacI completos
   dentro de `dna_topology`.
8. **Sin gold no hay accuracy.** El benchmark actual es `no_gold`; `partial`
   queda definido pero no ejecutado.

## 11. Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python estándar** (`csv`, `math`, `pathlib`, `gzip`, `json`) | TSV, FASTA/GBFF, aritmética local | PSF-2.0 | [Python](https://www.python.org/) |
| **RegulonDB / DBTBS** | **no usados** en este cálculo; no se descargan | — | No aplica |
| **MEME / FIMO / TREEMM** | **no usados**; no se invocan | — | No aplica |
| **Biopython** | **no usado**; el parser FASTA/GBFF es propio | — | No aplica |

No se acredita una herramienta que el módulo no usa. Créditos completos:
[`CREDITOS.md`](../CREDITOS.md).

## 12. Referencias conceptuales

- Koo HS, Wu HM, Crothers DM. DNA bending at adenine-thymine tracts.
  *Nature*. 1986;320:501–506.
- Crothers DM, Haran TE, Nadeau JG. Intrinsically bent DNA.
  *J Biol Chem*. 1990;265:7093–7096.
- Brukner I, et al. Sequence-dependent bending propensity of DNA as revealed
  by DNase I. *EMBO J*. 1995;14:1812–1818.
- Dorman CJ. H-NS: a universal regulator for a dynamic genome.
  *Nat Rev Microbiol*. 2004;2:391–400.
- Dillon SC, Dorman CJ. Bacterial nucleoid-associated proteins, nucleoid
  structure and gene expression. *Nat Rev Microbiol*. 2010;8:185–195.
- Wang JC. Cellular roles of DNA topoisomerases: a molecular perspective.
  *Nat Rev Mol Cell Biol*. 2002;3:430–440.
- Liu LF, Wang JC. Supercoiling of the DNA template during transcription.
  *PNAS*. 1987;84:7024–7027.
- Hatfield GW, Benham CJ. DNA topology-mediated control of global gene
  expression in *Escherichia coli*. *Annu Rev Genet*. 2002;36:175–203.
- Schleif R. DNA looping. *Annu Rev Biochem*. 1992;61:199–223.
- Oehler S, Eismann ER, Krämer H, Müller-Hill B. The three operators of the
  *lac* operon cooperate in repression. *EMBO J*. 1990;9:973–979.
- Browning DF, Busby SJW. Local and global regulation of transcription
  initiation in bacteria. *Nat Rev Microbiol*. 2016;14:638–650.
