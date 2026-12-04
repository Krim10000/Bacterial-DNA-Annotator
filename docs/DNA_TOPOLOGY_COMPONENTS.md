# Componentes de arquitectura y topología del ADN

> **Última modificación:** 2026-11-29
> **Estado:** cinco componentes separados. `dna_topology` extendido, dos
> módulos nuevos (`dna_architectural`, `dna_loop`) y dos interfaces explícitas
> (torsión y ocupación).
> **Regla:** arquitectura ≠ supercoiling · presencia ≠ unión · loop candidato
> ≠ loop demostrado · LacI O1/O2/O3 ≠ ciclo regulatorio.
> **Restricción respetada:** no se modificaron `control_loops`,
> `sigma_general`, `tf_candidates`, `webapp`, docs existentes, créditos ni
> datos. No hay commit.

## 1. Resumen ejecutivo

El pedido mezcla cinco preguntas con datos, escalas y gold distintos. La
decisión es mantenerlas como componentes independientes, cada uno con su
propio contrato de entrada/salida, estados explícitos, límites y benchmark
declarado. No hay un score único que las sume.

| # | Componente | Implementación | Módulo | Gold |
|---|---|---|---|---|
| A | Arquitectura del ADN (secuencia) | implementado + extendido | `dna_topology` | `no_gold` |
| B | Proteínas arquitectónicas H-NS/Fis/IHF/HU/StpA | implementado (presencia/ocupación) + interfaz de unión | `dna_architectural` | `no_gold` |
| C | Supercoiling/torsión (ΔLk, topoisomerasas) | **solo interfaz** | `dna_topology.torsion` | `no_gold` |
| D | Loops físicos de ADN (O1/O2/O3, distancia, orientación, fase) | implementado (geometría) | `dna_loop` | `no_gold` |
| E | Ocupación/roadblock (RNAP, nucleoide, competencia) | **solo interfaz** | `dna_topology.occupancy` | `no_gold` |

**Veredicto:** es viable como generador de hipótesis verificables y como tabla
de contexto para otros módulos. **No** es viable hoy como medición de
supercoiling, demostración de unión de NAPs, demostración de loops ni prueba
de roadblock: faltan gold y, en varios casos, faltan datos que la secuencia no
puede sustituir.

## 2. Los cinco componentes

### 2.1 A. Arquitectura del ADN — `dna_topology`

**Pregunta:** ¿la ventana tiene rasgos de composición, fase o flexibilidad que
merezcan anotarse como contexto arquitectónico?

**Base conceptual:** los A-tracts y la periodicidad de ~10.5 pb se asocian a
curvatura intrínseca [1,2,4]; la bendability por pasos YR se inspira en
parámetros derivados de DNase I [3]. El proxy G4 se inspira en la literatura de
G-cuádruplex [17], sin predecir estructura.

**Entradas**

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Regiones | `data/regulation/<genoma>/operons.tsv` o `genes.tsv` | sí | una fila por región |
| Secuencia | FASTA/GBFF en `genes_meta.json`, `reference_genomes/`, `annotations/` o `raw/` | no | ventana aguas arriba |

**Salidas** (en `out/dna_topology/<genoma>/`)

| Archivo | Contenido |
|---|---|
| `architectural_features.tsv` | features originales: AT, GC skew, A-tracts, curvatura proxy, bendability |
| `topology_candidates.tsv` | 5 mecanismos evaluados + 5 `not_checked` por región (contrato original) |
| `architecture_components.tsv` | **nuevo**: fase de A-tracts, AA/TT, G4 proxy, repeticiones directas/invertidas |
| `component_candidates.tsv` | **nuevo**: filas de las interfaces de torsión y ocupación |
| `component_contracts.tsv` | **nuevo**: los cinco contratos en formato tabla |

**Features extendidas** (`shape.py`)

| Columna | Definición | Límite |
|---|---|---|
| `a_tract_spacing_mean`, `a_tract_spacing_cv` | separación entre centros de A-tracts | descriptivo |
| `a_tract_phase_coherence` | coherencia circular con período 10.5 pb (0–1) | no es un ángulo ni una energía |
| `a_tract_phase_bp_ext` | fase dominante módulo 10.5 pb | requiere ≥ 3 A-tracts |
| `aa_tt_step_frac` | fracción de pasos AA/TT | proxy de A-filicidad |
| `g_run_count`, `g_run_max` | carreras de G ≥ 3 | una carrera de G no es un G4 |
| `g4_motif_count`, `g4_proxy_per_kb` | motivos `G3+…G3+…G3+…G3+` | proxy, no estructura medida |
| `direct_repeat_kmer_count`, `direct_repeat_density` | k-mers repetidos | no es apareamiento |
| `inverted_repeat_pairs`, `inverted_repeat_density` | pares k-mer/reverse-complement | no es un loop ni un cruciforme demostrado |
| `repeat_density_proxy` | promedio de las dos densidades | proxy |

Estados de la tabla extendida: `candidate` si se supera al menos un umbral
descriptivo declarado (`a_tract_phase_coherence >= 0.50`,
`g4_motif_count >= 1`, `inverted_repeat_pairs >= 1`); `no_evidence` si se
evaluó y no se superó ninguno; `not_checked` si no hay secuencia o bases
válidas. Cambiar un umbral cambia el estado, no la interpretación biológica.

**Integración:** solo contexto. No crea aristas, no filtra promotores y no
convierte un candidato de TF en unión. Ver §4.

### 2.2 B. Proteínas arquitectónicas — `dna_architectural`

**Pregunta:** ¿hay presencia candidata de una NAP y, por separado, evidencia de
ocupación o de unión?

**Base conceptual:** las NAPs son proteínas de nucleoide con modos de acción
diversos y frontera difusa con reguladores clásicos [5,6]; Fis, IHF y HU
tienen arquitecturas y funciones distintas [7,8].

**Entradas**

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Regiones | `data/regulation/<genoma>/{operons,genes}.tsv` | sí | contexto por región |
| Secuencia | FASTA/GBFF | no | features de arquitectura |
| Candidatos de proteína | `out/tf_candidates/<genoma>/tf_candidates.tsv` o `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | presencia candidata |
| Ocupación | `data/regulation/<genoma>/nap_occupancy.tsv` | no | ChIP/ChIP-exo/footprint/EMSA |

**Salidas** (en `out/dna_architectural/<genoma>/`)

| Archivo | Contenido |
|---|---|
| `nap_presence.tsv` | una fila por NAP detectada; presencia, nunca unión |
| `nap_context.tsv` | una fila por región: features + `presence_status`, `occupancy_status`, `binding_status` |
| `nap_candidates.tsv` | tres mecanismos por factor: `nap_presence`, `nap_occupancy`, `nap_binding`; `operator_model=not_discrete` |
| `benchmark.json` | contrato `no_gold` y recursos de referencia parcial |
| `component_contract.json` | contrato declarativo del componente B |

**Separación de estados**

| Estado | Significado |
|---|---|
| `presence_status` | `candidate` si el factor aparece como candidato en `tf_candidates`; `no_evidence` si la tabla existe y no aparece; `not_checked` sin tabla |
| `occupancy_status` | `candidate` si hay fila medida (ChIP/ChIP-exo/footprint/EMSA); `no_evidence` si la tabla existe sin fila; `not_checked` sin tabla |
| `binding_status` | `candidate` solo para footprint/EMSA/ChIP-exo; `no_evidence` para ChIP; `not_checked` sin tabla |

**H-NS, Fis, IHF, HU y StpA no son operadores discretos.** Se declara su modo
(`nucleoid_bridging_and_silencing`, `nucleoid_remodeling`,
`site_specific_bending_not_a_simple_operator`, `nucleoid_abundant_non_specific`,
`hns_paralog`) y `operator_model=not_discrete`. No se emite un mecanismo
`nap_operator`. La presencia de una proteína no se convierte en un sitio de
unión ni en una arista de regulación.

**Límites:** ChIP es ocupación poblacional; footprint/EMSA/ChIP-exo se acercan
a unión sitio-específica, pero ninguno demuestra función in vivo. Las features
AT/curvatura/G4/repeticiones son proxies de preferencia de secuencia, no de
ocupación.

### 2.3 C. Supercoiling/torsión — interfaz en `dna_topology.torsion`

**Pregunta:** ¿existe un ΔLk/Lk medido y una actividad de topoisomerasa
declarada para esta región?

**Base conceptual:** la topología del ADN y las topoisomerasas participan en
transcripción, replicación y expresión global [9,10,11].

**Entradas opcionales**

| Tabla | Ruta | Columnas mínimas |
|---|---|---|
| Mediciones | `data/regulation/<genoma>/torsion_measurements.tsv` | `region_id, measure, value, method, source`; `bp` si `measure=linking_number` o `superhelical_density` |
| Topoisomerasas | `data/regulation/<genoma>/topoisomerases.tsv` | `region_id, gene, evidence_kind` (`gene_presence`, `activity`, `susceptibility`) |

`measure` acepta `delta_lk`, `linking_number` y `superhelical_density`.
`writhe` **no** se acepta como ΔLk.

**Salidas:** `torsion_context.tsv`, integrada también en
`component_candidates.tsv`.

**Cálculo permitido:** ΔLk = Lk − Lk0 con Lk0 = N / 10.5 pb, **solo** si hay un
Lk medido y un largo en pb. Es una transformación aritmética de una medición,
no una predicción. Si hay densidad superhelicoidal medida, ΔLk = σ · Lk0 y se
declara `delta_lk_from_measured_sigma`.

**Estados**

| Caso | Estado |
|---|---|
| Medición con método declarado | `candidate` (hay medición, no predicción) |
| Tabla presente sin fila para la región | `not_checked` |
| Tabla ausente | `not_checked` |
| Solo presencia de gen de topoisomerasa | `not_checked` (presencia ≠ actividad) |
| Actividad/susceptibilidad medida | `candidate` para `topoisomerase_context` |

**Límites:** no se estima supercoiling desde la secuencia; no se generaliza una
medición a otras regiones; no se infiere susceptibilidad por nombre de gen.

### 2.4 D. Loops físicos — `dna_loop`

**Pregunta:** ¿dos sitios tienen distancia, orientación y fase helicoidal
compatibles con un loop?

**Base conceptual:** el looping de ADN es un mecanismo regulatorio documentado
[12]; los tres operadores lac cooperan en la represión [13]. La evidencia de
contacto se obtiene con 3C [16] y la ocupación sitio-específica con
ChIP-exo/footprinting [15].

**Entradas**

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Sitios | `data/regulation/<genoma>/dna_sites.tsv` | no | coordenadas, orientación, motivo, evidencia |
| PWMs | `data/regulation/<genoma>/dna_pwms.json` | no | sitios candidatos por escaneo |
| Regiones | `data/regulation/<genoma>/{operons,genes}.tsv` | no | agrupa pares; si faltan, se sintetizan desde los sitios |
| Secuencia | FASTA/GBFF | no | necesaria solo para PWM |

`dna_sites.tsv`: `site_id, region_id, contig, start, end, strand, motif,
family, source, evidence`. Coordenadas 1-based inclusive.

`dna_pwms.json`: `{"pwms": [{"name": "...", "matrix": [...]}]}`; cada fila es
un diccionario A/C/G/T o una lista de cuatro valores. El hit PWM es
`pwm_candidate`, **no** un sitio unido. La columna `score` es log-odds en bits
frente a un fondo uniforme; no es una probabilidad ni un score calibrado.

**Salidas** (en `out/dna_loop/<genoma>/`)

| Archivo | Contenido |
|---|---|
| `loop_sites.tsv` | sitios normalizados y su estado (`candidate` si las coordenadas son válidas; `not_checked` si no) |
| `loop_geometry.tsv` | un par por fila: distancia, giros, fase, misma cara/cara opuesta, orientación, disposición y estado |
| `loop_evidence.tsv` | estado por región: `candidate` si algún par es compatible; `no_evidence` si hay pares y ninguno; `not_checked` con < 2 sitios |
| `benchmark.json` | `no_gold`, resumen de estados y nulidad de fase |
| `component_contract.json` | contrato declarativo del componente D |

**Fase helicoidal:** `turns = distancia / 10.5`; `phase_deg = 360 · frac(turns)`.
`same_face` si la distancia está a ±`phase_tolerance` pb de un giro entero;
`opposite_face` si está a ±tolerancia de un giro medio. `geometry_compatible`
es la unión de ambas. `phase_class` es `same_face`, `opposite_face` o
`intermediate`.

**Estados y afirmación**

| Caso | Estado | `claim_level` |
|---|---|---|
| Par con distancia en rango, orientación requerida y fase compatible | `candidate` | `geometry_only` |
| Distancia fuera de rango, orientación incompatible o fase intermedia | `no_evidence` | `geometry_only` |
| Contigs distintos, coordenadas o hebra faltantes | `not_checked` | `geometry_only` |

`loop_demonstrated` es siempre `no`. Un `candidate` es una hipótesis
geométrica, no un loop observado.

**LacI O1/O2/O3 es caso de estudio, no entrenamiento.** El archivo
`modules/dna_loop/case_laci.json` declara `role=case_study_not_training` y
`training=false`. O1 tiene coordenada verificada en este repositorio
(366323–366343, hebra `-`, PDB 1JWL); O2 y O3 quedan `not_located` para no
inventar coordenadas. El caso no se usa para ajustar umbrales ni para reportar
desempeño.

### 2.5 E. Ocupación/roadblock — interfaz en `dna_topology.occupancy`

**Pregunta:** ¿hay evidencia funcional de que RNAP, nucleoide o un competidor
bloquee la región?

**Base conceptual:** la cromatina bacteriana puede afectar la transcripción por
oclusión, roadblock y restricciones topológicas [18,14].

**Entrada opcional:** `data/regulation/<genoma>/occupancy.tsv` con
`region_id, factor, factor_class, evidence_kind, value, method, source`.
`factor_class` ∈ {`rnap`, `nucleoid`, `competition`}. `evidence_kind` ∈
{`chip`, `chip_exo`, `footprint`, `emsa`, `competition`,
`rnap_occlusion`}.

**Salida:** `occupancy_context.tsv`, integrada en
`component_candidates.tsv`.

| Caso | Estado |
|---|---|
| Sin tabla | `not_checked` |
| Tabla sin fila para la región | `not_checked` |
| Ocupación medida (ChIP/footprint/EMSA) sin competencia | `no_evidence` |
| Competencia u oclusión declarada | `candidate` |

**Límite:** ocupación de RNAP o nucleoide no es roadblock; solo la evidencia
funcional declarada puede ser `candidate`. No se infiere competencia desde la
secuencia.

## 3. Contrato común

Cada componente declara, en
[`modules/dna_topology/contracts.py`](../modules/dna_topology/contracts.py):

- `inputs`: nombre, ruta, obligatoriedad y uso;
- `outputs`: nombre, ruta, columnas y descripción;
- `states`: exactamente `candidate`, `no_evidence`, `not_checked`;
- `limits`: qué no se puede afirmar;
- `gold` y `gold_note`: hoy `no_gold` en los cinco;
- `integrates_with`: `control_loops`, `sigma_general`, `tf_candidates`;
- `integration_rules`: qué está permitido y qué está prohibido;
- `implementation`: `implemented`, `implemented_and_interface` o
  `interface_only`.

La tabla `component_contracts.tsv` materializa el contrato en cada ejecución de
`dna_topology`.

### 3.1 Estados

| Estado | Significado | No significa |
|---|---|---|
| `candidate` | se cumplió un criterio declarado (medición presente, presencia, geometría compatible, etc.) | probabilidad, validación, función demostrada |
| `no_evidence` | se evaluó y no se cumplió el criterio | ausencia demostrada |
| `not_checked` | faltó entrada o el mecanismo no está implementado | cero |

Reglas:

1. No se emiten `p`, `q`, `confidence`, `score` calibrado ni “probabilidad de
   supercoiling/unión/loop”.
2. Si falta la secuencia, las features son `not_checked`, no `no_evidence`.
3. Si falta la tabla de torsión/ocupación, el mecanismo es `not_checked`.
4. Cambiar un umbral cambia `candidate`/`no_evidence`, no la interpretación.
5. La tabla se audita sin el módulo: métrica + umbral + evidencia + límite.

### 3.2 Cómo se crea una interfaz

Una interfaz **no se predice**: se materializa como un archivo de entrada en la
ruta documentada. El módulo solo lo lee; no lo rellena ni lo descarga. Para
crear cabeceras vacías (sin valores inventados):

```bash
python -m modules.dna_topology.templates data <genoma>
```

El comando escribe, bajo `data/regulation/<genoma>/`:

| Archivo | Cabecera / contenido | Quién lo rellena |
|---|---|---|
| `torsion_measurements.tsv` | `region_id measure value unit bp method source citation` | medición de Lk/ΔLk/σ |
| `topoisomerases.tsv` | `region_id gene family evidence_kind value method source citation` | anotación/actividad medida |
| `occupancy.tsv` | `region_id factor factor_class evidence_kind value method source citation` | RNAP/nucleoide/competencia |
| `nap_occupancy.tsv` | igual que `occupancy.tsv` | ChIP/ChIP-exo/footprint/EMSA de NAPs |
| `dna_sites.tsv` | `site_id region_id contig start end strand motif family source evidence` | operadores/sitios con coordenadas |
| `dna_pwms.json` | `{"pwms": []}` | PWMs reales, si se quieren escanear |

Por defecto no sobrescribe archivos existentes; usar `--overwrite` solo si se
quiere reemplazar la plantilla. Una tabla con **solo cabecera** se considera
presente pero sin filas: el mecanismo correspondiente queda `not_checked` o
`no_evidence` según el caso, nunca `candidate`.

**Ejemplos sintéticos** (no son datos del proyecto; sirven para ver el formato):

```text
# torsion_measurements.tsv
region_id	measure	value	unit	bp	method	source	citation
region_demo	delta_lk	-6	dimensionless	400	gel	synthetic_demo	no_aplica
```

```text
# topoisomerases.tsv
region_id	gene	family	evidence_kind	value	method	source	citation
region_demo	gyrA	gyrase	activity	1	supercoiling_assay	synthetic_demo	no_aplica
```

```text
# occupancy.tsv
region_id	factor	factor_class	evidence_kind	value	method	source	citation
region_demo	RNAP	rnap	rnap_occlusion	1	competitor_assay	synthetic_demo	no_aplica
```

```text
# nap_occupancy.tsv
region_id	factor	factor_class	evidence_kind	value	method	source	citation
region_demo	H-NS	nucleoid	footprint	1	footprint_seq	synthetic_demo	no_aplica
```

```text
# dna_sites.tsv
site_id	region_id	contig	start	end	strand	motif	family	source	evidence
site1	region_demo	chr_demo	100	120	+	motif_demo	family_demo	synthetic_demo	curated
site2	region_demo	chr_demo	121	141	-	motif_demo	family_demo	synthetic_demo	curated
```

`dna_pwms.json` se documenta con un ejemplo completo en
[`modules/dna_loop/README.md`](../modules/dna_loop/README.md). El hit PWM es
`pwm_candidate`; no es un sitio unido.

### 3.3 De dónde salen los datos

| Fuente | Qué puede aportar | Límite |
|---|---|---|
| Ensayo de laboratorio | Lk/ΔLk, actividad de topoisomerasa, footprint, EMSA, 3C/4C | condiciones concretas; no se generaliza |
| ChIP-seq / ChIP-exo | ocupación poblacional o sitio-específica | ChIP no es unión sitio-específica; ChIP-exo se acerca más [15] |
| 3C/4C | contacto físico entre loci | no prueba función ni ocupación [16] |
| RegulonDB / DBTBS | anotación curada de operones/sitios | referencia parcial, no gold de topología/loops |
| `tf_candidates` | presencia candidata de proteínas | presencia ≠ unión |
| Curaduría manual | coordenadas, método y cita | requiere fuente explícita; no se inventa |
| Módulo/importador futuro | tabla ya validada por otro pipeline | debe declarar método, fuente y límites |

No se acepta como dato: una feature de secuencia convertida en “medición”, la
presencia de un gen convertida en actividad, un hit PWM convertido en unión, ni
un loop geométrico convertido en loop demostrado.

### 3.4 Para qué se usa o se podría usar

**Usos permitidos hoy**

1. **Contexto para `control_loops`**: añadir una columna/evidencia de contexto
   topológico o de NAP, sin crear aristas ni signos.
2. **Priorizar experimentos**: elegir qué regiones medir primero (ΔLk,
   ChIP-exo, 3C) según las features y los estados ya disponibles.
3. **Triangular hipótesis**: comparar la geometría de un par con un ensayo 3C,
   un ΔLk con topo-seq, o una presencia de NAP con ChIP-exo.
4. **Auditoría**: cada fila tiene métrica, umbral, evidencia y límite; se puede
   revisar sin ejecutar el módulo.
5. **Interfaz para importadores futuros**: un módulo que lea RegulonDB/DBTBS,
   GEO o resultados propios puede escribir estas tablas con su cita.

**Qué se podría construir después**

| Productor futuro | Escribiría | Requisito |
|---|---|---|
| Importador de topo-seq / gyrase assays | `torsion_measurements.tsv`, `topoisomerases.tsv` | método, condiciones y cita |
| Importador de ChIP-exo/footprint | `nap_occupancy.tsv`, `occupancy.tsv` | réplicas y control de fondo |
| Importador de 3C/4C | `dna_sites.tsv` + evidencia de contacto | coordenadas y ensayo |
| Curador de operadores | `dna_sites.tsv` | coordenadas verificadas y fuente |
| Benchmark con gold | tabla de verdad + métricas | gold independiente, no el propio candidato |

**Usos prohibidos**: diagnóstico, inferencia causal, filtrado de promotores de
`sigma_general`, creación de aristas en `control_loops`, reporte de F1 sin
gold, o presentar un `candidate` como medición.

### 3.5 Importadores futuros: topo-seq/gyrase, ChIP-exo/footprint y 3C/4C

**No están implementados.** El diseño es deliberadamente conservador: cada
importador lee archivos que aporta el usuario, valida build/coordenadas,
normaliza y escribe **una tabla de interfaz**. No llama a la red, no descarga
datos y no rellena huecos con estimaciones.

```text
BED/BAM/bigWig/TSV/matriz
        │
        ▼
validar build, coordenadas, controles y metadatos
        │
        ▼
mapear a region_id / site_id
        │
        ▼
escribir data/regulation/<genoma>/<tabla>.tsv
        │
        ▼
dna_topology / dna_architectural / dna_loop leen y emiten estados
```

**Metadatos mínimos comunes:** genoma y build, nombres de contig, sistema de
coordenadas (0-based/1-based), hebra, método, fuente, cita, réplica, control y
normalización. Si falta un metadato crítico, el importador debe negarse a
escribir una fila `candidate`; puede escribir `not_checked` con el motivo.

#### A. Topo-seq / perfilado de topoisomerasas / gyrase assays

| Pregunta | Qué aporta | Qué **no** aporta |
|---|---|---|
| ¿Dónde actúa o se une una topoisomerasa? | picos de corte/ocupación (topo-seq/perfilado) | actividad enzimática por sí sola |
| ¿Cuánta actividad/susceptibilidad hay? | ensayo de gyrase/relajación, susceptibilidad a inhibidores | una medición de ΔLk por región |
| ¿Cuál es el Lk/ΔLk/σ? | gel, magnetic tweezers, ensayos de torsión | localización genómica si el ensayo es global |

**Salidas que llenaría**

- `topoisomerases.tsv`: `region_id, gene, family, evidence_kind, value, method, source, citation`.
  - `evidence_kind=gene_presence` → el módulo lo deja `not_checked`.
  - `evidence_kind=activity|susceptibility` → puede ser `candidate`, con la
    limitación de que el ensayo no prueba actuación en esa región.
- `torsion_measurements.tsv`: `region_id, measure, value, unit, bp, method, source, citation`.
  - `measure=linking_number` exige `bp` para calcular ΔLk.
  - `measure=superhelical_density` exige `bp` para derivar ΔLk.
  - `measure=delta_lk` se acepta tal cual.
  - `writhe` no se acepta como ΔLk.

**Reglas**

1. Un pico de topo-seq es ocupación/corte, no actividad; no se escribe
   `activity` sin un ensayo de actividad.
2. Un ensayo de gyrase in vitro puede ser global o de plásmido: no se asigna a
   una región sin un mapeo/normalización explícitos. Si es global, la interfaz
   actual (por región) no basta; haría falta una convención de fila genómica
   que **no** está implementada.
3. La presencia de `gyrA`/`parC`/`topA` no es actividad.
4. Se exigen condiciones (temperatura, fase de crecimiento, antibiótico) y
   réplicas; sin ellas, `not_checked`.

#### B. ChIP-exo / ChIP-seq / footprint / EMSA

| Ensayo | Qué mide | Cómo se trata |
|---|---|---|
| ChIP-seq | ocupación poblacional | `occupancy_status=candidate`; `binding_status=no_evidence` |
| ChIP-exo | entrecruzamiento a resolución casi de base | `binding_status=candidate` (proximidad a unión) |
| Footprint (DNase I/in vivo) | región protegida | `binding_status=candidate` |
| EMSA | unión in vitro | `binding_status=candidate` |

**Salidas que llenaría**

- `nap_occupancy.tsv` para H-NS/Fis/IHF/HU/StpA.
- `occupancy.tsv` para RNAP, nucleoide y competencia.
- Columnas: `region_id, factor, factor_class, evidence_kind, value, method, source, citation`.
- `factor_class` ∈ {`nucleoid`, `rnap`, `competition`}.
- `evidence_kind` ∈ {`chip`, `chip_exo`, `footprint`, `emsa`, `competition`, `rnap_occlusion`}.

**Reglas**

1. ChIP no es unión sitio-específica; ChIP-exo/footprint/EMSA se acercan más,
   pero no demuestran función.
2. Un pico de ChIP de H-NS/Fis/IHF/HU/StpA no se convierte en un operador
   discreto; esas proteínas pueden tener modos de acción extendidos.
3. Un pico de RNAP o nucleoide no es roadblock. Solo
   `competition`/`rnap_occlusion` declarados pueden ser `candidate` para
   `roadblock_occupancy`.
4. Se exigen anticuerpo, cepa, entrecruzamiento, input/mock, peak caller,
   réplicas/IDR y build. Un pico que solapa dos regiones se marca como ambiguo;
   no se duplica silenciosamente.
5. Si el pico no cae en la ventana regulatoria, no se asigna a la región.

#### C. 3C / 4C / 5C / Hi-C

| Ensayo | Qué mide | Alcance |
|---|---|---|
| 3C | frecuencia de contacto entre dos loci | par a par |
| 4C | contactos desde un viewpoint | uno contra todos |
| 5C/Hi-C | muchos contactos | matriz |

**Salida propuesta (futura):** `loop_contacts.tsv`

```text
contact_id  region_id  site_a  site_b  method  interaction_freq  normalized_freq
restriction_enzyme  bait  replicate  source  citation
```

- `method` ∈ {`3C`, `4C`, `5C`, `Hi-C`}.
- `site_a`/`site_b` deben existir en `dna_sites.tsv`; si no, el importador
  escribe `not_checked` y no inventa coordenadas.
- En 4C, `site_a` es el viewpoint y `site_b` el resto; no se generan pares
  inexistentes.
- `interaction_freq` no es una probabilidad; `normalized_freq` debe declarar la
  normalización (distancia, fragmento, profundidad).

**Cómo se combinaría con `dna_loop`**

1. `dna_loop` calcula geometría (`loop_geometry.tsv`).
2. El importador de 3C/4C escribe `loop_contacts.tsv`.
3. Una tabla de unión (futura) compara `site_a`/`site_b` y añade una columna
   `contact_evidence`.
4. El estado sigue siendo `candidate`; `claim_level` puede pasar de
   `geometry_only` a `geometry_plus_contact`, pero **no** a “loop demostrado”
   sin un estado/gold nuevo. No se añaden estados nuevos en esta iteración.

**Reglas**

1. Contacto físico ≠ función regulatoria; 3C no mide represión.
2. La frecuencia depende de distancia, enzima de restricción, entrecruzamiento,
   profundidad y normalización; sin réplicas y controles no se usa.
3. 4C no permite inferir todos los pares; 5C/Hi-C requieren matrices
   normalizadas.
4. Un contacto ausente no demuestra ausencia de loop; solo no apoya la
   hipótesis.

#### D. Cómo se implementaría sin romper lo existente

| Decisión | Propuesta |
|---|---|
| Alcance | `scope="species"` para importadores por genoma; `reference_species` si usan un panel externo |
| Modos | `modes=("species",)`; nunca `catalog` para datos de la especie activa |
| Entrada | archivos del usuario bajo `data/imports/<genoma>/...`; sin red |
| Salida | solo tablas de interfaz en `data/regulation/<genoma>/`; no escribe `out/` de análisis |
| Fallo | metadato faltante → `not_checked` con motivo; build inválido → error |
| Tests | BED/TSV/matriz sintética; sin datos reales; control de coordenadas y de estados |
| Integración | `dna_topology`, `dna_architectural` y `dna_loop` no cambian; solo leen las tablas |

Un importador no debe “arreglar” un estado `not_checked` convirtiéndolo en
`no_evidence` ni en `candidate` sin dato. Tampoco debe presentar un pico, un
contacto o una actividad in vitro como medición de la región in vivo.

## 4. Integración con módulos existentes

No se modificó código de `control_loops`, `sigma_general` ni `tf_candidates`.
Las interfaces son contratos de tabla y vocabulario.

| Módulo | Puede leer | Puede hacer | No puede hacer |
|---|---|---|---|
| `control_loops` | `topology_candidates.tsv`, `nap_context.tsv`, `loop_geometry.tsv` como contexto | añadir una columna/evidencia de contexto | crear una arista TF→operón o un signo a partir de una feature, presencia o geometría |
| `sigma_general` | `architectural_features.tsv`, `architecture_components.tsv` | compartir `operon_id` y ventana | filtrar promotores, reescribir PWM o convertir un proxy en fuerza de promotor |
| `tf_candidates` | `nap_presence.tsv` | reconocer `component=architectural` y factores NAP | tratar presencia como unión o como operador discreto |

**Clave de unión:** `genome` + `region_id` (o `operon_id` en el fallback). Las
coordenadas son 1-based inclusive. La ventana se trunca en los bordes del
contig; no se envuelve el genoma circular.

## 5. Datos necesarios y qué sería gold

| Componente | Dato mínimo actual | Lo que faltaría para un gold |
|---|---|---|
| A. Arquitectura | FASTA + regiones | mediciones de curvatura/bend (p. ej. ligation assays) por región |
| B. NAPs | `tf_candidates` (presencia) y `nap_occupancy` (opcional) | ChIP-exo/footprint cuantitativos por región y factor, con réplicas |
| C. Torsión | `torsion_measurements` (opcional) | Lk/ΔLk medidos por región o genoma, con método y condiciones |
| D. Loops | sitios + distancia + orientación | ensayo de looping (3C/4C, DNA-ligation) y ocupación de los operadores |
| E. Roadblock | `occupancy` (opcional) | competencia/oclusión medida y efecto transcripcional |

Sin esos datos, el resultado correcto es `not_checked`. No se crea un gold
sintético y se presenta como real.

## 6. Benchmarks

### 6.1 Estado actual: `no_gold`

No hay gold de supercoiling, ΔLk, unión de NAPs, loops ni roadblock para estas
regiones. Los cinco componentes declaran `no_gold`. El módulo **no** inventa
F1, accuracy, precision, recall ni AUC.

### 6.2 Referencia parcial: K-12/DBTBS

`RegulonDB (K-12)` y `DBTBS (B. subtilis)` se declaran como **referencia
parcial** de anotación, no como gold. No se descargan en los tests y no se usan
para puntuar. Cualquier comparación con ellas sería descriptiva, con la fuente
y el sesgo explícitos.

### 6.3 Controles negativos

| Control | Uso | Qué no demuestra |
|---|---|---|
| Secuencias *shuffled* | misma composición, orden destruido | que la feature sea específica de regulación |
| Regiones codificantes | control de composición/estructura no regulatoria | que la feature no aparezca en CDS |
| Nulidad de fase uniforme | comparar compatibilidad observada con distancias uniformes | significancia estadística |

Los reportes descriptivos viven en `modules/dna_architectural/benchmark.py` y
`modules/dna_loop/benchmark.py`. No incluyen claves `f1`, `accuracy`,
`precision`, `recall` ni `auc`.

### 6.4 Serie sintética

Los tests usan secuencias y tablas generadas en `tmp_path`; no leen `data/` ni
usan red. Verifican contrato, estados, aritmética de ΔLk, separación
presencia/ocupación/unión, fase helicoidal, PWM, geometría y ausencia de
probabilidades. No son un benchmark biológico.

## 7. Informe: implementado vs interfaz

### 7.1 Implementado

| Archivo | Qué hace |
|---|---|
| [`modules/dna_topology/shape.py`](../modules/dna_topology/shape.py) | features extendidas de secuencia (proxies declarados) |
| [`modules/dna_topology/contracts.py`](../modules/dna_topology/contracts.py) | los cinco contratos y la tabla de candidatos de interfaz |
| [`modules/dna_topology/torsion.py`](../modules/dna_topology/torsion.py) | lectura de mediciones, ΔLk aritmético y contexto de topoisomerasas |
| [`modules/dna_topology/occupancy.py`](../modules/dna_topology/occupancy.py) | lectura de ocupación y separación ocupación/roadblock |
| [`modules/dna_topology/templates.py`](../modules/dna_topology/templates.py) | plantillas de cabeceras para crear las tablas de interfaz |
| [`modules/dna_architectural/module.py`](../modules/dna_architectural/module.py) | ejecución, tablas y estados de NAPs |
| [`modules/dna_architectural/nap.py`](../modules/dna_architectural/nap.py) | alias, presencia, ocupación y binding |
| [`modules/dna_architectural/benchmark.py`](../modules/dna_architectural/benchmark.py) | `no_gold`, shuffled y CDS |
| [`modules/dna_loop/geometry.py`](../modules/dna_loop/geometry.py) | sitios, PWM, fase, orientación y geometría de pares |
| [`modules/dna_loop/module.py`](../modules/dna_loop/module.py) | ejecución, tablas y estados de loops |
| [`modules/dna_loop/case.py`](../modules/dna_loop/case.py) | caso LacI como estudio, no entrenamiento |
| [`modules/dna_loop/benchmark.py`](../modules/dna_loop/benchmark.py) | `no_gold` y nulidad de fase |
| [`modules/dna_topology/view2d.py`](../modules/dna_topology/view2d.py) | prototipo de visor 2D por capas (SVG/HTML) |
| [`modules/dna_topology/view_eval.py`](../modules/dna_topology/view_eval.py) | evaluación contract-level, FP/FN sintéticos y comparación de herramientas |

`dna_topology.run_fn` se extendió de forma aditiva: sigue escribiendo
`architectural_features.tsv` y `topology_candidates.tsv` con el mismo contrato,
y añade tablas nuevas. Los tests originales de `tests/test_dna_topology.py`
siguen pasando. El `README.md` original de `dna_topology` se conserva sin
cambios; este documento describe la extensión y los módulos nuevos.

### 7.2 Queda como interfaz

| Componente | Qué falta |
|---|---|
| Torsión | datos medidos de Lk/ΔLk y actividad de topoisomerasas; hoy solo se leen tablas opcionales |
| Ocupación/roadblock | datos de competencia/oclusión; hoy solo se leen tablas opcionales |
| Unión de NAPs | ocupación sitio-específica; hoy `binding_status` es `not_checked` sin tabla |
| Loops | evidencia de looping y ocupación de operadores; hoy solo geometría |
| Benchmark | gold real; hoy `no_gold` con controles descriptivos |

Ninguna interfaz “completa” la salida con una estimación cuando falta el dato.

## 8. Qué no se puede afirmar

- **No** se puede afirmar supercoiling, ΔLk o torsión local a partir de
  features de secuencia.
- **No** se puede afirmar actividad o susceptibilidad de topoisomerasas por la
  presencia de un gen.
- **No** se puede afirmar que H-NS/Fis/IHF/HU/StpA se unan a una región; la
  presencia candidata no es unión.
- **No** se puede tratar a esas proteínas como operadores discretos.
- **No** se puede afirmar un loop O1/O2/O3, ni su distancia, fase u orientación
  funcional, solo porque la geometría sea compatible.
- **No** se puede afirmar represión por roadblock por una ocupación de RNAP o
  del nucleoide.
- **No** se puede afirmar que `candidate` sea una probabilidad, un score
  calibrado o una validación experimental.
- **No** se puede usar LacI como set de entrenamiento ni reportar F1 con él.

## 9. Herramientas y bases de datos, y créditos

### 9.1 Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python estándar** (`csv`, `json`, `math`, `random`, `pathlib`, `re`, `dataclasses`) | TSV, JSON, aritmética y lectura local | PSF-2.0 | [Python](https://www.python.org/) |
| **RegulonDB / DBTBS** | **no usados** para puntuar; solo referencia parcial declarada | — | No aplica |
| **MEME / FIMO / TREEMM** | **no usados**; no se invocan | — | No aplica |
| **Biopython** | **no usado**; los parsers son propios | — | No aplica |
| **PDB 1JWL** | referencia de la coordenada O1 del caso LacI; no se descarga | — | Ver `CREDITOS.md` |

No se incorpora una base de datos nueva ni se redistribuyen secuencias.
Créditos completos y reglas de atribución:
[`CREDITOS.md`](../CREDITOS.md).

## 10. Tests

| Archivo | Cobertura |
|---|---|
| [`tests/test_dna_topology.py`](../tests/test_dna_topology.py) | contrato original; sigue pasando sin cambios |
| [`tests/test_dna_components_contract.py`](../tests/test_dna_components_contract.py) | cinco contratos, estados, integración, sin probabilidades |
| [`tests/test_dna_topology_extension.py`](../tests/test_dna_topology_extension.py) | features extendidas, ΔLk aritmético, torsión, ocupación, tablas nuevas |
| [`tests/test_dna_architectural.py`](../tests/test_dna_architectural.py) | presencia/ocupación/unión, no operadores, benchmarks, sin secuencia |
| [`tests/test_dna_loop.py`](../tests/test_dna_loop.py) | fase, orientación, PWM, geometría, caso LacI, benchmarks |

Todos los tests nuevos son sintéticos, sin red y sin datos reales. No se
modificó `tests/test_dna_topology.py`.

## 11. Referencias conceptuales

**Procedencia.** Estas referencias provienen del plan previo
[`docs/DNA_TOPOLOGY_PLAN.md`](DNA_TOPOLOGY_PLAN.md). En esta revisión se
verificaron las citas principales en PubMed/DOI y se añadieron las de métodos
(ChIP-exo, 3C), G4 y roadblock. No es una revisión sistemática ni un
metaanálisis: sirven para justificar el vocabulario y los límites, **no** para
calibrar scores ni para afirmar que estas regiones concretas tengan esas
propiedades.

| # | Referencia | Enlace |
|---|---|---|
| [1] | Koo HS, Wu HM, Crothers DM. DNA bending at adenine-thymine tracts. *Nature*. 1986;320:501–506. | [doi](https://doi.org/10.1038/320501a0) |
| [2] | Crothers DM, Haran TE, Nadeau JG. Intrinsically bent DNA. *J Biol Chem*. 1990;265:7093–7096. | — |
| [3] | Brukner I, Sánchez R, Suck D, Pongor S. Sequence-dependent bending propensity of DNA as revealed by DNase I: parameters for trinucleotides. *EMBO J*. 1995;14:1812–1818. | [doi](https://doi.org/10.1002/j.1460-2075.1995.tb07169.x) |
| [4] | Rhodes D, Klug A. Helical periodicity of DNA determined by enzyme digestion. *Nature*. 1980;286:573–578. | [doi](https://doi.org/10.1038/286573a0) |
| [5] | Dorman CJ. H-NS: a universal regulator for a dynamic genome. *Nat Rev Microbiol*. 2004;2:391–400. | [doi](https://doi.org/10.1038/nrmicro883) |
| [6] | Dillon SC, Dorman CJ. Bacterial nucleoid-associated proteins, nucleoid structure and gene expression. *Nat Rev Microbiol*. 2010;8:185–195. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/20140026/) |
| [7] | Finkel SE, Johnson RC. The Fis protein: it's not just for DNA inversion anymore. *Mol Microbiol*. 1992;6:3257–3265. | [doi](https://doi.org/10.1111/j.1365-2958.1992.tb02193.x) |
| [8] | Rice PA. Making DNA do a U-turn: IHF and related proteins. *Curr Opin Struct Biol*. 1997;7:86–93. | [doi](https://doi.org/10.1016/S0959-440X(97)80011-5) |
| [9] | Wang JC. Cellular roles of DNA topoisomerases: a molecular perspective. *Nat Rev Mol Cell Biol*. 2002;3:430–440. | [doi](https://doi.org/10.1038/nrm831) |
| [10] | Liu LF, Wang JC. Supercoiling of the DNA template during transcription. *PNAS*. 1987;84:7024–7027. | [doi](https://doi.org/10.1073/pnas.84.20.7024) |
| [11] | Hatfield GW, Benham CJ. DNA topology-mediated control of global gene expression in *Escherichia coli*. *Annu Rev Genet*. 2002;36:175–203. | [doi](https://doi.org/10.1146/annurev.genet.36.032902.111815) |
| [12] | Schleif R. DNA looping. *Annu Rev Biochem*. 1992;61:199–223. | [doi](https://doi.org/10.1146/annurev.bi.61.070192.001215) |
| [13] | Oehler S, Eismann ER, Krämer H, Müller-Hill B. The three operators of the *lac* operon cooperate in repression. *EMBO J*. 1990;9:973–979. | [doi](https://doi.org/10.1002/j.1460-2075.1990.tb08199.x) |
| [14] | Browning DF, Busby SJW. Local and global regulation of transcription initiation in bacteria. *Nat Rev Microbiol*. 2016;14:638–650. | [doi](https://doi.org/10.1038/nrmicro.2016.103) |
| [15] | Rhee HS, Pugh BF. Comprehensive genome-wide protein-DNA interactions detected at single-nucleotide resolution. *Cell*. 2011;147:1408–1419. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/22153082/) |
| [16] | Dekker J, Rippe K, Dekker M, Kleckner N. Capturing chromosome conformation. *Science*. 2002;295:1306–1311. | [doi](https://doi.org/10.1126/science.1067799) |
| [17] | Bochman ML, Paeschke K, Zakian VA. DNA secondary structures: stability and function of G-quadruplex structures. *Nat Rev Genet*. 2012;13:770–780. | [doi](https://doi.org/10.1038/nrg3296) |
| [18] | Hustmyer CM, Landick R. Bacterial chromatin proteins, transcription, and DNA topology: inseparable partners in the control of gene expression. *Mol Microbiol*. 2024;122:81–112. | [PubMed](https://pubmed.ncbi.nlm.nih.gov/38847475/) |

### 11.1 Trazabilidad afirmación → referencia

| Afirmación | Referencias |
|---|---|
| A-tracts, curvatura intrínseca y periodicidad de ~10.5 pb | [1,2,4] |
| Bendability por pasos YR/DNase I | [3] |
| NAPs de nucleoide y modos de acción no discretos | [5,6,7,8] |
| Topoisomerasas, supercoiling y topología | [9,10,11] |
| Looping de ADN y cooperación de O1/O2/O3 | [12,13] |
| ChIP-exo y 3C como métodos de evidencia | [15,16] |
| G-cuádruplex (proxy, no estructura medida) | [17] |
| Oclusión, roadblock y cromatina bacteriana | [18,14] |

Esta tabla conecta vocabulario con literatura general. No demuestra que una
región concreta tenga curvatura, unión, torsión o un loop; para eso faltan los
datos y el gold descritos en §5.

## 12. Visualización y cruce de efectos (diseño, no implementado)

**Sí es posible un solo visor para cruzar efectos**, pero debe ser un visor
**2D por coordenadas**, no un 3D físico. La razón es simple: los datos actuales
son por región/ventana (features, ocupación, ΔLk medido, geometría de pares),
no coordenadas 3D de la hélice. Un 3D físico solo podría mostrar un caso
aislado y con un modelo aparte.

### 12.1 Un eje, varias pistas

| Pista | Fuente | Dibujo | Qué afirma |
|---|---|---|---|
| Arquitectura | `architecture_components.tsv` | banda/heatmap por región | proxy de secuencia |
| Candidatos topológicos | `topology_candidates.tsv` | marcas por mecanismo | `candidate`/`no_evidence`/`not_checked` |
| NAPs: presencia | `nap_context.tsv` | banda por factor | presencia, no unión |
| NAPs: ocupación | `nap_candidates.tsv` | banda por método | ocupación medida |
| Torsión | `torsion_context.tsv` | marca solo si hay medición | ΔLk/Lk medido |
| Roadblock | `occupancy_context.tsv` | banda | evidencia funcional |
| Loops | `loop_geometry.tsv` | arco entre dos sitios | geometría, no loop demostrado |
| Sigma/genes | `browser.py` | pistas existentes | contexto |

Claves de unión: `genome`, `contig`, `region_id` y `site_id`. Un elemento sin
`region_id` no se inventa: se muestra como “sin región” o no se dibuja.

### 12.2 Casos múltiples

- Selector de una o varias regiones/operones.
- Para un caso: ventana lineal + arcos de loop + pistas.
- Para varios casos: *small multiples* (una fila por caso) o matriz
  región × mecanismo; no superponer todo en un solo dibujo.
- Leyenda de estados siempre visible; `not_checked` no se pinta como cero.
- Sin score compuesto: cruzar efectos es **co-localización visual**, no sumar
  proxies en un número.

### 12.3 Qué NO debe hacer el visor

- No dibujar un loop como “demostrado”; si acaso, `claim_level=geometry_only`.
- No pintar presencia de NAP como unión.
- No convertir una feature en ΔLk ni en torsión.
- No ocultar `not_checked`.
- No usar un 3D físico para cruzar efectos de varias regiones: no hay
  coordenadas 3D y sería una falsa precisión.

### 12.4 Implementación recomendada

1. **Ahora**: extender el navegador 2D existente con una capa de topología que
   lea los TSV; no reescribir el navegador.
2. **Si se necesita un genoma browser completo**: incrustar JBrowse 2 o IGV en
   lugar de seguir creciendo el SVG propio.
3. **Para figuras circulares**: Circos, CGView, DNAPlotter o pyCirclize.
4. **Para un 3D esquemático de un solo loop**: `py3Dmol`/NGL con una hélice
   paramétrica; etiquetar “esquema, no simulación”.
5. **Para 3D físico**: oxDNA/cgDNA/3SPN2 + NGL/ChimeraX; módulo aparte.

## 13. Herramientas existentes: reutilizar vs. reimplementar

| Necesidad | Herramientas existentes | Lo que hay en este repo | Decisión |
|---|---|---|---|
| Navegador genómico 2D | JBrowse 2, IGV, UCSC, Apollo | `browser.py` + `genome_track` | reutilizar/extender; no reescribir |
| Vista circular | Circos, CGView, DNAPlotter, pyCirclize | `circular_svg` | usar una herramienta para figuras |
| Visor 3D molecular | NGL, Mol*, 3Dmol.js, ChimeraX, PyMOL | `py3Dmol`/`stmol` | reutilizar |
| Forma/bendability del ADN | DNAshapeR, GBshape, Curves+, 3DNA, DSSR, bend.it | proxies `curvature_proxy`, `bendability_proxy` | mantener proxies etiquetados; importar herramienta si se necesita precisión |
| G4 / no-B / repeticiones | G4Hunter, pqsfinder, non-B DB, REPuter, MEME | regex/conteos proxy | usar herramienta si el claim importa |
| Picos ChIP/ChIP-exo/footprint | Bowtie2, samtools, MACS2, HOMER, deepTools, IDR, bedtools | solo contrato de tabla | no reimplementar alineamiento/peak calling |
| Torsión/topoisomerasas | topo-seq, gyrase/relaxation assays, torsión magnética | aritmética ΔLk y contrato | no reimplementar la medición |
| 3C/4C/Hi-C | HiC-Pro, cooler, Juicer, Mustache, HiCCUPS, Fit-Hi-C | solo geometría de fase | no reimplementar el análisis de contactos |
| Mecánica del ADN | oxDNA, cgDNA, 3SPN2 | ninguno | integrar como módulo aparte |
| Redes/grafos | Cytoscape, vis.js, Graphviz | `lib/vis-9.1.2` | reutilizar |

### 13.1 Qué es propio y qué no

**Propio y justificado**

- el contrato de cinco componentes, estados y límites;
- la separación presencia/ocupación/unión de NAPs;
- la aritmética ΔLk = Lk − Lk0 solo con Lk medido;
- la geometría de distancia/orientación/fase de pares;
- la tabla de evidencia/umbral/límite por fila.

**No propio: no reimplementar**

- alineamiento, peak calling, IDR, normalización de ChIP/Hi-C;
- medición de Lk/ΔLk o actividad de topoisomerasas;
- renderizado 3D, motores de genome browser, simulación mecánica;
- parámetros de forma del ADN ya calibrados por DNAshapeR/Curves+/3DNA/DSSR.

### 13.2 Regla de decisión

Si el cálculo es **trivial, auditable y declarado como proxy**, se implementa y
se documenta su límite. Si el cálculo es **una medición, un algoritmo
calibrado o un renderizador**, se envuelve la herramienta existente, se
registra versión/parámetros y se escribe la misma tabla de interfaz. Reinventar
sin gold no mejora la evidencia: solo añade mantenimiento y falsa precisión.

**Prototipo y evaluación:** el ejemplo 2D y la comparación de herramientas están
en [`docs/DNA_VISUALIZATION_EVALUATION.md`](DNA_VISUALIZATION_EVALUATION.md) y
[`docs/examples/dna_topology_view/`](examples/dna_topology_view/).

