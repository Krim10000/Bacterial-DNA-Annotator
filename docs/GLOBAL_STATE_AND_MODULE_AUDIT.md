# Estado global y auditoría de módulos

> **Última modificación:** 2026-12-01
> **Propósito:** explicar qué existe, qué encaja con el esquema actual y qué se
> implementará después.
> **No es un roadmap comercial.** Es una auditoría del repositorio.

## 1. Idea del proyecto

```text
ADN de una especie
→ genes, proteínas, operones, promotores
→ funciones y ligandos desde bases de datos
→ red regulatoria y metabólica
→ circuitos candidatos
→ hipótesis fuertes
```

No se exige cierre para publicar un resultado.

Resultados válidos:

```text
strong_suspicion
role_suspected
candidate
incomplete
regulator_missing
```

## 2. Qué existe hoy

### Núcleo

```text
GenomeIR
  ir_nodes.tsv
  ir_edges.tsv
  ir_circuits.tsv
```

K-12:

```text
9.959 nodos
15.608 aristas
140 circuitos
2 strong_suspicion
```

B. subtilis:

```text
6.653 nodos
4.492 aristas
65 circuitos
0 strong_suspicion
```

### Casos documentados

`control_loops` y `case_template_transfer`.

K-12:

```text
LacI → lac   strong_suspicion
TrpR → trp   strong_suspicion
```

Transferencia de plantillas:

```text
K-12:       12/49 instancias, 2 template_complete
B. subtilis: 7/49 instancias, 3 template_complete
```

### Candidatos teóricos por operón

`operon_regulator_candidates`.

K-12:

```text
997 operones con metabolitos
7.096 filas de metabolitos
514 filas teóricas
485 known_ligand_match
 29 theoretical_dbd
```

B. subtilis:

```text
520 operones con metabolitos
4.016 filas de metabolitos
147 filas teóricas
104 known_ligand_match
 43 theoretical_dbd
```

### Set de pruebas

```text
49 lazos documentados
27 esperados cerrados
22 abiertos
```

GenomeIR:

```text
10/27 con circuito
3 filas strong_suspicion
2 TFs únicos: LacI, TrpR
```

No es F1 ni cierre.

## 3. Esquema nuevo

```text
GenomeIR
 ├── nodos
 ├── aristas
 └── circuitos

case_template_transfer
 ├── instancia casos documentados
 └── template_complete/template_partial

operon_regulator_candidates
 ├── espacio de metabolitos por operón
 └── TF/ligando conocido o teórico
```

Los módulos deben alimentar ese IR.

No deben crear tablas paralelas con el mismo contenido.

## 4. Clasificación de módulos

### A. Núcleo del esquema: usar ya

```text
genome_ir
case_template_transfer
control_loops
regulatory_cycles
regulatory_network
regulon
tf_candidates
regulation
annotation
metabolic_edges
transport_inference
functional_prior
effector_consensus
condition_edges
operon_regulator_candidates
genome_ir
closure_audit
```

También como herramientas de apoyo:

```text
tools/regulation/loop_hypothesis_catalog.py
tools/regulation/compare_hypotheses_to_benchmark.py
tools/regulation/transfer_tf_annotation.py
```

### B. Productores de evidencia compatibles

Alimentan el IR sin definir el esquema:

```text
sigma_general
prodoric_pwms
de_novo_tfbs
motif_tf_assignment
sigma_pwm_learning
sign_normalization
ptm_evidence
dna_loop
dna_loop_abinitio
dna_binding_proteins
dna_interface_dictionary
dna_interface_mapping
effector_curated
effector_orthology
effector_context
effector_regprecise
effector_uniprot
tf_ligand_evidence
holo_ligand_evidence
pocket_catalog
pocket_metals
pocket_allostery
effector_structure
metal_regulatory_elements
ligand_pathway_match
gene_symbols
go_bp
go_mf_cc
go_orthology
labels
ncrna_go
complexes
```

### C. Refactorizar o consolidar

| Módulo | Problema | Acción |
|---|---|---|
| `soft_evidence_consensus` | solapa con `evidence_vector_consensus` | absorber o retirar |
| `sigma` | referencia antigua frente a `sigma_general` | dejar como baseline |
| `protein_class` | solapa con `dna_binding_proteins`/`catalog_protein_classifier` | consolidar |
| `pockets` | solapa con `pocket_catalog`/`pocket_pipeline` | elegir productor |
| `pocket_evidence` | capa antigua | revisar antes de usar |
| `substrate_search`/`substrate_scan` | fuera del esquema de lazos | congelar |
| `targets`/`target_map` | fuera del esquema de lazos | congelar |
| `next_analysis` | recomendador, no evidencia | congelar |
| `catalog_protein_classifier` | benchmark con fuga de etiqueta | no usar como prueba |
| `dna_topology`/`dna_supercoiling`/`dna_architectural` | física del ADN, no control | usar luego como evidencia |
| `dna_loop_discovery` | módulo roto sin `module.py` | retirar o reparar |
| `mobile`/`mobile_typing` | movilidad, no circuito | congelar |
| `taxonomy`/`taxonomy_assign`/`protein_cost` | soporte | congelar |

### D. Para autopoiesis o completitud metabólica

No borrar; se usarán después:

```text
metabolism
gap_evidence
gap_target
gap_context
membrane
transport_edges
curated_pathways
targets
protein_cost
```

### E. Rotos o fuera de alcance

```text
broken:dna_loop_discovery
dna_loop_discovery
next_analysis
```

No deben bloquear el IR.

## 5. Qué se implementará después

### 5.1 Refactoring a GenomeIR

**Estado: implementado (2026-12-01).** Ver
[`GENOME_IR_REFACTOR.md`](GENOME_IR_REFACTOR.md) y
[`REFACTOR_2026-12.md`](REFACTOR_2026-12.md).

```text
todos los módulos núcleo leen/escriben GenomeIR
eliminar tablas paralelas
GUI y benchmarks leen ir_circuits.tsv
```

Criterio:

```text
K-12 y B. subtilis reproducen los mismos circuitos
```

Resultado: K-12 mantiene **140 circuitos y 2 strong_suspicion**; B. subtilis
mantiene **65 circuitos y 0 strong_suspicion**. `ir_circuits.edges` ya no está
vacía (204/205 circuitos con aristas resueltas; `control:fur_regulon` queda
vacío porque su fuente publica dianas sueltas y no se inventan aristas), y la
GUI de ciclos regulatorios y el comparador de hipótesis leen el IR con reserva
a las tablas legacy. El IR crece en nodos/aristas (+1 073 aristas de
`control_loops` y +142/+196 de `regulatory_cycles` en K-12/B. subtilis) porque
ahora incluye las aristas que los circuitos necesitaban para ser
referenciables; no cambia ningún circuito, estado ni conclusión.

### 5.2 Auditoría de completitud metabólica

**Estado: implementado (2026-12-02).** Módulo
[`metabolic_completeness_audit`](../modules/metabolic_completeness_audit/README.md),
ficha [`METABOLIC_COMPLETENESS.md`](METABOLIC_COMPLETENESS.md), productor de
canales [`precompute_channel_evidence.py`](../tools/metabolism/precompute_channel_evidence.py)
y benchmark [`benchmark_candidate_recovery.py`](../tools/metabolism/benchmark_candidate_recovery.py).

Módulo:

```text
metabolic_completeness_audit
```

No fuerza rutas completas.

Clasifica:

```text
missing_enzyme
missing_transport
environment_supplied
auxotrophy
unknown_annotation
```

Salida:

```text
species
pathway
step
gene
reaction
status
missing
evidence
```

Resultado: K-12 5 361 pasos, 49 `candidate` / 2 951 `weak_candidate`; B. subtilis
127 / 2 873 (48 componentes de autopoiesis por genoma). La evidencia de canales
vive en `out/channel_evidence/` (productor aparte, no versionada).

### 5.3 Auditoría de autopoiesis

**Estado: implementado (2026-12-02).** Módulo
[`autopoiesis_audit`](../modules/autopoiesis_audit/README.md), ficha
[`AUTOPOIESIS_AUDIT.md`](AUTOPOIESIS_AUDIT.md). Resultado K-12: 20
`self_maintaining`/19 `partial`/3 `requires_environment`/6 `unknown`; B. subtilis:
19/21/0/8 (48 componentes por genoma). Sin score único y sin declarar
autopoiesis global sin medio.

Módulo:

```text
autopoiesis_audit
```

No un monolito.

Subsistemas:

```text
metabolismo de precursores
energía/redox
membrana/transporte
información
regulación/homeostasis
reparación/replicación
```

Estados:

```text
self_maintaining
partial
requires_environment
unknown
```

### 5.4 Transferencia de plantillas

Completar:

```text
template_orthologs.tsv
identity
synteny
```

Para que `case_template_transfer` no dependa del nombre.

### 5.5 Escalado

Solo después:

```text
10 especies piloto
→ 400+
```

Con métricas:

```text
strong_suspicion por especie
template_complete
cierres documentados
casos sin transferencia
```

## 6. Orden

```text
1. congelar módulos nuevos
2. refactor a GenomeIR                         (hecho: 2026-12-01)
3. metabolic_completeness_audit                (hecho: 2026-12-02)
4. autopoiesis_audit                           (hecho: 2026-12-02)
5. template_orthologs
6. piloto
7. 400+
```

## 7. Qué no se hará

```text
no llamar cierre a strong_suspicion
no forzar todas las rutas completas
no declarar autopoiesis sin medio
no usar catalog_protein_classifier como gold
no escalar sin K-12/B. subtilis reproducibles
no añadir módulos como métrica de avance
```

## 8. Respuesta corta

Lo que tenemos:

```text
GenomeIR
control_loops
case_template_transfer
operon_regulator_candidates
evidencia estructural y metabólica
```

Lo que falta:

```text
ortología de plantillas
escalado a 10/400
benchmark con gold y medios reales
```

Y el límite honesto:

```text
ADN + bases locales permiten hipótesis fuertes,
no cierres masivos.
```
