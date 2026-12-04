# Auditoría de pipelines y estrategia de integración

> **Última modificación:** 2026-11-30
> **Estado:** auditoría; no cambia código.

## 1. Hallazgo principal

Los módulos se descubren solos, pero el **grafo de ejecución** sigue siendo manual:

```text
modules/graph.py          FASTA_POLICY hardcodeada
modules/artifacts.py      specs/producers manuales
benchmarks/registry.tsv   fila manual
CREDITOS.md               fila manual
modules/README.md         fila manual
docs/*                    conteos manuales
tests                     expectativas de 25/39/57...
```

Cada módulo nuevo obliga a editar varios archivos. Eso ya causó fallos:

```text
test_graph: dependencia/orden
test_docs: fecha/créditos
conteos inconsistentes
```

## 2. Duplicación actual

```text
regulatory_network   construye nodos/aristas
regulatory_cycles    vuelve a construirlo internamente
```

Es el mayor riesgo de divergencia. Debe quedar:

```text
productores → regulatory_network → regulatory_cycles
```

## 3. Estrategia propuesta

### A. DAG derivado de `produces`/`consumes`

No editar `FASTA_POLICY` por módulo. El planificador debe:

```text
artefacto requerido
→ buscar productor por produces
→ resolver dependencias
→ orden topológico
→ ejecutar/cachear
```

### B. Pipeline por artefactos, no por IDs

Un manifiesto:

```yaml
pipeline: control_loops
genome: ecoli_k12
requires:
  - regulatory_network
  - regulatory_cycles
  - tf_ligand_evidence
```

El planner resuelve productores. No se edita una lista de módulos.

### C. Registro generado

Un script `tools/modules/registry.py` debe generar/validar:

```text
artifacts
FASTA_POLICY
benchmark stubs
README index
counts
```

La curaduría de benchmark/creditos se revisa, no se inventa.

### D. Contrato único

Cada módulo declara:

```text
id, scope, modes, consumes, produces,
input_kind, options, docs,
benchmark, versions
```

El test de contrato valida que:

```text
todo produces tiene artifact spec
todo consumes tiene productor o entrada externa
todo módulo tiene README/fecha/benchmark
no hay IDs duplicados
```

### E. Cache-first y costo

El executor debe distinguir:

```text
reuse (cache)
compute (CPU)
network (descarga)
blocked (falta)
```

Con límites:

```text
max_structures
allow_network
allow_gpu
timeout
```

### F. Paralelismo por genoma

Para 400 especies:

```text
por genoma: regulon → operon → metabolic_edges → network → cycles
workers: 8–16
```

No ejecutar 400 veces TREEMM si no se necesitan sigma.

## 4. Qué no automatizar

```text
benchmark status
claim_level
créditos/licencias
gold
```

Eso requiere revisión humana.

## 5. Prioridad

```text
P0: regulatory_cycles consume regulatory_network
P1: DAG derivado de produces/consumes
P2: registro generado
P3: manifiestos YAML
P4: paralelismo por genoma
```

## 6. Resultado esperado

```text
añadir módulo:
  crear module.py + README + tests + artifact
  ejecutar generador
  revisar diff
sin editar 6 archivos a mano
```

## 7. Regla

```text
un productor por artefacto
un conector canónico
un consumidor de ciclos
nada de lógica duplicada
```
