# Flujo de un FASTA nuevo

> **Última modificación:** 2026-11-29
> **Punto de entrada:** un FASTA.
> **Regla:** ningún módulo inventa datos; si falta un recurso, se omite con
> motivo y se marca qué falta.

## 1. Diagrama real

```mermaid
flowchart TD
    F[FASTA nuevo] --> A[annotation]
    A --> G[genes / proteins / GFF]
    G --> R[regulation]
    R --> O[operones / promotores]
    G --> T[tf_candidates]
    O --> S[sigma]
    O --> L[labels / GO]
    O --> RG[regulon]
    S --> CL[control_loops]
    RG --> CL
    T --> CL
    G --> M[metabolism]
    M --> GA[gaps]
    G --> C[complexes]
    G --> MB[mobile_typing]
    G --> TX[taxonomy_assign]
    G --> P[pockets]
    P --> PM[pocket_metals]
    P --> PA[pocket_allostery]
    P --> PE[pocket_evidence]
    GA --> GE[gap_evidence]
    GE --> E[evidence]
    GA --> GT[gap_target]
    GT --> GC[gap_context]
    O --> GC
    C --> GC
    GA --> TM[target_map]
    TM --> TG[targets]
    R --> V[validation]
    F --> V
```

## 2. Qué ocurre realmente

### Etapa 0 — pipeline base

`webapp.pipeline_adapter.run_in_memory()`:

```text
annotation
→ TSS/TTS precalculados
→ ncRNA
→ taxonomía local precalculada
→ functional (DIAMOND/Swiss-Prot)
→ dominios C
→ contexto C
→ structural B
→ complexes
→ regulation
→ membrane
→ oriC
→ metabolism opcional
→ report
```

Salidas principales:

```text
GFF3
proteins.faa
protein_paths.tsv
functional.tsv
complexes.tsv
operons_auto.tsv
promoters_auto.tsv
membrane.tsv
```

No descarga ni inventa: si una capa no tiene binario, base o panel, devuelve
`not_available` y sigue.

### Etapa 1 — cadena derivada

`webapp.module_pipeline.run_chain()` ejecuta, según dependencias:

```text
protein_cost
tf_candidates
ncrna_go
go_mf_cc
go_bp
labels
sigma
regulon
control_loops
protein_class
metabolism (opcional)
```

`regulon` produce:

```text
regulation/<genoma>/regulon.json
```

`control_loops` consume:

```text
operons.tsv
sigma_promoters.tsv
regulon.json
```

y escribe:

```text
control_nodes.tsv
control_edges.tsv
control_loops.tsv
control_statements.md
control_summary.json
```

### Etapa 2 — DAG y executor

`modules.dag.plan()` dice:

```text
ready
waiting
skipped_external
skipped_gold
blocked
```

`modules.executor.execute()` puede ejecutar el plan con staging.

Dry-run de K-12:

```text
planned: 36
blocked:  0
```

Pero un dry-run **no prueba** que las dependencias externas existan ni que
haya estructuras para ese genoma.

### Etapa 3 — capas que necesitan más que el FASTA

```text
structure_fetch  → PDB/AFDB/ESMFold
pockets          → P2Rank/fpocket
pocket_metals    → metal curado + BioMetAll
pocket_allostery → PASSer/AlloPred
pocket_evidence  → 126/134 sobre tablas base
gap_evidence     → DIAMOND + HMMER/Pfam
mobile_typing    → HMMER/Pfam + CRT
taxonomy_assign  → fastANI + panel/GTDB
target_map       → catálogo de targets
validation       → gold RegulonDB/DBTBS
```

Si falta un recurso:

```text
status = skipped_external o skipped_gold
skip_reason = "Falta <recurso>"
```

No se rellena con ceros ni con predicciones.

## 3. Qué está completo

```text
annotation
rrna
oric
regulation
complexes
ghost
membrane
tf_candidates
labels / GO
sigma
regulon
control_loops
pocket_pipeline (declarado)
pocket_evidence (integrador)
DAG + executor + staging
```

## 4. Qué falta para un FASTA nuevo

| Falta | Consecuencia |
|---|---|
| Ejecución real del executor sobre FASTA | solo hay dry-run |
| Staging completo de todos los artefactos | algunos módulos leen rutas globales |
| `structure_fetch` per-FASTA | sin estructuras no hay pockets |
| `pocket_pipeline` real | bloqueado por costo/entorno, no por ProDy |
| `mobile_typing` per-FASTA | hoy es lote global/piloto |
| `taxonomy_assign` per-FASTA | hoy usa panel/caché global |
| `target_map` per-FASTA | hoy usa catálogo del proyecto |
| `gap_evidence` per-FASTA | hoy es lote global |
| Traducciones | faltan cadenas de vistas nuevas |

## 5. Regla de oro

```text
FASTA
→ derivar todo lo que sea derivable
→ omitir con motivo lo que necesite recurso externo
→ no inventar
```

Un módulo no es “ejecutable” por aparecer en el DAG. Es ejecutable cuando:

```text
sus artefactos requeridos existen
o su productor puede ejecutarse
y su status() está disponible
```

## 6. Ejemplo de salida esperada

```text
genome: nuevo.fasta
annotation: done
regulation: done
tf_candidates: done
sigma: done
regulon: done
control_loops: done
pocket_pipeline: skipped (sin estructuras)
pocket_metals: skipped (sin pockets)
mobile_typing: skipped (sin panel/tiempo)
taxonomy_assign: skipped (sin panel)
validation: skipped (sin gold)
```

Los `skipped` no son errores: son límites declarados.
