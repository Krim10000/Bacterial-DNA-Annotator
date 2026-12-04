# Flujo de análisis por especie

> **Última modificación:** 2026-11-30

```mermaid
flowchart TD
  G[Genoma / genes / operones] --> A[annotation]
  A --> P[proteínas]
  A --> R[regulation: operones/promotores]
  P --> TF[tf_candidates]
  R --> SIG[sigma_general]
  SIG --> DN[de_novo_tfbs]
  P --> PW[prodoric_pwms / PWMs]
  DN --> MTA[motif_tf_assignment]
  PW --> MTA
  R --> REG[regulon: PRODORIC + motif]
  P --> MET[metabolism: DIAMOND/Swiss-Prot → EC → Rhea]
  MET --> ME[metabolic_edges]
  P --> TR[transport_inference]
  TF --> FP[functional_prior]
  FP --> EF1[effector_orthology]
  FP --> EF2[effector_context]
  EF1 --> EC[effector_consensus]
  EF2 --> EC
  EC --> NET[regulatory_network]
  ME --> NET
  TR --> NET
  REG --> NET
  MTA --> NET
  NET --> CYC[regulatory_cycles]
  CYC --> CMP[comparación 49 lazos]
  G --> ST[structures/pockets]
  ST --> HOL[holo_ligand_evidence]
  ST --> TLE[tf_ligand_evidence]
  HOL --> EC
  TLE --> EC
  EC --> SOFT[soft_evidence_consensus gates]
  CYC --> SOFT
```

## Orden

```text
1. annotation
2. regulation
3. tf_candidates
4. sigma_general
5. de_novo_tfbs
6. prodoric_pwms
7. motif_tf_assignment
8. regulon
9. metabolism → metabolic_edges
10. transport_inference
11. functional_prior
12. effector_orthology / effector_context
13. effector_regprecise / effector_uniprot
14. holo_ligand_evidence / tf_ligand_evidence
15. effector_consensus
16. regulatory_network
17. regulatory_cycles
18. comparación con 49 lazos
19. soft_evidence_consensus
```

## Qué significa cada salto

| Paso | Evidencia | Claim |
|---|---|---|
| `regulon` PRODORIC | sitio curado externo | `documented_reference` |
| `regulon` motif | PWM/motivo | `motif` |
| `de_novo_tfbs` | TREEMM | `de_novo_motif` |
| `motif_tf_assignment` | PWM + contexto | `soft_assignment` |
| `metabolic_edges` | DIAMOND/Swiss-Prot→Rhea | `curated_reference`/`metabolic` |
| `transport_inference` | transportador+consumo | `soft_inference` |
| `functional_prior` | UniProt/GO/texto | `functional_prior` |
| `effector_regprecise` | RegPrecise | `curated_reference` |
| `effector_uniprot` | UniProt/GO | `functional_prior` |
| `holo_ligand_evidence` | HETATM | `holo_structure` |
| `tf_ligand_evidence` | bolsillo+consenso | `ligand_candidate` |
| `effector_consensus` | integración | `consensus`/`conflict` |
| `regulatory_network` | grafo+procedencia | `structural_candidate` |
| `regulatory_cycles` | topología | `topological_candidate`/`incomplete` |

## Regla

```text
documented_reference ≠ gold
soft_inference ≠ importe
ligand_candidate ≠ unión
topological_candidate ≠ lazo demostrado
```

## Estado por especie

```text
K-12:        capas completas + 4 ciclos
B. subtilis: capas completas + 86 ciclos
V. cholerae: capas parciales + 1 autoregulación
C. difficile: capas parciales + 4 ciclos
S. aureus:    capas parciales + 0
M. tuberculosis: capas parciales + 0
P. aeruginosa: PRODORIC regulón + 0
```

## Bloqueo principal

```text
1. PWMs por especie → motif_tf_assignment
2. efector metabolito→TF → ciclos metabólicos
3. comparación estricta con los 49
```
