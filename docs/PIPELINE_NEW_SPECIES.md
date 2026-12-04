# Análisis de una especie nueva: flujo de información

> **Última modificación:** 2026-11-30
> **Objetivo:** qué corre, en qué orden, qué se reutiliza y dónde puede parar.

![Flujo de una especie nueva](diagrams/new_species_pipeline.png)

```mermaid
flowchart TD
  IN[FASTA / GFF / genes / operones] --> V{¿anotación?}
  V -- no --> ANN[annotation: CDS, tRNA, rRNA, proteínas]
  V -- sí --> PROT[proteínas]
  ANN --> PROT
  PROT --> TF[tf_candidates]
  PROT --> EC[metabolism / DIAMOND Swiss-Prot → EC → Rhea]
  IN --> REG[regulation: operones/promotores]
  REG --> SIG[sigma_general]
  SIG --> DN[de_novo_tfbs]
  PROT --> PP[prodoric_pwms]
  DN --> MTA[motif_tf_assignment]
  PP --> MTA
  REG --> RUL[regulon: PRODORIC + motif]
  EC --> ME[metabolic_edges]
  PROT --> TR[transport_inference]
  TF --> FP[functional_prior]
  FP --> EO[effector_orthology]
  FP --> CTX[effector_context]
  EO --> CONS[effector_consensus]
  CTX --> CONS
  RP[effector_regprecise] --> CONS
  UP[effector_uniprot] --> CONS
  ME --> NET[regulatory_network]
  TR --> NET
  RUL --> NET
  MTA --> NET
  NET --> CYC[regulatory_cycles]
  CYC --> CMP[comparación 49 lazos]
  G[estructuras/pockets] --> HOL[holo_ligand_evidence]
  G --> TLE[tf_ligand_evidence]
  HOL --> CONS
  TLE --> CONS
  CONS --> NET
  CYC --> SOFT[soft_evidence_consensus gates]
```

## Orden exacto

```text
0. cache-first: si existe out/ o data/, reutilizar
1. annotation
2. regulation
3. tf_candidates
4. sigma_general
5. de_novo_tfbs
6. prodoric_pwms
7. motif_tf_assignment
8. regulon
9. metabolism -> metabolic_edges
10. transport_inference
11. functional_prior
12. effector_orthology / effector_context
13. effector_regprecise / effector_uniprot
14. holo_ligand_evidence / tf_ligand_evidence
15. effector_consensus
16. regulatory_network
17. regulatory_cycles
18. comparación con 49
19. soft_evidence_consensus
```

## Decisiones del planner

```text
si falta proteoma       -> annotation
si faltan operones      -> regulation
si faltan TF            -> tf_candidates
si faltan PWMs          -> prodoric_pwms o de_novo
si faltan EC            -> metabolism (DIAMOND/Swiss-Prot)
si falta transporte     -> transport_inference (soft)
si falta efector        -> functional_prior/orthology/context
si falta ligando        -> holo/tf_ligand
si falta red            -> regulatory_network
si falta ciclo          -> regulatory_cycles
```

## Qué se produce

| Etapa | Salida | Claim |
|---|---|---|
| annotation | GFF3/proteínas | structural |
| regulation | operones/promotores | candidate |
| tf_candidates | TF candidatos | candidate |
| sigma_general | promotores sigma | predicted |
| de_novo_tfbs | motivos TREEMM | de_novo_motif |
| prodoric_pwms | PWMs por especie | reference |
| motif_tf_assignment | clase→TF | soft_assignment |
| regulon | TF→operón | documented/motif |
| metabolic_edges | reacción→metabolito | reference |
| transport_inference | importe/exporte | soft_inference |
| functional_prior | rol/efector | functional_prior |
| effector_consensus | efector consenso | consensus/conflict |
| regulatory_network | nodos/aristas | structural/topological |
| regulatory_cycles | ciclos | topological_candidate |
| soft_evidence_consensus | gates | supported/insufficient |

## Regla de parada

```text
sin proteínas        -> annotation
sin operones         -> regulation
sin EC               -> metabolism
sin PWMs             -> prodoric_pwms/de_novo
sin efector          -> consensus incompleto
sin red              -> network
sin ciclos           -> no inventar
```

## Regla de interpretación

```text
candidate ≠ loop demostrado
soft_inference ≠ importe revisado
ligand_candidate ≠ unión
topological_candidate ≠ lazo demostrado
```

## Estado por especie

```text
K-12:             4 ciclos
B. subtilis:     86 ciclos
V. cholerae:       1
C. difficile:      4
S. aureus:         0
M. tuberculosis:   0
```

## Comparación 49

```text
cerrados esperados:       27
cerrados recuperados:      5
cerrados no recuperados:  22
abiertos detectados:       5
abiertos no detectados:   17
```

No es F1; el comparador solo cruza TF.
