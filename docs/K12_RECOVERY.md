# Qué se está recuperando de K-12

> **Última modificación:** 2026-11-29

## Recuperado

| Fuente | Cobertura actual |
|---|---|
| `regulon.json` | 65 aristas TF→operón |
| `tf_candidates` | 298 TF candidatos |
| `sigma_general` | 192 `known_sigma`, 708 `novel_treemm`, 1.644 `unresolved` |
| TREEMM | 8 clases; 5 asignadas |
| FIMO | 82 motivos; 265.352 pares TF×promotor |
| `effector_curated` | 252 filas; 171 TF; 26 organismos |
| `effector_orthology` | 64/298 TF mapeados; 110 transferred |
| `effector_context` | 8 TF evaluados; 0 candidate |
| `effector_consensus` | 63 consensus; 73 conflict; 208 not_checked |
| `metal_regulatory_elements` | 36 sitios; 8 efectores; Fur/FNR |
| `regulatory_cycles` | 3 ciclos topológicos; 1 incompleto |
| estructuras K-12 | 7 TF AFDB v6 |
| pockets K-12 | 20 P2Rank / 164 fpocket |
| `rhea` reaction→metabolite | 3.219 aristas |
| transporte | 44 aristas |

## No recuperado

```text
proteoma completo de K-12 en estructuras
pockets de todo K-12
curated_pathways/ecoli_k12
efectores de ~208 TF
sitios de unión experimentales (ChIP/footprint)
TSS medidos para todos los operones
verdad de lazos completa
```

## Lo que sí es recuperación real

```text
effector_curated → transferencia por ortología
Rhea participants → reacción→metabolito
transport → sensing
TREEMM/FIMO → motivos sin nombrar
```

## Lo que no es recuperación

```text
consensus ≠ efector demostrado
topological_candidate ≠ lazo demostrado
predicted_occupancy ≠ ChIP
pocket ≠ metal unido
```

## Módulos que faltan

| Módulo | Para qué |
|---|---|
| `structure_catalog` | saber qué estructuras hay por genoma |
| `structure_fetch` | descargar AFDB/PDB si falta |
| `metabolic_edges` | Rhea participants por genoma |
| `transport_edges` | importe/exporte de metabolitos |
| `tss_inference` | TSS medido o promotor candidato |
| `footprint_inference` | bases protegidas con estructura TF–ADN |
| `tf_dna_interface` | ranking estructural de sitios |
| `pathway_coverage` | qué rutas faltan por genoma |

`regulatory_cycles`, `pocket_metals`, `effector_*` y `metal_regulatory_elements`
ya existen; lo que falta es **cobertura y conexión**, no otro detector.
