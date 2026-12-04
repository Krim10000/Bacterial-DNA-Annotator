# Registro generado de módulos y artefactos

> **Última modificación:** 2026-12-01
> **Generado automáticamente.** No editar a mano.
> Regenerar con `python3 tools/modules/generate_registry.py --write`.
> Plantilla y ciclo de vida del contrato: [`MODULE_CONTRACT.md`](MODULE_CONTRACT.md).

- Módulos: **90** (contrato completo: **90**)
- Artefactos registrados en `data_root`: **68**
- Artefactos lógicos declarados como deuda: **83**
- Módulos con al menos una fuente acreditada: **73** (ver [`CREDITS_MODULES.md`](CREDITS_MODULES.md))

## Módulos

| orden | id | scope | input_kind | deliverable | produce | falta artefacto | créditos |
|---:|---|---|---|---|---|---|---:|
| 10 | `annotation` | species (species) | fasta | `genome_annotation` | genome_annotation, proteins, functional_annotation | — | 8 |
| 11 | `rrna` | species (species) | fasta | `rrna_features` | rrna_features | rrna_features | 5 |
| 15 | `oric` | species (species) | fasta | `oric_prediction` | oric_prediction | oric_prediction | 4 |
| 20 | `metabolism` | reference_species (species) | proteins | `metabolism_network` | gaps, metabolism_network | metabolism_network | 8 |
| 21 | `evidence` | catalog (catalog) | — | `evidence_summary` | evidence_summary | evidence_summary | 6 |
| 22 | `gap_evidence` | reference_species (species) | genome | `gap_evidence` | gap_evidence | — | 0 |
| 23 | `metabolic_edges` | catalog_species (catalog, species) | genome | `metabolic_edges` | metabolic_edges | metabolic_edges | 4 |
| 25 | `protein_cost` | species (species) | genome | `protein_cost_grid` | protein_cost_grid | protein_cost_grid | 3 |
| 27 | `tf_candidates` | reference_species (species) | genome | `tf_candidates` | tf_candidates | — | 7 |
| 28 | `protein_class` | reference_species (species) | genome | `protein_class_table` | protein_class_table | — | 4 |
| 29 | `catalog_protein_classifier` | catalog (catalog, benchmark) | — | `catalog_protein_class_labels` | catalog_protein_class_labels | catalog_protein_class_labels | 5 |
| 29 | `ncrna_go` | reference_species (species) | genome | `ncrna_go` | ncrna_go | — | 5 |
| 30 | `regulation` | species (species) | genome | `operons` | genes, operons, operon_genes, promoters | — | 8 |
| 31 | `go_mf_cc` | reference_species (species) | genome | `go_mf_cc` | go_mf_cc | — | 3 |
| 32 | `labels` | reference_species (species) | genome | `labels` | labels | — | 6 |
| 33 | `go_bp` | reference_species (species) | genome | `go_bp` | go_bp | — | 2 |
| 34 | `regulon` | species (species) | genome | `regulon` | regulon | — | 1 |
| 35 | `sigma` | reference_species (species) | genome | `sigma_promoters` | sigma_promoters, sigma_factors | sigma_factors | 8 |
| 36 | `esmfold_queue` | catalog (catalog) | — | `esmfold_queue` | esmfold_queue | — | 3 |
| 36 | `go_orthology` | catalog_species (species) | genome | `go_orthology` | go_orthology | — | 4 |
| 36 | `sigma_general` | catalog_species (species) | genome | `convergence` | promoter_candidates, tfbs_candidates, convergence | — | 3 |
| 37 | `effector_curated` | catalog (catalog) | — | `effector_curated` | effector_curated | effector_curated | 2 |
| 37 | `esmfold_results` | catalog (catalog) | — | `esmfold_catalog` | esmfold_catalog, esmfold_pending | — | 3 |
| 37 | `sigma_pwm_learning` | catalog_species (species) | genome | `learned_pwms` | learned_pwms | learned_pwms | 2 |
| 38 | `effector_orthology` | reference_species (species) | genome | `tf_effector_orthology` | tf_effector_orthology | tf_effector_orthology | 5 |
| 38 | `structure_catalog` | catalog (catalog) | — | `structure_catalog` | structure_catalog | structure_catalog | 3 |
| 39 | `effector_context` | catalog_species (species) | genome | `tf_effector_context` | tf_effector_context | tf_effector_context | 3 |
| 39 | `next_analysis` | catalog (catalog) | — | `analysis_recommendations` | analysis_recommendations | — | 1 |
| 39 | `pocket_catalog` | catalog (catalog) | — | `pocket_catalog` | pocket_catalog | pocket_catalog | 2 |
| 39 | `structure_fetch` | species (species) | genome | `structures` | structures | — | 3 |
| 40 | `effector_consensus` | catalog_species (species) | genome | `effector_consensus` | effector_consensus | effector_consensus | 5 |
| 40 | `structure` | catalog (catalog) | — | `structure_summary` | structure_summary | structure_summary | 10 |
| 41 | `effector_uniprot` | reference_species (species) | genome | `effector_uniprot` | effector_uniprot | effector_uniprot | 3 |
| 41 | `pockets` | species (species) | structure | `pockets` | pockets | — | 3 |
| 41 | `sign_normalization` | catalog_species (species) | genome | `sign_normalization` | sign_normalization | sign_normalization | 5 |
| 42 | `effector_regprecise` | catalog (catalog) | — | `effector_regprecise` | effector_regprecise | effector_regprecise | 1 |
| 42 | `pocket_metals` | catalog_species (catalog, species) | genome | `pocket_metal_labels` | pocket_metal_labels | pocket_metal_labels | 8 |
| 42 | `pocket_pipeline` | catalog (catalog) | — | `pockets` | pockets, pocket_catalysis, allostery_prior, pocket_allosteric_allopred, allosteric_consensus, pocket_multievidence, pocket_metal_v3 | — | 12 |
| 43 | `pocket_allostery` | catalog_species (catalog, species) | genome | `pocket_allostery_labels` | pocket_allostery_labels | pocket_allostery_labels | 5 |
| 44 | `metal_regulatory_elements` | species (species) | genome | `metal_tfbs_candidates` | metal_tfbs_candidates, metal_effector_candidates | metal_tfbs_candidates, metal_effector_candidates | 5 |
| 44 | `pocket_evidence` | catalog (catalog) | — | `pocket_multievidence` | pocket_multievidence, pocket_metal_v3 | — | 7 |
| 45 | `complexes` | catalog_species (species) | genome | `complexes` | complexes | — | 5 |
| 45 | `condition_edges` | catalog_species (species) | genome | `condition_edges` | condition_edges | condition_edges | 0 |
| 45 | `effector_structure` | catalog_species (species) | genome | `tf_effector_structure` | tf_effector_structure | tf_effector_structure | 10 |
| 45 | `gap_target` | species (species) | genome | `gap_target` | gap_target | — | 0 |
| 46 | `prodoric_pwms` | catalog (catalog) | — | `prodoric_pwms` | prodoric_pwms | — | 1 |
| 46 | `substrate_scan` | catalog_species (species) | genome | `substrate_scan` | substrate_scan | substrate_scan | 0 |
| 46 | `tf_ligand_evidence` | catalog_species (species) | genome | `tf_ligand_evidence` | tf_ligand_evidence | tf_ligand_evidence | 12 |
| 47 | `de_novo_tfbs` | catalog_species (species) | genome | `de_novo_tfbs` | de_novo_tfbs | de_novo_tfbs | 1 |
| 47 | `gap_context` | species (species) | genome | `gap_context_table` | gap_context_table | gap_context_table | 3 |
| 47 | `holo_ligand_evidence` | catalog_species (species) | genome | `holo_ligand_evidence` | holo_ligand_evidence | holo_ligand_evidence | 4 |
| 47 | `soft_evidence_consensus` | species (species) | genome | `soft_evidence_consensus` | soft_evidence_consensus | soft_evidence_consensus | 7 |
| 47 | `substrate_search` | catalog_species (species) | genome | `substrate_hypotheses` | substrate_hypotheses | substrate_hypotheses | 0 |
| 48 | `control_loops` | species (species) | genome | `control_loops` | control_loops, control_edges | control_loops, control_edges | 0 |
| 48 | `evidence_vector_consensus` | species (species) | genome | `evidence_vector_consensus` | evidence_vector_consensus | evidence_vector_consensus | 9 |
| 48 | `motif_tf_assignment` | species (species) | genome | `motif_tf_assignment` | motif_tf_assignment | motif_tf_assignment | 1 |
| 48 | `regulatory_network` | catalog_species (species) | genome | `regulatory_network` | regulatory_network | regulatory_network | 5 |
| 49 | `dna_topology` | species (species) | genome | `dna_topology_features` | dna_topology_features, dna_topology_candidates | dna_topology_features, dna_topology_candidates | 0 |
| 49 | `regulatory_cycles` | catalog_species (species) | genome | `regulatory_cycles` | regulatory_cycles, cycle_edges | regulatory_cycles, cycle_edges | 0 |
| 50 | `mobile` | reference_species (species) | genome | `mobile_summary` | mobile_summary | mobile_summary | 3 |
| 51 | `mobile_typing` | reference_species (species) | genome | `mobile_typing` | mobile_typing | — | 3 |
| 52 | `dna_architectural` | species (species) | genome | `nap_presence` | nap_presence, nap_context, dna_architectural_candidates | nap_presence, nap_context, dna_architectural_candidates | 0 |
| 53 | `dna_loop` | species (species) | genome | `dna_loop_sites` | dna_loop_sites, dna_loop_geometry, dna_loop_evidence | dna_loop_sites, dna_loop_geometry, dna_loop_evidence | 0 |
| 54 | `dna_loop_abinitio` | species (species) | genome | `dna_loop_candidates` | dna_loop_candidates | dna_loop_candidates | 1 |
| 54 | `functional_prior` | species (species) | genome | `functional_prior` | functional_prior | functional_prior | 8 |
| 55 | `dna_supercoiling` | species (species) | genome | `supercoiling_context` | supercoiling_context | supercoiling_context | 0 |
| 56 | `dna_binding_proteins` | species (species) | genome | `dna_binding_proteins` | dna_binding_proteins | dna_binding_proteins | 7 |
| 56 | `gene_symbols` | species (species) | genome | `gene_symbols` | gene_symbols | gene_symbols | 0 |
| 57 | `ligand_pathway_match` | catalog_species (species) | genome | `ligand_pathway_match` | ligand_pathway_match | ligand_pathway_match | 4 |
| 58 | `ptm_evidence` | species (species) | genome | `ptm_evidence` | ptm_evidence | ptm_evidence | 4 |
| 59 | `dna_interface_dictionary` | catalog (catalog) | — | `dna_interface_contacts` | dna_interface_contacts, dna_interface_kmer_dictionary | dna_interface_contacts, dna_interface_kmer_dictionary | 1 |
| 60 | `closure_audit` | species (species) | genome | `closure_audit` | closure_audit | closure_audit | 0 |
| 60 | `dna_interface_mapping` | catalog_species (species) | genome | `dna_interface_tf_map` | dna_interface_tf_map | dna_interface_tf_map | 1 |
| 60 | `ghost` | species (species) | fasta | `ghost_candidates` | ghost_candidates | ghost_candidates | 6 |
| 61 | `operon_regulator_candidates` | catalog_species (species) | genome | `theoretical_regulators` | operon_regulator_candidates, theoretical_regulators | operon_regulator_candidates, theoretical_regulators | 0 |
| 62 | `genome_ir` | species (species) | genome | `ir_circuits` | ir_nodes, ir_edges, ir_circuits | ir_nodes, ir_edges, ir_circuits | 0 |
| 63 | `case_template_transfer` | species (species) | genome | `case_instances` | case_instances | case_instances | 0 |
| 70 | `taxonomy` | reference_species (species) | genome | `taxonomy_summary` | taxonomy_summary | taxonomy_summary | 3 |
| 71 | `taxonomy_assign` | reference_species (species) | genome | `taxonomy` | taxonomy | — | 3 |
| 80 | `membrane` | reference_species (species) | genome | `membrane` | membrane | — | 3 |
| 81 | `transport_edges` | catalog_species (catalog, species) | genome | `transport_edges` | transport_edges | transport_edges | 4 |
| 82 | `transport_inference` | catalog_species (species) | genome | `transport_inference` | transport_inference | transport_inference | 6 |
| 90 | `targets` | catalog (catalog) | — | `targets_summary` | targets_summary | targets_summary | 3 |
| 91 | `target_map` | catalog_species (catalog, species) | genome | `target_map` | target_map | — | 0 |
| 92 | `curated_pathways` | catalog_species (species) | genome | `curated_pathways` | curated_pathways | — | 5 |
| 93 | `metabolic_completeness_audit` | species (species) | genome | `pathway_completeness` | pathway_completeness, missing_enzyme_candidates | pathway_completeness, missing_enzyme_candidates | 7 |
| 94 | `autopoiesis_audit` | species (species) | genome | `autopoiesis_subsystems` | autopoiesis_subsystems, autopoiesis_summary | autopoiesis_subsystems, autopoiesis_summary | 5 |
| 95 | `metabolic_closure_cycle` | species (species) | genome | `closure_cycle_recommendations` | closure_cycle_gaps, closure_cycle_candidates, closure_cycle_recommendations, closure_cycle_summary | closure_cycle_gaps, closure_cycle_candidates, closure_cycle_recommendations, closure_cycle_summary | 8 |
| 96 | `autopoiesis_closure_workflow` | species (species) | genome | `autopoiesis_closure_report` | autopoiesis_closure_summary, autopoiesis_closure_report, autopoiesis_closure_state | autopoiesis_closure_summary, autopoiesis_closure_report, autopoiesis_closure_state | 10 |
| 100 | `validation` | benchmark (benchmark) | — | `validation_summary` | validation_summary | validation_summary | 4 |

## Deuda de artefactos no declarada

- `control_loops`: `control_loops`, `control_edges`
- `operon_regulator_candidates`: `operon_regulator_candidates`, `theoretical_regulators`
- `genome_ir`: `ir_nodes`, `ir_edges`, `ir_circuits`
- `case_template_transfer`: `case_instances`

## Políticas derivadas

| id | modo | after |
|---|---|---|
| `annotation` | core | — |
| `rrna` | core | annotation |
| `oric` | core | annotation |
| `metabolism` | derived | annotation |
| `evidence` | project | metabolism |
| `gap_evidence` | project | metabolism |
| `metabolic_edges` | project | annotation |
| `protein_cost` | derived | annotation |
| `tf_candidates` | derived | annotation |
| `protein_class` | derived | annotation |
| `catalog_protein_classifier` | project | — |
| `ncrna_go` | derived | annotation |
| `regulation` | core | annotation |
| `go_mf_cc` | derived | annotation |
| `labels` | derived | regulation, annotation |
| `go_bp` | derived | go_mf_cc |
| `regulon` | derived | regulation |
| `sigma` | derived | regulation, labels |
| `esmfold_queue` | project | — |
| `go_orthology` | derived | annotation, go_mf_cc |
| `sigma_general` | derived | regulation, tf_candidates |
| `effector_curated` | project | — |
| `esmfold_results` | project | esmfold_queue |
| `sigma_pwm_learning` | derived | sigma_general |
| `effector_orthology` | project | tf_candidates |
| `structure_catalog` | project | — |
| `effector_context` | project | regulation, metabolism |
| `next_analysis` | project | esmfold_results |
| `pocket_catalog` | project | — |
| `structure_fetch` | project | structure_catalog, tf_candidates |
| `effector_consensus` | project | effector_curated, effector_orthology, effector_context |
| `structure` | project | annotation |
| `effector_uniprot` | project | — |
| `pockets` | structure | annotation |
| `sign_normalization` | project | effector_consensus |
| `effector_regprecise` | project | — |
| `pocket_metals` | project | pockets |
| `pocket_pipeline` | project | structure_fetch |
| `pocket_allostery` | project | pockets |
| `metal_regulatory_elements` | project | regulation, tf_candidates, effector_consensus |
| `pocket_evidence` | project | pockets |
| `complexes` | core | annotation |
| `condition_edges` | project | — |
| `effector_structure` | project | pocket_metals, tf_candidates |
| `gap_target` | project | metabolism, gap_evidence |
| `prodoric_pwms` | project | — |
| `substrate_scan` | project | — |
| `tf_ligand_evidence` | project | pocket_catalog, effector_consensus |
| `de_novo_tfbs` | project | sigma_general |
| `gap_context` | project | metabolism, regulation, tf_candidates |
| `holo_ligand_evidence` | project | structure_catalog, tf_candidates |
| `soft_evidence_consensus` | project | — |
| `substrate_search` | project | — |
| `control_loops` | project | regulation, tf_candidates, sigma, regulon |
| `evidence_vector_consensus` | project | — |
| `motif_tf_assignment` | project | de_novo_tfbs, sigma_general, tf_candidates |
| `regulatory_network` | project | — |
| `dna_topology` | derived | regulation |
| `regulatory_cycles` | project | regulon, effector_consensus, metabolism |
| `mobile` | project | annotation |
| `mobile_typing` | project | annotation |
| `dna_architectural` | derived | tf_candidates, regulation |
| `dna_loop` | derived | dna_topology, regulation |
| `dna_loop_abinitio` | derived | regulation, tf_candidates |
| `functional_prior` | project | regulation, tf_candidates |
| `dna_supercoiling` | project | — |
| `dna_binding_proteins` | derived | regulation, tf_candidates, sigma |
| `gene_symbols` | derived | annotation |
| `ligand_pathway_match` | project | — |
| `ptm_evidence` | project | — |
| `dna_interface_dictionary` | project | — |
| `closure_audit` | project | — |
| `dna_interface_mapping` | project | — |
| `ghost` | core | annotation |
| `operon_regulator_candidates` | project | — |
| `genome_ir` | project | — |
| `case_template_transfer` | project | — |
| `taxonomy` | project | annotation |
| `taxonomy_assign` | project | — |
| `membrane` | core | annotation |
| `transport_edges` | project | tf_candidates, effector_consensus |
| `transport_inference` | project | regulation, metabolic_edges, effector_consensus |
| `targets` | project | metabolism |
| `target_map` | project | metabolism |
| `curated_pathways` | derived | annotation, metabolism |
| `metabolic_completeness_audit` | project | metabolism, gap_context |
| `autopoiesis_audit` | project | metabolism, regulation |
| `metabolic_closure_cycle` | project | metabolic_completeness_audit, autopoiesis_audit |
| `autopoiesis_closure_workflow` | project | metabolic_completeness_audit, autopoiesis_audit, metabolic_closure_cycle |
| `validation` | project | — |
