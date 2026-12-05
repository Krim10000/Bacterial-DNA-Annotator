# Créditos por módulo

> **Última modificación:** 2026-12-01
> **Generado automáticamente.** No editar a mano: regenerar con
> `python3 tools/modules/sync_credits.py --write`.

Este documento responde una pregunta que ni `CREDITOS.md` ni la GUI respondían solos: **¿qué fuentes respaldan cada módulo?** La fuente de verdad es `provenance/sources.tsv`; el vínculo módulo → fuente lo declaran los decoradores `@credit` de `module.py` y, como pista histórica, la columna `module` del TSV.

## Resumen

- Módulos: **90**
- Con al menos una fuente acreditada: **73** (81 %)
- Sin crédito verificado: **17**
- Fuentes en el registro: **61**
- Problemas de validación: **0**

## Módulos y fuentes

| Módulo | Categoría | Fuentes |
|---|---|---|
| `annotation` | anotación | `SRC:barrnap` — barrnap · anotación de tRNA y rRNA<br>`SRC:esm2` — ESM-2 / fair-esm · puntuación de ORFs con ESM-2<br>`SRC:infernal` — Infernal · anotación de tRNA y rRNA<br>`SRC:pyrodigal` — pyrodigal · predicción de CDS<br>`SRC:rfam` — Rfam · anotación de tRNA y rRNA<br>`SRC:trnascan` — tRNAscan-SE · anotación de tRNA y rRNA<br>`SRC:ncbi` — NCBI RefSeq / GenBank<br>`SRC:uniprot` — UniProt / Swiss-Prot |
| `rrna` | anotación | `SRC:barrnap` — barrnap · detección de rRNA contra Rfam<br>`SRC:infernal` — Infernal · detección de rRNA contra Rfam<br>`SRC:rfam` — Rfam · detección de rRNA contra Rfam<br>`SRC:ncbi` — NCBI RefSeq / GenBank<br>`SRC:pyrodigal` — pyrodigal |
| `protein_class` | anotación | `SRC:go` — Gene Ontology · dominios y ontología<br>`SRC:goa` — GOA / UniProt-GOA · dominios y ontología<br>`SRC:pfam` — Pfam / InterPro · dominios y ontología<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación |
| `catalog_protein_classifier` | anotación | `SRC:diamond` — DIAMOND · features de entrada del clasificador<br>`SRC:go` — Gene Ontology · features de entrada del clasificador<br>`SRC:hmmer` — HMMER · features de entrada del clasificador<br>`SRC:pfam` — Pfam / InterPro · features de entrada del clasificador<br>`SRC:uniprot` — UniProt / Swiss-Prot · features de entrada del clasificador |
| `ncrna_go` | anotación | `SRC:go` — Gene Ontology · términos GO<br>`SRC:goa` — GOA / UniProt-GOA · términos GO<br>`SRC:infernal` — Infernal · ncRNA contra Rfam<br>`SRC:rfam` — Rfam · ncRNA contra Rfam<br>`SRC:trnascan` — tRNAscan-SE · ncRNA contra Rfam |
| `go_mf_cc` | anotación | `SRC:go` — Gene Ontology · ontología y anotaciones<br>`SRC:goa` — GOA / UniProt-GOA · ontología y anotaciones<br>`SRC:uniprot` — UniProt / Swiss-Prot · ontología y anotaciones |
| `labels` | anotación | `SRC:go` — Gene Ontology · términos y rutas<br>`SRC:goa` — GOA / UniProt-GOA · términos y rutas<br>`SRC:kegg` — KEGG · términos y rutas<br>`SRC:rhea` — Rhea · reacciones<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación<br>`SRC:pfam` — Pfam / InterPro |
| `go_bp` | anotación | `SRC:go` — Gene Ontology · ontología y anotaciones<br>`SRC:goa` — GOA / UniProt-GOA · ontología y anotaciones |
| `go_orthology` | anotación | `SRC:diamond` — DIAMOND · homología<br>`SRC:go` — Gene Ontology · ontología y anotaciones<br>`SRC:goa` — GOA / UniProt-GOA · ontología y anotaciones<br>`SRC:uniprot` — UniProt / Swiss-Prot · ontología y anotaciones |
| `gene_symbols` | anotación | — (sin crédito verificado) |
| `ghost` | anotación | `SRC:diamond` — DIAMOND · homología y anotación<br>`SRC:esm2` — ESM-2 / fair-esm · puntuación y dominios<br>`SRC:hmmer` — HMMER · puntuación y dominios<br>`SRC:pfam` — Pfam / InterPro · puntuación y dominios<br>`SRC:pyrodigal` — pyrodigal · predicción de ORFs<br>`SRC:uniprot` — UniProt / Swiss-Prot · homología y anotación |
| `esmfold_queue` | estructura | `SRC:afdb` — AlphaFold DB · estructuras de referencia<br>`SRC:esmfold` — ESMFold · plegado de proteínas<br>`SRC:pdb` — PDB / wwPDB · estructuras de referencia |
| `esmfold_results` | estructura | `SRC:afdb` — AlphaFold DB · estructuras de referencia<br>`SRC:esmfold` — ESMFold · plegado de proteínas<br>`SRC:pdb` — PDB / wwPDB · estructuras de referencia |
| `structure_catalog` | estructura | `SRC:afdb` — AlphaFold DB · catálogo de estructuras<br>`SRC:pdb` — PDB / wwPDB · catálogo de estructuras<br>`SRC:uniprot` — UniProt / Swiss-Prot · catálogo de estructuras |
| `next_analysis` | estructura | `SRC:esmfold` — ESMFold · confianza del modelo ESMFold |
| `pocket_catalog` | estructura | `SRC:fpocket` — fpocket · bolsillos ya calculados<br>`SRC:p2rank` — P2Rank · bolsillos ya calculados |
| `structure_fetch` | estructura | `SRC:afdb` — AlphaFold DB · descarga cache-first<br>`SRC:pdb` — PDB / wwPDB · descarga cache-first<br>`SRC:uniprot` — UniProt / Swiss-Prot · descarga cache-first |
| `structure` | estructura | `SRC:afdb` — AlphaFold DB · anotación y estructuras<br>`SRC:alphafill` — AlphaFill · estructura y catálisis<br>`SRC:enzymm` — EnzyMM / PyJess · estructura y catálisis<br>`SRC:esmfold` — ESMFold · anotación y estructuras<br>`SRC:foldseek` — Foldseek · estructura y catálisis<br>`SRC:m-csa` — M-CSA · estructura y catálisis<br>`SRC:p2rank` — P2Rank · estructura y catálisis<br>`SRC:pdb` — PDB / wwPDB · anotación y estructuras<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación y estructuras<br>`SRC:hmmer` — HMMER |
| `pockets` | estructura | `SRC:fpocket` — fpocket · detección de bolsillos<br>`SRC:p2rank` — P2Rank · detección de bolsillos<br>`SRC:pdb` — PDB / wwPDB |
| `pocket_metals` | estructura | `SRC:biolip3` — BioLiP3 · sitios metálicos curados<br>`SRC:biometall` — BioMetAll · predicción geométrica<br>`SRC:lmetalsite` — LMetalSite · predicción geométrica<br>`SRC:metalpdb` — MetalPDB · sitios metálicos curados<br>`SRC:mib2` — MIB2 · predicción geométrica<br>`SRC:p2rank` — P2Rank · bolsillos<br>`SRC:uniprot` — UniProt / Swiss-Prot · sitios metálicos curados<br>`SRC:m-csa` — M-CSA |
| `pocket_pipeline` | estructura | `SRC:allopred` — AlloPred (port) · alostería<br>`SRC:alphafill` — AlphaFill · trasplante de ligandos<br>`SRC:biolip3` — BioLiP3 · metal y ligandos<br>`SRC:biometall` — BioMetAll · metal y ligandos<br>`SRC:enzymm` — EnzyMM / PyJess · catálisis<br>`SRC:fpocket` — fpocket · bolsillos<br>`SRC:lmetalsite` — LMetalSite · metal y ligandos<br>`SRC:m-csa` — M-CSA · catálisis<br>`SRC:metalpdb` — MetalPDB · metal y ligandos<br>`SRC:p2rank` — P2Rank · bolsillos<br>`SRC:passer` — PASSer · alostería<br>`SRC:uniprot` — UniProt / Swiss-Prot · metal y ligandos |
| `pocket_allostery` | estructura | `SRC:allopred` — AlloPred (port) · alostería<br>`SRC:asd` — ASD / ASBench · sitios alostéricos curados<br>`SRC:fpocket` — fpocket · bolsillos<br>`SRC:p2rank` — P2Rank · bolsillos<br>`SRC:passer` — PASSer · alostería |
| `pocket_evidence` | estructura | `SRC:allopred` — AlloPred (port) · integra evidencia por bolsillo<br>`SRC:biolip3` — BioLiP3 · integra evidencia por bolsillo<br>`SRC:lmetalsite` — LMetalSite · integra evidencia por bolsillo<br>`SRC:m-csa` — M-CSA · integra evidencia por bolsillo<br>`SRC:metalpdb` — MetalPDB · integra evidencia por bolsillo<br>`SRC:p2rank` — P2Rank · integra evidencia por bolsillo<br>`SRC:passer` — PASSer · integra evidencia por bolsillo |
| `complexes` | estructura | `SRC:complexportal` — ComplexPortal · complejos y homología estructural<br>`SRC:foldseek` — Foldseek · complejos y homología estructural<br>`SRC:pdb` — PDB / wwPDB · estructuras y anotación<br>`SRC:string` — STRING · complejos y homología estructural<br>`SRC:uniprot` — UniProt / Swiss-Prot · estructuras y anotación |
| `effector_structure` | estructura | `SRC:alphafill` — AlphaFill · ligandos, homología y catálisis<br>`SRC:biolip3` — BioLiP3 · bolsillos y evidencia<br>`SRC:biometall` — BioMetAll · bolsillos y evidencia<br>`SRC:enzymm` — EnzyMM / PyJess · ligandos, homología y catálisis<br>`SRC:foldseek` — Foldseek · ligandos, homología y catálisis<br>`SRC:fpocket` — fpocket · bolsillos y evidencia<br>`SRC:lmetalsite` — LMetalSite · bolsillos y evidencia<br>`SRC:metalpdb` — MetalPDB · bolsillos y evidencia<br>`SRC:p2rank` — P2Rank · bolsillos y evidencia<br>`SRC:uniprot` — UniProt / Swiss-Prot · bolsillos y evidencia |
| `substrate_scan` | estructura | — (sin crédito verificado) |
| `tf_ligand_evidence` | estructura | `SRC:alphafill` — AlphaFill · metal y ligandos<br>`SRC:biolip3` — BioLiP3 · metal y ligandos<br>`SRC:biometall` — BioMetAll · metal y ligandos<br>`SRC:enzymm` — EnzyMM / PyJess · curaduría y homología<br>`SRC:foldseek` — Foldseek · curaduría y homología<br>`SRC:fpocket` — fpocket · bolsillos<br>`SRC:lmetalsite` — LMetalSite · metal y ligandos<br>`SRC:metalpdb` — MetalPDB · metal y ligandos<br>`SRC:p2rank` — P2Rank · bolsillos<br>`SRC:prodoric` — PRODORIC · curaduría y homología<br>`SRC:regulondb` — RegulonDB · curaduría y homología<br>`SRC:uniprot` — UniProt / Swiss-Prot · metal y ligandos |
| `holo_ligand_evidence` | estructura | `SRC:afdb` — AlphaFold DB · estructuras y anotación<br>`SRC:chebi` — ChEBI · moléculas<br>`SRC:pdb` — PDB / wwPDB · estructuras y anotación<br>`SRC:uniprot` — UniProt / Swiss-Prot · estructuras y anotación |
| `substrate_search` | estructura | — (sin crédito verificado) |
| `dna_interface_dictionary` | estructura | `SRC:pdb` — PDB / wwPDB · estructuras PDB locales |
| `oric` | genómica | `SRC:doric` — DoriC · verdad curada<br>`SRC:orca` — ORCA / orcapy · predicción de oriC<br>`SRC:pyrodigal` — pyrodigal · composición/skew del genoma<br>`SRC:ncbi` — NCBI RefSeq / GenBank |
| `protein_cost` | genómica | `SRC:akashi-gojobori-2002` — Akashi & Gojobori 2002 · coste aminoacídico<br>`SRC:ncbi` — NCBI RefSeq / GenBank · proteomas de referencia<br>`SRC:pyrodigal` — pyrodigal · predicción de CDS |
| `mobile` | genómica | `SRC:hmmer` — HMMER · dominios y genomas<br>`SRC:ncbi` — NCBI RefSeq / GenBank · dominios y genomas<br>`SRC:pfam` — Pfam / InterPro · dominios y genomas |
| `mobile_typing` | genómica | `SRC:hmmer` — HMMER · dominios y genomas<br>`SRC:ncbi` — NCBI RefSeq / GenBank · dominios y genomas<br>`SRC:pfam` — Pfam / InterPro · dominios y genomas |
| `taxonomy` | genómica | `SRC:fastani` — fastANI · ANI y linaje<br>`SRC:gtdb` — GTDB · ANI y linaje<br>`SRC:ncbi` — NCBI RefSeq / GenBank · ANI y linaje |
| `taxonomy_assign` | genómica | `SRC:fastani` — fastANI · ANI y linaje<br>`SRC:gtdb` — GTDB · ANI y linaje<br>`SRC:ncbi` — NCBI RefSeq / GenBank · ANI y linaje |
| `membrane` | genómica | `SRC:hmmer` — HMMER · dominios<br>`SRC:pfam` — Pfam / InterPro · dominios<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación |
| `genome_ir` | integración | — (sin crédito verificado) |
| `case_template_transfer` | integración | — (sin crédito verificado) |
| `metabolism` | metabolismo | `SRC:chebi` — ChEBI · reacciones y metabolitos<br>`SRC:diamond` — DIAMOND · homología y anotación funcional<br>`SRC:hmmer` — HMMER · dominios Pfam<br>`SRC:pfam` — Pfam / InterPro · dominios Pfam<br>`SRC:rhea` — Rhea · reacciones y metabolitos<br>`SRC:uniprot` — UniProt / Swiss-Prot · homología y anotación funcional<br>`SRC:gapmind` — GapMind<br>`SRC:gapseq` — gapseq |
| `evidence` | metabolismo | `SRC:diamond` — DIAMOND · homología de brechas<br>`SRC:hmmer` — HMMER · dominios<br>`SRC:ncbi` — NCBI RefSeq / GenBank · proteomas de referencia<br>`SRC:pfam` — Pfam / InterPro · dominios<br>`SRC:rhea` — Rhea · reacciones<br>`SRC:uniprot` — UniProt / Swiss-Prot · proteomas de referencia |
| `gap_evidence` | metabolismo | — (sin crédito verificado) |
| `metabolic_edges` | metabolismo | `SRC:chebi` — ChEBI · reacciones y metabolitos<br>`SRC:ncbi` — NCBI RefSeq / GenBank · anotación y genomas<br>`SRC:rhea` — Rhea · reacciones y metabolitos<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación y genomas |
| `gap_target` | metabolismo | — (sin crédito verificado) |
| `gap_context` | metabolismo | `SRC:diamond` — DIAMOND · anotación, homología y reacciones<br>`SRC:rhea` — Rhea · anotación, homología y reacciones<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación, homología y reacciones |
| `transport_edges` | metabolismo | `SRC:chebi` — ChEBI · reacciones y metabolitos<br>`SRC:ncbi` — NCBI RefSeq / GenBank · anotación y genomas<br>`SRC:rhea` — Rhea · reacciones y metabolitos<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación y genomas |
| `transport_inference` | metabolismo | `SRC:chebi` — ChEBI · metabolitos y reacciones<br>`SRC:diamond` — DIAMOND · anotación y homología<br>`SRC:ncbi` — NCBI RefSeq / GenBank · anotación y homología<br>`SRC:pyrodigal` — pyrodigal · anotación y homología<br>`SRC:rhea` — Rhea · metabolitos y reacciones<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación y homología |
| `targets` | metabolismo | `SRC:kegg` — KEGG · targets y rutas<br>`SRC:rhea` — Rhea · targets y rutas<br>`SRC:uniprot` — UniProt / Swiss-Prot · targets y rutas |
| `target_map` | metabolismo | — (sin crédito verificado) |
| `curated_pathways` | metabolismo | `SRC:diamond` — DIAMOND · homología y genomas<br>`SRC:kegg` — KEGG · rutas y anotación<br>`SRC:ncbi` — NCBI RefSeq / GenBank · homología y genomas<br>`SRC:rhea` — Rhea · rutas y anotación<br>`SRC:uniprot` — UniProt / Swiss-Prot · rutas y anotación |
| `metabolic_completeness_audit` | metabolismo | `SRC:chebi` — ChEBI · nombres de metabolito y homología<br>`SRC:diamond` — DIAMOND · nombres de metabolito y homología<br>`SRC:foldseek` — Foldseek · bolsillos y similitud estructural<br>`SRC:kegg` — KEGG · rutas, reacciones, EC y accesiones<br>`SRC:p2rank` — P2Rank · bolsillos y similitud estructural<br>`SRC:rhea` — Rhea · rutas, reacciones, EC y accesiones<br>`SRC:uniprot` — UniProt / Swiss-Prot · rutas, reacciones, EC y accesiones |
| `autopoiesis_audit` | metabolismo | `SRC:chebi` — ChEBI · nombres de metabolitos para el suministro del entorno<br>`SRC:go` — Gene Ontology · anotación génica de información/regulación<br>`SRC:goa` — GOA / UniProt-GOA · anotación génica de información/regulación<br>`SRC:kegg` — KEGG · rutas y reacciones<br>`SRC:rhea` — Rhea · rutas y reacciones |
| `metabolic_closure_cycle` | metabolismo | `SRC:chebi` — ChEBI · rutas, reacciones, EC y nombres de metabolitos<br>`SRC:diamond` — DIAMOND · plegado/caracterización local opt-in<br>`SRC:esmfold` — ESMFold · plegado/caracterización local opt-in<br>`SRC:foldseek` — Foldseek · plegado/caracterización local opt-in<br>`SRC:kegg` — KEGG · rutas, reacciones, EC y nombres de metabolitos<br>`SRC:p2rank` — P2Rank · bolsillos sobre modelos plegados<br>`SRC:pfam` — Pfam / InterPro · plegado/caracterización local opt-in<br>`SRC:rhea` — Rhea · rutas, reacciones, EC y nombres de metabolitos<br>`SRC:uniprot` — UniProt / Swiss-Prot · rutas, reacciones, EC y nombres de metabolitos |
| `autopoiesis_closure_workflow` | metabolismo | `SRC:chebi` — ChEBI · red, reacciones, EC y metabolitos<br>`SRC:diamond` — DIAMOND · plegado/caracterización local opt-in<br>`SRC:esmfold` — ESMFold · plegado/caracterización local opt-in<br>`SRC:foldseek` — Foldseek · plegado/caracterización local opt-in<br>`SRC:go` — Gene Ontology · subsistemas de información<br>`SRC:goa` — GOA / UniProt-GOA · subsistemas de información<br>`SRC:kegg` — KEGG · red, reacciones, EC y metabolitos<br>`SRC:pfam` — Pfam / InterPro · plegado/caracterización local opt-in<br>`SRC:rhea` — Rhea · red, reacciones, EC y metabolitos<br>`SRC:uniprot` — UniProt / Swiss-Prot · red, reacciones, EC y metabolitos |
| `tf_candidates` | regulación | `SRC:diamond` — DIAMOND · dominios y homología<br>`SRC:foldseek` — Foldseek · dominios y homología<br>`SRC:hmmer` — HMMER · dominios y homología<br>`SRC:pfam` — Pfam / InterPro · dominios y homología<br>`SRC:prodoric` — PRODORIC · curaduría de TF<br>`SRC:regulondb` — RegulonDB · curaduría de TF<br>`SRC:uniprot` — UniProt / Swiss-Prot · dominios y homología |
| `regulation` | regulación | `SRC:bsgatlas` — BSGatlas · curaduría regulatoria<br>`SRC:dbtbs` — DBTBS · curaduría regulatoria<br>`SRC:diamond` — DIAMOND · dominios y homología<br>`SRC:hmmer` — HMMER · dominios y homología<br>`SRC:pfam` — Pfam / InterPro · dominios y homología<br>`SRC:regulondb` — RegulonDB · curaduría regulatoria<br>`SRC:rhea` — Rhea · reacciones<br>`SRC:viennarna` — ViennaRNA · horquillas de terminación |
| `regulon` | regulación | `SRC:regulondb` — RegulonDB · operones y motivos curados |
| `sigma` | regulación | `SRC:dbtbs` — DBTBS · PWMs y operones curados<br>`SRC:diamond` — DIAMOND · dominios y homología<br>`SRC:hmmer` — HMMER · dominios y homología<br>`SRC:pfam` — Pfam / InterPro · dominios y homología<br>`SRC:regulondb` — RegulonDB · PWMs y operones curados<br>`SRC:bsgatlas` — BSGatlas<br>`SRC:meme_suite` — MEME Suite / FIMO<br>`SRC:treemm` — TREEMM |
| `sigma_general` | regulación | `SRC:meme_suite` — MEME Suite / FIMO · motivos de promotor<br>`SRC:regulondb` — RegulonDB · PWMs curadas<br>`SRC:treemm` — TREEMM · motivos de promotor |
| `effector_curated` | regulación | `SRC:prodoric` — PRODORIC · efectores curados<br>`SRC:regulondb` — RegulonDB · efectores curados |
| `sigma_pwm_learning` | regulación | `SRC:regulondb` — RegulonDB · PWMs curadas<br>`SRC:treemm` — TREEMM · motivos de promotor |
| `effector_orthology` | regulación | `SRC:diamond` — DIAMOND · dominios y homología<br>`SRC:hmmer` — HMMER · dominios y homología<br>`SRC:pfam` — Pfam / InterPro · dominios y homología<br>`SRC:prodoric` — PRODORIC · efectores curados<br>`SRC:uniprot` — UniProt / Swiss-Prot · dominios y homología |
| `effector_context` | regulación | `SRC:kegg` — KEGG · rutas y anotación<br>`SRC:rhea` — Rhea · rutas y anotación<br>`SRC:uniprot` — UniProt / Swiss-Prot · rutas y anotación |
| `effector_consensus` | regulación | `SRC:kegg` — KEGG · efectores curados y rutas<br>`SRC:prodoric` — PRODORIC · efectores curados y rutas<br>`SRC:regulondb` — RegulonDB · efectores curados y rutas<br>`SRC:rhea` — Rhea · reacciones y anotación<br>`SRC:uniprot` — UniProt / Swiss-Prot · reacciones y anotación |
| `effector_uniprot` | regulación | `SRC:diamond` — DIAMOND · homología<br>`SRC:go` — Gene Ontology · efectores y ontología<br>`SRC:uniprot` — UniProt / Swiss-Prot · efectores y ontología |
| `sign_normalization` | regulación | `SRC:chebi` — ChEBI · metabolitos y anotación<br>`SRC:go` — Gene Ontology · metabolitos y anotación<br>`SRC:prodoric` — PRODORIC · curaduría regulatoria<br>`SRC:regulondb` — RegulonDB · curaduría regulatoria<br>`SRC:uniprot` — UniProt / Swiss-Prot · metabolitos y anotación |
| `effector_regprecise` | regulación | `SRC:regprecise` — RegPrecise · efectores curados |
| `metal_regulatory_elements` | regulación | `SRC:biolip3` — BioLiP3 · sitios metálicos<br>`SRC:metalpdb` — MetalPDB · sitios metálicos<br>`SRC:prodoric` — PRODORIC · curaduría regulatoria<br>`SRC:regulondb` — RegulonDB · curaduría regulatoria<br>`SRC:uniprot` — UniProt / Swiss-Prot · sitios metálicos |
| `condition_edges` | regulación | — (sin crédito verificado) |
| `prodoric_pwms` | regulación | `SRC:prodoric` — PRODORIC · PWMs curadas |
| `de_novo_tfbs` | regulación | `SRC:treemm` — TREEMM · motivos de promotor |
| `soft_evidence_consensus` | regulación | `SRC:go` — Gene Ontology · curaduría y anotación<br>`SRC:kegg` — KEGG · reacciones y rutas<br>`SRC:pdb` — PDB / wwPDB · curaduría y anotación<br>`SRC:prodoric` — PRODORIC · curaduría y anotación<br>`SRC:regulondb` — RegulonDB · curaduría y anotación<br>`SRC:rhea` — Rhea · reacciones y rutas<br>`SRC:uniprot` — UniProt / Swiss-Prot · curaduría y anotación |
| `control_loops` | regulación | — (sin crédito verificado) |
| `evidence_vector_consensus` | regulación | `SRC:chebi` — ChEBI · reacciones y rutas<br>`SRC:go` — Gene Ontology · curaduría y anotación<br>`SRC:kegg` — KEGG · reacciones y rutas<br>`SRC:pdb` — PDB / wwPDB · curaduría y anotación<br>`SRC:prodoric` — PRODORIC · curaduría y anotación<br>`SRC:regprecise` — RegPrecise · curaduría y anotación<br>`SRC:regulondb` — RegulonDB · curaduría y anotación<br>`SRC:rhea` — Rhea · reacciones y rutas<br>`SRC:uniprot` — UniProt / Swiss-Prot · curaduría y anotación |
| `motif_tf_assignment` | regulación | `SRC:treemm` — TREEMM · motivos de entrada |
| `regulatory_network` | regulación | `SRC:chebi` — ChEBI · reacciones y metabolitos<br>`SRC:dbtbs` — DBTBS · curaduría regulatoria<br>`SRC:prodoric` — PRODORIC · curaduría regulatoria<br>`SRC:regulondb` — RegulonDB · curaduría regulatoria<br>`SRC:rhea` — Rhea · reacciones y metabolitos |
| `dna_topology` | regulación | — (sin crédito verificado) |
| `regulatory_cycles` | regulación | — (sin crédito verificado) |
| `dna_architectural` | regulación | — (sin crédito verificado) |
| `dna_loop` | regulación | — (sin crédito verificado) |
| `dna_loop_abinitio` | regulación | `SRC:treemm` — TREEMM · motivos de promotor |
| `functional_prior` | regulación | `SRC:afdb` — AlphaFold DB · estructura y curaduría<br>`SRC:diamond` — DIAMOND · homología y dominios<br>`SRC:go` — Gene Ontology · anotación y ontología<br>`SRC:hmmer` — HMMER · homología y dominios<br>`SRC:ncbi` — NCBI RefSeq / GenBank · anotación y ontología<br>`SRC:prodoric` — PRODORIC · estructura y curaduría<br>`SRC:regulondb` — RegulonDB · estructura y curaduría<br>`SRC:uniprot` — UniProt / Swiss-Prot · anotación y ontología |
| `dna_supercoiling` | regulación | — (sin crédito verificado) |
| `dna_binding_proteins` | regulación | `SRC:dbtbs` — DBTBS · curaduría regulatoria<br>`SRC:diamond` — DIAMOND · dominios y homología<br>`SRC:go` — Gene Ontology · ontología y anotación<br>`SRC:hmmer` — HMMER · dominios y homología<br>`SRC:pdb` — PDB / wwPDB · estructuras<br>`SRC:regulondb` — RegulonDB · curaduría regulatoria<br>`SRC:uniprot` — UniProt / Swiss-Prot · ontología y anotación |
| `ligand_pathway_match` | regulación | `SRC:chebi` — ChEBI · reacciones y metabolitos<br>`SRC:prodoric` — PRODORIC · curaduría regulatoria<br>`SRC:regulondb` — RegulonDB · curaduría regulatoria<br>`SRC:rhea` — Rhea · reacciones y metabolitos |
| `ptm_evidence` | regulación | `SRC:go` — Gene Ontology · ontología y anotación<br>`SRC:hmmer` — HMMER · dominios<br>`SRC:pfam` — Pfam / InterPro · dominios<br>`SRC:uniprot` — UniProt / Swiss-Prot · ontología y anotación |
| `closure_audit` | regulación | — (sin crédito verificado) |
| `dna_interface_mapping` | regulación | `SRC:pdb` — PDB / wwPDB · estructuras PDB locales |
| `operon_regulator_candidates` | regulación | — (sin crédito verificado) |
| `validation` | validación | `SRC:bsgatlas` — BSGatlas · gold curado y genomas<br>`SRC:dbtbs` — DBTBS · gold curado y genomas<br>`SRC:ncbi` — NCBI RefSeq / GenBank · gold curado y genomas<br>`SRC:regulondb` — RegulonDB · gold curado y genomas |

## Módulos sin crédito verificado

No se inventan fuentes: estos módulos no tienen una fila de `provenance/sources.tsv` ni un decorador `@credit` que los respalde. La deuda queda visible para cerrarla módulo a módulo.

- `gene_symbols`
- `substrate_scan`
- `substrate_search`
- `genome_ir`
- `case_template_transfer`
- `gap_evidence`
- `gap_target`
- `target_map`
- `condition_edges`
- `control_loops`
- `dna_topology`
- `regulatory_cycles`
- `dna_architectural`
- `dna_loop`
- `dna_supercoiling`
- `closure_audit`
- `operon_regulator_candidates`

## Fuentes del registro sin uso declarado

Filas de `provenance/sources.tsv` que ningún módulo acredita. Pueden ser dependencias de scripts históricos, de la capa de curaduría o fuentes pendientes de conectar a un módulo.

- `SRC:operon_mapper`
- `SRC:bacdive`
- `SRC:dsmz`
- `SRC:atcc`
- `SRC:biosample`
- `SRC:gold`
- `SRC:absa`
- `SRC:phac_psds`
- `SRC:madin2020`
- `SRC:biosafety_guidelines`
- `SRC:merops`

## Pistas de procedencia que no son módulos

La columna `module` del TSV es histórica y a veces nombra etapas (no IDs de `modules/`). Se conservan como pistas; no son enlaces válidos por sí mismas.

Ninguna.

## Deuda de artefactos fuera del registro

Artefactos lógicos citados por el contrato de los módulos que todavía no tienen `ArtifactSpec` (viven en `out_root` o son recursos externos sin catalogar). Se listan en `modules/artifacts.py::UNREGISTERED_ARTIFACTS` y se explican en `docs/MODULE_CONTRACT.md`.

Total: **83** artefactos.

- `autopoiesis_closure_report`
- `autopoiesis_closure_state`
- `autopoiesis_closure_summary`
- `autopoiesis_subsystems`
- `autopoiesis_summary`
- `candidate_decision_matrix`
- `catalog_protein_class_labels`
- `chebi_names`
- `closure_audit`
- `closure_cycle_candidates`
- `closure_cycle_gaps`
- `closure_cycle_recommendations`
- `closure_cycle_summary`
- `condition_edges`
- `cycle_edges`
- `cycles`
- `de_novo_tfbs`
- `dna_architectural_candidates`
- `dna_binding_proteins`
- `dna_interface_contacts`
- `dna_interface_kmer_dictionary`
- `dna_interface_tf_map`
- `dna_loop_candidates`
- `dna_loop_evidence`
- `dna_loop_geometry`
- `dna_loop_sites`
- `dna_sites`
- `dna_topology_candidates`
- `dna_topology_features`
- `effector_consensus`
- `effector_curated`
- `effector_regprecise`
- `effector_uniprot`
- `evidence_summary`
- `evidence_vector_consensus`
- `functional_prior`
- `gap_context_table`
- `gene_symbols`
- `ghost_candidates`
- `holo_ligand_evidence`
- `learned_pwms`
- `ligand_names`
- `ligand_pathway_match`
- `metabolic_edges`
- `metabolism_network`
- `metal_effector_candidates`
- `metal_tfbs_candidates`
- `missing_enzyme_candidates`
- `mobile_summary`
- `motif_tf_assignment`
- `nap_context`
- `nap_presence`
- `oric_prediction`
- `pathway_completeness`
- `pocket_allostery_labels`
- `pocket_catalog`
- `pocket_metal_labels`
- `prodoric_effectors`
- `protein_cost_grid`
- `ptm_evidence`
- `regprecise_effectors`
- `regulatory_cycles`
- `regulatory_network`
- `rrna_features`
- `sigma_factors`
- `sign_normalization`
- `soft_evidence_consensus`
- `structure_catalog`
- `structure_summary`
- `substrate_hypotheses`
- `substrate_scan`
- `supercoiling_context`
- `targets_summary`
- `taxonomy_summary`
- `tf_effector_context`
- `tf_effector_orthology`
- `tf_effector_structure`
- `tf_ligand_evidence`
- `transport`
- `transport_edges`
- `transport_inference`
- `uniprot_effectors`
- `validation_summary`

## Cómo mantenerlo

1. Si un módulo usa una herramienta o base de datos, añádela antes a `provenance/sources.tsv` (con `SRC:...`) y actualiza la tabla «Qué usa cada módulo» de `CREDITOS.md`.
2. Decora la función `run_fn` con `@credit("SRC:...", role="...")` en `modules/<id>/module.py`; para `run_fn` generados usa `modules.credits.declare()`.
3. Regenera con `python3 tools/modules/sync_credits.py --write` y comprueba `--check` en CI.
4. No acredites una herramienta que el módulo no ejecuta: es preferible dejar el módulo sin crédito y anotar la deuda.

