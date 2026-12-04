"""Plan de ejecución de módulos para un FASTA nuevo.

No ejecuta nada: declara qué corre hoy en `webapp.pipeline_adapter` y qué
necesita un paso adicional. Evita prometer que los 27 módulos se ejecutan
sobre un FASTA crudo cuando varios requieren datos precalculados.
"""
from __future__ import annotations

from .artifacts import DEFAULT_REGISTRY
from .registry import discover

#: mode:
#:   core      -> ya lo ejecuta pipeline_adapter para un FASTA nuevo
#:   derived   -> puede calcularse desde salidas del pipeline, pero aún no
#:                está conectado al adapter
#:   structure -> requiere estructura 3D ya descargada/plegada
#:   project   -> requiere tablas precalculadas de los 400 genomas
FASTA_POLICY: dict[str, dict] = {
    "annotation": {"mode": "core", "after": [], "reason": "CDS/tRNA/rRNA/ORFs base"},
    "rrna": {"mode": "core", "after": ["annotation"], "reason": "capa rRNA del adapter"},
    "oric": {"mode": "core", "after": ["annotation"], "reason": "ORCA + skew en el adapter"},
    "metabolism": {"mode": "derived", "after": ["annotation"], "reason": "necesita proteínas y DB Swiss-Prot; el adapter lo deja opcional"},
    "evidence": {"mode": "project", "after": ["metabolism"], "reason": "tabla de brechas de los 400"},
    "protein_cost": {"mode": "derived", "after": ["annotation"], "reason": "puede calcularse desde proteins.faa; staging integrado"},
    "tf_candidates": {"mode": "derived", "after": ["annotation"], "reason": "detecta TF desde proteoma con dominio, arquitectura y homología"},
    "protein_class": {"mode": "derived", "after": ["annotation"], "reason": "necesita gene_evidence; falta staging"},
    "ncrna_go": {"mode": "derived", "after": ["annotation"], "reason": "necesita features ncRNA y GO; falta staging"},
    "regulation": {"mode": "core", "after": ["annotation"], "reason": "operones/promotores por reglas en el adapter"},
    "regulon": {"mode": "derived", "after": ["regulation"], "reason": "construye regulon.json para control_loops"},
    "effector_curated": {"mode": "project", "after": [], "reason": "catálogo curado TF→efector"},
    "effector_orthology": {"mode": "project", "after": ["tf_candidates"], "reason": "transferencia de efector por ortología"},
    "effector_context": {"mode": "project", "after": ["regulation", "metabolism"], "reason": "contexto TF→operón→ruta"},
    "effector_consensus": {"mode": "project", "after": ["effector_curated", "effector_orthology", "effector_context"], "reason": "consenso de efectores"},
    "gap_target": {"mode": "project", "after": ["metabolism", "gap_evidence"], "reason": "DIAMOND/RBH de genes diana"},
    "gap_evidence": {"mode": "project", "after": ["metabolism"], "reason": "DIAMOND+HMMER de brechas"},
    "structure_fetch": {"mode": "project", "after": ["annotation"], "reason": "selección/descarga/plegado de estructuras"},
    "mobile_typing": {"mode": "project", "after": ["annotation"], "reason": "HMMER/Pfam y detector CRT"},
    "taxonomy_assign": {"mode": "project", "after": [], "reason": "fastANI/GTDB y panel de referencia"},
    "target_map": {"mode": "project", "after": ["metabolism"], "reason": "búsqueda de candidatos de targets"},
    "go_mf_cc": {"mode": "derived", "after": ["annotation"], "reason": "necesita accesión UniProt; falta staging"},
    "labels": {"mode": "derived", "after": ["regulation", "annotation"], "reason": "necesita GO/KEGG/léxico; falta staging"},
    "go_orthology": {"mode": "derived", "after": ["annotation", "go_mf_cc"], "reason": "transfiere GO por accesión/RBH"},
    "curated_pathways": {"mode": "derived", "after": ["annotation", "metabolism"], "reason": "mapea plantillas curadas P1/P2/P3"},
    "go_bp": {"mode": "derived", "after": ["go_mf_cc"], "reason": "necesita la salida MF/CC"},
    "sigma": {"mode": "derived", "after": ["regulation", "labels"], "reason": "necesita PWMs y operones en data_root"},
    "sigma_general": {"mode": "derived", "after": ["regulation", "tf_candidates"], "reason": "promotor-primero + TF-primero y convergencia"},
    "structure": {"mode": "project", "after": ["annotation"], "reason": "resume filtros de estructuras del proyecto"},
    "pockets": {"mode": "structure", "after": ["annotation"], "reason": "requiere PDB/mmCIF plegado o descargado"},
    "pocket_metals": {"mode": "project", "after": ["pockets"], "reason": "lee MetalPDB/BioLiP/BioMetAll ya calculados"},
    "pocket_allostery": {"mode": "project", "after": ["pockets"], "reason": "lee PASSer/AlloPred ya calculados"},
    "pocket_evidence": {"mode": "project", "after": ["pockets"], "reason": "integra catálisis/metal/alostería por bolsillo"},
    "pocket_pipeline": {"mode": "project", "after": ["structure_fetch"], "reason": "cadena P2Rank/fpocket→catálisis→metal→alostería"},
    "complexes": {"mode": "core", "after": ["annotation"], "reason": "inferencia por vecindad en el adapter"},
    "gap_context": {"mode": "project", "after": ["metabolism", "regulation", "tf_candidates"], "reason": "necesita gap_target_gene y tablas de operón/complejo"},
    "dna_topology": {"mode": "derived", "after": ["regulation"], "reason": "features de arquitectura del ADN"},
    "dna_architectural": {"mode": "derived", "after": ["tf_candidates", "regulation"], "reason": "NAPs: presencia/ocupación, no unión"},
    "dna_loop": {"mode": "derived", "after": ["dna_topology", "regulation"], "reason": "geometría de pares de sitios; no loop demostrado"},
    "dna_loop_abinitio": {"mode": "derived", "after": ["regulation", "tf_candidates"], "reason": "pares candidatos; no loop demostrado"},
    "dna_binding_proteins": {"mode": "derived", "after": ["regulation", "tf_candidates", "sigma"], "reason": "clasificación funcional de unión al ADN"},
    "dna_supercoiling": {"mode": "project", "after": [], "reason": "módulo en desarrollo; no usar"},
    "metal_regulatory_elements": {"mode": "project", "after": ["regulation", "tf_candidates", "effector_consensus"], "reason": "TFBS de metal; no ChIP"},
    "effector_structure": {"mode": "project", "after": ["pocket_metals", "tf_candidates"], "reason": "efector desde bolsillo; no unión"},
    "regulatory_cycles": {"mode": "project", "after": ["regulon", "effector_consensus", "metabolism"], "reason": "ciclos genéricos; no CASES"},
    "structure_catalog": {"mode": "project", "after": [], "reason": "catálogo de estructuras existentes"},
    "structure_fetch": {"mode": "project", "after": ["structure_catalog", "tf_candidates"], "reason": "descarga cache-first"},
    "metabolic_edges": {"mode": "project", "after": ["annotation"], "reason": "Rhea reacción→metabolito"},
    "transport_edges": {"mode": "project", "after": ["tf_candidates", "effector_consensus"], "reason": "transporte/importe"},
    "pocket_catalog": {"mode": "project", "after": [], "reason": "índice de pockets ya calculados"},
    "substrate_scan": {"mode": "project", "after": [], "reason": "sustratos candidatos; exploratory"},
    "tf_ligand_evidence": {"mode": "project", "after": ["pocket_catalog", "effector_consensus"], "reason": "ligando/metal TF; no unión demostrada"},
    "regulatory_network": {"mode": "project", "after": [], "reason": "conector canónico de nodos/aristas"},
    "de_novo_tfbs": {"mode": "project", "after": ["sigma_general"], "reason": "motivos TREEMM sin TF"},
    "esmfold_queue": {"mode": "project", "after": [], "reason": "cola de plegado"},
    "esmfold_results": {"mode": "project", "after": ["esmfold_queue"], "reason": "ingesta de plegados"},
    "next_analysis": {"mode": "project", "after": ["esmfold_results"], "reason": "recomendación por proteína"},
    "transport_inference": {"mode": "project", "after": ["regulation", "metabolic_edges", "effector_consensus"], "reason": "transporte por evidencia suave"},
    "motif_tf_assignment": {"mode": "project", "after": ["de_novo_tfbs", "sigma_general", "tf_candidates"], "reason": "asignación suave de motivo a TF"},
    "functional_prior": {"mode": "project", "after": ["regulation", "tf_candidates"], "reason": "prior funcional; no CASES"},
    "holo_ligand_evidence": {"mode": "project", "after": ["structure_catalog", "tf_candidates"], "reason": "ligando HETATM; no docking"},
    "sign_normalization": {"mode": "project", "after": ["effector_consensus"], "reason": "separa sign_target/sign_effector"},
    "soft_evidence_consensus": {"mode": "project", "after": [], "reason": "fusión suave; nunca cierra"},
    "evidence_vector_consensus": {"mode": "project", "after": [], "reason": "soporte vectorial; no closed"},
    "condition_edges": {"mode": "project", "after": [], "reason": "condición→TF curada"},
    "ptm_evidence": {"mode": "project", "after": [], "reason": "fosforilación candidata"},
    "ligand_pathway_match": {"mode": "project", "after": [], "reason": "calce ligando–operón; soft_match"},
    "catalog_protein_classifier": {"mode": "project", "after": [], "reason": "modelo de catálogo; benchmark agrupado"},
    "dna_interface_dictionary": {"mode": "project", "after": [], "reason": "contactos PDB; no especificidad"},
    "dna_interface_mapping": {"mode": "project", "after": [], "reason": "mapeo PDB→TF; structural_match"},
    "closure_audit": {"mode": "project", "after": [], "reason": "auditoría; no suma scores"},
    "operon_regulator_candidates": {"mode": "project", "after": [], "reason": "ligandos por operón; theoretical_candidate"},
    "genome_ir": {"mode": "project", "after": [], "reason": "IR único; no crea evidencia"},
    "case_template_transfer": {"mode": "project", "after": [], "reason": "plantillas; no cierra"},
    "gene_symbols": {"mode": "derived", "after": ["annotation"], "reason": "símbolos desde GFF local"},
    "sigma_pwm_learning": {"mode": "derived", "after": ["sigma_general"], "reason": "PWM de novo; no nombra sigma"},
    "prodoric_pwms": {"mode": "project", "after": [], "reason": "PWMs PRODORIC por especie"},
    "effector_regprecise": {"mode": "project", "after": [], "reason": "efectores RegPrecise"},
    "effector_uniprot": {"mode": "project", "after": [], "reason": "efectores UniProt/GO"},
    "broken:dna_loop_discovery": {"mode": "project", "after": [], "reason": "módulo en construcción"},
    "substrate_search": {"mode": "project", "after": [], "reason": "enrutador de sustratos; no docking"},
    "control_loops": {"mode": "project", "after": ["regulation", "tf_candidates", "sigma", "regulon"], "reason": "necesita regulón, sigma y operones precalculados"},
    "mobile": {"mode": "project", "after": ["annotation"], "reason": "panel Pfam y tablas de los 400"},
    "ghost": {"mode": "core", "after": ["annotation"], "reason": "ORFs de novo en el adapter"},
    "taxonomy": {"mode": "project", "after": ["annotation"], "reason": "panel ANI/GTDB precalculado"},
    "membrane": {"mode": "core", "after": ["annotation"], "reason": "hmmscan + panel Pfam en el adapter"},
    "targets": {"mode": "project", "after": ["metabolism"], "reason": "tabla de esencialidad del proyecto"},
    "validation": {"mode": "project", "after": [], "reason": "gold RegulonDB/DBTBS"},
    "metabolic_completeness_audit": {"mode": "project", "after": ["metabolism", "gap_context"], "reason": "audita rutas con tablas de proyecto; no corre sobre FASTA crudo"},
    "autopoiesis_audit": {"mode": "project", "after": ["metabolism", "regulation"], "reason": "audita subsistemas con tablas del proyecto; no corre sobre FASTA crudo"},
    "metabolic_closure_cycle": {"mode": "project", "after": ["metabolic_completeness_audit", "autopoiesis_audit"], "reason": "planifica vacíos y candidatas; el plegado local es opt-in"},
    "autopoiesis_closure_workflow": {"mode": "project", "after": ["metabolic_completeness_audit", "autopoiesis_audit", "metabolic_closure_cycle"], "reason": "flujo automático de auditorías, cierre y plegado opt-in"},
}


def _contract_policy(module) -> dict:
    """Política derivada del contrato cuando no hay política manual."""
    known = {m.id for m in discover()}
    after: list[str] = []
    artifacts = tuple(getattr(module, "consumes", ()) or ()) + \
        tuple(DEFAULT_REGISTRY.documented_consumes(module.id))
    for artifact in artifacts:
        producer = DEFAULT_REGISTRY.producer_of(artifact)
        if producer is None:
            for candidate in discover():
                if artifact in (getattr(candidate, "produces", ()) or ()):
                    producer = candidate.id
                    break
        if producer and producer in known and producer != module.id:
            after.append(producer)
    return {"mode": "project", "after": list(dict.fromkeys(after)),
            "reason": "derivada de consumes/produces; sin política manual"}


def plan() -> list[dict]:
    out = []
    for m in discover():
        policy = FASTA_POLICY.get(m.id)
        if policy is None:
            policy = _contract_policy(m)
        out.append({"id": m.id, "name": m.name, "order": m.order,
                    **policy})
    return sorted(out, key=lambda x: (x["order"], x["id"]))
