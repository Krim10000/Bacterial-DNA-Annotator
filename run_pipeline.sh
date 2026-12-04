#!/usr/bin/env bash
# run_pipeline.sh — orquestador por etapas.
#
# Etapas de datos base y modelo, más el cierre de brechas por dominio:
#   bash run_pipeline.sh closure        # worklist -> scan -> veredictos
#   bash run_pipeline.sh closure 100    # lote de 100 brechas
#
# Nota: tras la reorganización de `scripts/` en subcarpetas, este fichero seguía
# apuntando a las rutas viejas y a `python` del sistema. Ambas cosas corregidas.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
mkdir -p logs reports data/tokenizer data/processed

PY="python"
[ -x ".venv/bin/python" ] && PY=".venv/bin/python"

# Sin argumentos NO se ejecuta todo: se pide la etapa explícita. Evita lanzar
# descargas completas por accidente (pasó dos veces durante el desarrollo).
STAGE="${1:-}"
ARG="${2:-}"
if [ -z "$STAGE" ]; then
  echo "Uso: $0 <etapa>  (usa 'all' para la cadena completa)"
  echo "  datos:  catalog|filter|phylum|sample|download|corpus|step1"
  echo "  modelo: tokenizer|precompute|verify|step2"
  echo "  opera:  tss|rules|rules_all|coverage|hairpins|suspects|sigma|sigma_eval|sigma_features|sigma_multilabel|sigma_modules|sigma_candidates|sigma_validation|sigma_experimental|sigma_control|sigma_cases|sigma_regulon_cases|sigma_tfscan|sigma_cross|sigma_sites|sigma_loops|sigma_partners|closure [top]"
  echo "  cpu:    sigma_kaggler|sigma_structures|sigma_pocket_dict|sigma_local_plddt|sigma_ligand_review|sigma_mapping|sigma_sigma_evidence|sigma_protein_evidence|sigma_context_evidence|sigma_context_cross|sigma_annotations|sigma_complex_manifest|sigma_quaternary|sigma_p2rank|sigma_p2rank_b|sigma_p2rank_c|sigma_p2rank_bc|sigma_complex_inputs|sigma_negative_controls|sigma_complex_scores|protein_cost"
  echo "  red:    census (consulta GEO, requiere internet)"
  echo "  todo:   all"
  exit 1
fi

case "$STAGE" in
  catalog)    "$PY" scripts/data_prep/00_download_catalog.py ;;
  filter)     "$PY" scripts/data_prep/01_filter_candidates.py ;;
  phylum)     "$PY" scripts/data_prep/02_annotate_phylum.py ;;
  sample)     "$PY" scripts/data_prep/03_stratified_sample.py ;;
  download)   "$PY" scripts/data_prep/04_download_fasta.py ;;
  corpus)     "$PY" scripts/data_prep/05_build_corpus.py ;;
  tokenizer)  "$PY" scripts/07_ml/06_train_tokenizer.py ;;
  precompute) "$PY" scripts/07_ml/07_precompute.py ;;
  verify)     "$PY" scripts/07_ml/08_verify_tokenizer.py ;;
  rna)        "$PY" scripts/annotation/18b_rebuild_rna_strand.py ;;
  parse)      "$PY" scripts/annotation/14_parse_gff.py ;;
  closure)    bash scripts/ghost/run_closure_domain.sh "${ARG:-1000}" ;;
  doctor)     "$PY" scripts/00_doctor.py ;;
  tss)
    # unir TSS curados y de alto rendimiento: la regla del promotor gana a todo
    # el resto cuando el dato existe (docs/TSS_FIRST.md)
    "$PY" scripts/validation/build_tss_union.py \
        --curated data/regulondb/tss_k12.tsv \
        --ht data/regulondb/ht/ht_tss.tsv \
        --out data/regulondb/tss_k12_union.tsv ;;
  rules)
    TSSARG=""
    [ -f data/regulondb/tss_k12_union.tsv ] && TSSARG="--tss data/regulondb/tss_k12_union.tsv --gap 99999"
    "$PY" scripts/regulation/rule_operons.py --prom 14 $TSSARG ;;
  suspects)   "$PY" scripts/regulation/operon_suspects.py ;;
  rules_all)  JOBS="${JOBS:-4}" bash scripts/regulation/run_rules_all.sh ;;
  coverage)   "$PY" scripts/validation/coverage_map.py ;;
  sigma)      "$PY" scripts/sigma/10_annotate_sigma.py --all --jobs "${SIGMA_JOBS:-4}"
              "$PY" scripts/sigma/20_group_sigma.py --all --threads "${SIGMA_JOBS:-4}" ;;
  sigma_eval) "$PY" scripts/sigma/50_eval_layers.py --gold-root data/sigma/gold --all ;;
  sigma_features) "$PY" scripts/sigma/60_feature_combinations.py --all --min-support 10 --top 8 ;;
  sigma_multilabel) "$PY" scripts/sigma/74_multilabel.py --all --source promoters --top-k 3 --no-refine ;;
  sigma_modules) "$PY" scripts/sigma/80_build_modules.py --all ;;
  sigma_candidates) "$PY" scripts/sigma/82_select_candidates.py --all --top 15 ;;
  sigma_validation) "$PY" scripts/sigma/83_build_validation_dossier.py --all ;;
  sigma_experimental) "$PY" scripts/sigma/84_design_experimental_plan.py --all ;;
  sigma_control) "$PY" scripts/sigma/90_build_control_graph.py --genome ecoli_k12 ;;
  sigma_cases) "$PY" scripts/sigma/91_annotate_cases.py --genome ecoli_k12 ;;
  sigma_regulon_cases) "$PY" scripts/sigma/92_regulon_cases.py --genome ecoli_k12 ;;
  sigma_tfscan) "$PY" scripts/sigma/93_scan_tf_sites.py --genome ecoli_k12 ;;
  sigma_cross) "$PY" scripts/sigma/94_cross_evidence.py --genome ecoli_k12 ;;
  sigma_sites) "$PY" scripts/sigma/95_site_cases.py --genome ecoli_k12 ;;
  sigma_loops) "$PY" scripts/sigma/97_assemble_pathways.py --genome ecoli_k12 ;;
  sigma_partners) "$PY" scripts/sigma/98_partner_candidates.py --genome ecoli_k12 ;;
  # Cadena CPU de estructura y complejos (docs/PIPELINE_CPU.md). No modela:
  # indexa estructuras, calcula pockets y prepara/ingiere insumos de complejos.
  sigma_kaggler) "$PY" scripts/sigma/99_ingest_kaggler.py ;;
  sigma_structures) "$PY" scripts/sigma/100_enrich_structures.py ;;
  sigma_pocket_dict) "$PY" scripts/sigma/105_build_pocket_dictionary.py ;;
  sigma_local_plddt) "$PY" scripts/sigma/108_local_plddt.py ;;
  sigma_ligand_review) "$PY" scripts/sigma/113_review_ligand_pockets.py ;;
  sigma_mapping) "$PY" scripts/sigma/114_map_uniprot_pdb.py --no-foldseek ;;
  sigma_sigma_evidence) "$PY" scripts/sigma/117_sigma_evidence.py ;;
  sigma_protein_evidence) "$PY" scripts/sigma/119_build_protein_evidence.py ;;
  sigma_context_evidence) "$PY" scripts/sigma/120_build_context_evidence.py ;;
  sigma_context_cross) "$PY" scripts/sigma/121_cross_context_evidence.py ;;
  sigma_annotations) "$PY" scripts/sigma/122_annotate_sigma_sources.py ;;
  sigma_complex_manifest) "$PY" scripts/sigma/123_build_sigma_complex_manifest.py ;;
  sigma_quaternary) "$PY" scripts/sigma/101_quaternary_queue.py ;;
  sigma_p2rank)
    # Tier A con 4 workers. Reanudable: 102 omite las accesiones cuyo
    # *_predictions.csv ya existe (usar --force para recalcular).
    "$PY" scripts/sigma/102_p2rank_batch.py --tier A --jobs 4 ;;
  sigma_p2rank_c)
    "$PY" scripts/sigma/102_p2rank_batch.py --tier C --jobs 8 --missing --limit 20
    ;;
  sigma_p2rank_bc)
    bash scripts/sigma/107_run_b_then_c.sh
    ;;
  sigma_p2rank_b)
    # Opcional, después de A y con la misma mecánica reanudable.
    "$PY" scripts/sigma/102_p2rank_batch.py --tier B --jobs 4 ;;
  sigma_complex_inputs) "$PY" scripts/sigma/103_prepare_complex_inputs.py ;;
  # Perfil de longitud y coste de aminoácidos por proteína y especie
  # (docs/PROTEIN_COST.md). Sólo lee FASTA/TSV; no ejecuta P2Rank.
  protein_cost) "$PY" scripts/genome/123_protein_cost_stats.py ;;
  # Alias histórico; la etapa ya no pertenece a sigma.
  sigma_protein_cost) "$PY" scripts/genome/123_protein_cost_stats.py ;;
  sigma_negative_controls) "$PY" scripts/sigma/106_prepare_negative_controls.py ;;
  sigma_complex_scores)
    # 104 no modela: ingiere ipTM/PAE de AlphaFold-Multimer/Boltz/ColabFold.
    if [ -z "$ARG" ]; then
      echo "Uso: $0 sigma_complex_scores <dir-con-json-de-scores>"
      echo "  ejemplo: $0 sigma_complex_scores out/afm/"
      exit 1
    fi
    [ -e "$ARG" ] || { echo "No existe: $ARG"; exit 1; }
    "$PY" scripts/sigma/104_ingest_complex_scores.py --input "$ARG" ;;
  census)     "$PY" scripts/validation/census_geo.py ;;
  hairpins)   "$PY" scripts/regulation/annotate_hairpins.py --k12 ;;
  components)
    # verdad de referencia + inventario de piezas por operón (RegulonDB)
    "$PY" scripts/validation/regulondb_gt.py --offline
    "$PY" scripts/validation/operon_components.py ;;
  pwms)
    # PWMs de TF y de cajas -10/-35 por sigma desde sitios curados
    "$PY" scripts/validation/build_tf_pwms.py --test --promoters ;;
  step1)
    for s in catalog filter phylum sample download; do
      echo "=== $s ==="; "$PY" scripts/data_prep/0*_${s}*.py
    done ;;
  step2)
    echo "=== corpus ===";     "$PY" scripts/data_prep/05_build_corpus.py
    echo "=== tokenizer ===";  "$PY" scripts/07_ml/06_train_tokenizer.py
    echo "=== precompute ==="; "$PY" scripts/07_ml/07_precompute.py
    echo "=== verify ===";     "$PY" scripts/07_ml/08_verify_tokenizer.py ;;
  all)
    echo "=== step1 ==="; bash "$0" step1
    echo "=== step2 ==="; bash "$0" step2 ;;
  *)
    echo "Uso: $0 [catalog|filter|phylum|sample|download|corpus|tokenizer|"
    echo "          precompute|verify|rna|parse|sigma|sigma_eval|sigma_features|sigma_multilabel|sigma_modules|sigma_candidates|sigma_validation|sigma_experimental|sigma_control|sigma_cases|sigma_regulon_cases|sigma_tfscan|sigma_cross|sigma_sites|sigma_loops|sigma_partners|closure [top]|components|pwms|"
    echo "          sigma_kaggler|sigma_structures|sigma_pocket_dict|sigma_local_plddt|sigma_ligand_review|sigma_mapping|sigma_sigma_evidence|sigma_quaternary|sigma_p2rank|sigma_p2rank_b|sigma_p2rank_c|sigma_p2rank_bc|sigma_complex_inputs|sigma_negative_controls|sigma_complex_scores|"
    echo "          step1|step2|all]"
    exit 1 ;;
esac
