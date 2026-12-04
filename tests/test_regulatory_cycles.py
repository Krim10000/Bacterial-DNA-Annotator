"""Pruebas sintéticas de ``regulatory_cycles``.

No usan red, ``data/`` real, ``CASES`` ni RegulonDB GT como entrada. Cada
prueba construye su propio genoma mínimo en ``tmp_path``.

Las pruebas específicas de AraC/CRP/TrpR usan un fixture Rhea mínimo con
sustratos/productos reales de ``rhea_participants.tsv`` (2.7.1.16 consume
ribulosa, 2.4.2.8 no produce cAMP, 4.2.1.20 sí produce triptófano) y una tabla
de transporte mínima. No hay listas de casos en el código.
"""
from __future__ import annotations

import csv
import json
import shutil
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.regulatory_cycles import module as rc_module
from modules.regulatory_cycles.graph import (
    Graph,
    benchmark_gt,
    classify_cycle,
    normalize_metabolite,
)
from modules.regulatory_cycles.module import (
    CYCLE_COLUMNS,
    CYCLE_EDGE_COLUMNS,
    CYCLE_MISSING_COLUMNS,
    build,
)


def _write(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def _fixture(tmp_path: Path) -> tuple[Path, Path]:
    """Genoma sintético genérico con los tipos de ciclo del contrato."""
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / "g"
    reg.mkdir(parents=True)
    edges = [
        {"tf": "A", "target_operon": "O1", "target_label": "O1",
         "sign": "-", "source": "documented", "status": "validated",
         "target_genes": "gA", "evidence": "synthetic documented"},
        {"tf": "B", "target_operon": "O1", "target_label": "O1",
         "sign": "+", "source": "documented", "status": "validated",
         "target_genes": "gA", "evidence": "synthetic documented"},
        {"tf": "A", "target_operon": "O2", "target_label": "O2",
         "sign": "+", "source": "documented", "status": "validated",
         "target_genes": "gB", "evidence": "synthetic documented"},
        {"tf": "A", "target_operon": "O3", "target_label": "O3",
         "sign": "+", "source": "motif", "status": "consensus",
         "target_genes": "gA", "evidence": "synthetic motif"},
        {"tf": "C", "target_operon": "O1", "target_label": "O1",
         "sign": "", "source": "motif", "status": "consensus",
         "target_genes": "gA", "evidence": "synthetic unknown sign"},
        {"tf": "D", "target_operon": "O2", "target_label": "O2",
         "sign": "+", "source": "motif", "status": "consensus",
         "target_genes": "gB", "evidence": "synthetic motif"},
    ]
    _write(reg / "regulon.json",
           json.dumps({"genome": "g", "edges": edges}))
    _write(reg / "operon_genes.tsv",
           "operon_id\tposition\tgene_id\tgene_name\n"
           "O1\t1\tgA\tA\n"
           "O2\t1\tgB\tB\n"
           "O3\t1\tgA\tA\n")
    _write(reg / "genes.tsv",
           "genome\tgene_id\tlocus_tag\tgene_name\tec\tproduct\tstatus\n"
           "g\tgA\tb1\tA\t1.1.1.1\tenzyme A\tvalidated\n"
           "g\tgB\tb2\tB\t2.2.2.2\tenzyme B\tvalidated\n")
    _write(reg / "operons.tsv",
           "operon_id\tlabel\tgenes\tgene_names\n"
           "O1\tO1\tgA\tA\n"
           "O2\tO2\tgB\tB\n"
           "O3\tO3\tgA\tA\n")
    # Sigma en la ubicación real data/sigma/<genoma>/.
    _write(data / "sigma" / "g" / "sigma_promoters.tsv",
           "genome\toperon_id\toperon_label\tsigma\tstatus\n"
           "g\tO1\tO1\tsigma70\tassigned\n"
           "g\tO3\tO3\tsigma70\tassigned\n")
    _write(data / "metabolism" / "curated_pathways" / "g" /
           "curated_pathways.tsv",
           "genome\tpathway_id\tpathway\ttarget_id\ttarget\tstep_ec\t"
           "priority\tevidence\n"
           "g\tp1\tpathway 1\tm1\tM1\t1.1.1.1\tP1\tcurated\n"
           "g\tp2\tpathway 2\tm2\tM2\t2.2.2.2\tP1\tcurated\n")
    # Target table global: misma ruta EC→metabolito, otra fuente.
    _write(data / "metabolism" / "targets" / "targets.tsv",
           "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec\n"
           "m2\tmap1\tpathway 2\tM2\tcore\tP1\t\t2.2.2.2\n")
    _write(out / "effector_consensus" / "g" / "tf_effector_edges.tsv",
           "genome\ttf\teffector\teffector_type\tsign\tcondition\t"
           "claim_level\tstatus\tsources\tevidence\tpmid\tconflict\n"
           "g\tA\tM1\tmetabolite\t-\t\tcurated_reference\tconsensus\t"
           "curated\tcurated\t\t\n"
           "g\tB\tM1\tmetabolite\t-\t\tcurated_reference\tconsensus\t"
           "curated\tcurated\t\t\n"
           "g\tC\tM2\tmetabolite\t-\t\tcontext_candidate\tconsensus\t"
           "pathways\tcontext\t\t\n"
           "g\tD\tM2\tmetabolite\t\t\tcontext_candidate\tconsensus\t"
           "pathways\tcontext\t\t\n"
           "g\tE\tstress\tcondition\t+\tstress\tcontext_candidate\t"
           "consensus\tpathways\tcontext\t\t\n")
    return data, out


def _rhea_fixture(tmp_path: Path) -> tuple[Path, Path]:
    """Fixture mínimo AraC/CRP/TrpR/FNR con Rhea y transporte sintéticos."""
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / "g"
    reg.mkdir(parents=True)
    edges = [
        {"tf": "AraC", "target_operon": "O_ara", "target_label": "araBAD",
         "sign": "-", "source": "documented", "status": "validated"},
        {"tf": "CRP", "target_operon": "O_hpt", "target_label": "hpt",
         "sign": "+", "source": "documented", "status": "validated"},
        {"tf": "TrpR", "target_operon": "O_trp", "target_label": "trpLEDCBA",
         "sign": "-", "source": "documented", "status": "validated"},
        {"tf": "FNR", "target_operon": "O_fnr", "target_label": "fnr",
         "sign": "+", "source": "documented", "status": "validated"},
    ]
    _write(reg / "regulon.json",
           json.dumps({"genome": "g", "edges": edges}))
    _write(reg / "operon_genes.tsv",
           "operon_id\tposition\tgene_id\tgene_name\n"
           "O_ara\t1\tNP_B\taraB\n"
           "O_ara\t2\tNP_A\taraA\n"
           "O_hpt\t1\tNP_H\thpt\n"
           "O_trp\t1\tNP_E\ttrpE\n"
           "O_trp\t2\tNP_TA\ttrpA\n"
           "O_fnr\t1\tNP_F\tfnr\n")
    _write(reg / "operons.tsv",
           "operon_id\tlabel\tgenes\tgene_names\n"
           "O_ara\taraBAD\tNP_B,NP_A\taraB,araA\n"
           "O_hpt\thpt\tNP_H\thpt\n"
           "O_trp\ttrpLEDCBA\tNP_E,NP_TA\ttrpE,trpA\n"
           "O_fnr\tfnr\tNP_F\tfnr\n")
    _write(reg / "genes.tsv",
           "genome\tgene_id\tlocus_tag\tgene_name\tec\tacc\tproduct\tstatus\n"
           "g\tNP_B\tb0063\taraB\t2.7.1.16\tP08204\tribulokinase\tvalidated\n"
           "g\tNP_A\tb0062\taraA\t5.3.1.4\tP08202\tL-arabinose "
           "isomerase\tvalidated\n"
           "g\tNP_H\tb0125\thpt\t2.4.2.8\tP0A9M3\thypoxanthine "
           "phosphoribosyltransferase\tvalidated\n"
           "g\tNP_E\tb1264\ttrpE\t4.1.3.27\tP00895\tanthranilate "
           "synthase\tvalidated\n"
           "g\tNP_TA\tb1260\ttrpA\t4.1.2.8\tTRPA\ttryptophan synthase "
           "alpha\tvalidated\n"
           "g\tNP_C\tb3806\tcyaA\t4.6.1.1\tP00936\tadenylate "
           "cyclase\tvalidated\n"
           "g\tNP_F\tb1334\tfnr\t\tFNR\tFNR\tvalidated\n")
    rhea = data / "metabolism" / "tsv"
    _write(rhea / "rhea2ec.tsv",
           "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
           "17601\tUN\t17601\t2.7.1.16\n"
           "14821\tUN\t14821\t5.3.1.4\n"
           "17973\tUN\t17973\t2.4.2.8\n"
           "21732\tUN\t21732\t4.1.3.27\n"
           "10532\tUN\t10532\t4.2.1.20\n"
           "15389\tUN\t15389\t4.6.1.1\n")
    _write(rhea / "rhea_participants.tsv",
           "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
           "17601\tUN\tsubstrates\tCHEBI:16880\tfalse\t17601\n"
           "17601\tUN\tsubstrates\tCHEBI:30616\tfalse\t17601\n"
           "17601\tUN\tproducts\tCHEBI:58226\tfalse\t17601\n"
           "17601\tUN\tproducts\tCHEBI:456216\tfalse\t17601\n"
           "14821\tUN\tsubstrates\tCHEBI:40886\tfalse\t14821\n"
           "14821\tUN\tproducts\tCHEBI:16880\tfalse\t14821\n"
           "17973\tUN\tsubstrates\tCHEBI:58053\tfalse\t17973\n"
           "17973\tUN\tsubstrates\tCHEBI:33019\tfalse\t17973\n"
           "17973\tUN\tproducts\tCHEBI:17368\tfalse\t17973\n"
           "17973\tUN\tproducts\tCHEBI:58017\tfalse\t17973\n"
           "21732\tUN\tsubstrates\tCHEBI:29748\tfalse\t21732\n"
           "21732\tUN\tsubstrates\tCHEBI:58359\tfalse\t21732\n"
           "21732\tUN\tproducts\tCHEBI:16567\tfalse\t21732\n"
           "10532\tUN\tsubstrates\tCHEBI:33384\tfalse\t10532\n"
           "10532\tUN\tsubstrates\tCHEBI:58866\tfalse\t10532\n"
           "10532\tUN\tproducts\tCHEBI:57912\tfalse\t10532\n"
           "15389\tUN\tsubstrates\tCHEBI:30616\tfalse\t15389\n"
           "15389\tUN\tproducts\tCHEBI:58165\tfalse\t15389\n")
    _write(rhea / "chebiId_name.tsv",
           "CHEBI:16880\tL-ribulose\n"
           "CHEBI:30616\tATP\n"
           "CHEBI:58226\tL-ribulose 5-phosphate\n"
           "CHEBI:456216\tADP\n"
           "CHEBI:40886\tbeta-L-arabinopyranose\n"
           "CHEBI:58053\tIMP\n"
           "CHEBI:33019\tdiphosphate\n"
           "CHEBI:17368\thypoxanthine\n"
           "CHEBI:58017\t5-phospho-alpha-D-ribose 1-diphosphate\n"
           "CHEBI:29748\tchorismate\n"
           "CHEBI:58359\tL-glutamine\n"
           "CHEBI:16567\tanthranilate\n"
           "CHEBI:33384\tL-serine\n"
           "CHEBI:58866\t1-C-(indol-3-yl)glycerol 3-phosphate\n"
           "CHEBI:57912\tL-tryptophan\n"
           "CHEBI:58165\t3',5'-cyclic AMP\n"
           "CHEBI:17535\tL-arabinose\n")
    _write(rhea / "rhea2uniprot_sprot.tsv",
           "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
           "17601\tUN\t17601\tP08204\n"
           "14821\tUN\t14821\tP08202\n"
           "17973\tUN\t17973\tP0A9M3\n"
           "21732\tUN\t21732\tP00895\n"
           "10532\tUN\t10532\tTRPA\n"
           "15389\tUN\t15389\tP00936\n")
    _write(data / "metabolism" / "transport_evidence.tsv",
           "genome\tgap\tchebi\ttransport_rhea\ttransporter_acc\n"
           "g\tL-arabinose\tCHEBI:17535\tRHEA:30007\tT_ARA\n")
    _write(out / "effector_consensus" / "g" / "tf_effector_edges.tsv",
           "genome\ttf\teffector\teffector_type\tsign\tcondition\t"
           "claim_level\tstatus\tsources\tevidence\tpmid\tconflict\n"
           "g\tAraC\tArabinose\tmetabolite\t-\t\tcurated_reference\t"
           "consensus\tcurated\tcurated\t\t\n"
           "g\tCRP\tcAMP\tmetabolite\t+\t\tcurated_reference\t"
           "consensus\tcurated\tcurated\t\t\n"
           "g\tCRP\tcyclic-AMP\tmetabolite\t+\t\tcurated_reference\t"
           "consensus\tcurated\tcurated\t\t\n"
           "g\tTrpR\tL-tryptophan\tmetabolite\t-\t\tcurated_reference\t"
           "consensus\tcurated\tcurated\t\t\n"
           "g\tTrpR\tTryptophan\tmetabolite\t-\t\tcurated_reference\t"
           "consensus\tcurated\tcurated\t\t\n"
           "g\tFNR\tOxygen\tcondition\t+\tOxygen\tcurated_reference\t"
           "consensus\tcurated\tcurated\t\t\n")
    return data, out


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _run(tmp_path: Path, options: dict | None = None):
    data, out = _fixture(tmp_path)
    mod = get("regulatory_cycles")
    assert mod is not None
    config = dict(mod.defaults())
    config.update(options or {})
    ctx = RunContext(data, out, config)
    result = mod.run(ctx, "g")
    assert result.ok, result.error
    return result, data, out


def _run_rhea(tmp_path: Path, options: dict | None = None,
              transport: bool = True):
    data, out = _rhea_fixture(tmp_path)
    if not transport:
        (data / "metabolism" / "transport_evidence.tsv").unlink()
    mod = get("regulatory_cycles")
    assert mod is not None
    config = dict(mod.defaults())
    config.update(options or {})
    ctx = RunContext(data, out, config)
    result = mod.run(ctx, "g")
    assert result.ok, result.error
    return result, data, out


def _drop_raw_rhea(data: Path) -> None:
    """Elimina el Rhea crudo para demostrar que la tabla se reutiliza."""
    rhea = data / "metabolism" / "tsv"
    for path in rhea.iterdir():
        path.unlink()
    rhea.rmdir()


def _write_metabolic_edges(out: Path, rows: list[str]) -> None:
    _write(
        out / "metabolic_edges" / "g" / "reaction_metabolite.tsv",
        "genome\tgene\tprotein_id\tec\trhea_id\treaction_id\tdirection\t"
        "metabolite\trole\tsource\tevidence\tstatus\n"
        + "\n".join(rows) + "\n")


def _write_transport_edges(out: Path, rows: list[str]) -> None:
    _write(
        out / "transport_edges" / "g" / "transport_edges.tsv",
        "genome\tgene\tprotein_id\tmetabolite\tdirection\ttransporter\t"
        "rhea_id\tsource\tevidence\tstatus\n"
        + "\n".join(rows) + "\n")


def test_reuses_metabolic_edges_without_rhea(tmp_path: Path):
    """Si existe reaction_metabolite.tsv no se relee Rhea crudo."""
    data, out = _rhea_fixture(tmp_path)
    _drop_raw_rhea(data)
    _write_metabolic_edges(out, [
        "g\ttrpA\tNP_TA\t4.2.1.20\tRHEA:10532\tRHEA:10532\tUN\t"
        "L-tryptophan\tproduct\tsynthetic\trhea=RHEA:10532\tedge",
        "g\ttrpA\tNP_TA\t4.2.1.20\tRHEA:10532\tRHEA:10532\tUN\t"
        "L-serine\tconsume\tsynthetic\trhea=RHEA:10532\tconsume",
        "g\ttrpE\tNP_E\t4.1.3.27\tRHEA:21732\tRHEA:21732\tUN\t"
        "anthranilate\tproduct\tsynthetic\trhea=RHEA:21732\tedge",
        "g\taraB\tNP_B\t2.7.1.16\tRHEA:17601\tRHEA:17601\tUN\t"
        "D-ribulose 5-phosphate\tproduct\tsynthetic\trhea=RHEA:17601\tedge",
        "g\taraB\tNP_B\t2.7.1.16\tRHEA:17601\tRHEA:17601\tUN\t"
        "L-arabinose\tconsume\tsynthetic\trhea=RHEA:17601\tconsume",
        "g\taraA\tNP_A\t5.3.1.4\tRHEA:14821\tRHEA:14821\tUN\t"
        "L-ribulose\tproduct\tsynthetic\trhea=RHEA:14821\tedge",
        "g\thpt\tNP_H\t2.4.2.8\tRHEA:17973\tRHEA:17973\tUN\t"
        "hypoxanthine\tproduct\tsynthetic\trhea=RHEA:17973\tedge",
        "g\tcyaA\tNP_C\t4.6.1.1\tRHEA:15389\tRHEA:15389\tUN\t"
        "3',5'-cyclic AMP\tproduct\tsynthetic\trhea=RHEA:15389\tedge",
        # Fila de otro genoma: no debe entrar.
        "other\ttrpA\tNP_TA\t4.2.1.20\tRHEA:10532\tRHEA:10532\tUN\t"
        "L-tryptophan\tproduct\tsynthetic\trhea=RHEA:10532\tedge",
        # Producto inválido (status distinto de edge): se omite.
        "g\ttrpA\tNP_TA\t4.2.1.20\tRHEA:10532\tRHEA:10532\tUN\t"
        "bogus\tproduct\tsynthetic\trhea=RHEA:10532\tconsume",
        # Producto de reacción de transporte: no es biosíntesis.
        "g\tpyrF\tNP_P\t4.1.1.23\tRHEA:99999\tRHEA:99999\tUN\t"
        "uracil\tproduct\tsynthetic\ttransport=true\ttransport_reaction",
    ])
    result = build(data, out, "g")
    summary = result["summary"]
    graph = result["graph"]
    assert summary["inputs"]["metabolic_edges_source"] == "reused"
    assert summary["inputs"]["transport_edges_source"] == "computed"
    assert summary["inputs"]["metabolic_edges"]["n_used"] >= 9
    assert summary["inputs"]["metabolic_edges"]["n_skipped"] >= 1
    assert summary["inputs"]["metabolic_edges"]["n_transport_reactions"] == 1
    # Sin Rhea crudo: el catálogo queda vacío y no se emite la advertencia.
    assert summary["inputs"]["rhea"]["n_relevant_masters"] == 0
    assert summary["inputs"]["rhea"]["source"] == "reused_via_metabolic_edges"
    assert not any("Sin rhea_participants" in warning
                   for warning in summary["warnings"])
    # Solo role=product/status=edge crea reacción→metabolito.
    assert "L-tryptophan" in graph.reaction_products["4.2.1.20"]
    assert "L-serine" not in graph.reaction_products["4.2.1.20"]
    assert "L-serine" in graph.reaction_substrates["4.2.1.20"]
    # La reacción de transporte registra el producto para diagnóstico, pero
    # no publica reaction→metabolite ni crea el nodo metabolito.
    assert not any(edge.type == "reaction_metabolite"
                   and edge.source == "reaction:4.1.1.23"
                   for edge in graph.edges)
    assert graph.find_metabolite("uracil") == ""
    assert graph.find_metabolite("bogus") == ""
    # Los ciclos actuales se conservan con el reuso.
    trpr = [cycle for cycle in result["cycles"]
            if cycle.tf == "TrpR"
            and cycle.cycle_type == "feedback_metabolic"]
    assert trpr and trpr[0].status == "topological_candidate"
    for tf in ("AraC", "CRP"):
        cycle = next(cycle for cycle in result["cycles"] if cycle.tf == tf)
        assert cycle.status == "incomplete"
    fnr = [cycle for cycle in result["cycles"] if cycle.tf == "FNR"]
    assert any(cycle.cycle_type == "redox_sensing"
               and cycle.status == "incomplete" for cycle in fnr)


def test_reuses_transport_edges_only_reviewed_import(tmp_path: Path):
    """Solo reviewed+import crea environment→metabolito desde la tabla."""
    data, out = _rhea_fixture(tmp_path)
    _write_transport_edges(out, [
        "g\tT_ARA\tT_ARA\tL-arabinose\timport\tT_ARA\tRHEA:30007\t"
        "synthetic\treviewed import\ttransport_reviewed",
        "g\tT_CAMP\tT_CAMP\tcAMP\ttransport\tT_CAMP\tRHEA:99998\t"
        "synthetic\treviewed transport\ttransport_reviewed",
        "g\tT_TRP\tT_TRP\tL-tryptophan\timport\tT_TRP\tRHEA:99997\t"
        "synthetic\treaction only\ttransport_reaction_only",
        "g\t\t\tUracil\timport\t\t\t"
        "synthetic\tno effector\ttransport_reviewed",
        "other\tT_ARA\tT_ARA\tL-arabinose\timport\tT_ARA\tRHEA:30007\t"
        "synthetic\totro genoma\ttransport_reviewed",
    ])
    result = build(data, out, "g")
    summary = result["summary"]
    graph = result["graph"]
    assert summary["inputs"]["metabolic_edges_source"] == "computed"
    assert summary["inputs"]["transport_edges_source"] == "reused"
    assert summary["inputs"]["transport_edges"]["n_edges"] == 1
    assert summary["inputs"]["transport_edges"]["n_reviewed_import"] == 1
    env_edges = [edge for edge in graph.edges
                 if edge.type == "transport_metabolite"]
    assert len(env_edges) == 1
    assert normalize_metabolite(graph.label(env_edges[0].target)) == \
        normalize_metabolite("L-arabinose")
    # Estados conservados sin inventar importe ni nodo para no-efectores.
    assert graph.transport_status[
        normalize_metabolite("cAMP")] == "transport_reviewed_not_import"
    assert graph.transport_status[
        normalize_metabolite("L-tryptophan")] == "transport_reaction_only"
    assert graph.find_metabolite("Uracil") == ""
    trpr = [cycle for cycle in result["cycles"]
            if cycle.tf == "TrpR"
            and cycle.cycle_type == "feedback_metabolic"]
    assert trpr and trpr[0].status == "topological_candidate"
    arac = next(cycle for cycle in result["cycles"] if cycle.tf == "AraC")
    assert arac.cycle_type == "sensing_transport"
    assert arac.status == "incomplete"
    crp = next(cycle for cycle in result["cycles"] if cycle.tf == "CRP")
    assert crp.status == "incomplete"
    fnr = [cycle for cycle in result["cycles"] if cycle.tf == "FNR"]
    assert any(cycle.cycle_type == "redox_sensing"
               and cycle.status == "incomplete" for cycle in fnr)


def test_module_contract():
    mod = get("regulatory_cycles")
    assert mod is not None
    assert mod.id == "regulatory_cycles"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.run_fn is not None
    assert mod.status_fn is not None
    assert mod.selftest_fn is not None
    assert mod.docs == "modules/regulatory_cycles/README.md"
    keys = {option.key for option in mod.options}
    assert {"max_cycles", "max_depth", "include_feed_forward",
            "include_incomplete", "use_rhea_participants",
            "include_transport", "include_condition_sensing",
            "benchmark_gt"} <= keys
    assert not hasattr(rc_module, "CASES")


def test_status_requires_regulon(tmp_path: Path):
    mod = get("regulatory_cycles")
    empty = tmp_path / "empty"
    empty.mkdir()
    assert mod.status(empty).available is False
    data, _ = _fixture(tmp_path)
    assert mod.status(data).available is True


def test_synthetic_cycles_end_to_end(tmp_path: Path):
    result, data, _ = _run(tmp_path)
    rows = _rows(result.outputs["cycles"])
    edge_rows = _rows(result.outputs["cycle_edges"])
    missing_rows = _rows(result.outputs["cycle_missing"])
    summary = json.loads(result.outputs["summary"].read_text(
        encoding="utf-8"))

    assert tuple(rows[0]) == CYCLE_COLUMNS
    assert tuple(edge_rows[0]) == CYCLE_EDGE_COLUMNS
    assert tuple(missing_rows[0]) == CYCLE_MISSING_COLUMNS
    assert len(rows) == summary["n_rows"]
    assert len(edge_rows) == summary["n_cycle_edges"]
    assert len(missing_rows) == summary["n_missing"]
    assert len(edge_rows) == sum(int(row["n_edges"]) for row in rows)

    types = {row["cycle_type"] for row in rows}
    assert {"autoregulation", "feedback_metabolic", "feed_forward",
            "incomplete"} <= types

    metabolic = [row for row in rows
                 if row["cycle_type"] == "feedback_metabolic"]
    positive = [row for row in metabolic if row["sign_product"] == "+"]
    negative = [row for row in metabolic if row["sign_product"] == "-"]
    assert positive and negative

    auto = [row for row in rows
            if row["cycle_type"] == "autoregulation"
            and "operon:O1" in row["nodes"]]
    assert auto
    assert auto[0]["n_edges"] == "3"
    assert auto[0]["nodes"].startswith("tf:A → operon:O1 → gene:gA → tf:A")
    assert auto[0]["status"] == "topological_candidate"

    ffl = [row for row in rows if row["cycle_type"] == "feed_forward"]
    assert ffl
    assert ffl[0]["n_edges"] == "5"
    assert "tf:A" in ffl[0]["nodes"] and "tf:B" in ffl[0]["nodes"]
    assert "operon:O1" in ffl[0]["nodes"]
    assert summary["search"]["feed_forward"]["coherence"].get(
        "incoherent", 0) >= 1

    # D cierra el lazo metabólico pero su efector no tiene signo: la estructura
    # está completa y el signo queda desconocido, no se marca incompleto.
    incomplete_d = [row for row in rows
                    if row["cycle_type"] == "feedback_metabolic"
                    and row["tf"] == "D"]
    assert incomplete_d
    assert "signo:" in incomplete_d[0]["missing"]
    assert incomplete_d[0]["status"] == "topological_candidate"
    incomplete_c = [row for row in rows
                    if row["cycle_type"] == "incomplete"
                    and row["tf"] == "C" and row["metabolite"] == "M2"]
    assert incomplete_c
    assert "reaction->metabolite" in incomplete_c[0]["missing"]
    # A sí produce M1 en O1/O3: no se emite un incompleto por O2.
    assert not any(row["cycle_type"] == "incomplete"
                   and row["tf"] == "A" and row["metabolite"] == "M1"
                   for row in rows)

    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["benchmark_gt"]["enabled"] is False
    # Sin tablas nuevas se usa el cálculo interno (Rhea crudo).
    assert summary["inputs"]["metabolic_edges_source"] == "computed"
    assert summary["inputs"]["transport_edges_source"] == "computed"
    assert summary["benchmark_gt"]["used_as_input"] is False
    assert summary["inputs"]["effector_consensus"]["present"] is True
    assert summary["inputs"]["effector_consensus"]["n_used"] >= 1
    assert summary["inputs"]["sigma_promoters"]["present"] is True
    assert summary["inputs"]["sigma_promoters"]["path"].endswith(
        "data/sigma/g/sigma_promoters.tsv")
    target_tables = summary["inputs"]["target_tables"]
    assert target_tables and target_tables[0]["n_rows"] == 1
    assert summary["graph"]["by_edge_type"]["condition_tf"] == 1
    assert summary["graph"]["by_edge_type"]["gene_tf"] >= 1
    assert summary["n_missing_cycles"] >= 1
    assert data.exists()


def test_rhea_arac_crp_trpr_end_to_end(tmp_path: Path):
    result, data, _ = _run_rhea(tmp_path)
    rows = _rows(result.outputs["cycles"])
    summary = json.loads(result.outputs["summary"].read_text(
        encoding="utf-8"))
    by_tf = {row["tf"]: row for row in rows}

    # TrpR: la reacción correcta es 4.2.1.20 (triptófano sintasa), no
    # 4.1.3.27 (antranilato sintasa), y el lazo cierra.
    trpr = [row for row in rows
            if row["tf"] == "TrpR"
            and row["cycle_type"] == "feedback_metabolic"]
    assert trpr
    assert trpr[0]["enzyme"] == "4.2.1.20"
    assert "L-tryptophan" in trpr[0]["metabolite"] \
        or "Tryptophan" in trpr[0]["metabolite"]
    assert trpr[0]["status"] == "topological_candidate"
    assert not any(row["cycle_type"] == "incomplete"
                   and row["tf"] == "TrpR" for row in rows)

    # AraC: 2.7.1.16 consume ribulosa, no produce arabinosa; el origen es
    # transporte/importe.
    arac = by_tf["AraC"]
    assert arac["cycle_type"] == "sensing_transport"
    assert "2.7.1.16" in arac["missing"]
    assert "no produce" in arac["missing"]
    assert "ribulose" in arac["missing"].casefold()
    assert "transporte" in arac["missing"].casefold()

    # CRP: 2.4.2.8 (HPRT) no produce cAMP; el productor global es cyaA
    # (4.6.1.1), fuera del operón hpt.
    crp = by_tf["CRP"]
    assert crp["cycle_type"] == "incomplete"
    assert "2.4.2.8" in crp["missing"]
    assert "hypoxanthine" in crp["missing"].casefold()
    assert "cyaA" in crp["missing"]
    assert "4.6.1.1" in crp["missing"]
    assert "global_source" in crp["missing"]

    # FNR/oxígeno se declara redox, no feedback negativo.
    fnr = by_tf["FNR"]
    assert fnr["cycle_type"] == "redox_sensing"
    assert "environment->condition" in fnr["missing"]

    assert summary["inputs"]["metabolic_edges_source"] == "computed"
    assert summary["inputs"]["transport_edges_source"] == "computed"
    assert summary["n_feedback_metabolic"] == 1
    assert summary["n_sensing_transport"] == 1
    assert summary["n_redox_sensing"] == 1
    assert summary["n_incomplete"] == 1
    assert summary["graph"]["by_edge_type"]["transport_metabolite"] >= 1
    assert summary["inputs"]["rhea"]["n_products"] >= 4
    assert summary["inputs"]["rhea"]["n_global_producer_metabolites"] >= 1
    assert summary["inputs"]["transport"]["checked"] is True
    assert data.exists()


def test_global_source_and_no_cases(tmp_path: Path):
    data, out = _rhea_fixture(tmp_path)
    result = build(data, out, "g")
    graph = result["graph"]
    # cyaA no está en el operón hpt, pero la fuente global lo detecta.
    producers = graph.metabolite_producers.get(
        normalize_metabolite("cAMP"), [])
    assert any(entry["gene"] == "cyaA" and entry["ec"] == "4.6.1.1"
               for entry in producers)
    # trpA/trpB llegan a 4.2.1.20 por accesión UniProt, no por EC anotada.
    assert "4.2.1.20" in graph.reaction_products
    assert "L-tryptophan" in graph.reaction_products["4.2.1.20"]
    assert not hasattr(rc_module, "CASES")
    summary = result["summary"]
    assert summary["benchmark_gt"]["used_as_input"] is False
    assert data.exists()


def test_transport_absent_is_not_checked(tmp_path: Path):
    result, _, _ = _run_rhea(tmp_path, transport=False)
    rows = _rows(result.outputs["cycles"])
    arac = next(row for row in rows if row["tf"] == "AraC")
    assert arac["cycle_type"] == "incomplete"
    assert "not_checked" in arac["missing"]
    summary = json.loads(result.outputs["summary"].read_text(
        encoding="utf-8"))
    assert summary["graph"]["n_transport_edges"] == 0
    assert summary["inputs"]["transport"]["checked"] is False
    assert summary["inputs"]["transport_edges_source"] == "computed"


def test_metabolite_aliases_merge_effector_spellings():
    assert normalize_metabolite("cAMP") == normalize_metabolite(
        "cyclic-AMP") == normalize_metabolite("3',5'-cyclic AMP")
    assert normalize_metabolite("L-tryptophan") == normalize_metabolite(
        "Tryptophan")
    assert normalize_metabolite("beta-L-arabinopyranose") == \
        normalize_metabolite("Arabinose")


def test_classify_condition_sensing_is_not_feedback_negative():
    graph = Graph()
    condition = graph.add_condition("Oxygen")
    tf = graph.add_tf("FNR")
    operon = graph.add_node("operon:O1", "operon", "O1")
    gene = graph.add_node("gene:g1", "gene", "g1")
    edges = (
        graph.add_edge(condition, tf, "condition_tf", sign="+",
                       status="curated_reference",
                       claim_level="curated_reference"),
        graph.add_edge(tf, operon, "tf_operon", sign="+",
                       status="documented", claim_level="documented"),
        graph.add_edge(operon, gene, "operon_gene", sign="+",
                       status="structural", claim_level="structural"),
        graph.add_edge(gene, tf, "gene_tf", sign="+",
                       status="annotation", claim_level="structural"),
    )
    cycle = classify_cycle(graph, (condition, tf, operon, gene), edges)
    assert cycle.cycle_type == "redox_sensing"
    assert cycle.cycle_type != "feedback_negative"

    graph2 = Graph()
    condition2 = graph2.add_condition("Envelope stress")
    tf2 = graph2.add_tf("CpxR")
    operon2 = graph2.add_node("operon:O2", "operon", "O2")
    gene2 = graph2.add_node("gene:g2", "gene", "g2")
    edges2 = (
        graph2.add_edge(condition2, tf2, "condition_tf", sign="+",
                        status="curated_reference",
                        claim_level="curated_reference"),
        graph2.add_edge(tf2, operon2, "tf_operon", sign="+",
                        status="documented", claim_level="documented"),
        graph2.add_edge(operon2, gene2, "operon_gene", sign="+",
                        status="structural", claim_level="structural"),
        graph2.add_edge(gene2, tf2, "gene_tf", sign="+",
                        status="annotation", claim_level="structural"),
    )
    cycle2 = classify_cycle(graph2, (condition2, tf2, operon2, gene2),
                            edges2)
    assert cycle2.cycle_type == "sensing_environment"


def test_options_disable_feed_forward_and_incomplete(tmp_path: Path):
    result, _, _ = _run(tmp_path, {
        "include_feed_forward": False,
        "include_incomplete": False,
    })
    rows = _rows(result.outputs["cycles"])
    assert rows
    assert all(row["cycle_type"] in {
        "autoregulation", "feedback_metabolic", "feedback_regulatory",
        "incomplete"} for row in rows)
    assert not any(row["cycle_type"] == "feed_forward" for row in rows)
    summary = json.loads(result.outputs["summary"].read_text(
        encoding="utf-8"))
    assert summary["n_feed_forward"] == 0
    # include_incomplete apaga lazos abiertos; un ciclo cerrado sin signo
    # sigue siendo feedback_metabolic con estado incompleto y su faltante.
    assert summary["n_feedback_metabolic"] >= 1
    missing = _rows(result.outputs["cycle_missing"])
    assert all(row["missing_type"] in {"signo", "conflicto"}
               for row in missing)
    assert not any(row["missing_type"] in {
        "reaction->metabolite", "gene->reaction", "operon->gene"}
        for row in missing)


def test_transport_disabled_is_not_checked(tmp_path: Path):
    result, _, _ = _run_rhea(tmp_path, {"include_transport": False})
    summary = json.loads(result.outputs["summary"].read_text(
        encoding="utf-8"))
    assert summary["inputs"]["transport_edges_source"] == "not_checked"
    assert summary["graph"]["n_transport_edges"] == 0


def test_max_depth_keeps_short_cycles_only(tmp_path: Path):
    result, _, _ = _run(tmp_path, {"max_depth": 3,
                                   "include_feed_forward": False,
                                   "include_incomplete": False})
    rows = _rows(result.outputs["cycles"])
    assert rows
    assert all(int(row["n_edges"]) <= 3 for row in rows)
    assert all(row["cycle_type"] == "autoregulation" for row in rows)


def test_conflicting_signs_are_not_forced():
    graph = Graph()
    tf = graph.add_tf("X")
    operon = graph.add_node("operon:O", "operon", "O")
    graph.add_edge(tf, operon, "tf_operon", sign="+",
                   status="documented", claim_level="documented")
    graph.add_edge(tf, operon, "tf_operon", sign="-",
                   status="documented", claim_level="documented")
    assert len(graph.edges) == 1
    edge = graph.edges[0]
    assert edge.sign == "unknown"
    assert edge.status == "conflict"
    assert edge.conflict is True


def test_missing_inputs_are_explicit(tmp_path: Path):
    mod = get("regulatory_cycles")
    ctx = RunContext(tmp_path / "data", tmp_path / "out", mod.defaults())
    result = mod.run(ctx, "g")
    assert result.ok is False
    assert "regulon.json" in (result.error or "")


def test_selftest_is_synthetic_and_ok():
    mod = get("regulatory_cycles")
    message = mod.selftest()
    assert "OK" in message
    assert not hasattr(rc_module, "CASES")


def test_gt_benchmark_is_optional_and_not_input(tmp_path: Path):
    graph = Graph()
    tf = graph.add_tf("A")
    operon = graph.add_node("operon:O1", "operon", "O1")
    gene = graph.add_node("gene:gA", "gene", "A", locus_tag="b1")
    graph.add_edge(tf, operon, "tf_operon", sign="-",
                   status="documented", claim_level="documented")
    graph.add_edge(operon, gene, "operon_gene", sign="+",
                   status="structural", claim_level="structural")
    gt = tmp_path / "gt_tus.tsv"
    gt.write_text(
        "tu_id\ttu_name\ttfs\tgenes\n"
        "TU1\tTU1\tA\tb1,b2\n",
        encoding="utf-8")
    result = benchmark_gt(graph, gt, "ecoli_k12")
    assert result["used_as_input"] is False
    assert result["available"] is True
    assert result["n_tf_operon_edges"] == 1
    assert result["n_supported"] == 1
    assert result["n_unsupported"] == 0
    # Ninguna arista GT entró al grafo.
    assert len(graph.edges) == 2
    assert not any(edge.type == "gt" for edge in graph.edges)


def test_output_files_and_summary(tmp_path: Path):
    result, _, _ = _run(tmp_path)
    expected = {"cycles.tsv", "cycle_edges.tsv", "cycle_missing.tsv",
                "summary.json"}
    for name in expected:
        path = result.outputs[name.split(".")[0]]
        assert path.exists()
        assert path.stat().st_size > 0
    summary = json.loads(result.outputs["summary"].read_text(
        encoding="utf-8"))
    assert summary["module"] == "regulatory_cycles"
    assert summary["genome"] == "g"
    assert summary["status"] == "ok"
    assert summary["limitations"]
    assert summary["inputs"]["metabolic_edges_source"] == "computed"
    assert summary["inputs"]["transport_edges_source"] == "computed"
    assert "metabolic_edges" in summary["inputs"]
    assert "transport_edges" in summary["inputs"]
    assert any("no es un lazo demostrado" in warning
               for warning in summary["warnings"])


# ---------------------------------------------------------------------------
# Reuso del grafo canónico de regulatory_network
# ---------------------------------------------------------------------------
_NETWORK_NODES = [
    ("tf:A", "tf", "A"),
    ("tf:B", "tf", "B"),
    ("tf:C", "tf", "C"),
    ("tf:D", "tf", "D"),
    ("tf:E", "tf", "E"),
    ("operon:O1", "operon", "O1"),
    ("operon:O2", "operon", "O2"),
    ("operon:O3", "operon", "O3"),
    ("gene:gA", "gene", "A"),
    ("gene:gB", "gene", "B"),
    ("reaction:1.1.1.1", "reaction", "1.1.1.1"),
    ("reaction:2.2.2.2", "reaction", "2.2.2.2"),
    ("metabolite:M1", "metabolite", "M1"),
    ("metabolite:M2", "metabolite", "M2"),
    ("condition:stress", "condition", "stress"),
    ("environment:extracellular", "environment", "extracellular"),
    ("sigma:sigma70", "sigma", "sigma70"),
]

_NETWORK_EDGES = [
    ("tf:A", "operon:O1", "tf", "operon", "tf_operon", "-", "documented"),
    ("tf:B", "operon:O1", "tf", "operon", "tf_operon", "+", "documented"),
    ("tf:A", "operon:O2", "tf", "operon", "tf_operon", "+", "documented"),
    ("tf:A", "operon:O3", "tf", "operon", "tf_operon", "+", "motif"),
    ("tf:C", "operon:O1", "tf", "operon", "tf_operon", "", "motif"),
    ("tf:D", "operon:O2", "tf", "operon", "tf_operon", "+", "motif"),
    ("operon:O1", "gene:gA", "operon", "gene", "operon_gene", "+",
     "structural"),
    ("operon:O2", "gene:gB", "operon", "gene", "operon_gene", "+",
     "structural"),
    ("operon:O3", "gene:gA", "operon", "gene", "operon_gene", "+",
     "structural"),
    ("gene:gA", "reaction:1.1.1.1", "gene", "reaction", "gene_reaction", "+",
     "curated_reference"),
    ("gene:gB", "reaction:2.2.2.2", "gene", "reaction", "gene_reaction", "+",
     "curated_reference"),
    ("reaction:1.1.1.1", "metabolite:M1", "reaction", "metabolite",
     "reaction_metabolite", "+", "curated_reference"),
    ("reaction:2.2.2.2", "metabolite:M2", "reaction", "metabolite",
     "reaction_metabolite", "+", "curated_reference"),
    ("metabolite:M1", "tf:A", "metabolite", "tf", "metabolite_tf", "-",
     "curated_reference"),
    ("metabolite:M1", "tf:B", "metabolite", "tf", "metabolite_tf", "-",
     "curated_reference"),
    ("metabolite:M2", "tf:C", "metabolite", "tf", "metabolite_tf", "-",
     "curated_reference"),
    ("metabolite:M2", "tf:D", "metabolite", "tf", "metabolite_tf", "",
     "curated_reference"),
    ("condition:stress", "tf:E", "condition", "tf", "condition_tf", "+",
     "curated_reference"),
    ("environment:extracellular", "metabolite:M1", "environment",
     "metabolite", "environment_metabolite", "+", "transport_reviewed"),
    ("sigma:sigma70", "operon:O1", "sigma", "operon", "sigma_operon", "+",
     "candidate"),
]


def _write_network(out: Path) -> None:
    directory = out / "regulatory_network" / "g"
    nodes = ("node_id\tnode_type\tlabel\tsource\tevidence\tstatus\n"
             + "\n".join(
                 f"{node_id}\t{node_type}\t{label}\tsynthetic\t"
                 f"net\tstructural"
                 for node_id, node_type, label in _NETWORK_NODES) + "\n")
    edges = ("edge_id\tsource\ttarget\tsource_type\ttarget_type\tedge_type\t"
             "sign\tevidence\tsource_artifact\tsource_ref\tclaim_level\t"
             "status\tconflict\n")
    rows = []
    for index, (source, target, source_type, target_type, edge_type, sign,
                claim) in enumerate(_NETWORK_EDGES, 1):
        rows.append(
            f"edge:{index}\t{source}\t{target}\t{source_type}\t"
            f"{target_type}\t{edge_type}\t{sign}\tnet\t"
            f"out/regulatory_network/g/edges.tsv\trow={index}\t{claim}\t"
            f"{claim}\tno")
    _write(directory / "nodes.tsv", nodes)
    _write(directory / "edges.tsv", edges + "\n".join(rows) + "\n")


def _network_fixture(tmp_path: Path) -> tuple[Path, Path]:
    """Fixture interna + marcadores crudos + grafo canónico presente.

    Los marcadores (Rhea, metabolic_edges, transport_edges) solo pueden
    aparecer en el grafo si el módulo deja de preferir ``regulatory_network``.
    """
    data, out = _fixture(tmp_path)
    rhea = data / "metabolism" / "tsv"
    _write(rhea / "rhea2ec.tsv",
           "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
           "99999\tUN\t99999\t1.1.1.1\n")
    _write(rhea / "rhea_participants.tsv",
           "# RHEA_ID\tDIRECTION_TYPE\tROLE\tCHEBI_ID\tTRANSPORT\tMASTER_ID\n"
           "99999\tUN\tproducts\tCHEBI:99999\tfalse\t99999\n")
    _write(rhea / "chebiId_name.tsv", "CHEBI:99999\turacil\n")
    _write(data / "metabolism" / "transport_evidence.tsv",
           "genome\tgap\tchebi\ttransport_rhea\ttransporter_acc\n"
           "g\tM1\tCHEBI:99999\tRHEA:99999\tT_MARKER\n")
    _write_metabolic_edges(out, [
        "g\tgA\tb1\t1.1.1.1\tRHEA:99999\tRHEA:99999\tUN\t"
        "uracil\tproduct\tsynthetic\tmarker\tedge",
    ])
    _write_transport_edges(out, [
        "g\tT_MARKER\tT_MARKER\tM1\timport\tT_MARKER\tRHEA:99999\t"
        "synthetic\tmarker\ttransport_reviewed",
    ])
    _write_network(out)
    return data, out


def test_regulatory_network_is_preferred_without_rebuilding(tmp_path: Path):
    """Con red canónica presente no se lee Rhea ni se reconstruyen aristas."""
    data, out = _network_fixture(tmp_path)
    result = build(data, out, "g")
    summary = result["summary"]
    graph = result["graph"]

    assert summary["inputs"]["regulatory_network_source"] == "reused"
    assert summary["inputs"]["regulatory_network"]["present"] is True
    assert summary["inputs"]["metabolic_edges_source"] == \
        "reused_via_regulatory_network"
    assert summary["inputs"]["transport_edges_source"] == \
        "reused_via_regulatory_network"
    assert summary["inputs"]["rhea"]["source"] == \
        "reused_via_regulatory_network"
    # Los marcadores crudos no se leyeron: no hay uracil ni doble conteo.
    assert summary["inputs"]["rhea"]["rhea_participants"]["n_rows"] == 0
    assert summary["inputs"]["metabolic_edges"]["n_rows"] == 0
    assert summary["inputs"]["transport_edges"]["n_rows"] == 0
    assert graph.find_metabolite("uracil") == ""
    assert "uracil" not in graph.reaction_products.get("1.1.1.1", ())
    # El grafo es exactamente el del conector (sin sigma_operon).
    assert summary["graph"]["by_edge_type"] == {
        "condition_tf": 1, "gene_reaction": 2, "metabolite_tf": 4,
        "operon_gene": 3, "reaction_metabolite": 2, "tf_operon": 6,
        "transport_metabolite": 1,
    }
    assert graph.transport_status[normalize_metabolite("M1")] == \
        "transport_reviewed"
    assert summary["inputs"]["regulatory_network"]["n_sigma_edges_skipped"] == 1
    assert summary["inputs"]["regulatory_network"]["n_edges_skipped"] == 1
    assert summary["inputs"]["regulatory_network"]["n_edges_added"] == 19

    # Solo se enumeran ciclos/feed-forward/incompletos de las aristas dadas.
    assert {cycle.tf for cycle in result["cycles"]
            if cycle.cycle_type == "feedback_metabolic"} >= {"A", "B", "D"}
    c_cycle = next(cycle for cycle in result["cycles"]
                   if cycle.tf == "C" and cycle.cycle_type == "incomplete")
    assert any(missing.startswith("reaction->metabolite")
               for missing in c_cycle.missing)
    # El conector no publica gene->tf: no se inventa autoregulación.
    assert not any(cycle.cycle_type in {"autoregulation", "feed_forward"}
                   for cycle in result["cycles"])


def test_regulatory_network_absent_falls_back_to_computed(tmp_path: Path):
    """Sin red canónica se conserva el grafo interno y source=computed."""
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    summary = result["summary"]
    assert summary["inputs"]["regulatory_network_source"] == "computed"
    assert summary["inputs"]["regulatory_network"]["present"] is False
    assert summary["inputs"]["metabolic_edges_source"] == "computed"
    assert summary["inputs"]["transport_edges_source"] == "computed"
    assert summary["inputs"]["rhea"]["source"] == "computed"
    assert summary["graph"]["by_edge_type"]["gene_tf"] >= 1
    assert any(cycle.cycle_type == "autoregulation"
               for cycle in result["cycles"])
    assert data.exists()


def test_regulatory_network_only_needs_the_connector(tmp_path: Path):
    """Con el conector presente no hacen falta regulon/sigma/effector."""
    data, out = _network_fixture(tmp_path)
    shutil.rmtree(data / "regulation")
    shutil.rmtree(out / "effector_consensus")
    result = build(data, out, "g")
    summary = result["summary"]
    assert summary["inputs"]["regulatory_network_source"] == "reused"
    assert summary["inputs"]["regulatory_network"]["n_edges_added"] == 19
    assert summary["inputs"]["regulon"]["present"] is False
    assert summary["inputs"]["effector_consensus"]["present"] is False
    assert summary["n_rows"] >= 3
    assert any(cycle.cycle_type == "feedback_metabolic"
               for cycle in result["cycles"])
    assert get("regulatory_cycles").status(data).available is True
