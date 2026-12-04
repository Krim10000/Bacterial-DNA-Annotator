"""Pruebas sintéticas de ``operon_regulator_candidates`` (sin red ni datos reales).

Cubren el contrato de las dos tablas, el espacio de metabolitos por operón
(2 enzimas → 3 metabolitos), la deduplicación por operón × metabolito × rol,
la coincidencia de ligando conocido (exacta/normalizada/alias), los candidatos
teóricos por bolsillo y por DBD, el filtro DBD/``tf_candidate=yes``, la
ausencia de metabolismo (``missing=metabolites``), la ausencia de fuentes de
ligando y la escritura del módulo. No usan CASES ni GT.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.operon_regulator_candidates import module as orc
from modules.operon_regulator_candidates.module import (
    CLAIM_LEVEL,
    EVIDENCE_DBD,
    EVIDENCE_KNOWN,
    EVIDENCE_POCKET,
    METABOLITE_COLUMNS,
    MISSING_LIGAND,
    MISSING_LIGAND_EVIDENCE,
    MISSING_METABOLITES,
    REGULATOR_COLUMNS,
    STATUS_CANDIDATE,
    STATUS_THEORETICAL,
    build,
    match_ligand,
)

GENOME = "g"

OPERON_HEADER = "operon_id\tposition\tgene_id\tgene_name\tlocus_tag\n"
GENES_HEADER = "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tacc\n"
TF_HEADER = (
    "genome\tprotein_id\tgene\ttf_candidate\thmm_dbd\tarchitecture\t"
    "family_action\ttf_family\tcontext_operon\tstatus\tconfidence\tevidence\n")
METABOLIC_HEADER = (
    "genome\tgene\tprotein_id\treaction_id\tmetabolite\trole\tstatus\n")
EFFECTOR_HEADER = (
    "genome\ttf\teffector\teffector_type\tstatus\tclaim_level\n")
LIGAND_HEADER = (
    "genome\ttf\tprotein_id\tpocket_id\tligand\tligand_type\tstatus\n")
POCKET_HEADER = (
    "accession\ttier\tgenome\tprotein_id\tpocket_rank\tscore\tligand\t"
    "status\n")

OPERONS = (
    OPERON_HEADER
    # op_met: 2 enzimas (enzA, enzB) + TFs codificados en el operón.
    + "op_met\t1\tg1\tenzA\tb1\n"
    + "op_met\t2\tg2\tenzB\tb2\n"
    + "op_met\t3\tg5\tregD\tb5\n"
    + "op_met\t4\tg6\tregP\tb6\n"
    + "op_met\t5\tg7\tregN\tb7\n"
    + "op_met\t6\tg8\tregF\tb8\n"
    + "op_met\t7\tg10\tregS\tb10\n"
    + "op_met\t8\tg11\tregH\tb11\n"
    # op_sin: operón sin reacciones, con un TF de contexto.
    + "op_sin\t1\tg3\tenzC\tb3\n"
    + "op_sin\t2\tg9\tregQ\tb9\n"
    # op_solo: tiene reacciones, pero su TF tiene un ligando que no coincide.
    + "op_solo\t1\tg4\tenzD\tb4\n"
    + "op_solo\t2\tg12\tregK\tb12\n"
)

GENES = (
    GENES_HEADER
    + "g\tg1\tb1\tenzA\tenzima A\tP00001\n"
    + "g\tg2\tb2\tenzB\tenzima B\tP00002\n"
    + "g\tg3\tb3\tenzC\tenzima C\tP00003\n"
    + "g\tg4\tb4\tenzD\tenzima D\tP00004\n"
    + "g\tg5\tb5\tregD\tregulador D\tP00005\n"
    + "g\tg6\tb6\tregP\tregulador P\tP00006\n"
    + "g\tg7\tb7\tregN\tproteína N\tP00007\n"
    + "g\tg8\tb8\tregF\tregulador F\tP00008\n"
    + "g\tg9\tb9\tregQ\tregulador Q\tP00009\n"
    + "g\tg10\tb10\tregS\tregulador S\tP00010\n"
    + "g\tg11\tb11\tregH\tregulador H\tP00011\n"
    + "g\tg12\tb12\tregK\tregulador K\tP00012\n"
)

TF_CANDIDATES = (
    TF_HEADER
    + "g\tTF1\tregA\tyes\tLysR_substrate\t\t\tother\top_met\tcandidate\thigh\thmm_dbd\n"
    + "g\tTF2\tregF\tyes\tHTH_18\t\t\tother\top_met\tcandidate\thigh\thmm_dbd\n"
    + "g\tTF3\tregD\tyes\tGntR\t\t\tother\top_met\tcandidate\thigh\thmm_dbd\n"
    + "g\tTF4\tregP\tyes\t\t\t\tother\top_met\tcandidate\tmedium\texternal\n"
    + "g\tTF5\tregN\tno\t\t\t\tother\top_met\tnot_candidate\tlow\tnone\n"
    + "g\tTF6\tregS\tyes\t\t\t\tother\top_met\tcandidate\tmedium\texternal\n"
    + "g\tTF7\tregQ\tyes\tLysR_substrate\t\t\tother\top_sin\tcandidate\thigh\thmm_dbd\n"
    + "g\tTF8\tregK\tyes\tAraC_binding\t\t\tother\top_solo\tcandidate\thigh\thmm_dbd\n"
    + "g\tTF9\tregH\tno\tLysR_substrate\t\t\tother\top_met\tnot_candidate\tlow\thmm_dbd\n"
)

METABOLIC = (
    METABOLIC_HEADER
    # 2 enzimas → 3 metabolitos (L-arabinose, L-ribulose, D-xylulose 5-P)
    + "g\tenzA\tg1\tRHEA:1\tL-arabinose\tconsume\tedge\n"
    + "g\tenzA\tg1\tRHEA:1\tL-ribulose\tproduct\tedge\n"
    + "g\tenzB\tg2\tRHEA:2\tL-ribulose\tconsume\tedge\n"
    + "g\tenzB\tg2\tRHEA:2\tD-xylulose 5-phosphate\tproduct\tedge\n"
    # Duplicados exactos que deben deduplicarse por operón+metabolito+rol.
    + "g\tenzA\tg1\tRHEA:1\tL-arabinose\tconsume\tedge\n"
    + "g\tenzB\tg2\tRHEA:2\tL-ribulose\tconsume\tedge\n"
    # op_solo: reacciones que no coinciden con el ligando de regK.
    + "g\tenzD\tg4\tRHEA:3\tglycine\tconsume\tedge\n"
    + "g\tenzD\tg4\tRHEA:3\tL-serine\tproduct\tedge\n"
)

EFFECTORS = (
    EFFECTOR_HEADER
    + "g\tregA\tArabinose\tmetabolite\tconsensus\tcurated_reference\n"
    + "g\tregF\tCoA\tmetabolite\tconsensus\tcurated_reference\n"
    + "g\tregK\tTryptophan\tmetabolite\tconsensus\tcurated_reference\n"
)

LIGANDS = (
    LIGAND_HEADER
    # El TF regA recibe además una etiqueta exacta (score 1.0) del bolsillo.
    + "g\tregA\tTF1\tTF1:p1\tL-arabinose\tmetabolite\tligand_candidate\n"
    # regP solo tiene geometría de bolsillo: ligando desconocido.
    + "g\tregP\tTF4\tTF4:p1\t\t\tpocket_only\n"
    # Sin bolsillo ni ligando: no se usa como evidencia.
    + "g\tregD\tTF3\t\t\t\tno_data\n"
)

POCKETS = (
    POCKET_HEADER
    + "A7ZL79\tpriority\tg\tTF4\t1\t25.61\tnot_available\tpocket_only\n"
)


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _fixture(tmp_path: Path, *, metabolism: bool = True,
             effector: bool = True, ligand: bool = True,
             pockets: bool = False) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / GENOME
    _write(reg / "operon_genes.tsv", OPERONS)
    _write(reg / "genes.tsv", GENES)
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv",
           TF_CANDIDATES)
    _write(out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv",
           METABOLIC if metabolism else
           METABOLIC_HEADER)
    if effector:
        _write(out / "effector_consensus" / GENOME
               / "tf_effector_edges.tsv", EFFECTORS)
    if ligand:
        _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
               LIGANDS)
    if pockets:
        _write(out / "pocket_catalog" / GENOME / "pockets.tsv", POCKETS)
    return data, out


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _header(path: Path) -> tuple[str, ...]:
    with path.open(encoding="utf-8", newline="") as handle:
        return tuple(next(csv.reader(handle, delimiter="\t")))


def _regulators(result: dict) -> list[dict[str, str]]:
    return result["rows"]["theoretical_regulators"]


def _metabolites(result: dict) -> list[dict[str, str]]:
    return result["rows"]["operon_metabolites"]


def _by_evidence(result: dict, evidence: str) -> list[dict[str, str]]:
    return [row for row in _regulators(result)
            if row["evidence_type"] == evidence]


# ---------------------------------------------------------------------------
# Contrato y registro
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("operon_regulator_candidates")
    assert mod is not None
    assert mod.id == "operon_regulator_candidates"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.docs == "modules/operon_regulator_candidates/README.md"
    assert mod.run_fn is not None and mod.status_fn is not None
    assert set(mod.defaults()) == {"input_root", "include_transport"}
    data, _out = _fixture(tmp_path)
    status = mod.status(data)
    assert status.available, status.reasons
    assert status.detail["n_genomes_with_operon_genes"] == 1
    assert mod.selftest().startswith("OK operon_regulator_candidates")


def test_contract_has_exact_columns_and_values(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    assert tuple(result["summary"]["columns"]["operon_metabolites"]) == (
        METABOLITE_COLUMNS)
    assert tuple(result["summary"]["columns"]["theoretical_regulators"]) == (
        REGULATOR_COLUMNS)
    assert _metabolites(result)
    assert _regulators(result)
    for row in _metabolites(result):
        assert tuple(row) == METABOLITE_COLUMNS
        assert row["genome"] == GENOME
        assert row["role"] in {"consume", "product"}
        assert row["source"].endswith("reaction_metabolite.tsv")
    for row in _regulators(result):
        assert tuple(row) == REGULATOR_COLUMNS
        assert row["genome"] == GENOME
        assert row["claim_level"] == CLAIM_LEVEL
        assert row["status"] in {STATUS_CANDIDATE, STATUS_THEORETICAL}
        assert row["evidence_type"] in {
            EVIDENCE_KNOWN, EVIDENCE_POCKET, EVIDENCE_DBD}


def test_build_requires_out_root():
    with pytest.raises(ValueError):
        build("data", GENOME)
    with pytest.raises(ValueError):
        build("data", "../malo", "out")


# ---------------------------------------------------------------------------
# Espacio de metabolitos: 2 enzimas → 3 metabolitos y deduplicación
# ---------------------------------------------------------------------------
def test_two_enzymes_three_metabolites(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = [row for row in _metabolites(result)
            if row["operon_id"] == "op_met"]
    assert len(rows) == 4, rows
    assert {row["metabolite"] for row in rows} == {
        "L-arabinose", "L-ribulose", "D-xylulose 5-phosphate"}
    # Una fila por operón+metabolito+rol: L-ribulose aparece dos veces por rol.
    assert len({(row["operon_id"], row["metabolite"], row["role"])
                for row in rows}) == 4
    assert result["summary"]["input_stats"]["metabolic_edges"][
        "operon_metabolites_duplicates_removed"] == 2
    assert result["summary"]["n_operon_metabolite_rows"] == len(
        _metabolites(result))


def test_operon_label_from_first_and_last_gene(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    labels = {row["operon_id"]: row["operon_label"]
              for row in _metabolites(result)}
    assert labels["op_met"] == "enzA..regH"
    assert labels["op_solo"] == "enzD..regK"


def test_repeated_gene_name_is_not_resolved_by_name(tmp_path: Path):
    data, out = _fixture(tmp_path)
    operons = data / "regulation" / GENOME / "operon_genes.tsv"
    _write(operons, OPERONS
           + "op_dupA\t1\tgda\tPurine\tbda\n"
           + "op_dupB\t1\tgdb\tPurine\tbdb\n")
    metabolic = out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv"
    _write(metabolic, METABOLIC
           + "g\tPurine\tgda\tRHEA:10\tphosphate\tconsume\tedge\n"
           + "g\tPurine\t\tRHEA:11\tphosphate\tconsume\tedge\n")
    result = build(data, GENOME, out)
    dup_rows = [row for row in _metabolites(result)
                if row["operon_id"].startswith("op_dup")]
    assert dup_rows
    assert {row["operon_id"] for row in dup_rows} == {"op_dupA"}
    stats = result["summary"]["input_stats"]["metabolic_edges"]
    assert stats["operon_metabolites_edges_ambiguous_gene_name"] == 1


# ---------------------------------------------------------------------------
# Ligando conocido: exacto, normalizado y alias
# ---------------------------------------------------------------------------
def test_known_ligand_match_exact(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = _by_evidence(result, EVIDENCE_KNOWN)
    assert rows
    reg_a = [row for row in rows if row["candidate_tf"] == "regA"]
    assert len(reg_a) == 1, reg_a
    row = reg_a[0]
    assert row["operon_id"] == "op_met"
    assert row["known_ligand"] == "L-arabinose"
    assert row["matched_metabolite"] == "L-arabinose"
    assert row["score"] == "1.0"
    assert row["status"] == STATUS_CANDIDATE
    assert row["claim_level"] == CLAIM_LEVEL
    assert row["missing"] == ""
    assert row["dbd"] == "LysR_substrate"
    assert row["protein_id"] == "TF1"


def test_known_ligand_alias_score(tmp_path: Path):
    data, out = _fixture(tmp_path, ligand=False)
    result = build(data, GENOME, out)
    rows = [row for row in _by_evidence(result, EVIDENCE_KNOWN)
            if row["candidate_tf"] == "regA"]
    assert len(rows) == 1, rows
    assert rows[0]["known_ligand"] == "Arabinose"
    assert rows[0]["matched_metabolite"] == "L-arabinose"
    # Tryptophan (regK) no coincide con glycine/L-serine de op_solo.
    assert all(row["candidate_tf"] != "regK" for row in _regulators(result))


def test_known_ligand_normalized_score(tmp_path: Path):
    data, out = _fixture(tmp_path, ligand=False)
    effector = out / "effector_consensus" / GENOME / "tf_effector_edges.tsv"
    _write(effector, EFFECTOR_HEADER
           + "g\tregA\tL-Arabinose\tmetabolite\tconsensus\tcurated_reference\n")
    result = build(data, GENOME, out)
    rows = [row for row in _by_evidence(result, EVIDENCE_KNOWN)
            if row["candidate_tf"] == "regA"]
    assert rows and rows[0]["score"] == "0.8", rows


def test_match_ligand_levels():
    assert match_ligand("L-arabinose", "L-arabinose") == ("exact", 1.0)
    assert match_ligand("L-Arabinose", "L-arabinose") == ("normalized", 0.8)
    assert match_ligand("Tryptophan", "L-tryptophan") == ("alias", 0.6)
    assert match_ligand("cAMP", "3',5'-cyclic AMP") == ("alias", 0.6)
    assert match_ligand("glucose", "D-glucose") == ("alias", 0.6)
    assert match_ligand("Tryptophan", "D-tryptophan") is None
    assert match_ligand("", "L-tryptophan") is None


def test_known_match_is_global_across_operons(tmp_path: Path):
    """Un TF de otro operón se propone si su ligando está en el espacio."""
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    reg_a_operons = {row["operon_id"]
                     for row in _by_evidence(result, EVIDENCE_KNOWN)
                     if row["candidate_tf"] == "regA"}
    assert reg_a_operons == {"op_met"}


# ---------------------------------------------------------------------------
# Candidatos teóricos: bolsillo, DBD y filtro
# ---------------------------------------------------------------------------
def test_structural_pocket_candidate(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = _by_evidence(result, EVIDENCE_POCKET)
    assert len(rows) == 1, rows
    row = rows[0]
    assert row["candidate_tf"] == "regP"
    assert row["protein_id"] == "TF4"
    assert row["evidence_type"] == EVIDENCE_POCKET
    assert row["status"] == STATUS_THEORETICAL
    assert row["claim_level"] == CLAIM_LEVEL
    assert row["score"] == "0.4"
    assert row["known_ligand"] == ""
    assert row["matched_metabolite"] == ""
    assert row["missing"] == MISSING_LIGAND


def test_structural_pocket_from_optional_catalog(tmp_path: Path):
    data, out = _fixture(tmp_path, pockets=True)
    ligand = out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv"
    # Sin pocket_id en tf_ligand_edges: el bolsillo viene del catálogo.
    _write(ligand, LIGAND_HEADER
           + "g\tregA\tTF1\t\tL-arabinose\tmetabolite\tligand_candidate\n")
    result = build(data, GENOME, out)
    rows = _by_evidence(result, EVIDENCE_POCKET)
    assert len(rows) == 1, rows
    assert rows[0]["candidate_tf"] == "regP"
    assert result["summary"]["input_stats"]["pockets"][
        "from_pocket_catalog"] == 1


def test_theoretical_dbd_candidate(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = _by_evidence(result, EVIDENCE_DBD)
    assert rows
    by_tf = {row["candidate_tf"]: row for row in rows}
    # regD: DBD concreto sin ligando declarado.
    assert by_tf["regD"]["dbd"] == "GntR"
    assert by_tf["regD"]["status"] == STATUS_THEORETICAL
    assert by_tf["regD"]["score"] == "0.2"
    assert by_tf["regD"]["missing"] == MISSING_LIGAND
    # regH: hmm_dbd válido con tf_candidate=no también pasa el filtro DBD.
    assert by_tf["regH"]["dbd"] == "LysR_substrate"
    # regS: tf_candidate=yes sin familia HMM (rescate externo).
    assert by_tf["regS"]["dbd"] == "external_tf_candidate"


def test_tf_without_dbd_is_not_candidate(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    assert all(row["candidate_tf"] != "regN" for row in _regulators(result))
    assert "regN" not in result["summary"]["by_candidate_tf"]


def test_tf_with_known_ligand_without_match_is_skipped(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    # regK está codificado en op_solo y su ligando (Tryptophan) no coincide
    # con glycine/L-serine: no se etiqueta como "sin ligando".
    assert all(row["candidate_tf"] != "regK" for row in _regulators(result))
    skipped = result["summary"]["input_stats"]["context_skipped"]
    assert skipped["con_ligando_sin_coincidencia"] >= 1


def test_pocket_requires_unknown_ligand(tmp_path: Path):
    """regA tiene bolsillo y ligando conocido: no es structural_pocket."""
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    assert all(row["candidate_tf"] != "regA"
               for row in _by_evidence(result, EVIDENCE_POCKET))


# ---------------------------------------------------------------------------
# Ligandos ubicuos: no elevan una coincidencia a known_ligand_match
# ---------------------------------------------------------------------------
def test_generic_ligand_does_not_elevate_to_known_match(tmp_path: Path):
    data, out = _fixture(tmp_path)
    # "Phospate" es variante de alias de phosphate (GENERIC_LIGANDS).
    metabolic = out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv"
    _write(metabolic, METABOLIC
           + "g\tenzB\tg2\tRHEA:5\tphosphate\tproduct\tedge\n")
    effector = out / "effector_consensus" / GENOME / "tf_effector_edges.tsv"
    _write(effector, EFFECTORS
           + "g\tregD\tPhospate\tmetabolite\tconsensus\t"
             "curated_reference\n")
    result = build(data, GENOME, out)
    # El metabolito ubicuo permanece en el espacio del operón.
    assert any(row["metabolite"] == "phosphate"
               for row in _metabolites(result))
    # Pero no se publica como known_ligand_match.
    assert all(row["candidate_tf"] != "regD"
               for row in _by_evidence(result, EVIDENCE_KNOWN))
    matching = result["summary"]["input_stats"]["ligand_matching"]
    assert matching["generic_ligand_skipped"] >= 1
    assert result["summary"]["n_generic_ligand_skipped"] >= 1
    # Un ligando no ubicuo (Arabinose) sigue generando candidate.
    assert any(row["candidate_tf"] == "regA"
               for row in _by_evidence(result, EVIDENCE_KNOWN))


# ---------------------------------------------------------------------------
# Sin metabolismo: no se inventan filas teóricas
# ---------------------------------------------------------------------------
def test_no_metabolism_emits_no_theoretical_rows(tmp_path: Path):
    data, out = _fixture(tmp_path, metabolism=False)
    result = build(data, GENOME, out)
    assert _metabolites(result) == []
    assert _regulators(result) == []
    assert result["summary"]["n_operon_metabolite_rows"] == 0
    assert result["summary"]["n_theoretical_rows"] == 0
    missing = result["summary"]["missing"][MISSING_METABOLITES]
    assert missing["n_operons"] == result["summary"]["n_operons"]
    assert "op_met" in missing["sample"]
    assert any("reaction_metabolite" in warning
               for warning in result["summary"]["warnings"])


# ---------------------------------------------------------------------------
# Fuentes de ligando ausentes: no se afirma ausencia de ligando
# ---------------------------------------------------------------------------
def test_missing_ligand_sources_do_not_claim_no_ligand(tmp_path: Path):
    data, out = _fixture(tmp_path, effector=False, ligand=False)
    result = build(data, GENOME, out)
    assert _by_evidence(result, EVIDENCE_KNOWN) == []
    rows = _by_evidence(result, EVIDENCE_DBD)
    assert rows
    assert all(row["missing"] == MISSING_LIGAND_EVIDENCE for row in rows)
    assert result["summary"]["missing"][MISSING_LIGAND_EVIDENCE]["n_rows"] == (
        len(rows))
    assert any("ambas fuentes de ligando" in warning
               for warning in result["summary"]["warnings"])


def test_effector_only_source_matches_known_ligand(tmp_path: Path):
    data, out = _fixture(tmp_path, ligand=False)
    result = build(data, GENOME, out)
    rows = [row for row in _by_evidence(result, EVIDENCE_KNOWN)
            if row["candidate_tf"] == "regA"]
    assert rows and rows[0]["score"] == "0.6"
    assert any("tf_ligand_edges" in warning
               for warning in result["summary"]["warnings"])
    # Sin tf_ligand_edges no hay bolsillos publicados.
    assert _by_evidence(result, EVIDENCE_POCKET) == []


# ---------------------------------------------------------------------------
# Transporte
# ---------------------------------------------------------------------------
def test_transport_rows_can_be_excluded(tmp_path: Path):
    data, out = _fixture(tmp_path)
    metabolic = out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv"
    _write(metabolic, METABOLIC
           + "g\tenzA\tg1\tRHEA:4\tL-arabinose\tproduct\ttransport_reaction\n")
    included = build(data, GENOME, out, include_transport=True)
    excluded = build(data, GENOME, out, include_transport=False)
    extra_included = [row for row in _metabolites(included)
                      if row["reaction"] == "RHEA:4"]
    extra_excluded = [row for row in _metabolites(excluded)
                      if row["reaction"] == "RHEA:4"]
    assert len(extra_included) == 1
    assert extra_excluded == []
    # El transporte de L-arabinose (product) no crea un rol nuevo.
    assert len({row["role"] for row in _metabolites(excluded)}) == 2


# ---------------------------------------------------------------------------
# Ejecución del módulo
# ---------------------------------------------------------------------------
def test_run_writes_tsv_and_summary(tmp_path: Path):
    data, out = _fixture(tmp_path)
    mod = get("operon_regulator_candidates")
    assert mod is not None
    ctx = RunContext(data_root=data, out_root=out,
                     config=mod.defaults(), log=lambda _message: None)
    result = mod.run(ctx, GENOME)
    assert result.ok, result.error
    metabolite_tsv = result.outputs["operon_metabolites"]
    regulator_tsv = result.outputs["theoretical_regulators"]
    summary_path = result.outputs["summary"]
    assert metabolite_tsv.is_file() and regulator_tsv.is_file()
    assert summary_path.is_file()
    assert _header(metabolite_tsv) == METABOLITE_COLUMNS
    assert _header(regulator_tsv) == REGULATOR_COLUMNS
    metabolite_rows = _rows(metabolite_tsv)
    regulator_rows = _rows(regulator_tsv)
    assert {row["evidence_type"] for row in regulator_rows} == {
        EVIDENCE_KNOWN, EVIDENCE_POCKET, EVIDENCE_DBD}
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["module"] == "operon_regulator_candidates"
    assert summary["claim_level"] == CLAIM_LEVEL
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["benchmark"]["no_gold"] is True
    assert summary["binding_claim"] is False
    assert summary["regulatory_link_claim"] is False
    assert summary["cycle_closure"] is False
    assert summary["n_operon_metabolite_rows"] == len(metabolite_rows)
    assert summary["n_theoretical_rows"] == len(regulator_rows)
    assert summary["n_candidate"] == sum(
        1 for row in regulator_rows if row["status"] == STATUS_CANDIDATE)
    assert result.metrics["n_theoretical_rows"] == len(regulator_rows)
    assert ctx.results["operon_regulator_candidates"] == [
        metabolite_tsv, regulator_tsv, summary_path]


def test_summary_counts_are_consistent(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    summary = result["summary"]
    rows = _regulators(result)
    assert summary["n_theoretical_rows"] == len(rows)
    assert summary["n_candidate"] + summary["n_theoretical_candidate"] == len(rows)
    assert summary["by_evidence_type"] == {
        evidence: len(_by_evidence(result, evidence))
        for evidence in (EVIDENCE_KNOWN, EVIDENCE_POCKET, EVIDENCE_DBD)
        if _by_evidence(result, evidence)}
    assert summary["n_tf_pool"] == 8  # todos salvo regN (sin DBD)
    assert summary["missing"][MISSING_METABOLITES]["n_operons"] == 1
