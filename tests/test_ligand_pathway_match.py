"""Pruebas sintéticas de ``ligand_pathway_match`` (sin red ni datos reales).

Cubren el contrato, la unión TF–ligando de dos fuentes, el calce con
metabolismo/regulón, los alias, ChEBI, la ausencia de metabolismo, la
insuficiencia de evidencia y la escritura del módulo. No usan CASES ni GT.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.ligand_pathway_match import module as lpm
from modules.ligand_pathway_match.module import (
    CONTRACT_COLUMNS,
    STATUS_CANDIDATE,
    STATUS_INSUFFICIENT,
    STATUS_NOT_CHECKED,
    build,
    match_names,
)

GENOME = "g"

EFFECTOR_HEADER = (
    "genome\ttf\teffector\teffector_type\tsign\tclaim_level\tstatus\t"
    "evidence\n")
LIGAND_HEADER = (
    "genome\ttf\tligand\tligand_type\tpocket_id\tsource\tclaim_level\t"
    "status\tevidence\n")
METABOLIC_HEADER = (
    "genome\tgene\treaction_id\tmetabolite\trole\tstatus\tevidence\n")
OPERON_HEADER = "operon_id\tposition\tgene_id\tgene_name\tlocus_tag\n"
NETWORK_HEADER = (
    "source\ttarget\tedge_type\tsign\tevidence\tclaim_level\tstatus\n")

EFFECTORS = (
    EFFECTOR_HEADER
    + "g\tTrpR\tTryptophan\tmetabolite\t-\tcurated_reference\tconsensus\t"
    "synthetic\n"
    + "g\tAraC\tArabinose\tmetabolite\t+\tcurated_reference\tconsensus\t"
    "synthetic\n"
    + "g\tCRP\tcAMP\tmetabolite\t+\tcurated_reference\tconsensus\t"
    "synthetic\n"
    + "g\tLacI\tIPTG\tmetabolite\t-\tcurated_reference\tconsensus\t"
    "synthetic\n"
)

LIGANDS = (
    LIGAND_HEADER
    + "g\tTrpR\tL-tryptophan\tmetabolite\tp1\tlocal\tligand_candidate\t"
    "ligand_candidate\tsynthetic\n"
    + "g\tCRP\tcAMP;cyclic-AMP\tmetabolite\tp2\tlocal\tligand_candidate\t"
    "ligand_candidate\tsynthetic\n"
)

METABOLIC = (
    METABOLIC_HEADER
    + "g\ttrpA\tRHEA:10532\tL-tryptophan\tproduct\tedge\t"
    "chebi=CHEBI:57912\n"
    + "g\taraA\tRHEA:14821\tL-arabinose\tconsume\tconsume\t"
    "chebi=CHEBI:17535\n"
    + "g\taraA\tRHEA:30007\tL-arabinose\tproduct\ttransport_reaction\t"
    "chebi=CHEBI:17535\n"
    + "g\tcyaA\tRHEA:15389\t3',5'-cyclic AMP\tproduct\tedge\t"
    "chebi=CHEBI:58165\n"
    + "g\tlacZ\tRHEA:99999\tlactose\tproduct\tedge\t"
    "chebi=CHEBI:17716\n"
    + "g\tg6\tRHEA:10532\tL-tryptophan\tproduct\tedge\t"
    "chebi=CHEBI:57912\n"
)

OPERON_GENES = (
    OPERON_HEADER
    + "op_trp\t1\tg1\ttrpE\tb1\n"
    + "op_trp\t2\tg2\ttrpA\tb2\n"
    + "op_ara\t1\tg3\taraA\tb3\n"
    + "op_cya\t1\tg4\tcyaA\tb4\n"
    + "op_lac\t1\tg5\tlacZ\tb5\n"
    + "op_other\t1\tg6\tg6\tb6\n"
)

REGULON = {
    "edges": [
        {"tf": "TrpR", "target_operon": "op_trp", "sign": "-",
         "source": "synthetic", "status": "validated",
         "evidence": "synthetic documented"},
        {"tf": "AraC", "target_operon": "op_ara", "sign": "+",
         "source": "synthetic", "status": "validated",
         "evidence": "synthetic documented"},
        {"tf": "CRP", "target_operon": "op_cya", "sign": "+",
         "source": "synthetic", "status": "validated",
         "evidence": "synthetic documented"},
        {"tf": "LacI", "target_operon": "op_lac", "sign": "-",
         "source": "synthetic", "status": "validated",
         "evidence": "synthetic documented"},
    ],
}

NETWORK = (
    NETWORK_HEADER
    + "tf:TrpR\toperon:op_trp\ttf_operon\t-\tsynthetic\tdocumented\t"
    "documented\n"
    + "tf:TrpR\toperon:op_trp\ttf_operon\t-\tsynthetic\tdocumented\t"
    "documented\n"
)

CHEBI_NAMES = (
    "CHEBI:57912\tL-tryptophan\n"
    "CHEBI:58165\t3',5'-cyclic AMP\n"
    "CHEBI:17535\tL-arabinose\n"
    "CHEBI:17716\tlactose\n"
)


def _write(path: Path, content: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")
    return path


def _fixture(tmp_path: Path, *, metabolism: bool = True,
             ligand_evidence: bool = True) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    reg = data / "regulation" / GENOME
    _write(reg / "operon_genes.tsv", OPERON_GENES)
    _write(reg / "regulon.json", json.dumps(REGULON))
    _write(data / "metabolism" / "tsv" / "chebiId_name.tsv", CHEBI_NAMES)
    _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
           EFFECTORS)
    if ligand_evidence:
        _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
               LIGANDS)
    if metabolism:
        _write(out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv",
               METABOLIC)
    _write(out / "regulatory_network" / GENOME / "edges.tsv", NETWORK)
    return data, out


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _header(path: Path) -> tuple[str, ...]:
    with path.open(encoding="utf-8", newline="") as handle:
        return tuple(next(csv.reader(handle, delimiter="\t")))


def _candidates(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if row["status"] == STATUS_CANDIDATE]


def _find(rows: list[dict[str, str]], tf: str, ligand: str,
          status: str = STATUS_CANDIDATE) -> list[dict[str, str]]:
    return [row for row in rows
            if row["tf"] == tf and row["ligand"] == ligand
            and row["status"] == status]


# ---------------------------------------------------------------------------
# Contrato y registro
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("ligand_pathway_match")
    assert mod is not None
    assert mod.id == "ligand_pathway_match"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.run_fn is not None and mod.status_fn is not None
    assert set(mod.defaults()) == {
        "input_root", "include_transport", "include_insufficient",
        "include_not_checked", "max_rows"}
    data, _out = _fixture(tmp_path)
    status = mod.status(data)
    assert status.available, status.reasons
    assert status.detail["n_genomes_with_operon_genes"] == 1
    assert mod.selftest().startswith("OK ligand_pathway_match")


def test_contract_has_exact_columns(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    assert tuple(result["summary"]["columns"]) == CONTRACT_COLUMNS
    assert len(result["rows"]) > 0
    for row in result["rows"]:
        assert tuple(row) == CONTRACT_COLUMNS
        assert row["status"] in {
            STATUS_CANDIDATE, STATUS_INSUFFICIENT, STATUS_NOT_CHECKED}
        assert row["claim_level"] == lpm.CLAIM_LEVEL


# ---------------------------------------------------------------------------
# Calces TrpR/trp, AraC/ara, CRP/cAMP
# ---------------------------------------------------------------------------
def test_trpr_trp_candidate_exact(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    exact = [row for row in _find(result["rows"], "TrpR", "L-tryptophan")
             if row["operon_id"] == "op_trp"
             and row["enzyme_gene"] == "trpA"]
    assert len(exact) == 1, exact
    row = exact[0]
    assert row["reaction"] == "RHEA:10532"
    assert row["metabolite"] == "L-tryptophan"
    assert row["direction"] == "produces"
    assert row["match_level"] == "exact"
    assert row["score"] == "1.0"
    assert row["claim_level"] == lpm.CLAIM_LEVEL
    assert row["status"] == STATUS_CANDIDATE


def test_arac_ara_consumes_arabinose_exact_or_alias(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = _find(result["rows"], "AraC", "Arabinose")
    consumes = [row for row in rows
                if row["direction"] == "consumes"
                and row["enzyme_gene"] == "araA"
                and row["reaction"] == "RHEA:14821"]
    assert len(consumes) == 1, rows
    assert consumes[0]["operon_id"] == "op_ara"
    assert consumes[0]["match_level"] == "alias"
    assert consumes[0]["score"] == "0.6"


def test_crp_camp_candidate_alias(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = [row for row in _candidates(result["rows"])
            if row["tf"] == "CRP"]
    assert rows
    assert all(row["operon_id"] == "op_cya" for row in rows)
    assert all(row["direction"] == "produces" for row in rows)
    assert all(row["enzyme_gene"] == "cyaA" for row in rows)
    assert {row["ligand"] for row in rows} == {"cAMP", "cyclic-AMP"}
    assert {row["match_level"] for row in rows} == {"alias"}
    assert {row["score"] for row in rows} == {"0.6"}


# ---------------------------------------------------------------------------
# Alias, normalización y ChEBI
# ---------------------------------------------------------------------------
def test_match_names_exact_normalized_alias_chebi():
    assert match_names("L-tryptophan", (), "L-tryptophan", ())[0] == "exact"
    assert match_names("L-Tryptophan", (), "L-tryptophan", ())[0] == (
        "normalized")
    assert match_names("Tryptophan", (), "L-tryptophan", ())[0] == "alias"
    assert match_names("cAMP", (), "cyclic-AMP", ())[0] == "alias"
    assert match_names("Tryptophan", (), "L-tryptophan", ())[1] == 0.6
    assert match_names("L-Trp", {"CHEBI:57912"},
                       "L-tryptophan", {"CHEBI:57912"})[0] == "chebi"
    assert match_names("Tryptophan", (), "D-tryptophan", ()) is None


def test_alias_tryptophan_and_camp_in_rows(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    trp_alias = _find(result["rows"], "TrpR", "Tryptophan")
    assert trp_alias, result["rows"]
    assert all(row["match_level"] == "alias" for row in trp_alias)
    camp_alias = [row for row in _candidates(result["rows"])
                  if row["ligand"] in {"cAMP", "cyclic-AMP"}]
    assert camp_alias
    assert all(row["match_level"] == "alias" for row in camp_alias)


def test_chebi_only_match(tmp_path: Path):
    data, out = _fixture(tmp_path)
    chebi = data / "metabolism" / "tsv" / "chebiId_name.tsv"
    _write(chebi, CHEBI_NAMES + "CHEBI:57912\tL-Trp\n")
    ligand = out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv"
    _write(ligand, LIGANDS
           + "g\tTrpR\tL-Trp\tmetabolite\tp3\tlocal\tligand_candidate\t"
             "ligand_candidate\tsynthetic\n")
    result = build(data, GENOME, out)
    rows = _find(result["rows"], "TrpR", "L-Trp")
    assert rows, result["rows"]
    assert all(row["match_level"] == "chebi" for row in rows)
    assert all(row["score"] == "0.6" for row in rows)


def test_chebi_columns_are_accepted(tmp_path: Path):
    data, out = _fixture(tmp_path)
    ligand = out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv"
    _write(ligand,
           LIGAND_HEADER.rstrip("\n") + "\tchebi\n"
           "g\tTrpR\tL-Trp\tmetabolite\tp3\tlocal\tligand_candidate\t"
           "ligand_candidate\tsynthetic\tCHEBI:57912\n")
    metabolic = out / "metabolic_edges" / GENOME / "reaction_metabolite.tsv"
    _write(metabolic,
           METABOLIC_HEADER.rstrip("\n") + "\tchebi\n"
           "g\ttrpA\tRHEA:10532\tL-tryptophan\tproduct\tedge\t"
           "synthetic\tCHEBI:57912\n")
    result = build(data, GENOME, out)
    rows = _find(result["rows"], "TrpR", "L-Trp")
    assert rows, result["rows"]
    assert all(row["match_level"] == "chebi" for row in rows)
    assert all(row["score"] == "0.6" for row in rows)


# ---------------------------------------------------------------------------
# Reglas de procedencia y estados
# ---------------------------------------------------------------------------
def test_insufficient_when_no_metabolic_match(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = _find(result["rows"], "LacI", "IPTG", STATUS_INSUFFICIENT)
    assert len(rows) == 1, result["rows"]
    assert rows[0]["operon_id"] == ""
    assert rows[0]["reaction"] == ""
    assert rows[0]["claim_level"] == lpm.CLAIM_LEVEL
    assert "sin calce" in rows[0]["evidence"]


def test_missing_metabolism_is_not_checked(tmp_path: Path):
    data, out = _fixture(tmp_path, metabolism=False)
    result = build(data, GENOME, out)
    assert result["summary"]["n_candidate"] == 0
    assert result["rows"]
    assert all(row["status"] == STATUS_NOT_CHECKED
               for row in result["rows"])
    assert "reaction_metabolite" in result["rows"][0]["evidence"]


def test_missing_ligand_evidence_uses_consensus(tmp_path: Path):
    data, out = _fixture(tmp_path, ligand_evidence=False)
    result = build(data, GENOME, out)
    candidates = _candidates(result["rows"])
    assert {row["tf"] for row in candidates} >= {"TrpR", "AraC", "CRP"}
    assert not _find(result["rows"], "TrpR", "Tryptophan",
                     STATUS_NOT_CHECKED)


def test_no_tf_ligand_sources_emits_placeholder(tmp_path: Path):
    data, out = _fixture(tmp_path)
    for directory, table in (
            ("effector_consensus", "tf_effector_edges.tsv"),
            ("tf_ligand_evidence", "tf_ligand_edges.tsv")):
        (out / directory / GENOME / table).unlink()
    result = build(data, GENOME, out)
    assert result["summary"]["n_ligand_pairs"] == 0
    assert len(result["rows"]) == 1
    assert result["rows"][0]["status"] == STATUS_NOT_CHECKED
    assert result["rows"][0]["tf"] == ""


def test_same_operon_is_required(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    # g6 está en op_other, que ningún TF regula: no debe generar calce.
    assert not [row for row in result["rows"]
                if row["operon_id"] == "op_other"
                and row["status"] == STATUS_CANDIDATE]


def test_duplicate_tf_operon_edges_are_merged(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, GENOME, out)
    rows = [row for row in _find(result["rows"], "TrpR", "L-tryptophan")
            if row["operon_id"] == "op_trp"
            and row["enzyme_gene"] == "trpA"]
    assert len(rows) == 1, rows


def test_transport_can_be_excluded(tmp_path: Path):
    data, out = _fixture(tmp_path)
    included = build(data, GENOME, out, include_transport=True)
    excluded = build(data, GENOME, out, include_transport=False)
    transport = [row for row in _candidates(included["rows"])
                 if row["reaction"] == "RHEA:30007"]
    assert transport
    assert not [row for row in _candidates(excluded["rows"])
                if row["reaction"] == "RHEA:30007"]
    assert any(row["reaction"] == "RHEA:14821"
               for row in _candidates(excluded["rows"]))


# ---------------------------------------------------------------------------
# Ejecución del módulo
# ---------------------------------------------------------------------------
def test_run_writes_tsv_and_summary(tmp_path: Path):
    data, out = _fixture(tmp_path)
    mod = get("ligand_pathway_match")
    assert mod is not None
    ctx = RunContext(data_root=data, out_root=out,
                     config=mod.defaults(), log=lambda _message: None)
    result = mod.run(ctx, GENOME)
    assert result.ok, result.error
    tsv = result.outputs["tsv"]
    summary_path = result.outputs["summary"]
    assert tsv.is_file() and summary_path.is_file()
    assert _header(tsv) == CONTRACT_COLUMNS
    rows = _rows(tsv)
    assert any(row["status"] == STATUS_CANDIDATE for row in rows)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["benchmark"]["no_gold"] is True
    assert summary["cycle_closure"] is False
    assert summary["binding_claim"] is False
    assert summary["n_rows"] == len(rows)
    assert summary["n_candidate"] >= 1
