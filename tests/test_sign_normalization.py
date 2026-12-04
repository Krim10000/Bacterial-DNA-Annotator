"""Pruebas sintéticas de ``sign_normalization``.

No usan red, no leen ``data/`` ni ``out/`` reales y no escriben en el proyecto.
Construyen un genoma mínimo en ``tmp_path`` y comprueban:

- separación ``sign_target`` / ``sign_effector``;
- TrpR (- / + -> -) y AraC (+ / + -> +);
- alias ``L-tryptophan``/``Tryptophan`` y ``cAMP``/``cyclic-AMP``;
- que ``regulation=repressed/activated`` no se reutiliza como signo del efector;
- conflicto conservado cuando dos semánticas explícitas discrepan;
- ausencia de efector, ligandos y ``functional_prior`` opcional;
- contrato de columnas, resumen y ejecución desde la GUI.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.sign_normalization.module import (
    BUILTIN_FUNCTIONAL_PRIORS,
    OUTPUT_COLUMNS,
    SIGN_SEMANTICS,
    build,
)

GENOME = "g1"

CONSENSUS_HEADER = (
    "genome\ttf\teffector\tsign\tsource\tevidence\tclaim_level\tstatus\t"
    "sources\tconflict"
)
PRIOR_HEADER = (
    "genome\ttf\teffector\trole\tsign_effector\tsign_target\t"
    "mechanism\tsource\tevidence\tclaim_level\tstatus"
)
LIGAND_HEADER = (
    "genome\ttf\tligand\tligand_type\tsource\tevidence\tclaim_level\tstatus"
)


# ---------------------------------------------------------------------------
# Utilidades sintéticas
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _write_json(path: Path, payload: object) -> Path:
    return _write(path, json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def _consensus_rows(rows: list[str]) -> str:
    return CONSENSUS_HEADER + "\n" + "\n".join(rows) + "\n"


def _prior_rows(rows: list[str]) -> str:
    return PRIOR_HEADER + "\n" + "\n".join(rows) + "\n"


def _ligand_rows(rows: list[str]) -> str:
    return LIGAND_HEADER + "\n" + "\n".join(rows) + "\n"


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _regulon(path: Path, edges: list[dict[str, object]]) -> Path:
    return _write_json(path, {"genome": GENOME, "edges": edges})


def _edge(tf: str, sign: str, target: str = "op1") -> dict[str, object]:
    return {
        "tf": tf,
        "target_operon": f"{GENOME}:{target}",
        "target_label": target,
        "sign": sign,
        "source": "documented",
        "status": "validated",
        "evidence": "synthetic",
    }


def _dataset(tmp_path: Path) -> tuple[Path, Path]:
    """Dataset canónico: TrpR, AraC, CRP, FNR y un TF sin datos."""
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("TrpR", "-", "trpLEDCBA"),
        _edge("AraC", "+", "araBAD"),
        _edge("CRP", "+", "lacZYA"),
        _edge("FNR", "+", "narGHJI"),
    ])
    _write(
        out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
        _consensus_rows([
            # Mismo par: signo - de active_conformation y + de regulation.
            f"{GENOME}\ttrpR\tL-tryptophan\t-\tRegulonDB\t"
            "active_conformation=DNA-binding transcriptional repressor "
            "TrpR-L-tryptophan\tcurated_reference\tconsensus\t"
            "effector_curated\tno",
            f"{GENOME}\ttrpR\tTryptophan\t+\tPRODORIC\t"
            "regulation=activated\tcurated_reference\tconsensus\t"
            "effector_curated\tno",
            # AraC: PRODORIC dice regulation=repressed; NO es sign_effector.
            f"{GENOME}\taraC\tArabinose\t-\tPRODORIC\t"
            "regulation=repressed\tcurated_reference\tconsensus\t"
            "effector_curated\tno",
            # CRP: alias cAMP / cyclic-AMP; la forma activa nombra el efector.
            f"{GENOME}\tcrp\tcAMP\t+\tPRODORIC\t"
            "regulation=activated\tcurated_reference\tconsensus\t"
            "effector_curated\tno",
            f"{GENOME}\tcrp\tcyclic-AMP\t\tRegulonDB\t"
            "active_conformation=CRP-cyclic-AMP DNA-binding transcriptional "
            "dual regulator\tcurated_reference\tconsensus\t"
            "effector_curated\tno",
            # FNR: regulation=repressed no se reutiliza; queda partial.
            f"{GENOME}\tfnr\tOxygen\t-\tPRODORIC\t"
            "regulation=repressed\tcurated_reference\tconsensus\t"
            "effector_curated\tno",
        ]),
    )
    _write(
        data / "metabolism" / "tsv" / "chebiId_name.tsv",
        "CHEBI:57912\t L-tryptophan\n"
        "CHEBI:58165\t 3',5'-cyclic AMP\n"
        "CHEBI:17535\t L-arabinose\n",
    )
    _write(
        out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
        _ligand_rows([
            f"{GENOME}\taraC\tArabinose\tmetabolite\teffector_structure\t"
            "ligand_candidate: bolsillo x efector\tligand_candidate\t"
            "ligand_candidate",
        ]),
    )
    return out, data


def _build(out: Path, data: Path, **config):
    return build(out, GENOME, data,
                 **{"include_no_effector": True,
                    "use_functional_prior": True,
                    "use_builtin_prior": True,
                    "use_ligand_evidence": True,
                    "include_binding_only": False, **config})


def _by_tf(result: dict) -> dict[str, dict[str, str]]:
    return {row["tf"]: row for row in result["rows"]}


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("sign_normalization")
    assert mod is not None
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.order == 41
    assert {option.key for option in mod.options} == {
        "include_no_effector", "use_functional_prior", "use_builtin_prior",
        "use_ligand_evidence", "include_binding_only",
    }
    status = mod.status(tmp_path)
    assert status.available
    assert isinstance(mod.selftest(), str)
    assert "sign_normalization" in mod.selftest()
    assert OUTPUT_COLUMNS == (
        "genome", "tf", "effector", "sign_target", "sign_effector",
        "cycle_sign", "sign_semantics", "sources", "conflict", "evidence",
        "claim_level", "status",
    )
    assert "TF->operon" in SIGN_SEMANTICS
    assert "effector->TF" in SIGN_SEMANTICS
    assert {prior["tf"] for prior in BUILTIN_FUNCTIONAL_PRIORS} == {
        "TrpR", "AraC"}


# ---------------------------------------------------------------------------
# Separación de signos y alias
# ---------------------------------------------------------------------------
def test_trpr_arac_crp_keep_two_sign_semantics(tmp_path: Path):
    out, data = _dataset(tmp_path)
    result = _build(out, data)
    rows = _by_tf(result)

    assert set(rows) == {"TrpR", "AraC", "CRP", "FNR"}

    trpr = rows["TrpR"]
    assert trpr["effector"] == "L-tryptophan"
    assert trpr["sign_target"] == "-"
    assert trpr["sign_effector"] == "+"
    assert trpr["cycle_sign"] == "-"
    assert trpr["conflict"] == "no"
    assert trpr["claim_level"] == "normalized_prior"
    assert trpr["status"] == "normalized"
    assert trpr["sign_semantics"] == SIGN_SEMANTICS
    assert "regulon" in trpr["sources"]
    assert "effector_consensus" in trpr["sources"]
    assert "functional_prior" in trpr["sources"]
    assert "target_regulation(rejected)" in trpr["evidence"]
    assert "active_conformation" in trpr["evidence"]
    assert "Tryptophan->L-tryptophan" in trpr["evidence"]
    assert "CHEBI:57912" in trpr["evidence"]

    arac = rows["AraC"]
    assert arac["effector"] == "Arabinose"
    assert arac["sign_target"] == "+"
    assert arac["sign_effector"] == "+"
    assert arac["cycle_sign"] == "+"
    assert arac["conflict"] == "no"
    assert arac["claim_level"] == "soft"   # prior builtin, no active_conf
    assert arac["status"] == "normalized"
    assert "tf_ligand_evidence" in arac["sources"]
    assert "regulation=repressed" in arac["evidence"]
    assert "target_regulation(rejected)" in arac["evidence"]
    # El signo - de PRODORIC no se copia al efector.
    assert arac["sign_effector"] != "-"

    crp = rows["CRP"]
    assert crp["effector"] == "3',5'-cyclic AMP"
    assert crp["sign_target"] == "+"
    assert crp["sign_effector"] == "+"
    assert crp["cycle_sign"] == "+"
    assert crp["conflict"] == "no"
    assert crp["claim_level"] == "normalized_prior"
    assert crp["status"] == "normalized"
    assert "cAMP->3',5'-cyclic AMP" in crp["evidence"]
    assert "cyclic-AMP->3',5'-cyclic AMP" in crp["evidence"]
    assert "CHEBI:58165" in crp["evidence"]
    assert sum(1 for row in result["rows"] if row["tf"] == "CRP") == 1

    fnr = rows["FNR"]
    assert fnr["sign_target"] == "+"
    assert fnr["sign_effector"] == "unknown"
    assert fnr["cycle_sign"] == "unknown"
    assert fnr["conflict"] == "no"
    assert fnr["status"] == "partial"
    assert fnr["claim_level"] == "soft"

    summary = result["summary"]
    assert summary["n_tfs"] == 4
    assert summary["n_rows"] == 4
    assert summary["n_normalized"] == 3
    assert summary["n_partial"] == 1
    assert summary["by_sign_effector"]["+"] == 3
    assert summary["by_sign_effector"]["unknown"] == 1
    assert summary["by_cycle_sign"]["+"] == 2
    assert summary["by_cycle_sign"]["-"] == 1
    assert summary["n_alias_merges"] >= 2
    assert summary["n_rejected_regulation_signs"] >= 3


def test_builtin_prior_can_be_disabled(tmp_path: Path):
    out, data = _dataset(tmp_path)
    result = _by_tf(_build(out, data, use_builtin_prior=False))
    arac = result["AraC"]
    assert arac["sign_target"] == "+"
    assert arac["sign_effector"] == "unknown"
    assert arac["cycle_sign"] == "unknown"
    assert arac["conflict"] == "no"       # no es contradicción, es unknown
    assert arac["status"] == "partial"
    assert arac["claim_level"] == "soft"
    # TrpR conserva + por active_conformation, sin prior builtin.
    assert result["TrpR"]["sign_effector"] == "+"


def test_column_contract_is_written(tmp_path: Path):
    out, data = _dataset(tmp_path)
    mod = get("sign_normalization")
    assert mod is not None
    cfg = mod.defaults()
    ctx = RunContext(data_root=data, out_root=out, config=cfg)
    run = mod.run(ctx, GENOME)
    assert run.ok, run.error
    table = run.outputs["table"]
    assert table == out / "sign_normalization" / GENOME / \
        "tf_sign_normalization.tsv"
    with table.open(encoding="utf-8", newline="") as fh:
        header = tuple(next(csv.reader(fh, delimiter="\t")))
    assert header == OUTPUT_COLUMNS
    assert _read(table)
    summary = json.loads(run.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["module"] == "sign_normalization"
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] == "no_gold"
    assert summary["inputs"]["regulon"]["present"] is True
    assert summary["inputs"]["effector_consensus"]["n_used"] == 6
    assert summary["inputs"]["chebi"]["present"] is True
    assert any("sign_effector" in rule for rule in summary["rules"])
    assert run.metrics["n_normalized"] == 3
    assert run.metrics["n_partial"] == 1
    assert ctx.results["sign_normalization"] == [table,
                                                 run.outputs["summary"]]


# ---------------------------------------------------------------------------
# Conflictos
# ---------------------------------------------------------------------------
def test_mixed_target_signs_are_a_conflict(tmp_path: Path):
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("Dual", "+", "opA"),
        _edge("Dual", "-", "opB"),
    ])
    _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
           _consensus_rows([
               f"{GENOME}\tdual\tsignal\t+\tRegulonDB\t"
               "active_conformation=Dual-signal DNA-binding transcriptional "
               "activator\tcurated_reference\tconsensus\teffector_curated\tno",
           ]))
    row = _by_tf(_build(out, data))["Dual"]
    assert row["sign_target"] == "unknown"
    assert row["sign_effector"] == "+"
    assert row["cycle_sign"] == "unknown"
    assert row["conflict"] == "yes"
    assert row["status"] == "conflict"
    assert row["claim_level"] == "soft"
    assert "sign_target en conflicto" in row["evidence"]


def test_disagreeing_effector_semantics_are_a_conflict(tmp_path: Path):
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("T2", "+", "opA"),
    ])
    _write(out / "effector_consensus" / GENOME / "tf_effector_edges.tsv",
           _consensus_rows([
               f"{GENOME}\tt2\tE\t+\tRegulonDB\t"
               "active_conformation=T2-E DNA-binding transcriptional "
               "activator\tcurated_reference\tconsensus\teffector_curated\tno",
           ]))
    # ``functional_prior`` explícito dice lo contrario.
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           _prior_rows([
               f"{GENOME}\tT2\tE\t\t-\t\t\tUniProt\tsynthetic\t"
               "normalized_prior\tsoft",
           ]))
    row = _by_tf(_build(out, data))["T2"]
    assert row["sign_target"] == "+"
    assert row["sign_effector"] == "unknown"
    assert row["cycle_sign"] == "unknown"
    assert row["conflict"] == "yes"
    assert row["status"] == "conflict"
    assert "sign_effector en conflicto" in row["evidence"]


def test_role_conflict_does_not_force_the_cycle(tmp_path: Path):
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("T3", "+", "opA"),
    ])
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           _prior_rows([
               f"{GENOME}\tT3\tE\tactivator\t+\t\t\tUniProt\tsynthetic\t"
               "normalized_prior\tsoft",
               f"{GENOME}\tT3\tF\trepressor\t+\t\t\tUniProt\tsynthetic\t"
               "normalized_prior\tsoft",
           ]))
    result = _build(out, data)
    # E no tiene role conflict; F sí (repressor vs sign_target +).
    rows = {row["effector"]: row for row in result["rows"]}
    assert rows["E"]["conflict"] == "no"
    assert rows["E"]["cycle_sign"] == "+"
    assert rows["F"]["conflict"] == "yes"
    assert rows["F"]["cycle_sign"] == "unknown"
    assert "role=repressor" in rows["F"]["evidence"]


# ---------------------------------------------------------------------------
# Faltantes y fuentes opcionales
# ---------------------------------------------------------------------------
def test_no_effector_rows_and_toggle(tmp_path: Path):
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("Orphan", "-", "opA"),
    ])
    result = _build(out, data)
    row = _by_tf(result)["Orphan"]
    assert row["effector"] == ""
    assert row["sign_target"] == "-"
    assert row["sign_effector"] == "unknown"
    assert row["status"] == "no_effector"
    assert row["claim_level"] == "soft"
    assert "effector[none]" in row["evidence"]

    hidden = _build(out, data, include_no_effector=False)
    assert hidden["rows"] == []
    assert hidden["summary"]["n_no_effector"] == 0


def test_without_inputs_is_an_error(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        build(tmp_path / "out", GENOME, tmp_path / "data")


def test_ligand_only_rows_are_opt_in(tmp_path: Path):
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("T1", "+", "opA"),
    ])
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv",
           _ligand_rows([
               f"{GENOME}\tT4\tLigandX\tmetabolite\teffector_structure\t"
               "ligand_candidate\tligand_candidate\tligand_candidate",
           ]))
    without = _build(out, data)
    assert "T4" not in {row["tf"] for row in without["rows"]}

    with_binding = _build(out, data, include_binding_only=True)
    row = _by_tf(with_binding)["T4"]
    assert row["effector"] == "LigandX"
    assert row["sign_effector"] == "unknown"
    assert row["status"] == "binding_only"
    assert row["sources"] == "tf_ligand_evidence"


def test_functional_prior_adds_pair_and_mechanism(tmp_path: Path):
    out, data = tmp_path / "out", tmp_path / "data"
    _regulon(data / "regulation" / GENOME / "regulon.json", [
        _edge("T5", "-", "opA"),
        _edge("T6", "-", "opB"),
    ])
    _write(out / "functional_prior" / GENOME / "functional_prior.tsv",
           _prior_rows([
               # sign_effector explícito, sin consenso.
               f"{GENOME}\tT5\tE5\t\t+\t\t\tUniProt\tsynthetic\t"
               "normalized_prior\tsoft",
               # Solo rol + mecanismo: corepresor de un represor -> +.
               f"{GENOME}\tT6\tE6\trepressor\t\t\tcorepressor\tUniProt\t\t"
               "normalized_prior\tsoft",
           ]))
    result = _build(out, data)
    rows = _by_tf(result)
    assert rows["T5"]["sign_target"] == "-"
    assert rows["T5"]["sign_effector"] == "+"
    assert rows["T5"]["cycle_sign"] == "-"
    assert rows["T5"]["status"] == "normalized"
    assert rows["T6"]["sign_effector"] == "+"
    assert rows["T6"]["conflict"] == "no"
    assert "functional_prior" in rows["T5"]["sources"]


# ---------------------------------------------------------------------------
# Validación y degradación
# ---------------------------------------------------------------------------
def test_invalid_genome_is_rejected(tmp_path: Path):
    for bad in ("", "../x", "a/b", ".."):
        with pytest.raises(ValueError):
            build(tmp_path, bad, tmp_path)

    mod = get("sign_normalization")
    assert mod is not None
    ctx = RunContext(data_root=tmp_path, out_root=tmp_path,
                     config=mod.defaults())
    assert not mod.run(ctx, "").ok
