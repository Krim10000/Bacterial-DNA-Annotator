"""Pruebas sintéticas de ``functional_prior`` (sin red ni datos reales)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.functional_prior.module import (
    COLUMNS,
    MODULE_ID,
    build,
)


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rows_by_tf(result: dict) -> dict[str, dict[str, str]]:
    return {row["tf"]: row for row in result["rows"]}


def _base_data(tmp_path: Path) -> tuple[Path, Path]:
    """Datos mínimos: TrpR, AraC, RecA y un candidato sin texto."""
    data = tmp_path / "data"
    out = tmp_path / "out"
    genome = "g1"
    _write(data / "regulation" / genome / "genes.tsv",
           "genome\tgene_id\tgene_name\tproduct\tdbxref\n"
           f"{genome}\tP1\ttrpR\tDNA-binding transcriptional repressor "
           "TrpR; tryptophan-binding\t\n"
           f"{genome}\tP2\taraC\tDNA-binding transcriptional activator "
           "AraC; arabinose-responsive\t\n"
           f"{genome}\tP3\trecA\tDNA recombination/repair protein RecA\t\n"
           f"{genome}\tP4\tyxx\t\t\n")
    _write(data / "tf_candidates" / genome / "tf_candidates.tsv",
           "genome\tprotein_id\tgene\ttf_candidate\ttf_family\t"
           "architecture\tcomponent\n"
           f"{genome}\tP1\ttrpR\tyes\tother\ttf_like\tother\n"
           f"{genome}\tP2\taraC\tyes\tother\ttf_like\tother\n"
           f"{genome}\tP3\trecA\tno\tother\ttf_like\tother\n"
           f"{genome}\tP4\tyxx\tyes\tother\ttf_like\tother\n")
    return data, out


def test_roles_effectors_and_signs(tmp_path: Path) -> None:
    data, out = _base_data(tmp_path)
    result = build(data, "g1", out)
    rows = _rows_by_tf(result)

    assert set(rows) == {"trpR", "araC", "recA", "yxx"}
    assert set(rows["trpR"]) == set(COLUMNS)
    assert [row["tf"] for row in result["rows"]] == ["araC", "recA", "trpR",
                                                    "yxx"]

    trp = rows["trpR"]
    assert trp["role"] == "repressor"
    assert trp["effector"] == "tryptophan"
    assert trp["effector_type"] == "metabolite"
    assert trp["sign_target"] == "-"
    assert trp["sign_effector"] == "+"
    assert trp["claim_level"] == "functional_prior"
    assert trp["status"] == "candidate"

    ara = rows["araC"]
    assert ara["role"] == "activator"
    assert ara["effector"] == "arabinose"
    assert ara["effector_type"] == "metabolite"
    assert ara["sign_target"] == "+"
    assert ara["sign_effector"] == "+"
    assert ara["status"] == "candidate"

    rec = rows["recA"]
    assert rec["role"] == "unknown"
    assert rec["condition"] == "DNA damage/SOS"
    assert rec["effector"] == ""
    assert rec["sign_target"] == "unknown"
    assert rec["sign_effector"] == "unknown"
    assert rec["status"] == "candidate"
    assert "accesorio SOS" in rec["evidence"]
    assert "no cierra el ciclo" in rec["evidence"]

    missing = rows["yxx"]
    assert missing["role"] == "unknown"
    assert missing["effector"] == ""
    assert missing["condition"] == ""
    assert missing["sign_target"] == "unknown"
    assert missing["sign_effector"] == "unknown"
    assert missing["status"] == "not_checked"
    assert missing["claim_level"] == "functional_prior"
    assert "not_checked no es ausencia" in missing["evidence"]

    summary = result["summary"]
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["n_rows"] == 4
    assert summary["by_status"] == {"candidate": 3, "not_checked": 1}
    assert summary["no_cases"] is True
    assert summary["no_ground_truth"] is True
    assert summary["network"] is False


def test_sign_effector_is_not_copied_from_sign_target(tmp_path: Path) -> None:
    data = tmp_path / "data"
    genome = "g1"
    _write(data / "regulation" / genome / "genes.tsv",
           "genome\tgene_id\tgene_name\tproduct\n"
           f"{genome}\tP1\tlexA\tDNA-binding transcriptional repressor LexA\n"
           f"{genome}\tP2\taraC\tDNA-binding transcriptional dual regulator "
           "AraC; arabinose-responsive\n")
    _write(data / "tf_candidates" / genome / "tf_candidates.tsv",
           "genome\tprotein_id\tgene\ttf_candidate\n"
           f"{genome}\tP1\tlexA\tyes\n"
           f"{genome}\tP2\taraC\tyes\n")
    rows = _rows_by_tf(build(data, genome))
    assert rows["lexA"]["sign_target"] == "-"
    assert rows["lexA"]["sign_effector"] == "unknown"
    assert rows["araC"]["role"] == "dual"
    assert rows["araC"]["effector"] == "arabinose"
    assert rows["araC"]["sign_target"] == "unknown"
    assert rows["araC"]["sign_effector"] == "unknown"


def test_go_role_and_effector(tmp_path: Path) -> None:
    data = tmp_path / "data"
    genome = "g1"
    _write(data / "regulation" / genome / "genes.tsv",
           "genome\tgene_id\tgene_name\tproduct\n"
           f"{genome}\tP1\tx\tHTH-type transcriptional regulator X\n")
    _write(data / "tf_candidates" / genome / "tf_candidates.tsv",
           "genome\tprotein_id\tgene\ttf_candidate\n"
           f"{genome}\tP1\tx\tyes\n")
    _write(data / "labels" / "go_mf_cc" / genome / "gene_go.tsv",
           "genome\tgene_id\tgene_name\tacc\tgo_id\tgo_name\taspect\t"
           "namespace\tevidence\tevidence_class\tsource\ttaxon\tassigned_by\n"
           f"{genome}\tP1\tx\t\tGO:0001217\tDNA-binding transcription "
           "repressor activity\tF\tmolecular_function\tIDA\texperimental\t"
           "synthetic\t\t\n"
           f"{genome}\tP1\tx\t\tGO:0004830\ttryptophan binding\tF\t"
           "molecular_function\tIDA\texperimental\tsynthetic\t\t\n")
    rows = _rows_by_tf(build(data, genome))
    assert rows["x"]["role"] == "repressor"
    assert rows["x"]["effector"] == "tryptophan"
    assert rows["x"]["sign_target"] == "-"
    assert rows["x"]["sign_effector"] == "+"
    assert "GO:0001217" in rows["x"]["evidence"]
    assert "GO:0004830" in rows["x"]["evidence"]


def test_headerless_functional_annotation(tmp_path: Path) -> None:
    data = tmp_path / "data"
    genome = "g1"
    _write(data / "regulation" / genome / "genes.tsv",
           "genome\tgene_id\tgene_name\tproduct\n"
           f"{genome}\tP1\ttrpR\t\n")
    _write(data / "tf_candidates" / genome / "tf_candidates.tsv",
           "genome\tprotein_id\tgene\ttf_candidate\n"
           f"{genome}\tP1\ttrpR\tyes\n")
    _write(data / "annotations_ab_initio" / genome / "functional.tsv",
           "P1\tsp|P0A8T5|TRPR_ECOLI\t99\t100\t0\t0\t1\t100\t1\t100\t"
           "1e-50\t200\tsp|P0A8T5|TRPR_ECOLI Tryptophan-responsive "
           "transcriptional repressor OS=Escherichia coli GN=trpR PE=1 "
           "SV=1\n")
    rows = _rows_by_tf(build(data, genome))
    assert rows["trpR"]["role"] == "repressor"
    assert rows["trpR"]["effector"] == "tryptophan"
    assert rows["trpR"]["sign_effector"] == "+"
    assert "functional" in rows["trpR"]["evidence"]


def test_header_functional_annotation(tmp_path: Path) -> None:
    data = tmp_path / "data"
    genome = "g1"
    _write(data / "regulation" / genome / "genes.tsv",
           "genome\tgene_id\tgene_name\tproduct\n"
           f"{genome}\tP1\taraC\t\n")
    _write(data / "tf_candidates" / genome / "tf_candidates.tsv",
           "genome\tprotein_id\tgene\ttf_candidate\n"
           f"{genome}\tP1\taraC\tyes\n")
    _write(data / "annotations_ab_initio" / genome / "functional.tsv",
           "qseqid\tsseqid\tpident\tlength\tevalue\tbitscore\tstitle\n"
           "P1\tsp|P0A9E1|ARAC_ECOLI\t99\t100\t1e-50\t200\t"
           "sp|P0A9E1|ARAC_ECOLI Arabinose operon regulatory protein "
           "OS=Escherichia coli GN=araC PE=1 SV=1\n")
    rows = _rows_by_tf(build(data, genome))
    assert rows["araC"]["role"] == "unknown"
    assert rows["araC"]["effector"] == "arabinose"
    assert rows["araC"]["status"] == "candidate"


def test_run_writes_table_and_summary(tmp_path: Path) -> None:
    data, out = _base_data(tmp_path)
    mod = get(MODULE_ID)
    assert mod is not None
    ctx = RunContext(data_root=data, out_root=out, config=mod.defaults())
    result = mod.run(ctx, "g1")
    assert result.ok, result.error
    table = out / MODULE_ID / "g1" / "functional_prior.tsv"
    summary_path = out / MODULE_ID / "g1" / "summary.json"
    assert table.is_file()
    assert summary_path.is_file()
    rows = _read(table)
    assert list(rows[0]) == list(COLUMNS)
    assert len(rows) == 4
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["outputs"]["table"].endswith("functional_prior.tsv")


def test_option_drops_not_checked(tmp_path: Path) -> None:
    data, out = _base_data(tmp_path)
    result = build(data, "g1", out, include_not_checked=False)
    rows = _rows_by_tf(result)
    assert "yxx" not in rows
    assert result["summary"]["n_rows"] == 3



def test_tf_candidates_product_without_genes_or_flag(tmp_path: Path) -> None:
    data = tmp_path / "data"
    genome = "g1"
    _write(data / "tf_candidates" / genome / "tf_candidates.tsv",
           "genome\tprotein_id\tgene\tproduct\n"
           f"{genome}\tP1\ttrpR\tDNA-binding transcriptional repressor "
           "TrpR; tryptophan-binding\n")
    rows = _rows_by_tf(build(data, genome))
    assert rows["trpR"]["role"] == "repressor"
    assert rows["trpR"]["effector"] == "tryptophan"
    assert rows["trpR"]["sign_effector"] == "+"
    assert rows["trpR"]["status"] == "candidate"

def test_module_does_not_use_network_or_cases() -> None:
    source = Path(__file__).resolve().parents[1] / \
        "modules" / "functional_prior" / "module.py"
    text = source.read_text(encoding="utf-8")
    for forbidden in ("import requests", "import urllib", "http://",
                      "https://"):
        assert forbidden not in text
    mod = get(MODULE_ID)
    assert mod is not None
    artifacts = set(mod.consumes) | set(mod.produces)
    assert "cases" not in artifacts
    assert "regulon" not in artifacts
    assert "ground_truth" not in artifacts
