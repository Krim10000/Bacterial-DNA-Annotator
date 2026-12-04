"""Esquema y módulo control_loops."""
from __future__ import annotations

from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.control_loops.schema import Edge, Node


def test_schema_types():
    n = Node("tf:LacI", "tf", "LacI")
    e = Edge("tf:LacI", "operon:lac", "tf_regulon", "-", status="documented")
    assert n.type == "tf"
    assert e.sign == "-"


def test_control_loops_k12(tmp_path: Path):
    mod = get("control_loops")
    assert mod is not None
    ctx = RunContext(Path("data"), tmp_path, mod.defaults())
    r = mod.run(ctx, "ecoli_k12")
    assert r.ok, r.error
    assert r.metrics["loops"] == 7
    assert r.metrics["statements"] == 7
    text = (tmp_path / "control_loops/ecoli_k12/control_statements.md").read_text()
    assert "LacI" in text and "reprime" in text
    assert "TrpR" in text
    assert "LexA" in text
    assert "Fur" in text
    assert "CRP/glucosa" not in text  # el case id es crp_glucose
    assert "crp_glucose" in text and "fnr_anaerobiosis" in text
    assert "sigma70" in text and "RegulonDB GT lacZp1" in text
    assert "strong_suspicion" in text
    assert "85" in text
    assert "incomplete" in text
    assert (tmp_path / "control_loops/ecoli_k12/control_validation.tsv").exists()


def test_control_loops_generic_genome(tmp_path: Path):
    mod = get("control_loops")
    ctx = RunContext(Path("data"), tmp_path, mod.defaults())
    r = mod.run(ctx, "GCF_001296145.1_ASM129614v1")
    assert r.ok, r.error
    assert r.metrics["loops"] == 0
    assert r.metrics["statements"] >= 1
    text = (tmp_path / "control_loops/GCF_001296145.1_ASM129614v1/control_statements.md").read_text()
    assert "Lazo" not in text or "sin" in text.lower()


def test_ambiguous_sigma_is_not_forced():
    from modules.control_loops.module import _sigma_choice
    row = {"sigma": "sigma32", "status": "unresolved",
           "alternatives": '[{"sigma":"sigma32","score":10.858,"pvalue":0.109},'
                           '{"sigma":"sigma70","score":9.680,"pvalue":0.109}]'}
    txt, status, _ = _sigma_choice(row)
    assert txt == "sigma32/sigma70"
    assert status == "ambiguous"


def test_external_edges_contract(tmp_path: Path):
    import shutil
    from modules.control_loops.module import _external_edges
    d = tmp_path / "regulation" / "g"
    d.mkdir(parents=True)
    (d / "external_edges.tsv").write_text(
        "genome\tsource\tkind\ttf\toperon_id\ttarget_label\tsign\tscore\tconfidence\tstatus\tevidence\n"
        "g\tAbasy\ttf_operon\tCRP\top1\tlacZYA\t+\t0.9\tmedium\texternal_candidate\tcurated\n",
        encoding="utf-8")
    rows = _external_edges(tmp_path, "g")
    assert rows and rows[0]["source"] == "Abasy"
