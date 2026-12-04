"""Pruebas sintéticas de ``effector_context`` (sin red ni datos reales)."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.effector_context.module import CANONICAL_COLUMNS


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _dataset(tmp_path: Path, *, with_curated: bool = True,
             with_targets: bool = True, with_network: bool = True) -> Path:
    root = tmp_path / "data"
    genome = "g1"
    reg = root / "regulation" / genome
    _write(reg / "genes.tsv", (
        "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tec\tacc\n"
        "g1\tp1\tb1\tg1a\tenzyme one\t1.1.1.1\tP1\n"
        "g1\tp2\tb2\tg1b\tenzyme two\t\t\n"
        "g1\tp3\tb3\tg1c\tenzyme three\t2.2.2.2\tP3\n"
        "g1\tp4\tb4\tg1d\tenzyme four\t\t\n"
    ))
    _write(reg / "operon_genes.tsv", (
        "operon_id\tposition\tgene_id\tgene_name\tcontig\tstart\tend\tstrand\n"
        "op1\t1\tp1\tg1a\tc1\t10\t20\t1\n"
        "op1\t2\tp2\tg1b\tc1\t30\t50\t1\n"
        "op2\t1\tp3\tg1c\tc1\t60\t80\t1\n"
        "op3\t1\tp4\tg1d\tc1\t90\t110\t1\n"
    ))
    _write(reg / "regulon.json", json.dumps({
        "edges": [
            {"tf": "T1", "target_operon": "op1", "target_genes": "b1",
             "sign": "-", "source": "documented", "evidence": "edge-T1-op1"},
            {"tf": "T1", "target_operon": "op2", "target_genes": "b3",
             "sign": "-", "source": "documented", "evidence": "edge-T1-op2"},
            {"tf": "T2", "target_operon": "op3", "target_genes": "b4",
             "sign": "+", "source": "motif", "evidence": "edge-T2-op3"},
            {"tf": "T3", "target_operon": "op_sin_genes",
             "target_genes": "b9", "sign": "+", "source": "motif",
             "evidence": "edge-T3"},
        ]
    }))
    if with_curated:
        _write(root / "metabolism" / "curated_pathways" / genome /
               "curated_pathways.tsv", (
            "genome\tpathway_id\tpathway\ttarget_id\ttarget\tstep_ec\t"
            "step_rhea\tcandidate_gene\tcandidate_protein\tstatus\tevidence\n"
            "g1\tmap1\tPath one\tmap1::trehalose\ttrehalose\t1.1.1.1\t"
            "RHEA:1111\tp1\tp1\tcomplete\trhea=RHEA:1111\n"
            "g1\tmap2\tPath two\tmap2::glycine\tglycine\t2.2.2.2\t"
            "RHEA:2222\tp3\tp3\tcomplete\trhea=RHEA:2222\n"
        ))
    if with_targets:
        _write(root / "metabolism" / "targets" / "targets.tsv", (
            "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec\n"
            "map1::trehalose\tmap1\tPath one\ttrehalose\tcore\tP1\t"
            "RHEA:1111\t1.1.1.1\n"
            "map2::glycine\tmap2\tPath two\tglycine\tcore\tP2\t"
            "RHEA:2222\t2.2.2.2\n"
        ))
    if with_network:
        _write(root / "metabolism" / "g1_network.json", json.dumps({
            "nodes": [{"type": "protein", "id": "P1"},
                      {"type": "reaction", "id": "RHEA:1111"}],
            "links": [{"relation": "catalyzes", "source": "P1",
                       "target": "RHEA:1111"}],
        }))
    return root


def _run(root: Path, out: Path, **config) -> tuple[object, list[dict[str, str]]]:
    mod = get("effector_context")
    assert mod is not None
    cfg = mod.defaults()
    cfg.update(config)
    ctx = RunContext(data_root=root, out_root=out, config=cfg)
    result = mod.run(ctx, "g1")
    return result, _read(result.outputs["tsv"]) if result.ok else []


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("effector_context")
    assert mod is not None
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert {option.key for option in mod.options} == {
        "max_tfs", "include_no_data", "use_network"}
    root = _dataset(tmp_path)
    status = mod.status(root)
    assert status.available
    assert status.detail["n_genomes_with_operon_genes"] == 1
    assert status.detail["n_genomes_with_curated_pathways"] == 1
    assert isinstance(mod.selftest(), str) and "effector_context" in mod.selftest()


# ---------------------------------------------------------------------------
# Asociación explícita
# ---------------------------------------------------------------------------
def test_only_explicit_operon_pathway_links_become_candidates(tmp_path: Path):
    root = _dataset(tmp_path)
    result, rows = _run(root, tmp_path / "out")
    assert result.ok, result.error
    assert result.outputs["tsv"].exists()
    assert result.outputs["summary"].exists()

    with result.outputs["tsv"].open(encoding="utf-8", newline="") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    assert tuple(header[:len(CANONICAL_COLUMNS)]) == CANONICAL_COLUMNS

    candidates = [row for row in rows if row["effector"]]
    assert {row["effector"] for row in candidates} == {"trehalose", "glycine"}
    for row in candidates:
        assert row["tf"] == "T1"
        assert row["genome"] == "g1"
        assert row["claim_level"] == "context_candidate"
        assert row["status"] == "context_candidate"
        assert row["effector_type"] == "metabolite"
        assert row["sign"] == "unknown"
        assert row["tf_edge_sign"] == "-"
        assert row["conflict"] == "no"
        assert row["condition"] == ""
        assert row["ion"] == ""
        assert "curated_gene=" in row["evidence"]
        assert "tf=T1" in row["evidence"]
        assert "curated_pathways" in row["sources"]
        assert int(row["n_sources"]) >= 4
        assert row["operon_id"] in {"op1", "op2"}
        assert row["pathway_id"] in {"map1", "map2"}
        assert row["target_id"].startswith("map")

    by_effector = {row["effector"]: row for row in candidates}
    assert by_effector["trehalose"]["network_reaction"] == "yes"
    assert by_effector["trehalose"]["step_rhea"] == "RHEA:1111"
    assert by_effector["trehalose"]["priority"] == "P1"
    assert by_effector["trehalose"]["tier"] == "core"
    assert by_effector["glycine"]["network_reaction"] == "no"
    assert by_effector["glycine"]["priority"] == "P2"

    no_data = {row["tf"]: row for row in rows if not row["effector"]}
    assert set(no_data) == {"T2", "T3"}
    assert all(row["status"] == "no_data" for row in no_data.values())
    assert all(row["claim_level"] == "context_candidate"
               for row in no_data.values())
    assert "sin_paso_curado" in no_data["T2"]["evidence"]
    assert "operon_sin_genes" in no_data["T3"]["evidence"]

    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_tfs"] == 3
    assert summary["n_context_candidate"] == 2
    assert summary["n_no_data"] == 2
    assert summary["inputs"]["curated_pathways"] is True
    assert summary["inputs"]["metabolism_network"] is True
    assert summary["benchmark"]["status"] == "partial"


def test_missing_curated_table_is_not_checked_not_no_data(tmp_path: Path):
    root = _dataset(tmp_path, with_curated=False)
    result, rows = _run(root, tmp_path / "out")
    assert result.ok, result.error
    assert rows
    assert all(row["effector"] == "" for row in rows)
    assert all(row["status"] == "not_checked" for row in rows)
    assert all("curated_pathways_ausente" in row["evidence"] for row in rows)
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_not_checked"] == 3
    assert summary["n_context_candidate"] == 0
    assert summary["inputs"]["curated_pathways"] is False


def test_missing_targets_and_network_are_declared(tmp_path: Path):
    root = _dataset(tmp_path, with_targets=False, with_network=False)
    result, rows = _run(root, tmp_path / "out", use_network=False)
    assert result.ok, result.error
    candidates = [row for row in rows if row["effector"]]
    assert len(candidates) == 2
    assert all(row["priority"] == "" for row in candidates)
    assert all(row["network_reaction"] == "not_checked" for row in candidates)
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["targets"] is False
    assert summary["inputs"]["metabolism_network"] is False
    assert any("Sin red metabólica" in warning
               for warning in summary["warnings"])


def test_options_limit_tfs_and_hide_no_data(tmp_path: Path):
    root = _dataset(tmp_path)
    result, rows = _run(root, tmp_path / "out", max_tfs=1,
                        include_no_data=False)
    assert result.ok, result.error
    assert {row["tf"] for row in rows} == {"T1"}
    assert all(row["effector"] for row in rows)
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["n_tfs"] == 1
    assert summary["n_no_data"] == 0


def test_missing_operon_is_an_error(tmp_path: Path):
    root = _dataset(tmp_path)
    (root / "regulation" / "g1" / "operon_genes.tsv").unlink()
    result, _ = _run(root, tmp_path / "out")
    assert not result.ok
    assert "operon_genes.tsv" in (result.error or "")


def test_missing_regulon_is_an_error(tmp_path: Path):
    root = _dataset(tmp_path)
    (root / "regulation" / "g1" / "regulon.json").unlink()
    result, _ = _run(root, tmp_path / "out")
    assert not result.ok
    assert "regulon.json" in (result.error or "")


def test_context_does_not_use_network_as_absence(tmp_path: Path):
    root = _dataset(tmp_path, with_network=False)
    result, rows = _run(root, tmp_path / "out", use_network=True)
    assert result.ok, result.error
    assert all(row["network_reaction"] == "not_checked"
               for row in rows if row["effector"])


def test_unreadable_network_is_not_checked_not_absent(tmp_path: Path):
    root = _dataset(tmp_path)
    _write(root / "metabolism" / "g1_network.json", "{no es json")
    result, rows = _run(root, tmp_path / "out", use_network=True)
    assert result.ok, result.error
    assert all(row["network_reaction"] == "not_checked"
               for row in rows if row["effector"])
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["metabolism_network"] is False


def test_malformed_regulon_is_an_error(tmp_path: Path):
    root = _dataset(tmp_path)
    _write(root / "regulation" / "g1" / "regulon.json", "{no es json")
    result, _ = _run(root, tmp_path / "out")
    assert not result.ok
    assert "regulon.json inválido" in (result.error or "")
