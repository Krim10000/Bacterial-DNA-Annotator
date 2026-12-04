"""Pruebas sintéticas del benchmark de lazos para especies nuevas.

No usan datos reales ni el benchmark 49: construyen ``cycles.tsv``,
``edges.tsv`` y un benchmark mínimo en ``tmp_path``. Comprueban la
clasificación por procedencia, la normalización de identificadores, el cruce
con el benchmark y la advertencia ``no_gold``.
"""
from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "benchmark_new_species",
    ROOT / "tools" / "regulation" / "benchmark_new_species.py",
)
M = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(M)

CYCLE_COLUMNS = [
    "genome", "cycle_id", "cycle_type", "nodes", "edges", "sign_product",
    "tf", "operon", "enzyme", "metabolite", "condition", "n_edges",
    "n_missing", "missing", "claim_level", "status",
]
NETWORK_COLUMNS = [
    "edge_id", "source", "target", "source_type", "target_type",
    "edge_type", "sign", "evidence", "source_artifact", "source_ref",
    "claim_level", "status", "conflict",
]
BENCH_COLUMNS = ["loop_id", "species", "genome", "tf", "closure_status"]


def _write_tsv(path: Path, columns: list[str],
               rows: list[dict[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _network_row(source: str, target: str, edge_type: str,
                 status: str, claim: str) -> dict[str, str]:
    return {
        "edge_id": f"e:{source}->{target}:{edge_type}",
        "source": source,
        "target": target,
        "source_type": source.split(":", 1)[0],
        "target_type": target.split(":", 1)[0],
        "edge_type": edge_type,
        "sign": "+",
        "evidence": f"status={status}",
        "source_artifact": "synthetic.tsv",
        "source_ref": f"source={status}",
        "claim_level": claim,
        "status": status,
        "conflict": "no",
    }


def _cycle_row(cycle_id: str, tf: str, cycle_type: str, edges: str,
               n_edges: int, claim: str = "mixed") -> dict[str, str]:
    return {
        "genome": "synth",
        "cycle_id": cycle_id,
        "cycle_type": cycle_type,
        "nodes": "",
        "edges": edges,
        "sign_product": "+",
        "tf": tf,
        "operon": "",
        "enzyme": "",
        "metabolite": "",
        "condition": "",
        "n_edges": str(n_edges),
        "n_missing": "0",
        "missing": "",
        "claim_level": claim,
        "status": "topological_candidate",
    }


def _fixture(tmp_path: Path) -> tuple[Path, Path, Path]:
    cycles = [
        _cycle_row(
            "c_doc", "A", "autoregulation",
            "tf:A→operon:O1(tf_operon,-) | "
            "operon:O1→gene:g1(operon_gene,+) | "
            "gene:g1→tf:A(gene_tf,+)",
            3, "documented"),
        _cycle_row(
            "c_ind", "B", "autoregulation",
            "tf:B→operon:O2(tf_operon,+) | "
            "operon:O2→gene:g2(operon_gene,+) | "
            "gene:g2→tf:B(gene_tf,+)",
            3, "motif"),
        _cycle_row(
            "c_mix", "C", "feedback_metabolic",
            "tf:C→operon:O3(tf_operon,-) | "
            "operon:O3→gene:g3(operon_gene,+) | "
            "gene:g3→reaction:1.1.1.1(gene_reaction,+) | "
            "reaction:1.1.1.1→metabolite:L-tryptophan"
            "(reaction_metabolite,+) | "
            "metabolite:L-tryptophan→tf:C(metabolite_tf,-)",
            5),
        _cycle_row(
            "c_other", "D", "autoregulation",
            "tf:D→operon:O4(tf_operon,+) | "
            "operon:O4→gene:g4(operon_gene,+) | "
            "gene:g4→tf:D(gene_tf,+)",
            3, "candidate"),
        _cycle_row(
            "c_mix_ff", "F;G", "feed_forward",
            "tf:F→operon:O5(tf_operon,+) | "
            "tf:G→operon:O6(tf_operon,-) | "
            "operon:O5→gene:g5(operon_gene,+) | "
            "operon:O6→gene:g6(operon_gene,+)",
            4),
        _cycle_row(
            "c_no_rel", "H", "sensing_environment",
            "condition:Oxygen→tf:H(condition_tf,+) | ⇢ ? ⇢",
            1),
    ]
    network = [
        _network_row("tf:A", "operon:O1", "tf_operon",
                     "documented", "documented"),
        _network_row("tf:B", "operon:O2", "tf_operon", "motif", "motif"),
        _network_row("tf:C", "operon:O3", "tf_operon",
                     "documented", "documented"),
        # target en minúsculas y metabolito sin prefijo L-: prueba normalización
        _network_row("metabolite:tryptophan", "tf:c", "metabolite_tf",
                     "conflict", "unknown"),
        _network_row("tf:D", "operon:O4", "tf_operon",
                     "candidate", "candidate"),
        _network_row("tf:F", "operon:O5", "tf_operon",
                     "documented", "documented"),
        _network_row("tf:G", "operon:O6", "tf_operon", "motif", "motif"),
        _network_row("condition:Oxygen", "tf:H", "condition_tf",
                     "consensus", "curated_reference"),
    ]
    bench = [
        {"loop_id": "S_doc", "species": "Synthetic",
         "genome": "synth", "tf": "A", "closure_status": "closed_documented"},
        {"loop_id": "S_mix", "species": "Synthetic",
         "genome": "synth", "tf": "C", "closure_status": "closed_documented"},
        {"loop_id": "S_open", "species": "Synthetic",
         "genome": "synth", "tf": "D", "closure_status": "open_documented"},
    ]
    cycles_path = _write_tsv(
        tmp_path / "cycles" / "cycles.tsv", CYCLE_COLUMNS, cycles)
    network_path = _write_tsv(
        tmp_path / "network" / "edges.tsv", NETWORK_COLUMNS, network)
    bench_path = _write_tsv(
        tmp_path / "bench.tsv", BENCH_COLUMNS, bench)
    return cycles_path, network_path, bench_path


def _run(tmp_path: Path) -> tuple[dict[str, str], dict, list[dict[str, str]]]:
    cycles, network, bench = _fixture(tmp_path)
    out = tmp_path / "out"
    code = M.main([
        "--genome", "synth",
        "--cycles", str(cycles),
        "--network", str(network),
        "--bench", str(bench),
        "--out", str(out),
    ])
    assert code == 0
    with (out / "new_species_loop_benchmark.tsv").open(
            encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    summary = json.loads((out / "summary.json").read_text(encoding="utf-8"))
    return out, summary, rows


def test_classes_and_benchmark(tmp_path):
    out, summary, rows = _run(tmp_path)
    by_id = {row["loop_id"]: row for row in rows}

    assert list(rows[0]) == list(M.BENCH_COLUMNS)
    assert by_id["c_doc"]["evidence_class"] == "documented_only"
    assert by_id["c_doc"]["matched_expected"] == "yes"
    assert by_id["c_doc"]["n_independent"] == "0"

    assert by_id["c_ind"]["evidence_class"] == "independent"
    assert by_id["c_ind"]["n_independent"] == "1"
    assert by_id["c_ind"]["matched_expected"] == "no"

    # documentada + metabolito en conflicto: mixed, no independiente
    assert by_id["c_mix"]["evidence_class"] == "mixed"
    assert by_id["c_mix"]["matched_expected"] == "yes"
    assert by_id["c_mix"]["n_independent"] == "0"
    assert "metabolite_tf=other" in by_id["c_mix"]["notes"]

    # solo candidate: no entra en independent
    assert by_id["c_other"]["evidence_class"] == "mixed"
    assert by_id["c_other"]["n_independent"] == "0"
    assert "solo_evidencia_no_clasificada" in by_id["c_other"]["notes"]
    assert "expected_open_only=S_open" in by_id["c_other"]["notes"]

    # documentada + motif en el mismo ciclo: mixed con 1 independiente
    assert by_id["c_mix_ff"]["evidence_class"] == "mixed"
    assert by_id["c_mix_ff"]["n_independent"] == "1"
    assert "documentada_mas_independiente" in by_id["c_mix_ff"]["notes"]

    # ciclo sin tf_operon/metabolite_tf: no se fuerza documented_only
    assert by_id["c_no_rel"]["evidence_class"] == "mixed"
    assert "sin_aristas_regulatorias" in by_id["c_no_rel"]["notes"]

    counts = summary["counts"]
    assert counts["n_cycles"] == 6
    assert counts["by_evidence_class"] == {
        "documented_only": 1, "independent": 1, "mixed": 4,
    }
    assert counts["n_cycles_matched_expected_closed"] == 2
    assert counts["n_independent_cycles_matched_expected_closed"] == 0
    assert counts["by_edge_provenance"] == {
        "documented": 3, "independent": 2, "other": 2, "unknown": 0,
    }

    ref = summary["benchmark_49"]
    assert ref["used_as_gold"] is False
    assert ref["n_expected_for_genome"] == 3
    assert ref["n_expected_closed_for_genome"] == 2
    assert ref["n_expected_closed_recovered_any"] == 2
    assert ref["n_expected_closed_recovered_independent"] == 0
    assert ref["recall_reference_independent"] == 0.0
    assert ref["crosstab_cycles"] == {
        "expected_closed_independent": 0,
        "expected_closed_not_independent": 2,
        "not_expected_closed_independent": 1,
        "not_expected_closed_not_independent": 3,
    }

    assert summary["warning"] == "no_gold"
    assert summary["benchmark"]["status"] == "no_gold"
    assert summary["benchmark"]["gold"] is False
    assert summary["benchmark"]["warning"] == "no_gold"
    assert (out / "summary.json").exists()


def test_normalizers_and_edge_parser():
    assert M._norm_tf("Spo0A~P") == M._norm_tf("Spo0A")
    assert M._norm_tf("AlgU (sigma22/AlgT)") == "algu"
    assert M._norm_tf("tf:AraC") == "arac"
    assert M._norm_metabolite("L-tryptophan") == "tryptophan"
    assert M._norm_metabolite("3',5'-cyclic AMP") == "camp"
    assert M._norm_metabolite("alpha,alpha-trehalose") == "trehalose"
    assert M._norm_metabolite("Fe2+") == "fe"

    parsed = M.parse_cycle_edges(
        "tf:A→operon:O1(tf_operon,-) | ⇢ ? ⇢ | "
        "metabolite:M→tf:A(metabolite_tf,+)")
    assert [edge["edge_type"] for edge in parsed] == [
        "tf_operon", "", "metabolite_tf"]
    assert parsed[0]["source"] == "tf:A"
    assert parsed[0]["target"] == "operon:O1"
    assert parsed[2]["sign"] == "+"


def test_missing_network_fails(tmp_path):
    cycles, _, bench = _fixture(tmp_path)
    code = M.main([
        "--genome", "synth",
        "--cycles", str(cycles),
        "--network", str(tmp_path / "does_not_exist.tsv"),
        "--bench", str(bench),
        "--out", str(tmp_path / "out"),
    ])
    assert code == 2


def test_bench_accepts_expected_closed_and_full_species(tmp_path):
    bench = _write_tsv(
        tmp_path / "bench_derived.tsv",
        ["loop_id", "genome", "tf", "expected_closed"],
        [
            {"loop_id": "D1", "genome": "synth", "tf": "Spo0A~P",
             "expected_closed": "True"},
            {"loop_id": "D2", "genome": "synth", "tf": "D",
             "expected_closed": "False"},
        ],
    )
    rows = M.load_bench(bench, "synth")
    assert [row["expected_closed"] for row in rows] == [True, False]
    assert rows[0]["tf_tokens"] == ["spo0a"]

    full = _write_tsv(
        tmp_path / "bench_full.tsv",
        ["loop_id", "species", "genome", "tf", "closure_status"],
        [{
            "loop_id": "F1",
            "species": "Bacillus subtilis",
            "genome": "Bacillus subtilis 168 (NC_000964.3)",
            "tf": "PerR",
            "closure_status": "closed_documented",
        }],
    )
    rows = M.load_bench(full, "subtilis")
    assert rows[0]["genome"] == "subtilis"
    assert rows[0]["expected_closed"] is True

