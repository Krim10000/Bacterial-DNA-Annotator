"""Pruebas sintéticas de ``dna_architectural``.

Presencia, ocupación y unión son estados separados; H-NS/Fis/IHF/HU/StpA no se
tratan como operadores discretos. Sin red, sin datos reales.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.dna_architectural import benchmark
from modules.dna_architectural.module import (
    CANDIDATE_FIELDS,
    CONTEXT_FIELDS,
    PRESENCE_FIELDS,
    run_fn,
)
from modules.dna_architectural.nap import (
    NAP_FACTORS,
    classify_occupancy,
    detect_nap_presence,
)

HEADER_OPERONS = "operon_id\tlabel\tcontig\tstart\tend\tstrand\n"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_data(tmp_path: Path, *, with_sequence: bool = True,
               with_tf: bool = True, with_occ: bool = False) -> tuple[
                   Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    base = data / "regulation" / "napgen"
    base.mkdir(parents=True)
    seq = list("ACGT" * 300)  # 1200 pb
    # Ventanas ricas en AT y con A-tracts.
    seq[200:400] = list(("AAAATTTT" * 25))
    seq[600:800] = list(("GCGCGCGC" * 25))
    (base / "operons.tsv").write_text(
        HEADER_OPERONS
        + "op1\tuno\tchr1\t401\t500\t1\n"
        + "op2\tdos\tchr1\t801\t900\t1\n",
        encoding="utf-8",
    )
    (base / "genes_meta.json").write_text(json.dumps({
        "genome": "napgen",
        "seq_source": {"kind": "fasta",
                       "path": "regulation/napgen/demo.fna"},
    }), encoding="utf-8")
    if with_sequence:
        text = "".join(seq)
        (base / "demo.fna").write_text(
            ">chr1\n" + "\n".join(text[i:i + 60]
                                  for i in range(0, len(text), 60)) + "\n",
            encoding="utf-8",
        )
    else:
        (base / "genes_meta.json").write_text(json.dumps({
            "genome": "napgen", "seq_source": {"kind": "none"},
        }), encoding="utf-8")

    if with_tf:
        tf_dir = out / "tf_candidates" / "napgen"
        tf_dir.mkdir(parents=True)
        fields = ["genome", "protein_id", "gene", "tf_candidate", "component",
                  "component_evidence", "complex_name"]
        rows = [
            {"genome": "napgen", "protein_id": "p1", "gene": "hns",
             "tf_candidate": "yes", "component": "architectural",
             "component_evidence": "H-NS histone-like", "complex_name": ""},
            {"genome": "napgen", "protein_id": "p2", "gene": "fis",
             "tf_candidate": "yes", "component": "architectural",
             "component_evidence": "Fis DNA-binding", "complex_name": ""},
            {"genome": "napgen", "protein_id": "p3", "gene": "hupA",
             "tf_candidate": "yes", "component": "architectural",
             "component_evidence": "HU DNA-binding", "complex_name": ""},
            {"genome": "napgen", "protein_id": "p4", "gene": "lexA",
             "tf_candidate": "yes", "component": "enzyme",
             "component_evidence": "LexA repressor", "complex_name": ""},
        ]
        with (tf_dir / "tf_candidates.tsv").open(
                "w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

    if with_occ:
        (base / "nap_occupancy.tsv").write_text(
            "region_id\tfactor\tfactor_class\tevidence_kind\tvalue\tmethod\t"
            "source\tcitation\n"
            "op1\tH-NS\tnucleoid\tchip\t1\tchip\tsynthetic\tnone\n"
            "op2\tFis\tnucleoid\tfootprint\t1\tfootprint\tsynthetic\tnone\n",
            encoding="utf-8",
        )
    return data, out


def _run(data: Path, out: Path, **cfg):
    mod = get("dna_architectural")
    assert mod is not None
    return mod.run(RunContext(data, out, mod.config(cfg)), "napgen")


def test_module_contract_and_selftest():
    mod = get("dna_architectural")
    assert mod is not None
    assert mod.id == "dna_architectural"
    assert mod.input_kind == "genome"
    assert mod.order == 52
    assert set(mod.defaults()) == {"window", "max_regions"}
    assert "OK" in mod.selftest()
    assert mod.scope == "species"


def test_detect_nap_presence_does_not_use_other_tfs():
    rows = [
        {"tf_candidate": "yes", "gene": "hns", "protein_id": "p1",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "fis", "protein_id": "p2",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "ihfA", "protein_id": "p3",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "hupB", "protein_id": "p4",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "stpA", "protein_id": "p5",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "lexA", "protein_id": "p6",
         "component": "enzyme"},
    ]
    found = detect_nap_presence(rows)
    assert [row["factor"] for row in found] == list(NAP_FACTORS)
    assert all(row["operator_model"] == "not_discrete" for row in found)
    assert all("no demuestra unión" in row["evidence"] for row in found)


def test_presence_does_not_require_tf_candidate_yes():
    rows = [{"tf_candidate": "no", "gene": "hns", "protein_id": "p1",
             "component": "architectural"}]
    found = detect_nap_presence(rows)
    assert [row["factor"] for row in found] == ["H-NS"]
    assert found[0]["presence_status"] == "candidate"


def test_presence_occupancy_and_binding_are_separated():
    absent = classify_occupancy([], table_present=False,
                                region_id="r1", factor="H-NS")
    assert absent["occupancy_status"] == "not_checked"
    assert absent["binding_status"] == "not_checked"

    chip = [{"region_id": "r1", "factor": "hns", "factor_class": "nucleoid",
             "evidence_kind": "chip", "value": "1", "method": "chip"}]
    chip_state = classify_occupancy(chip, table_present=True,
                                    region_id="r1", factor="H-NS")
    assert chip_state["occupancy_status"] == "candidate"
    assert chip_state["binding_status"] == "no_evidence"

    fp = [{"region_id": "r1", "factor": "H-NS", "factor_class": "nucleoid",
           "evidence_kind": "footprint", "value": "1",
           "method": "footprint"}]
    fp_state = classify_occupancy(fp, table_present=True,
                                  region_id="r1", factor="H-NS")
    assert fp_state["binding_status"] == "candidate"


def test_run_without_tf_or_occupancy_keeps_not_checked(tmp_path: Path):
    data, out = _make_data(tmp_path, with_tf=False, with_occ=False)
    result = _run(data, out)
    assert result.ok, result.error
    assert result.metrics["tf_table_present"] is False
    presence = _read_tsv(result.outputs["presence"])
    assert presence == []
    context = _read_tsv(result.outputs["context"])
    assert len(context) == 2
    assert all(row["presence_status"] == "not_checked" for row in context)
    assert all(row["binding_status"] == "not_checked" for row in context)
    candidates = _read_tsv(result.outputs["candidates"])
    assert all(row["status"] != "candidate" for row in candidates)
    assert any("tf_candidates.tsv" in warning for warning in result.warnings)


def test_run_with_presence_but_no_occupancy(tmp_path: Path):
    data, out = _make_data(tmp_path, with_tf=True, with_occ=False)
    result = _run(data, out)
    assert result.ok, result.error
    presence = _read_tsv(result.outputs["presence"])
    assert {row["factor"] for row in presence} == {"H-NS", "Fis", "HU"}
    assert all(row["operator_model"] == "not_discrete" for row in presence)
    context = _read_tsv(result.outputs["context"])
    assert all(row["presence_status"] == "candidate" for row in context)
    assert all(row["binding_status"] == "not_checked" for row in context)
    candidates = _read_tsv(result.outputs["candidates"])
    # Presencia candidata por factor, sin binding.
    presence_rows = [row for row in candidates
                     if row["mechanism"] == "nap_presence"
                     and row["status"] == "candidate"]
    assert {row["factor"] for row in presence_rows} == {
        "H-NS", "Fis", "HU"}
    assert all(row["mechanism"] != "nap_operator" for row in candidates)
    assert all(row["operator_model"] == "not_discrete"
               for row in candidates)
    assert all(row["status"] != "candidate" for row in candidates
               if row["mechanism"] == "nap_binding")
    assert tuple(context[0]) == CONTEXT_FIELDS
    assert tuple(presence[0]) == PRESENCE_FIELDS


def test_run_with_occupancy_separates_chip_from_footprint(tmp_path: Path):
    data, out = _make_data(tmp_path, with_tf=True, with_occ=True)
    result = _run(data, out)
    assert result.ok, result.error
    context = {row["region_id"]: row
               for row in _read_tsv(result.outputs["context"])}
    assert context["op1"]["occupancy_status"] == "candidate"
    assert context["op1"]["binding_status"] == "no_evidence"
    assert context["op2"]["occupancy_status"] == "candidate"
    assert context["op2"]["binding_status"] == "candidate"
    candidates = _read_tsv(result.outputs["candidates"])
    by_key = {(row["region_id"], row["factor"], row["mechanism"]): row
              for row in candidates}
    assert by_key[("op1", "H-NS", "nap_occupancy")]["status"] == "candidate"
    assert by_key[("op1", "H-NS", "nap_binding")]["status"] == "no_evidence"
    assert by_key[("op2", "Fis", "nap_binding")]["status"] == "candidate"
    assert result.metrics["occupancy_table_present"] is True
    assert tuple(candidates[0]) == CANDIDATE_FIELDS
    contract = json.loads(
        (out / "dna_architectural" / "napgen"
         / "component_contract.json").read_text(encoding="utf-8"))
    assert contract["component_id"] == "architectural_proteins"
    assert contract["gold"] == "no_gold"


def test_run_without_sequence_leaves_features_empty(tmp_path: Path):
    data, out = _make_data(tmp_path, with_sequence=False, with_tf=True)
    result = _run(data, out)
    assert result.ok, result.error
    context = _read_tsv(result.outputs["context"])
    assert all(row["valid_bp"] == "0" for row in context)
    assert all(row["at_frac"] == "" for row in context)
    assert result.metrics["sequence_available"] is False


def test_status_fn_requires_regions(tmp_path: Path):
    empty = tmp_path / "data"
    empty.mkdir()
    mod = get("dna_architectural")
    assert not mod.status(empty).available
    base = empty / "regulation" / "g"
    base.mkdir(parents=True)
    (base / "genes.tsv").write_text(
        "genome\tcontig\tstart\tend\tstrand\tgene_id\tgene_name\n",
        encoding="utf-8")
    status = mod.status(empty)
    assert status.available
    assert status.detail["genomes_with_regions"] == 1


def test_benchmark_is_no_gold_and_has_no_invented_f1():
    report = benchmark.negative_control_report(
        ["AAAATTTT"], ["ATATATAT"], ["GCGCGCGC"],
        lambda seq: seq.count("A") >= 4, label="at_rich")
    assert report["status"] == "no_gold"
    assert "f1" not in report
    assert "accuracy" not in report
    assert report["forbidden_metrics"] == benchmark.FORBIDDEN_METRICS
    assert benchmark.BENCHMARK["status"] == "no_gold"
    assert all(not resource["used_for_scoring"]
               for resource in benchmark.REFERENCE_RESOURCES)


def test_shuffle_preserves_composition_and_is_deterministic():
    seq = "AAAACCCCGGGGTTTT"
    a = benchmark.shuffle_sequence(seq, seed=7)
    b = benchmark.shuffle_sequence(seq, seed=7)
    c = benchmark.shuffle_sequence(seq, seed=8)
    assert a == b
    assert sorted(a) == sorted(seq)
    assert a != seq or c != seq  # al menos un barajado cambia el orden


def test_coding_windows_use_gene_center():
    seq = "A" * 1000
    genes = [{"contig": "chr1", "start": 101, "end": 300,
              "gene_id": "g1", "strand": "1"}]
    windows = benchmark.coding_windows(genes, {"chr1": seq}, window=50)
    assert len(windows) == 1
    assert windows[0]["control"] == "coding"
    assert windows[0]["end"] - windows[0]["start"] + 1 == 50
