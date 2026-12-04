"""Pruebas sintéticas de ``dna_loop``.

Cubren fase helicoidal, orientación, PWM, estados y el caso LacI como caso de
estudio (no entrenamiento). Sin red, sin datos reales.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.dna_loop import benchmark
from modules.dna_loop.case import case_report, case_sites, load_case
from modules.dna_loop.geometry import (
    EVIDENCE_FIELDS,
    GEOMETRY_FIELDS,
    SITE_FIELDS,
    Site,
    arrangement,
    helical_phase,
    loop_pairs,
    pair_geometry,
    pwm_sites,
    read_pwms,
    read_sites,
    region_evidence,
    relative_orientation,
    site_from_row,
    site_row,
)
from modules.dna_loop.module import run_fn

HEADER_OPERONS = "operon_id\tlabel\tcontig\tstart\tend\tstrand\n"


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_data(tmp_path: Path, *, with_sites: bool = True,
               with_pwm: bool = False) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    base = data / "regulation" / "loopgen"
    base.mkdir(parents=True)
    seq = list("ACGT" * 400)  # 1600 pb
    # Ventana de op1: [200, 400). Dos copias separadas 21 pb entre centros.
    motif = "AAAACG"
    seq[249:249 + len(motif)] = motif
    seq[270:270 + len(motif)] = motif
    (base / "operons.tsv").write_text(
        HEADER_OPERONS + "op1\tuno\tchr1\t401\t500\t1\n",
        encoding="utf-8",
    )
    (base / "genes_meta.json").write_text(json.dumps({
        "genome": "loopgen",
        "seq_source": {"kind": "fasta",
                       "path": "regulation/loopgen/demo.fna"},
    }), encoding="utf-8")
    text = "".join(seq)
    (base / "demo.fna").write_text(
        ">chr1\n" + "\n".join(text[i:i + 60]
                              for i in range(0, len(text), 60)) + "\n",
        encoding="utf-8",
    )
    if with_sites:
        (base / "dna_sites.tsv").write_text(
            "site_id\tregion_id\tcontig\tstart\tend\tstrand\tmotif\tfamily\t"
            "source\tevidence\n"
            "s1\top1\tchr1\t450\t470\t+\tO1\tLacI\tcurated\tcurated\n"
            "s2\top1\tchr1\t471\t491\t-\tO2\tLacI\tcurated\tcurated\n",
            encoding="utf-8",
        )
    if with_pwm:
        pwm = {
            "name": "AAAACG",
            "matrix": [
                {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
                {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
                {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
                {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
                {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
                {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
            ],
        }
        (base / "dna_pwms.json").write_text(
            json.dumps({"pwms": [pwm]}), encoding="utf-8")
    return data, out


def _run(data: Path, out: Path, **cfg):
    mod = get("dna_loop")
    assert mod is not None
    return mod.run(RunContext(data, out, mod.config(cfg)), "loopgen")


# ---------------------------------------------------------------------------
# Fase y geometría
# ---------------------------------------------------------------------------
def test_helical_phase_marks_same_and_opposite_faces():
    same = helical_phase(21.0)
    assert same["turns"] == 2.0
    assert same["same_face"] is True
    assert same["opposite_face"] is False
    assert same["geometry_compatible"] is True

    half = helical_phase(26.25)
    assert half["turns"] == 2.5
    assert half["opposite_face"] is True
    assert half["same_face"] is False

    intermediate = helical_phase(3.0)
    assert intermediate["phase_class"] == "intermediate"
    assert intermediate["geometry_compatible"] is False


def test_relative_orientation_and_arrangement():
    a = Site("a", "r1", "chr1", 10, 20, "+")
    b = Site("b", "r1", "chr1", 31, 41, "-")
    c = Site("c", "r1", "chr1", 52, 62, "+")
    d = Site("d", "r1", "chr1", 73, 83, "-")
    assert relative_orientation(a, b) == "inverted"
    assert arrangement(a, b) == "convergent"
    assert arrangement(b, c) == "divergent"
    assert relative_orientation(a, c) == "same"
    assert arrangement(a, c) == "tandem"
    assert arrangement(a, d) == "convergent"


def test_pair_geometry_candidate_is_only_geometric():
    a = Site("s1", "r1", "chr1", 100, 120, "+")
    b = Site("s2", "r1", "chr1", 121, 141, "-")
    row = pair_geometry(a, b)
    assert row["distance_bp"] == 21.0
    assert row["status"] == "candidate"
    assert row["claim_level"] == "geometry_only"
    assert row["loop_demonstrated"] == "no"
    assert "no demuestra loop" in row["evidence"]
    assert row["geometry_compatible"] is True


def test_pair_geometry_not_checked_without_coordinates_or_contig():
    a = Site("s1", "r1", "chr1", 100, 120, "+")
    other_contig = Site("s2", "r1", "chr2", 121, 141, "+")
    assert pair_geometry(a, other_contig)["status"] == "not_checked"

    unknown = Site("s3", "r1", "chr1", 121, 141, "")
    assert pair_geometry(a, unknown)["status"] == "not_checked"

    invalid = Site("s4", "r1", "chr1", 0, 0, "+")
    assert pair_geometry(a, invalid)["status"] == "not_checked"


def test_pair_geometry_no_evidence_for_distance_or_orientation():
    a = Site("s1", "r1", "chr1", 100, 120, "+")
    far = Site("s2", "r1", "chr1", 5000, 5020, "+")
    assert pair_geometry(a, far, max_distance_bp=1000)["status"] == \
        "no_evidence"

    # Misma orientación pero se exige invertida.
    same = Site("s3", "r1", "chr1", 121, 141, "+")
    assert pair_geometry(a, same, required_orientation="inverted")[
        "status"] == "no_evidence"

    quarter = Site("s4", "r1", "chr1", 112, 113, "+")
    out = pair_geometry(a, quarter, min_distance_bp=1)
    assert out["status"] == "no_evidence"
    assert out["phase_class"] == "intermediate"


def test_site_validation_and_row_status():
    invalid = site_from_row({"site_id": "x", "contig": "chr1",
                             "start": "0", "end": "0", "strand": "+"})
    assert invalid.validation_error() == "coordenadas_invalidas"
    row = site_row("g", invalid)
    assert row["status"] == "not_checked"
    assert row["reason"] == "coordenadas_invalidas"

    valid = site_from_row({"site_id": "y", "contig": "chr1",
                           "start": "1", "end": "10", "strand": "+"})
    assert valid.validation_error() == ""
    assert site_row("g", valid)["status"] == "candidate"


def test_loop_pairs_does_not_cross_regions():
    a = Site("a", "r1", "chr1", 10, 20, "+")
    b = Site("b", "r1", "chr1", 31, 41, "+")
    c = Site("c", "r2", "chr1", 52, 62, "+")
    pairs, truncated = loop_pairs([a, b, c], min_distance_bp=1)
    assert len(pairs) == 1
    assert truncated == 0
    assert {pairs[0]["site_a"], pairs[0]["site_b"]} == {"a", "b"}


def test_region_evidence_without_two_sites_is_not_checked():
    regions = [{"region_id": "r1", "contig": "chr1"}]
    sites = [Site("a", "r1", "chr1", 10, 20, "+")]
    rows = region_evidence("g", regions, sites, [])
    assert rows[0]["n_sites"] == 1
    assert rows[0]["status"] == "not_checked"


def test_region_evidence_reports_site_groups_not_in_regions():
    regions = [{"region_id": "r1", "contig": "chr1"}]
    sites = [
        Site("a", "r1", "chr1", 10, 20, "+"),
        Site("b", "r2", "chr1", 30, 40, "+"),
        Site("c", "r2", "chr1", 51, 61, "+"),
    ]
    rows = region_evidence("g", regions, sites, [{
        "region_id": "r2", "status": "candidate"}])
    by_id = {row["region_id"]: row for row in rows}
    assert set(by_id) == {"r1", "r2"}
    assert by_id["r2"]["n_sites"] == 2
    assert by_id["r2"]["status"] == "candidate"


# ---------------------------------------------------------------------------
# PWM
# ---------------------------------------------------------------------------
def _pwm() -> dict:
    return {
        "name": "AAAACG",
        "matrix": [
            {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
            {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
            {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
            {"A": 0.85, "C": 0.05, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.85, "G": 0.05, "T": 0.05},
            {"A": 0.05, "C": 0.05, "G": 0.85, "T": 0.05},
        ],
    }


def test_pwm_sites_are_candidates_on_both_strands():
    seq = "TTTAAAACGTTTTCGTTTTGGG"
    sites = pwm_sites(_pwm(), seq, contig="chr1", region_id="r1",
                      min_score=6.0)
    assert sites
    assert {site.strand for site in sites} == {"+", "-"}
    assert all(site.evidence == "pwm_candidate" for site in sites)
    assert all(site.source == "pwm" for site in sites)
    assert any(site.motif == "AAAACG" for site in sites)


def test_read_pwms_and_sites_roundtrip(tmp_path: Path):
    pwms_path = tmp_path / "dna_pwms.json"
    pwms_path.write_text(json.dumps({"pwms": [_pwm()]}), encoding="utf-8")
    pwms = read_pwms(pwms_path)
    assert len(pwms) == 1
    assert pwms[0]["length"] == 6

    sites_path = tmp_path / "dna_sites.tsv"
    sites_path.write_text(
        "site_id\tregion_id\tcontig\tstart\tend\tstrand\n"
        "s1\tr1\tchr1\t10\t20\t+\n", encoding="utf-8")
    sites = read_sites(sites_path)
    assert len(sites) == 1
    assert sites[0].site_id == "s1"


def test_pwm_scan_on_minus_region_maps_back_to_genomic_coordinates():
    from modules.dna_loop.geometry import pwm_sites_from_regions

    seq = list("ACGT" * 250)  # 1000 pb
    # La ventana de la región '-' es revcomp(seq[500:700]); para que contenga
    # AAAACG, el genoma debe tener CGTTTT al final de la ventana.
    seq[694:700] = list("CGTTTT")
    region = {"region_id": "r1", "contig": "chr1", "start": 401,
              "end": 500, "strand": "-"}
    sites = pwm_sites_from_regions(
        [_pwm()], [region], {"chr1": "".join(seq)}, window=200,
        min_score=6.0,
    )
    assert sites
    hit = [site for site in sites
           if site.strand == "-" and site.start == 695 and site.end == 700]
    assert hit, sites
    assert hit[0].evidence == "pwm_candidate"


def test_loop_pairs_reports_pairs_truncated_by_cap():
    sites = [Site(f"s{i}", "r1", "chr1", 10 + i * 30, 20 + i * 30, "+")
             for i in range(4)]
    pairs, truncated = loop_pairs(sites, min_distance_bp=1, max_pairs=2)
    assert len(pairs) == 2
    assert truncated == 4


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------
def test_run_with_coordinate_sites_writes_geometry(tmp_path: Path):
    data, out = _make_data(tmp_path, with_sites=True)
    result = _run(data, out)
    assert result.ok, result.error
    sites = _read_tsv(result.outputs["sites"])
    geometry = _read_tsv(result.outputs["geometry"])
    evidence = _read_tsv(result.outputs["evidence"])
    assert len(sites) == 2
    assert len(geometry) == 1
    assert tuple(sites[0]) == SITE_FIELDS
    assert tuple(geometry[0]) == GEOMETRY_FIELDS
    assert tuple(evidence[0]) == EVIDENCE_FIELDS
    assert geometry[0]["status"] == "candidate"
    assert geometry[0]["claim_level"] == "geometry_only"
    assert geometry[0]["loop_demonstrated"] == "no"
    assert evidence[0]["status"] == "candidate"
    assert result.metrics["candidate"] == 1
    assert result.metrics["benchmark_status"] == "no_gold"
    assert (out / "dna_loop" / "loopgen" / "benchmark.json").exists()
    contract = json.loads(
        (out / "dna_loop" / "loopgen"
         / "component_contract.json").read_text(encoding="utf-8"))
    assert contract["component_id"] == "dna_loops"
    assert contract["gold"] == "no_gold"


def test_run_with_pwm_generates_candidate_sites(tmp_path: Path):
    data, out = _make_data(tmp_path, with_sites=False, with_pwm=True)
    result = _run(data, out)
    assert result.ok, result.error
    assert result.metrics["pwm_sites"] >= 2
    sites = _read_tsv(result.outputs["sites"])
    assert any(row["source"] == "pwm" for row in sites)
    assert all(row["status"] == "candidate" for row in sites)
    geometry = _read_tsv(result.outputs["geometry"])
    assert geometry
    assert all(row["claim_level"] == "geometry_only" for row in geometry)


def test_run_without_sites_writes_not_checked_evidence(tmp_path: Path):
    data, out = _make_data(tmp_path, with_sites=False)
    result = _run(data, out)
    assert result.ok, result.error
    assert result.metrics["sites"] == 0
    assert _read_tsv(result.outputs["sites"]) == []
    assert _read_tsv(result.outputs["geometry"]) == []
    evidence = _read_tsv(result.outputs["evidence"])
    assert len(evidence) == 1
    assert evidence[0]["status"] == "not_checked"
    assert "sitio(s)" in evidence[0]["evidence"]
    assert any("dna_sites.tsv" in warning for warning in result.warnings)


def test_run_without_regions_but_with_sites_uses_synthetic_regions(
        tmp_path: Path):
    data, out = _make_data(tmp_path, with_sites=True)
    base = data / "regulation" / "loopgen"
    (base / "operons.tsv").unlink()
    result = _run(data, out)
    assert result.ok, result.error
    assert result.metrics["regions"] == 1
    assert result.metrics["pairs"] == 1


# ---------------------------------------------------------------------------
# Caso de estudio LacI
# ---------------------------------------------------------------------------
def test_laci_case_is_study_not_training_and_does_not_invent_o2_o3():
    # Solo se comprueba el rol y el esquema del caso; no se usa la coordenada
    # para calcular geometría ni para evaluar desempeño.
    case = load_case()
    assert case["role"] == "case_study_not_training"
    assert case["training"] is False
    sites = case_sites(case)
    assert [site.site_id for site in sites] == ["lacO1"]
    report = case_report(case)
    by_id = {row["site_id"]: row for row in report}
    assert by_id["lacO1"]["status"] == "candidate"
    assert by_id["lacO2"]["status"] == "not_checked"
    assert by_id["lacO3"]["status"] == "not_checked"
    assert by_id["lacO2"]["claim_level"] == "case_study_geometry_only"


# ---------------------------------------------------------------------------
# Benchmark
# ---------------------------------------------------------------------------
def test_benchmark_is_no_gold_and_has_no_invented_f1():
    rows = [{"status": "candidate"}, {"status": "not_checked"}]
    summary = benchmark.geometry_summary(rows)
    assert summary["status"] == "no_gold"
    assert summary["n_pairs"] == 2
    assert "f1" not in summary
    null = benchmark.phase_uniform_null([21.0, 26.25, 3.0], seed=1,
                                        n_null=50)
    assert null["status"] == "no_gold"
    assert "pvalue" not in null
    assert null["observed_fraction"] == 2 / 3
    assert benchmark.BENCHMARK["status"] == "no_gold"
    assert all(not resource["used_for_scoring"]
               for resource in benchmark.REFERENCE_RESOURCES)


def test_module_contract():
    mod = get("dna_loop")
    assert mod is not None
    assert mod.id == "dna_loop"
    assert mod.input_kind == "genome"
    assert mod.order == 53
    assert "required_orientation" in mod.defaults()
    assert "OK" in mod.selftest()
