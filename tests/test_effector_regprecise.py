"""Pruebas sintéticas de ``modules.effector_regprecise``.

No usan red, no leen ``data/`` del proyecto y no ejecutan herramientas
externas. Cada prueba construye su propio ``data_root`` temporal.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.effector_regprecise import module as er

HEADER = "organismo\tgenome_id\ttf\tefector\truta\tfuente"


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _table(rows: list[str]) -> str:
    return HEADER + "\n" + "\n".join(rows) + ("\n" if rows else "")


def _make_root(tmp_path: Path, rows: list[str]) -> Path:
    root = tmp_path / "data"
    _write(root / er.REGPRECISE_PATH, _table(rows))
    return root


def _run(root: Path, out: Path, **overrides):
    module = get("effector_regprecise")
    assert module is not None
    config = {**module.defaults(), **overrides}
    ctx = RunContext(data_root=root, out_root=out / "out", config=config,
                     log=lambda _msg: None)
    return module.run(ctx, None)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _output(out: Path, name: str = "effector_regprecise.tsv") -> Path:
    return out / "out" / "effector_regprecise" / name


def _matches(rows: list[dict[str, str]], tf: str, effector: str
             ) -> list[dict[str, str]]:
    return [row for row in rows
            if er.normalize_tf_name(row["tf"]) == er.normalize_tf_name(tf)
            and er.normalize_key(row["effector"]) == er.normalize_key(effector)]


def _by(rows: list[dict[str, str]], tf: str, effector: str) -> dict[str, str]:
    matches = _matches(rows, tf, effector)
    assert len(matches) == 1, (tf, effector, matches)
    return matches[0]


def _keys(rows: list[dict[str, str]]) -> list[tuple[str, str, str]]:
    return [(er.normalize_key(row["organism"]), er.normalize_tf_name(row["tf"]),
             er.normalize_key(row["effector"])) for row in rows]


# ---------------------------------------------------------------------------
# Registro y contrato
# ---------------------------------------------------------------------------
def test_module_registered_and_selftest():
    module = get("effector_regprecise")
    assert module is not None
    assert module.id == "effector_regprecise"
    assert module.order == 42
    assert module.category == "regulación"
    assert module.scope == "catalog"
    assert module.modes == ("catalog",)
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert module.selftest_fn is not None
    assert {"split_effectors", "parse_ions"} == {
        option.key for option in module.options}
    assert module.config({})["split_effectors"] is True
    assert module.config({"split_effectors": False})["split_effectors"] is False
    with pytest.raises(ValueError):
        module.config({"opcion_inventada": True})
    assert "OK" in module.selftest()


def test_canonical_columns_are_exact():
    assert er.COLUMNS == er.CANONICAL_COLUMNS
    assert len(er.CANONICAL_COLUMNS) == 22
    assert er.CANONICAL_COLUMNS == (
        "genome", "tf", "reference_tf", "organism", "source_taxon",
        "effector", "effector_type", "ion", "condition", "sign", "mechanism",
        "source", "pmid", "identity", "coverage", "evalue", "evidence",
        "claim_level", "status", "n_sources", "sources", "conflict",
    )
    assert er.CANONICAL_COLUMNS[:5] == (
        "genome", "tf", "reference_tf", "organism", "source_taxon")
    assert er.CANONICAL_COLUMNS[-5:] == (
        "claim_level", "status", "n_sources", "sources", "conflict")


def test_genome_map_is_explicit_and_does_not_invent():
    expected = {
        "Escherichia coli": "ecoli_k12",
        "E. coli K-12": "ecoli_k12",
        "Bacillus subtilis": "subtilis",
        "B. subtilis subsp. subtilis str. 168": "subtilis",
        "Pseudomonas aeruginosa": "paeruginosa",
        "P. aeruginosa PAO1": "paeruginosa",
        "Staphylococcus aureus": "saureus",
        "S. aureus N315": "saureus",
        "Mycobacterium tuberculosis": "mtb_h37rv",
        "M. tuberculosis H37Rv": "mtb_h37rv",
        "Vibrio cholerae": "vcholerae",
        "V. cholerae O1": "vcholerae",
        "Clostridioides difficile": "cdifficile",
        "Clostridium difficile": "cdifficile",
        "C. difficile 630": "cdifficile",
    }
    for organism, genome in expected.items():
        assert er.map_organism_to_genome(organism) == genome, organism

    # Otras especies del mismo género u otros organismos no se mapean.
    for organism in (
        "Clostridium perfringens",
        "Clostridium novyi NT",
        "Escherichia albertii",
        "Streptococcus uberis",
        "Organismo inventado",
        "",
    ):
        assert er.map_organism_to_genome(organism) == er.GENOME_CATALOG

    assert er.GENOME_CATALOG == "__catalog__"
    assert set(er.GENOME_MAP.values()) == {
        "ecoli_k12", "subtilis", "paeruginosa", "saureus", "mtb_h37rv",
        "vcholerae", "cdifficile"}


# ---------------------------------------------------------------------------
# Construcción principal
# ---------------------------------------------------------------------------
def _full_table() -> list[str]:
    return [
        "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
        "Energy metabolism\tregprecise",
        "Escherichia coli K-12\t511145\tFnr\tOxygen\t"
        "Energy metabolism\tregprecise",
        "Bacillus subtilis subsp. subtilis str. 168\t224308\tResD\t"
        "ResE; HPr, phosphocarrier protein\tRespiratory metabolism\t"
        "regprecise",
        "Pseudomonas aeruginosa PAO1\t208964\tLasR\t"
        "3-oxo-C12-homoserine lactone\tQuorum sensing\tregprecise",
        "Staphylococcus aureus N315\t158879\tSarA\tZinc ion, (Zn2+)\t"
        "Zinc homeostasis\tregprecise",
        "Mycobacterium tuberculosis H37Rv\t83332\tIdeR\t"
        "Iron ion, (Fe2+); Manganese ion, (Mn2+)\t"
        "Iron homeostasis\tregprecise",
        "Vibrio cholerae O1\t243277\tToxT\tBile salts\t"
        "Virulence\tregprecise",
        "Clostridioides difficile 630\t272563\tCcpA\tGlucose\t"
        "Carbon catabolite repression\tregprecise",
        "Organismo inventado\t999\tX\tAdenine; Guanine\t"
        "Purine metabolism\tregprecise",
    ]


def test_build_maps_genomes_splits_and_dedupes(tmp_path):
    root = _make_root(tmp_path, _full_table())
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 11
    assert list(rows[0]) == list(er.CANONICAL_COLUMNS)
    assert len(_keys(rows)) == len(set(_keys(rows)))

    fnr = _by(rows, "FNR", "Oxygen")
    assert fnr["genome"] == "ecoli_k12"
    assert fnr["tf"] == "FNR"
    assert fnr["reference_tf"] == "FNR"
    assert fnr["organism"] == "Escherichia coli K-12"
    assert fnr["source_taxon"] == "Escherichia coli K-12"
    assert fnr["source"] == "RegPrecise"
    assert fnr["sources"] == "RegPrecise"
    assert fnr["n_sources"] == "1"
    assert fnr["claim_level"] == er.CLAIM_LEVEL == "curated_reference"
    assert fnr["status"] == er.STATUS == "curated_reference"
    assert fnr["conflict"] == ""
    assert "regprecise_genome_id=511145" in fnr["evidence"]
    assert "pathway=Energy metabolism" in fnr["evidence"]
    assert "genome_map=species->ecoli_k12" in fnr["evidence"]

    resd = [row for row in rows if er.normalize_tf_name(row["tf"]) == "resd"]
    assert {row["effector"] for row in resd} == {
        "ResE", "HPr, phosphocarrier protein"}
    assert {row["genome"] for row in resd} == {"subtilis"}
    for row in resd:
        assert "effector_raw=ResE; HPr, phosphocarrier protein" in row["evidence"]

    lasr = _by(rows, "LasR", "3-oxo-C12-homoserine lactone")
    assert lasr["genome"] == "paeruginosa"

    sara = _by(rows, "SarA", "Zinc ion, (Zn2+)")
    assert sara["genome"] == "saureus"
    assert sara["ion"] == "Zn2+"
    assert sara["effector_type"] == "ion"

    idr = [row for row in rows if er.normalize_tf_name(row["tf"]) == "ider"]
    assert {row["effector"] for row in idr} == {
        "Iron ion, (Fe2+)", "Manganese ion, (Mn2+)"}
    assert {row["ion"] for row in idr} == {"Fe2+", "Mn2+"}
    assert {row["genome"] for row in idr} == {"mtb_h37rv"}

    assert _by(rows, "ToxT", "Bile salts")["genome"] == "vcholerae"
    assert _by(rows, "CcpA", "Glucose")["genome"] == "cdifficile"

    unknown = [row for row in rows if row["tf"] == "X"]
    assert {row["effector"] for row in unknown} == {"Adenine", "Guanine"}
    assert {row["genome"] for row in unknown} == {er.GENOME_CATALOG}
    for row in unknown:
        assert "genome_map=unmapped->__catalog__" in row["evidence"]
        assert "regprecise_genome_id=999" in row["evidence"]


def test_summary_metrics_and_rules(tmp_path):
    root = _make_root(tmp_path, _full_table())
    result = _run(root, tmp_path)
    assert result.ok, result.error

    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["module"] == "effector_regprecise"
    assert summary["claim_level"] == "curated_reference"
    assert summary["status"] == "curated_reference"
    assert summary["is_local_curation"] is False
    assert summary["is_inference"] is False
    assert summary["columns"] == list(er.CANONICAL_COLUMNS)
    assert summary["parameters"]["dedupe_key"] == [
        "organism", "tf", "effector"]
    assert summary["parameters"]["genome_catalog"] == "__catalog__"
    assert summary["parameters"]["genome_map"]["Escherichia coli"] == \
        "ecoli_k12"

    metrics = summary["metrics"]
    assert metrics["n_input_rows"] == 9
    assert metrics["n_rows"] == 11
    assert metrics["n_duplicates_removed"] == 1
    assert metrics["n_input_multi_effector_rows"] == 3
    assert metrics["n_rows_from_multi_effector"] == 6
    assert metrics["n_ion"] == 3
    assert metrics["n_mapped_genome"] == 9
    assert metrics["n_catalog_genome"] == 2
    assert metrics["n_organisms"] == 8
    assert metrics["n_tfs"] == 8
    assert metrics["n_effectors"] == 11
    assert metrics["n_by_genome"]["ecoli_k12"] == 1
    assert metrics["n_by_genome"]["subtilis"] == 2
    assert metrics["n_by_genome"]["mtb_h37rv"] == 2
    assert metrics["n_by_genome"][er.GENOME_CATALOG] == 2
    assert metrics["n_by_effector_type"] == {"(empty)": 8, "ion": 3}
    assert metrics["n_by_source"] == {"RegPrecise": 11}

    assert any("No se infiere un genoma" in rule for rule in summary["rules"])
    assert any("No se duplica (organism, tf, effector)" in rule
               for rule in summary["rules"])
    assert any("fuera del mapa" in warning for warning in summary["warnings"])
    assert any("varios efectores" in warning for warning in summary["warnings"])
    assert summary["outputs"]["tsv"].endswith("effector_regprecise.tsv")
    assert summary["outputs"]["summary"].endswith("summary.json")


def test_claim_status_and_empty_evidence_fields(tmp_path):
    root = _make_root(tmp_path, [
        "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
        "Energy metabolism\tregprecise",
    ])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["claim_level"] == "curated_reference"
    assert row["status"] == "curated_reference"
    assert row["conflict"] == ""
    assert row["pmid"] == ""
    assert row["condition"] == ""
    assert row["sign"] == ""
    assert row["mechanism"] == ""
    assert row["identity"] == ""
    assert row["coverage"] == ""
    assert row["evalue"] == ""
    assert row["effector_type"] == ""  # la fuente no declara el tipo
    assert row["ion"] == ""


def test_unknown_organism_uses_catalog_not_genome_id(tmp_path):
    root = _make_root(tmp_path, [
        "Chlamydia muridarum str. Nigg\t279\tHrcA\tHeat shock\t"
        "Heat shock response\tregprecise",
    ])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["genome"] == "__catalog__"
    assert row["genome"] != "279"
    assert "regprecise_genome_id=279" in row["evidence"]
    assert "pathway=Heat shock response" in row["evidence"]
    assert "source=regprecise" in row["evidence"]


# ---------------------------------------------------------------------------
# Opciones y deduplicación
# ---------------------------------------------------------------------------
def test_split_effectors_false_keeps_raw_value(tmp_path):
    root = _make_root(tmp_path, [
        "Organismo inventado\t999\tX\tAdenine; Guanine\t"
        "Purine metabolism\tregprecise",
    ])
    result = _run(root, tmp_path, split_effectors=False)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["effector"] == "Adenine; Guanine"
    assert "effector_raw=" not in rows[0]["evidence"]
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["parameters"]["split_effectors"] is False
    assert summary["metrics"]["n_rows_from_multi_effector"] == 0


def test_parse_ions_false_leaves_ion_empty(tmp_path):
    root = _make_root(tmp_path, [
        "Organismo inventado\t999\tX\tZinc ion, (Zn2+)\t"
        "Zinc homeostasis\tregprecise",
    ])
    result = _run(root, tmp_path, parse_ions=False)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["ion"] == ""
    assert row["effector_type"] == ""
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["parameters"]["parse_ions"] is False
    assert summary["metrics"]["n_ion"] == 0


def test_dedupe_is_case_insensitive_and_preserves_source(tmp_path):
    root = _make_root(tmp_path, [
        "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
        "Energy metabolism\tregprecise",
        "Escherichia coli K-12\t511145\tFnr\tOxygen\t"
        "Energy metabolism\tregprecise",
        "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
        "Alternative pathway\tregprecise",
    ])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert row["tf"] == "FNR"
    assert row["organism"] == "Escherichia coli K-12"
    assert row["n_sources"] == "1"
    assert row["sources"] == "RegPrecise"
    assert "Energy metabolism" in row["evidence"]
    assert "Alternative pathway" in row["evidence"]
    assert row["conflict"] == ""
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_duplicates_removed"] == 2


def test_multiple_effects_are_published_once_each(tmp_path):
    root = _make_root(tmp_path, [
        "Organismo inventado\t999\tX\tAdenine; Guanine; Adenine\t"
        "Purine metabolism\tregprecise",
    ])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 2
    assert {row["effector"] for row in rows} == {"Adenine", "Guanine"}
    assert len(_keys(rows)) == len(set(_keys(rows)))


# ---------------------------------------------------------------------------
# Ausencia de datos y API
# ---------------------------------------------------------------------------
def test_missing_input_is_unavailable_and_run_fails(tmp_path):
    root = tmp_path / "data"
    root.mkdir()
    status = er.status_fn(root)
    assert status.available is False
    assert any("regprecise_effectors.tsv" in reason
               for reason in status.reasons)
    result = _run(root, tmp_path)
    assert result.ok is False
    assert "regprecise_effectors.tsv" in result.error


def test_status_detail_when_input_exists(tmp_path):
    root = _make_root(tmp_path, [
        "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
        "Energy metabolism\tregprecise",
    ])
    status = er.status_fn(root)
    assert status.available is True
    assert status.reasons == ()
    assert status.detail["regprecise_present"] is True
    assert status.detail["genome_catalog"] == "__catalog__"


def test_empty_input_does_not_invent_rows(tmp_path):
    root = _make_root(tmp_path, [])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    assert _rows(_output(tmp_path)) == []
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_rows"] == 0
    assert any("no produjo filas" in warning
               for warning in summary["warnings"])


def test_rows_without_required_fields_are_skipped(tmp_path):
    root = _make_root(tmp_path, [
        "\t999\tX\tAdenine\tPurine metabolism\tregprecise",
        "Organismo inventado\t999\t\tAdenine\tPurine metabolism\tregprecise",
        "Organismo inventado\t999\tX\t\tPurine metabolism\tregprecise",
        "Organismo inventado\t999\tX\tGuanine\tPurine metabolism\tregprecise",
    ])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["effector"] == "Guanine"
    assert rows[0]["organism"] == "Organismo inventado"


def test_run_outputs_and_parse_api(tmp_path):
    root = _make_root(tmp_path, [
        "Escherichia coli K-12\t511145\tFNR\tOxygen\t"
        "Energy metabolism\tregprecise",
    ])
    result = _run(root, tmp_path)
    assert result.ok, result.error
    assert set(result.outputs) == {
        "tsv", "table", "effector_regprecise", "summary", "summary_json"}
    assert result.outputs["tsv"] == result.outputs["table"]
    assert result.outputs["summary"] == result.outputs["summary_json"]

    parsed = er.parse_regprecise(root / er.REGPRECISE_PATH)
    assert len(parsed) == 1
    assert parsed[0].genome == "ecoli_k12"
    assert parsed[0].as_dict()["claim_level"] == "curated_reference"


# ---------------------------------------------------------------------------
# Helpers puros
# ---------------------------------------------------------------------------
def test_text_helpers_do_not_infer():
    assert er.clean_markup("Zn<SUP>2+</SUP>") == "Zn2+"
    assert er.clean_markup("&beta;-D-galactose") == "β-D-galactose"
    assert er.normalize_tf_name(" FNR ") == "fnr"
    assert er.normalize_key("  E. coli  ") == "e. coli"
    assert er.normalize_key("Adenine") == er.normalize_key(" adenine ")

    assert er.split_effectors("Adenine; Guanine") == ("Adenine", "Guanine")
    assert er.split_effectors("Adenine|Guanine") == ("Adenine", "Guanine")
    assert er.split_effectors("Zinc ion, (Zn2+)") == ("Zinc ion, (Zn2+)",)
    assert er.split_effectors("") == ()

    assert er.ion_from_effector("Zn2+") == "Zn2+"
    assert er.ion_from_effector("Na+") == "Na+"
    assert er.ion_from_effector("Zn<SUP>2+</SUP>") == "Zn2+"
    assert er.ion_from_effector("Zinc ion, (Zn2+)") == "Zn2+"
    assert er.ion_from_effector("Cadmium, ion (Cd2+)") == "Cd2+"
    assert er.ion_from_effector("Iron ion, (Fe2+)") == "Fe2+"
    assert er.ion_from_effector("Molybdate") == ""
    assert er.ion_from_effector("Iron") == ""
    assert er.ion_from_effector("sodium nitrate") == ""
    assert er.ion_from_effector(
        "Iron ion, (Fe2+); Manganese ion, (Mn2+)") == ""
    assert er.ion_from_effector("DNA") == ""


def test_parse_records_accepts_english_column_aliases():
    rows = er.parse_records([
        {"organism": "E. coli K-12", "genome": "511145", "name": "FNR",
         "effector": "Oxygen", "pathway": "Energy metabolism",
         "source": "regprecise"},
    ])
    assert len(rows) == 1
    assert rows[0].organism == "E. coli K-12"
    assert rows[0].genome == "ecoli_k12"
    assert rows[0].tf == "FNR"
    assert rows[0].effector == "Oxygen"
    assert rows[0].pathway == "Energy metabolism"
