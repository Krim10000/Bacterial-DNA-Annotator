"""Pruebas del consumo de ``gene_evidence.tsv`` por el clasificador.

No prueban biología ni validación experimental: fijan el contrato de
streaming, agrupamiento, no duplicación, asociaciones y salida. La fixture es
pequeña y se escribe en ``tmp_path``; no se toca ``data/labels`` real.
"""
from __future__ import annotations

import copy
import csv
import types

import pytest

import gene_evidence_classifier as classifier
import protein_class_router as router

ALLOWED_CLASSES = set(router.PROTEIN_CLASSES)
ALLOWED_CONFIDENCE = {"high", "medium", "low", "unknown"}
ALLOWED_COVERAGE = {"full", "partial", "no_data"}
ROUTE_FOR_CLASS = {
    "enzyme_like": "enzyme",
    "sigma_regulator": "sigma_regulator",
    "other_regulator": "regulator",
    "transporter": "transporter",
    "ribosomal": "ribosomal",
    "structural_accessory": "structural",
    "unknown": "unknown",
}


def make_row(
    genome: str = "ecoli_k12",
    gene_id: str = "b0001",
    protein_id: str | None = None,
    *,
    source: str = "ECOLI-uniprot.gaf.gz",
    evidence: str = "IEA",
    aspect: str = "F",
    term_id: str = "GO:0000001",
    term_name: str = "term",
    confidence: str = "medium",
    with_from: str = "",
    coverage: str = "direct",
    notes: str = "GOA",
) -> dict[str, str]:
    return {
        "genome": genome,
        "gene_id": gene_id,
        "protein_id": protein_id or f"{genome}|{gene_id}",
        "source": source,
        "evidence": evidence,
        "aspect": aspect,
        "term_id": term_id,
        "term_name": term_name,
        "confidence": confidence,
        "with_from": with_from,
        "coverage": coverage,
        "notes": notes,
    }


def no_data_row(
    genome: str = "ecoli_k12",
    gene_id: str = "b0001",
    protein_id: str | None = None,
) -> dict[str, str]:
    return make_row(
        genome,
        gene_id,
        protein_id,
        source="no_data",
        evidence="no_data",
        aspect="",
        term_id="",
        term_name="",
        confidence="unknown",
        with_from="",
        coverage="none",
        notes="sin evidencia GO",
    )


def write_tsv(path, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(classifier.EVIDENCE_FIELDS), delimiter="\t"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def assert_contract(record: dict[str, str]) -> None:
    assert tuple(record) == classifier.OUTPUT_FIELDS
    assert set(record) == set(classifier.OUTPUT_FIELDS)
    for field, value in record.items():
        assert isinstance(value, str), field
        assert "\t" not in value and "\n" not in value and "\r" not in value
    assert record["protein_class"] in ALLOWED_CLASSES
    assert record["class_confidence"] in ALLOWED_CONFIDENCE
    assert record["route"] in router.ROUTES
    assert record["route"] == ROUTE_FOR_CLASS[record["protein_class"]]
    assert record["coverage"] in ALLOWED_COVERAGE
    assert record["source"] == "gene_evidence"
    assert record["class_reason"].strip()
    assert record["process_association"]
    assert record["pathway_association"]
    assert record["evidence"]
    assert record["with_from"]
    assert "probability" not in record
    with pytest.raises(ValueError):
        float(record["class_confidence"])


def test_iter_evidence_streams_and_strips(tmp_path):
    path = tmp_path / "evidence.tsv"
    rows = [
        make_row(term_name="  alcohol dehydrogenase activity  "),
        make_row(gene_id="b0002", term_id="GO:0000002"),
    ]
    write_tsv(path, rows)

    stream = classifier.iter_evidence(path)
    assert isinstance(stream, types.GeneratorType)
    first = next(stream)
    assert first["term_name"] == "alcohol dehydrogenase activity"
    assert first["genome"] == "ecoli_k12"
    assert next(stream)["gene_id"] == "b0002"
    with pytest.raises(StopIteration):
        next(stream)


def test_iter_evidence_rejects_missing_columns(tmp_path):
    path = tmp_path / "bad.tsv"
    path.write_text("genome\tgene_id\nx\ty\n", encoding="utf-8")
    with pytest.raises(ValueError, match="faltan columnas"):
        list(classifier.iter_evidence(path))


def test_iter_evidence_missing_file_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        list(classifier.iter_evidence(tmp_path / "missing.tsv"))


def test_iter_evidence_can_filter_genomes(tmp_path):
    path = tmp_path / "evidence.tsv"
    write_tsv(path, [
        make_row(genome="g1", gene_id="a"),
        make_row(genome="g2", gene_id="b"),
    ])
    rows = list(classifier.iter_evidence(path, genomes=["g2"]))
    assert [row["genome"] for row in rows] == ["g2"]


def test_aggregate_groups_non_contiguous_rows_without_losing_ids(tmp_path):
    path = tmp_path / "evidence.tsv"
    a1 = make_row(gene_id="a", term_id="GO:1", term_name="term a1")
    b1 = make_row(gene_id="b", term_id="GO:2", term_name="term b1")
    a2 = make_row(gene_id="a", term_id="GO:3", term_name="term a2")
    write_tsv(path, [a1, b1, a2])

    groups = list(classifier.aggregate_by_protein(path))
    assert [key for key, _ in groups] == [
        ("ecoli_k12", "a", "ecoli_k12|a"),
        ("ecoli_k12", "b", "ecoli_k12|b"),
    ]
    rows_a = groups[0][1]
    assert len(rows_a) == 2
    assert {row["term_id"] for row in rows_a} == {"GO:1", "GO:3"}
    assert all(row["genome"] == "ecoli_k12" for row in rows_a)
    assert all(row["gene_id"] == "a" for row in rows_a)
    assert all(row["protein_id"] == "ecoli_k12|a" for row in rows_a)


def test_aggregate_can_filter_genomes(tmp_path):
    path = tmp_path / "evidence.tsv"
    write_tsv(path, [
        make_row(genome="g1", gene_id="a", term_name="alcohol dehydrogenase"),
        make_row(genome="g2", gene_id="b", term_name="sigma factor"),
    ])
    groups = list(classifier.aggregate_by_protein(path, genomes=["g2"]))
    assert [key[0] for key, _ in groups] == ["g2"]


def test_enzyme_by_go_term():
    rows = [make_row(
        term_id="GO:0004022",
        term_name="alcohol dehydrogenase (NAD+) activity",
    )]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"
    assert record["class_confidence"] == "high"
    assert "dehydrogenase" in record["class_reason"]
    assert record["coverage"] == "partial"
    assert record["process_association"] == "no_data"
    assert record["pathway_association"] == "no_data"
    assert record["evidence"] == "IEA"
    assert record["with_from"] == "ECOLI-uniprot.gaf.gz"


def test_enzyme_by_ec_only():
    rows = [make_row(
        term_id="EC:1.1.1.1",
        term_name="1.1.1.1",
        notes="anotación EC",
    )]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    assert record["protein_class"] == "enzyme_like"
    assert record["route"] == "enzyme"
    assert record["class_confidence"] == "medium"
    assert "EC anotado" in record["class_reason"]


def test_sigma_by_go_term_never_enzyme():
    rows = [make_row(
        term_id="GO:0016987",
        term_name="sigma factor activity",
    )]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    assert record["protein_class"] == "sigma_regulator"
    assert record["route"] == "sigma_regulator"
    assert record["route"] != "enzyme"
    assert record["class_confidence"] == "high"
    assert "F2" in record["class_reason"]
    assert "F3" in record["class_reason"]


def test_sigma_antagonist_is_not_sigma_factor():
    rows = [make_row(
        term_id="GO:0016989",
        term_name="sigma factor antagonist activity",
    )]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    assert record["protein_class"] == "unknown"
    assert record["route"] == "unknown"


def test_transporter_with_go_function_and_process():
    rows = [
        make_row(
            term_id="GO:0022857",
            term_name="transmembrane transporter activity",
            aspect="F",
        ),
        make_row(
            term_id="GO:0055085",
            term_name="transmembrane transport",
            aspect="P",
            evidence="IDA",
        ),
    ]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    assert record["protein_class"] == "transporter"
    assert record["route"] == "transporter"
    assert record["coverage"] == "full"
    assert "GO:0055085|transmembrane transport" in record["process_association"]
    assert record["pathway_association"] == "no_data"
    assert "tm_proxy=go_membrane_transport" in record["notes"]
    assert record["evidence"] == "IEA;IDA"


def test_process_and_pathway_associations():
    rows = [
        make_row(
            term_id="GO:0006096",
            term_name="glycolysis pathway",
            aspect="P",
        ),
        make_row(
            term_id="GO:0005975",
            term_name="carbohydrate metabolic process",
            aspect="P",
        ),
    ]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    assert "GO:0006096|glycolysis pathway" in record["process_association"]
    assert "GO:0005975|carbohydrate metabolic process" in record["process_association"]
    assert record["pathway_association"] == "GO:0006096|glycolysis pathway"
    assert record["coverage"] == "partial"


def test_no_data_row_gives_unknown_no_data():
    record = classifier.classify_protein([no_data_row()])
    assert_contract(record)
    assert record["genome"] == "ecoli_k12"
    assert record["gene_id"] == "b0001"
    assert record["protein_id"] == "ecoli_k12|b0001"
    assert record["protein_class"] == "unknown"
    assert record["class_confidence"] == "unknown"
    assert record["route"] == "unknown"
    assert record["process_association"] == "no_data"
    assert record["pathway_association"] == "no_data"
    assert record["evidence"] == "no_data"
    assert record["with_from"] == "no_data"
    assert record["coverage"] == "no_data"


def test_empty_input_with_key_gives_unknown_no_data():
    record = classifier.classify_protein([], key=("g", "gene", "protein"))
    assert_contract(record)
    assert (record["genome"], record["gene_id"], record["protein_id"]) == (
        "g", "gene", "protein",
    )
    assert record["protein_class"] == "unknown"
    assert record["coverage"] == "no_data"


def test_no_duplicate_rows_or_duplicate_outputs(tmp_path):
    path = tmp_path / "evidence.tsv"
    enzyme = make_row(
        gene_id="a", term_id="GO:0004022",
        term_name="alcohol dehydrogenase (NAD+) activity",
    )
    sigma = make_row(
        gene_id="b", term_id="GO:0016987", term_name="sigma factor activity",
    )
    # Fila idéntica repetida y filas de "a" no contiguas.
    write_tsv(path, [enzyme, sigma, enzyme, dict(enzyme)])

    records = [
        classifier.classify_protein(rows, key=key)
        for key, rows in classifier.aggregate_by_protein(path)
    ]
    assert len(records) == 2
    keys = [(r["genome"], r["gene_id"], r["protein_id"]) for r in records]
    assert len(set(keys)) == len(keys)
    enzyme_record = next(r for r in records if r["gene_id"] == "a")
    assert enzyme_record["evidence"] == "IEA"
    assert enzyme_record["notes"].startswith("terminos=1;")
    assert enzyme_record["with_from"] == "ECOLI-uniprot.gaf.gz"


def test_with_from_lists_sources_and_donors():
    rows = [
        make_row(
            gene_id="a",
            source="homology_transfer",
            evidence="ISS",
            with_from="GCF_1|NC_1",
            confidence="low",
            coverage="homology",
            notes="identity=80; donor=ECOLI",
        ),
        make_row(
            gene_id="a",
            source="ECOLI-uniprot.gaf.gz",
            evidence="IEA",
            with_from="UniProtKB:P1",
        ),
    ]
    record = classifier.classify_protein(rows)
    assert_contract(record)
    parts = set(record["with_from"].split(";"))
    assert {"homology_transfer", "GCF_1", "NC_1",
            "ECOLI-uniprot.gaf.gz", "UniProtKB:P1"} <= parts
    assert record["with_from"] == (
        "homology_transfer;GCF_1;NC_1;ECOLI-uniprot.gaf.gz;UniProtKB:P1"
    )
    assert set(record["evidence"].split(";")) == {"ISS", "IEA"}


@pytest.mark.parametrize("rows", [
    [make_row(term_name="alcohol dehydrogenase activity")],
    [make_row(term_name="sigma factor activity")],
    [make_row(term_id="GO:0022857",
              term_name="transmembrane transporter activity"),
     make_row(term_id="GO:0055085", term_name="transmembrane transport",
              aspect="P")],
    [no_data_row()],
])
def test_contract_fields_present_for_every_class(rows):
    record = classifier.classify_protein(rows)
    assert_contract(record)


def test_input_rows_are_not_mutated():
    rows = [
        make_row(term_id="GO:0004022",
                 term_name="alcohol dehydrogenase (NAD+) activity"),
        make_row(term_id="GO:0055085", term_name="transmembrane transport",
                 aspect="P"),
    ]
    before = copy.deepcopy(rows)
    classifier.classify_protein(rows)
    assert rows == before
