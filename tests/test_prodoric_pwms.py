"""Pruebas sintéticas de ``modules.prodoric_pwms``.

No usan red, no leen ``data/`` del proyecto y no modifican datos reales. Cada
prueba construye su propio ``data_root`` y ``out_root`` temporales.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.prodoric_pwms import module as pw

BASES = ("A", "C", "G", "T")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write_table(path: Path, rows: list[dict[str, str]],
                 fieldnames: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _counts(**values: list[float]) -> dict[str, list[float]]:
    return {base: [float(v) for v in values[base]] for base in BASES}


def _matrix(name: str, organism: str, consensus: str,
            counts: dict[str, list[float]], *, mx: int,
            deprecated: bool = False, gap: int = -1) -> dict:
    pwm = {base: list(counts[base]) for base in BASES}
    pwm.update({"gap_pos": gap, "gap_min": -1, "gap_max": -1})
    return {
        "mx": mx,
        "name": name,
        "organism": {"name": organism},
        "consensus": consensus,
        "pwm": pwm,
        "deprecated": deprecated,
    }


def _fixture(root: Path) -> tuple[Path, Path]:
    """data_root con un genoma mínimo, un TF alias y casos inválidos."""
    data = root / "data"
    out = root / "out"
    genes = [
        {"genome": "ecoli_k12", "contig": "c", "start": "1",
         "end": "100", "strand": "+", "gene_id": "P1",
         "locus_tag": "b0001", "gene_name": "crp"},
        {"genome": "ecoli_k12", "contig": "c", "start": "101",
         "end": "200", "strand": "+", "gene_id": "P2",
         "locus_tag": "b0002", "gene_name": "glnG"},
        {"genome": "ecoli_k12", "contig": "c", "start": "201",
         "end": "300", "strand": "+", "gene_id": "P3",
         "locus_tag": "b0003", "gene_name": "gapTF"},
        {"genome": "ecoli_k12", "contig": "c", "start": "301",
         "end": "400", "strand": "+", "gene_id": "P4",
         "locus_tag": "b0004", "gene_name": "oldTF"},
    ]
    _write_table(
        data / "regulation" / "ecoli_k12" / "genes.tsv", genes,
        ("genome", "contig", "start", "end", "strand", "gene_id",
         "locus_tag", "gene_name"))
    tf_rows = [
        {"genome": "ecoli_k12", "protein_id": "P1", "gene": "crp",
         "tf_candidate": "yes", "status": "candidate"},
        {"genome": "ecoli_k12", "protein_id": "P2", "gene": "glnG",
         "tf_candidate": "yes", "status": "candidate"},
        {"genome": "ecoli_k12", "protein_id": "P3", "gene": "gapTF",
         "tf_candidate": "no", "status": "not_candidate"},
        {"genome": "ecoli_k12", "protein_id": "P4", "gene": "oldTF",
         "tf_candidate": "yes", "status": "candidate"},
    ]
    _write_table(
        data / "tf_candidates" / "ecoli_k12" / "tf_candidates.tsv", tf_rows,
        ("genome", "protein_id", "gene", "tf_candidate", "status"))

    four = _counts(A=[4, 0, 0, 0], C=[0, 4, 0, 0],
                   G=[0, 0, 4, 0], T=[0, 0, 0, 4])
    variant = _counts(A=[2, 0, 0, 0], C=[0, 2, 0, 0],
                      G=[0, 0, 2, 0], T=[0, 0, 0, 2])
    tri = _counts(A=[2, 2, 2], C=[0, 0, 0], G=[0, 0, 0], T=[0, 0, 0])
    bad = {"A": [1.0, 1.0, 1.0, 1.0], "C": [1.0, 1.0, 1.0],
           "G": [1.0, 1.0, 1.0, 1.0], "T": [1.0, 1.0, 1.0, 1.0]}
    matrices = [
        _matrix("Crp", "Escherichia coli", "ACGT", four, mx=1),
        _matrix("Crp (22mer)", "Escherichia coli", "ACGT", variant, mx=2),
        _matrix("NtrC", "Escherichia coli", "AAA", tri, mx=3),
        _matrix("GapTF", "Escherichia coli", "ACGT", four, mx=4, gap=2),
        _matrix("OldTF", "Escherichia coli", "ACGT", four, mx=5,
                deprecated=True),
        _matrix("BadTF", "Escherichia coli", "ACGT", bad, mx=6),
        _matrix("NoSuchTF", "Escherichia coli", "ACGT", four, mx=7),
        _matrix("Unknown", "Organismo inventado", "ACGT", four, mx=8),
    ]
    path = data / pw.MATRICES_REL
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        json.dump(matrices, fh)
    return data, out


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Registro, mapeo y normalización
# ---------------------------------------------------------------------------
def test_module_registered_and_contract():
    module = get("prodoric_pwms")
    assert module is not None
    assert module.id == "prodoric_pwms"
    assert module.scope == "catalog"
    assert module.modes == ("catalog",)
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert module.selftest_fn is not None
    assert {"pseudocount", "include_deprecated"} <= {
        option.key for option in module.options}
    assert tuple(pw.COLUMNS) == ("tf", "width", "consensus", "pwm")
    assert len(pw.GENOMES) == 7
    assert len(set(pw.GENOMES)) == 7
    assert "OK" in module.selftest()


@pytest.mark.parametrize("organism,genome", [
    ("Escherichia coli", "ecoli_k12"),
    ("Bacillus subtilis", "subtilis"),
    ("Pseudomonas aeruginosa", "paeruginosa"),
    ("Staphylococcus aureus", "saureus"),
    ("Mycobacterium tuberculosis", "mtb_h37rv"),
    ("Vibrio cholerae", "vcholerae"),
    ("Clostridioides difficile", "cdifficile"),
])
def test_organism_mapping(organism, genome):
    assert pw.genome_for_organism(organism) == genome


def test_organism_mapping_is_case_insensitive_and_species_level():
    assert pw.genome_for_organism("  ESCHERICHIA   COLI ") == "ecoli_k12"
    assert pw.genome_for_organism("Escherichia coli K-12") == "ecoli_k12"
    assert pw.genome_for_organism(
        "Bacillus subtilis subsp. subtilis") == "subtilis"
    assert pw.genome_for_organism({"name": "Vibrio cholerae"}) == "vcholerae"


def test_unknown_organism_is_not_invented():
    assert pw.genome_for_organism("Salmonella enterica") is None
    assert pw.genome_for_organism("Organismo inventado") is None
    assert pw.genome_for_organism("") is None
    assert pw.genome_for_organism(None) is None


def test_tf_name_normalization_and_alias():
    assert pw.normalize_tf_name("Crp (22mer)") == "crp"
    assert pw.normalize_tf_name("CRP") == "crp"
    assert pw.normalize_tf_name("Lrp + Leucin (SELEX)") == "lrpleucin"
    assert pw.normalize_tf_name("DnaA-ATP") == "dnaaatp"
    assert pw.normalize_tf_name("  SIGMA54 ") == "sigma54"
    assert pw.normalize_tf_name("") == ""
    # El alias se resuelve contra el índice, no se escribe a ciegas.
    index = {
        "glng": {"tf": "glnG", "candidate": True},
        "rpon": {"tf": "rpoN", "candidate": True},
        "dnaa": {"tf": "dnaA", "candidate": True},
    }
    assert pw.resolve_tf("NtrC", index)["tf"] == "glnG"
    assert pw.resolve_tf("Sigma54", index)["tf"] == "rpoN"
    assert pw.resolve_tf("DnaA-ATP", index)["tf"] == "dnaA"
    assert pw.resolve_tf("NoSuchTF", index) is None


# ---------------------------------------------------------------------------
# PWM
# ---------------------------------------------------------------------------
def test_simple_matrix_becomes_four_column_pwm():
    counts = _counts(A=[2, 0, 0, 0], C=[0, 2, 0, 0],
                     G=[0, 0, 2, 0], T=[0, 0, 0, 2])
    matrix = pw.counts_to_pwm(counts, pseudocount=0.5)
    assert len(matrix) == 4
    assert all(len(row) == 4 for row in matrix)
    assert all(math.isfinite(value) for row in matrix for value in row)
    assert matrix[0][0] > 0 and matrix[0][1] < 0
    # La PWM es log-odds con fondo 0.25: 2**score * 0.25 suma 1 por columna.
    for row in matrix:
        assert sum((2 ** value) * 0.25 for value in row) == pytest.approx(
            1.0, abs=1e-4)


def test_pseudocount_handles_zero_columns():
    zeros = _counts(A=[0, 0], C=[0, 0], G=[0, 0], T=[0, 0])
    matrix = pw.counts_to_pwm(zeros, pseudocount=0.5)
    assert len(matrix) == 2
    assert all(abs(value) < 1e-9 for row in matrix for value in row)
    with pytest.raises(ValueError):
        pw.counts_to_pwm(zeros, pseudocount=0)


def test_consensus_from_counts():
    counts = _counts(A=[1, 4, 0], C=[3, 0, 0], G=[0, 0, 2], T=[0, 0, 1])
    assert pw.consensus_from_counts(counts) == "CAG"


# ---------------------------------------------------------------------------
# Construcción
# ---------------------------------------------------------------------------
def test_build_writes_contract_and_summary(tmp_path):
    data, out = _fixture(tmp_path)
    result = pw.build(data, out, genomes=["ecoli_k12"], write=True)
    summary = result["genomes"]["ecoli_k12"]
    assert summary["n_matrices"] == 7
    assert summary["n_deprecated_skipped"] == 1
    assert summary["n_gapped_skipped"] == 1
    assert summary["n_invalid_skipped"] == 1
    assert summary["n_unmatched"] == 1
    assert summary["n_matched_variants"] == 3
    assert summary["n_rows"] == 2
    assert summary["n_deduped"] == 1
    assert summary["n_candidate_rows"] == 2
    assert summary["n_non_candidate_rows"] == 0

    tsv = data / pw.PWMS_REL / "ecoli_k12.tsv"
    rows = _read_tsv(tsv)
    assert list(rows[0]) == list(pw.COLUMNS)
    assert [row["tf"] for row in rows] == ["crp", "glnG"]
    assert rows[0]["width"] == "4"
    assert rows[0]["consensus"] == "ACGT"
    pwm = json.loads(rows[0]["pwm"])
    assert len(pwm) == 4 and all(len(row) == 4 for row in pwm)

    # La matriz limpia gana a la variante entre paréntesis.
    tfs = {item["tf"]: item for item in summary["tfs"]}
    assert tfs["crp"]["source_name"] == "Crp"
    assert len(tfs["crp"]["variants"]) == 2
    # NtrC se cruza por alias con glnG.
    assert "glnG" in tfs
    # El hueco no se escribe como PWM de ancho fijo.
    assert "gapTF" not in tfs

    per_genome = out / pw.OUT_REL / "ecoli_k12" / "summary.json"
    aggregate = out / pw.OUT_REL / "summary.json"
    assert per_genome.exists() and aggregate.exists()
    assert json.loads(per_genome.read_text(encoding="utf-8")) == summary
    agg = json.loads(aggregate.read_text(encoding="utf-8"))
    assert agg["totals"]["n_rows"] == 2
    assert agg["unmapped_organisms"] == {"Organismo inventado": 1}
    assert agg["genomes"]["ecoli_k12"]["n_rows"] == 2


def test_automatic_mode_skips_genomes_absent_from_source(tmp_path):
    data, out = _fixture(tmp_path)
    result = pw.build(data, out, write=True)
    assert set(result["genomes"]) == {"ecoli_k12"}
    assert [path.name for path in (data / pw.PWMS_REL).glob("*.tsv")] == [
        "ecoli_k12.tsv"]
    assert not (out / pw.OUT_REL / "saureus" / "summary.json").exists()


def test_run_fn_writes_catalog_layer(tmp_path):
    data, out = _fixture(tmp_path)
    ctx = RunContext(data_root=data, out_root=out,
                     config=pw.MODULE.defaults(), log=lambda _msg: None)
    result = pw.run_fn(ctx, "ecoli_k12")
    assert result.ok, result.error
    assert result.metrics["n_rows"] == 2
    assert result.metrics["n_unmatched"] == 1
    assert (data / pw.PWMS_REL / "ecoli_k12.tsv").exists()
    assert (out / pw.OUT_REL / "summary.json").exists()


def test_unknown_organism_does_not_create_output(tmp_path):
    data, out = _fixture(tmp_path)
    result = pw.build(data, out, genomes=["ecoli_k12"], write=True)
    assert not (data / pw.PWMS_REL / "Organismo inventado.tsv").exists()
    assert result["unmapped_organisms"] == {"Organismo inventado": 1}
    assert all(row["organism"] == "Escherichia coli"
               for row in result["genomes"]["ecoli_k12"]["unmatched"])


def test_invalid_genome_is_rejected_without_writing(tmp_path):
    data, out = _fixture(tmp_path)
    with pytest.raises(ValueError):
        pw.build(data, out, genomes=["genoma_inventado"], write=True)
    assert not (data / pw.PWMS_REL).exists()


def test_include_deprecated_is_opt_in(tmp_path):
    data, out = _fixture(tmp_path)
    default = pw.build(data, out, genomes=["ecoli_k12"])
    assert default["genomes"]["ecoli_k12"]["n_rows"] == 2
    kept = pw.build(data, out, genomes=["ecoli_k12"],
                    include_deprecated=True)
    summary = kept["genomes"]["ecoli_k12"]
    assert summary["n_deprecated_skipped"] == 0
    assert summary["n_rows"] == 3
    assert "oldTF" in {row["tf"] for row in summary["tfs"]}


def test_dry_run_does_not_touch_data_or_out(tmp_path):
    data, out = _fixture(tmp_path)
    result = pw.build(data, out, genomes=["ecoli_k12"], write=False)
    assert result["totals"]["n_rows"] == 2
    assert not (data / pw.PWMS_REL).exists()
    assert not (out / pw.OUT_REL).exists()


def test_write_is_idempotent_and_does_not_mutate_source(tmp_path):
    data, out = _fixture(tmp_path)
    source = data / pw.MATRICES_REL
    before = _sha(source)
    pw.build(data, out, genomes=["ecoli_k12"], write=True)
    first_tsv = _sha(data / pw.PWMS_REL / "ecoli_k12.tsv")
    first_summary = _sha(out / pw.OUT_REL / "ecoli_k12" / "summary.json")
    first_aggregate = _sha(out / pw.OUT_REL / "summary.json")
    rows_first = _read_tsv(data / pw.PWMS_REL / "ecoli_k12.tsv")

    pw.build(data, out, genomes=["ecoli_k12"], write=True)
    assert _sha(source) == before
    assert _sha(data / pw.PWMS_REL / "ecoli_k12.tsv") == first_tsv
    assert _sha(out / pw.OUT_REL / "ecoli_k12" / "summary.json") == first_summary
    assert _sha(out / pw.OUT_REL / "summary.json") == first_aggregate
    assert _read_tsv(data / pw.PWMS_REL / "ecoli_k12.tsv") == rows_first


def test_cli_requires_write_flag(tmp_path, capsys):
    data, out = _fixture(tmp_path)
    base = ["--data-root", str(data), "--out-root", str(out),
            "--genome", "ecoli_k12"]
    assert pw.main(base) == 0
    assert not (data / pw.PWMS_REL).exists()
    assert "dry-run" in capsys.readouterr().out

    assert pw.main([*base, "--write"]) == 0
    assert (data / pw.PWMS_REL / "ecoli_k12.tsv").exists()
    assert (out / pw.OUT_REL / "summary.json").exists()


# ---------------------------------------------------------------------------
# Estado
# ---------------------------------------------------------------------------
def test_status_available_with_inventory(tmp_path):
    data, _out = _fixture(tmp_path)
    status = pw.status_fn(data)
    assert status.available
    assert status.detail["matrices_present"] is True
    assert status.detail["genomes_with_inventory"] == 1
    assert not status.reasons


def test_status_unavailable_without_inputs(tmp_path):
    status = pw.status_fn(tmp_path / "vacio")
    assert not status.available
    assert status.reasons
