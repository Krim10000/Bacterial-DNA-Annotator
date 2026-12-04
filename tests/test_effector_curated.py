"""Pruebas sintéticas de ``modules.effector_curated``.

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
from modules.effector_curated import module as ec

PRODORIC_HEADER = (
    "source\torganism\ttf\tmx\teffector_type\teffector\tcondition\t"
    "regulation\tprotein\treferences"
)
GT_HEADER = (
    "tf_id\tname\tgene\tbnumber\tactive_conformation\teffector"
)


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _prodoric(rows: list[str]) -> str:
    return PRODORIC_HEADER + "\n" + "\n".join(rows) + "\n"


def _gt(rows: list[str]) -> str:
    return GT_HEADER + "\n" + "\n".join(rows) + "\n"


def _make_root(tmp_path: Path, *, prodoric: str | None,
               gt: str | None = None) -> Path:
    root = tmp_path / "data"
    if prodoric is not None:
        _write(root / "metabolism" / "effectors_prodoric.tsv", prodoric)
    if gt is not None:
        _write(root / "regulondb" / "gt" / "gt_tfs.tsv", gt)
    return root


def _run(root: Path, out: Path, **overrides):
    module = get("effector_curated")
    assert module is not None
    config = {**module.defaults(), **overrides}
    ctx = RunContext(data_root=root, out_root=out / "out", config=config,
                     log=lambda _msg: None)
    return module.run(ctx, None)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _output(out: Path, name: str = "effector_curated.tsv") -> Path:
    return out / "out" / "effector_curated" / name


def _by_key(rows: list[dict[str, str]], tf: str, effector: str
            ) -> dict[str, str]:
    matches = [row for row in rows
               if row["tf"].casefold() == tf.casefold()
               and row["effector"].casefold() == effector.casefold()]
    assert len(matches) == 1, (tf, effector, matches)
    return matches[0]


# ---------------------------------------------------------------------------
# Registro y contrato
# ---------------------------------------------------------------------------
def test_module_registered_and_selftest():
    module = get("effector_curated")
    assert module is not None
    assert module.id == "effector_curated"
    assert module.scope == "catalog"
    assert module.modes == ("catalog",)
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert module.selftest_fn is not None
    assert {"include_regulondb", "genome_label", "parse_ions"} <= {
        option.key for option in module.options}
    assert "OK" in module.selftest()


def test_canonical_columns_are_complete():
    assert ec.CANONICAL_COLUMNS == ec.COLUMNS
    assert len(ec.CANONICAL_COLUMNS) >= 16
    assert ec.CANONICAL_COLUMNS[:5] == (
        "genome", "tf", "reference_tf", "organism", "source_taxon")
    assert ec.CANONICAL_COLUMNS[-5:] == (
        "claim_level", "status", "n_sources", "sources", "conflict")


def test_option_validation():
    module = get("effector_curated")
    assert module is not None
    assert module.config({})["genome_label"] == "__catalog__"
    assert module.config({"genome_label": "all"})["genome_label"] == "all"
    with pytest.raises(ValueError):
        module.config({"genome_label": "genoma_inventado"})


# ---------------------------------------------------------------------------
# Deduplicación y estados
# ---------------------------------------------------------------------------
def test_dedupe_key_and_catalog_genome(tmp_path):
    root = _make_root(tmp_path, prodoric=_prodoric([
        "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
        "repressed\t\t1;2",
        # Misma clave con distinta capitalización: debe deduplicar.
        "PRODORIC\tEscherichia coli\tFNR\t4\tcondition\tOxygen\tOxygen\t"
        "repressed\t\t1;2",
        "PRODORIC\tBacillus subtilis\tResD\t9\tprotein\tResE\t\tactivated\t"
        "ResE\t3",
    ]))
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 2
    assert list(rows[0]) == list(ec.CANONICAL_COLUMNS)

    fnr = _by_key(rows, "Fnr", "Oxygen")
    resd = _by_key(rows, "ResD", "ResE")
    assert fnr["genome"] == "__catalog__"
    assert fnr["tf"] == "Fnr"
    assert fnr["reference_tf"] == "Fnr"
    assert fnr["organism"] == "Escherichia coli"
    assert fnr["source_taxon"] == "Escherichia coli"
    assert fnr["effector_type"] == "condition"
    assert fnr["sign"] == "-"
    assert fnr["claim_level"] == ec.CLAIM_LEVEL == "curated_reference"
    assert fnr["status"] == ec.STATUS == "curated_reference"
    assert fnr["n_sources"] == "1"
    assert fnr["sources"] == "PRODORIC"
    assert fnr["conflict"] == ""
    assert fnr["identity"] == fnr["coverage"] == fnr["evalue"] == ""
    assert "matrix_mx=4" in fnr["evidence"]
    assert "references=1;2" in fnr["evidence"]
    assert resd["effector_type"] == "protein"
    assert resd["sign"] == "+"
    assert "protein=ResE" in resd["evidence"]

    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["claim_level"] == "curated_reference"
    assert summary["is_local_curation"] is False
    assert summary["metrics"]["n_rows"] == 2
    assert summary["metrics"]["n_duplicates_removed"] == 1
    assert summary["parameters"]["dedupe_key"] == [
        "organism", "tf", "effector", "condition"]
    assert summary["outputs"]["tsv"].endswith("effector_curated.tsv")
    assert any("No se infiere" in rule for rule in summary["rules"])


def test_regulondb_merges_sources_and_expands_effectors(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tNhaR\t5\tmetabolite\tNa+\t\t"
            "activated\t\t3",
            "PRODORIC\tEscherichia coli\tTyrR\t6\tmetabolite\tL-tyrosine\t\t"
            "activated\t\t4",
        ]),
        gt=_gt([
            "RDBECOLITFC1\tNhaR\tnhaR\tb0011\t"
            "NhaR-Na<SUP>+</SUP> DNA-binding transcriptional activator\t"
            "Na<SUP>+</SUP>",
            "RDBECOLITFC2\tTyrR\ttyrR\tb1323\tDNA-binding transcriptional "
            "dual regulator TyrR\tL-tyrosine|L-phenylalanine",
            "RDBECOLITFC3\tZntR\tzntR\tb4050\t"
            "ZntR-Zn<sup>2+</sup> DNA-binding transcriptional activator\t"
            "Zn<SUP>2+</SUP>|ZntR-Zn<sup>2+</sup> transcriptional activator",
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 4  # NhaR, TyrR (2), ZntR; ZntR descriptor filtrado

    nhar = _by_key(rows, "NhaR", "Na+")
    assert nhar["n_sources"] == "2"
    assert nhar["sources"] == "PRODORIC;RegulonDB"
    assert nhar["source"] == "PRODORIC"  # representante preferente
    assert nhar["ion"] == "Na+"
    assert nhar["sign"] == "+"
    assert nhar["pmid"] == ""  # refs cortas no se promueven a PMID
    assert "PRODORIC[" in nhar["evidence"]
    assert "RegulonDB[" in nhar["evidence"]
    assert "gt_tf_id=RDBECOLITFC1" in nhar["evidence"]

    tyr_tyr = _by_key(rows, "TyrR", "L-tyrosine")
    assert tyr_tyr["n_sources"] == "2"
    tyr_phe = _by_key(rows, "TyrR", "L-phenylalanine")
    assert tyr_phe["sources"] == "RegulonDB"
    assert tyr_phe["n_sources"] == "1"

    zntr = _by_key(rows, "ZntR", "Zn2+")
    assert zntr["ion"] == "Zn2+"
    assert zntr["effector_type"] == "ion"
    assert zntr["sources"] == "RegulonDB"
    assert "effector_raw=" in zntr["evidence"]

    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_input_prodoric"] == 2
    assert summary["metrics"]["n_input_regulondb"] == 4
    assert summary["metrics"]["n_multi_source"] == 2
    assert summary["metrics"]["n_ion"] == 2
    assert summary["metrics"]["n_by_source"]["RegulonDB"] == 2


def test_conflict_is_recorded_without_choosing_a_sign(tmp_path):
    root = _make_root(tmp_path, prodoric=_prodoric([
        "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
        "activated\t\t1",
        "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
        "repressed\t\t2",
    ]))
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert row["status"] == "curated_reference"
    assert row["sign"] == ""
    assert "sign:+|-" in row["conflict"]
    assert row["n_sources"] == "1"
    assert any("conflicto" in warning for warning in result.warnings)


def test_genome_label_all_and_disable_regulondb(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1",
        ]),
        gt=_gt([
            "RDBECOLITFC1\tFnr\tfnr\tb1334\t"
            "FNR-Oxygen DNA-binding transcriptional dual regulator\tOxygen",
        ]),
    )
    result = _run(root, tmp_path, genome_label="all",
                  include_regulondb=False)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["genome"] == "all"
    assert rows[0]["sources"] == "PRODORIC"
    assert "RegulonDB" not in rows[0]["evidence"]
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_input_regulondb"] == 0
    assert summary["inputs"]["regulondb_gt_used"] is False
    assert any("include_regulondb=false" in warning
               for warning in result.warnings)


def test_pmid_only_for_pmid_like_references(tmp_path):
    root = _make_root(tmp_path, prodoric=_prodoric([
        "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
        "repressed\t\t12345678;PMID:87654321;1;2",
    ]))
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["pmid"] == "12345678;87654321"
    assert "references=12345678;PMID:87654321;1;2" in row["evidence"]


# ---------------------------------------------------------------------------
# Ausencia de datos y API
# ---------------------------------------------------------------------------
def test_missing_prodoric_is_unavailable_and_run_fails(tmp_path):
    root = _make_root(tmp_path, prodoric=None)
    status = ec.status_fn(root)
    assert status.available is False
    assert any("effectors_prodoric.tsv" in reason for reason in status.reasons)
    result = _run(root, tmp_path)
    assert result.ok is False
    assert "effectors_prodoric.tsv" in result.error


def test_gt_tfs_is_optional(tmp_path):
    root = _make_root(tmp_path, prodoric=_prodoric([
        "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
        "repressed\t\t1",
    ]))
    status = ec.status_fn(root)
    assert status.available is True
    assert status.detail["regulondb_gt_tfs_present"] is False
    result = _run(root, tmp_path)
    assert result.ok, result.error
    assert any("RegulonDB" in warning for warning in result.warnings)


def test_empty_reference_does_not_invent_rows(tmp_path):
    root = _make_root(tmp_path, prodoric=_prodoric([]))
    result = _run(root, tmp_path)
    assert result.ok, result.error
    assert _rows(_output(tmp_path)) == []
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_rows"] == 0
    assert any("no produjo filas" in warning
               for warning in result.warnings)


# ---------------------------------------------------------------------------
# Helpers puros
# ---------------------------------------------------------------------------
def test_text_helpers_do_not_infer():
    assert ec.clean_markup("Zn<SUP>2+</SUP>") == "Zn2+"
    assert ec.clean_markup("&beta;-D-galactose") == "β-D-galactose"
    assert ec.normalize_tf_name(" Fnr ") == "fnr"
    assert ec.normalize_tf_name("FNR") == "fnr"
    assert ec.ion_from_text("Na+") == "Na+"
    assert ec.ion_from_text("Zn<SUP>2+</SUP>") == "Zn2+"
    assert ec.ion_from_text("sodium nitrate") == ""
    assert ec.ion_from_text("Fe2+ y Zn2+") == ""
    assert ec.sign_from_regulation("activated") == "+"
    assert ec.sign_from_regulation("repressed") == "-"
    assert ec.sign_from_regulation("") == ""
    assert ec.sign_from_regulation("unknown") == ""
    assert ec.sign_from_conformation("dual regulator") == ""
    assert ec.sign_from_conformation("DNA-binding transcriptional activator") == "+"
    assert ec.pmid_tokens("1;2;3") == ()
    assert ec.pmid_tokens("PMID:1234567") == ("1234567",)
    assert ec.split_regulondb_effectors(
        "L-tyrosine|L-phenylalanine") == ("L-tyrosine", "L-phenylalanine")
    assert ec.split_regulondb_effectors(
        "Zn<SUP>2+</SUP>|ZntR-Zn<sup>2+</sup> transcriptional activator") == (
        "Zn2+",)
