"""Pruebas sintéticas de ``modules.effector_orthology``.

No usan red, no leen ``data/`` del proyecto y no ejecutan DIAMOND ni ninguna
otra herramienta externa.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.effector_orthology import module as eo

PRODORIC_HEADER = (
    "source\torganism\ttf\tmx\teffector_type\teffector\tcondition\t"
    "regulation\tprotein\treferences"
)
CANDIDATE_HEADER = (
    "genome\tprotein_id\tgene\ttf_candidate\tstatus\tdiamond_tf\t"
    "diamond_pident\ttf_family\texternal_tf\tdiamond_target\tcoverage\t"
    "diamond_evalue"
)
GENES_HEADER = "gene_id\tlocus_tag\tgene_name\tproduct"
GENOME = "g1"


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _prodoric(rows: list[str]) -> str:
    return PRODORIC_HEADER + "\n" + "\n".join(rows) + "\n"


def _candidates(rows: list[str]) -> str:
    return CANDIDATE_HEADER + "\n" + "\n".join(rows) + "\n"


def _candidate(
    *,
    genome: str = GENOME,
    protein_id: str = "p1",
    gene: str = "fnr",
    candidate: str = "yes",
    status: str = "candidate",
    diamond_tf: str = "no",
    pident: str = "",
    family: str = "other",
    external: str = "yes",
    target: str = "",
    coverage: str = "",
    evalue: str = "",
) -> str:
    return "\t".join([
        genome, protein_id, gene, candidate, status, diamond_tf, pident,
        family, external, target, coverage, evalue,
    ])


def _make_root(tmp_path: Path, *, prodoric: str,
               candidates: str | None = None,
               genes: str | None = None,
               genome: str = GENOME) -> Path:
    root = tmp_path / "data"
    _write(root / "metabolism" / "effectors_prodoric.tsv", prodoric)
    if candidates is not None:
        _write(root / "tf_candidates" / genome / "tf_candidates.tsv",
               candidates)
    if genes is not None:
        _write(root / "regulation" / genome / "genes.tsv", genes)
    return root


def _run(root: Path, out: Path, genome: str | None = GENOME, **overrides):
    module = get("effector_orthology")
    assert module is not None
    config = {**module.defaults(), **overrides}
    ctx = RunContext(data_root=root, out_root=out / "out", config=config,
                     log=lambda _msg: None)
    return module.run(ctx, genome)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _output(out: Path, name: str = "tf_effector_orthology.tsv",
            genome: str = GENOME) -> Path:
    return out / "out" / "effector_orthology" / genome / name


def _for_tf(rows: list[dict[str, str]], tf: str) -> list[dict[str, str]]:
    return [row for row in rows if row["tf"].casefold() == tf.casefold()]


# ---------------------------------------------------------------------------
# Registro y contrato
# ---------------------------------------------------------------------------
def test_module_registered_and_selftest():
    module = get("effector_orthology")
    assert module is not None
    assert module.id == "effector_orthology"
    assert module.scope == "reference_species"
    assert module.modes == ("species",)
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert module.selftest_fn is not None
    assert {"include_non_candidates", "match_description", "source_organism",
            "min_identity", "min_coverage", "emit_unmapped"} <= {
        option.key for option in module.options}
    assert "OK" in module.selftest()


def test_canonical_columns_and_statuses():
    assert eo.CANONICAL_COLUMNS == eo.COLUMNS
    assert len(eo.CANONICAL_COLUMNS) >= 16
    assert set(eo.STATUSES) == {"transferred", "not_checked", "no_data"}
    assert eo.CLAIM_LEVEL == "ortholog_candidate"


def test_option_validation():
    module = get("effector_orthology")
    assert module is not None
    with pytest.raises(ValueError):
        module.config({"min_identity": 101})
    with pytest.raises(ValueError):
        module.config({"min_coverage": 2})
    with pytest.raises(ValueError):
        module.config({"opcion_inexistente": True})


# ---------------------------------------------------------------------------
# Mapeo por nombre y alineamiento disponible
# ---------------------------------------------------------------------------
def test_name_match_transfers_with_available_identity(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1;2",
        ]),
        candidates=_candidates([
            _candidate(gene="fnr", diamond_tf="yes", pident="91.5",
                       target="sp|P0A9Q4|FNR_ECOLI"),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert list(row) == list(eo.CANONICAL_COLUMNS)
    assert row["genome"] == GENOME
    assert row["tf"] == "fnr"
    assert row["reference_tf"] == "Fnr"
    assert row["organism"] == "Escherichia coli"
    assert row["source_taxon"] == "Escherichia coli"
    assert row["effector"] == "Oxygen"
    assert row["effector_type"] == "condition"
    assert row["sign"] == "-"
    assert row["claim_level"] == "ortholog_candidate"
    assert row["status"] == "transferred"
    assert row["identity"] == "91.5"
    assert row["coverage"] == ""
    assert row["evalue"] == ""
    assert row["n_sources"] == "1"
    assert row["sources"] == "PRODORIC"
    assert "match=name" in row["evidence"]
    assert "identity_from=diamond_pident" in row["evidence"]
    assert "matrix_mx=4" in row["evidence"]

    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["claim_level"] == "ortholog_candidate"
    assert summary["is_local_curation"] is False
    assert summary["diamond_used"] is False
    assert summary["parameters"]["diamond_executed"] is False
    assert summary["metrics"]["n_transferred"] == 1
    assert summary["metrics"]["n_with_identity"] == 1
    assert summary["metrics"]["n_with_coverage"] == 0
    assert summary["metrics"]["match_tiers"] == {"name": 1}


def test_alias_family_and_description_tiers(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tYafC\t10\tmetabolite\tL-carnitine"
            "\t\tactivated\t\t5",
            "PRODORIC\tBacillus subtilis\tResD\t9\tprotein\tResE\t\t"
            "activated\tResE\t3",
        ]),
        genes=GENES_HEADER + "\n" + "\n".join([
            "NP_1\tb0208\tyafC\tDNA-binding transcriptional regulator YafC",
            "NP_2\tunk1\tunk1\tputative regulator YafC",
            "NP_3\tunk2\tunk2\tresponse regulator",
        ]) + "\n",
        candidates=_candidates([
            _candidate(protein_id="NP_1", gene="b0208"),
            _candidate(protein_id="NP_2", gene="unk1"),
            _candidate(protein_id="NP_3", gene="unk2", family="ResD"),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))

    alias = _for_tf(rows, "b0208")[0]
    assert alias["reference_tf"] == "YafC"
    assert alias["effector"] == "L-carnitine"
    assert "match=alias" in alias["evidence"]

    described = _for_tf(rows, "unk1")[0]
    assert described["reference_tf"] == "YafC"
    assert "match=description" in described["evidence"]

    family = _for_tf(rows, "unk2")[0]
    assert family["reference_tf"] == "ResD"
    assert family["organism"] == "Bacillus subtilis"
    assert "match=family" in family["evidence"]

    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["match_tiers"] == {
        "alias": 1, "description": 1, "family": 1}
    assert any("familia/descripción" in warning
               for warning in result.warnings)


def test_description_does_not_use_family_or_homolog_suffix(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tAraC\t115\tmetabolite\tArabinose"
            "\t\tactivated\t\t2",
        ]),
        genes=GENES_HEADER + "\n" + "\n".join([
            "NP_4\typdC\typdC\tputative AraC-type DNA-binding "
            "transcriptional regulator YpdC",
            "NP_5\thom1\thom1\thomolog of AraC",
        ]) + "\n",
        candidates=_candidates([
            _candidate(protein_id="NP_4", gene="ypdC"),
            _candidate(protein_id="NP_5", gene="hom1"),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert rows
    assert all(row["status"] == "not_checked" for row in rows)
    assert all(row["reference_tf"] == "" for row in rows)
    assert all("match=none" in row["evidence"] for row in rows)


def test_description_can_be_disabled(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tYafC\t10\tmetabolite\tL-carnitine"
            "\t\tactivated\t\t5",
        ]),
        genes=GENES_HEADER + "\n"
        "NP_2\tunk1\tunk1\tputative regulator YafC\n",
        candidates=_candidates([_candidate(protein_id="NP_2", gene="unk1")]),
    )
    result = _run(root, tmp_path, match_description=False)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert row["reference_tf"] == ""


# ---------------------------------------------------------------------------
# Estados explícitos
# ---------------------------------------------------------------------------
def test_reference_tf_without_effector_is_no_data(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tNarL\t3\tmetabolite\tNitrate\t\t"
            "activated\t\t1",
            "PRODORIC\tEscherichia coli\tNarP\t3\tmetabolite\t\t\t\t\t1",
        ]),
        candidates=_candidates([_candidate(gene="narP")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert row["tf"] == "narP"
    assert row["reference_tf"] == "NarP"
    assert row["organism"] == "Escherichia coli"
    assert row["effector"] == ""
    assert row["status"] == "no_data"
    assert "reference_has_no_effector" in row["evidence"]
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_no_data"] == 1
    assert summary["metrics"]["n_transferred"] == 0


def test_unmapped_tf_is_not_checked_and_does_not_publish_identity(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1",
        ]),
        candidates=_candidates([
            _candidate(gene="zzzZ", diamond_tf="yes", pident="100.0"),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert row["reference_tf"] == ""
    assert row["effector"] == ""
    assert row["identity"] == ""
    assert row["coverage"] == ""
    assert "match=none" in row["evidence"]
    assert "diamond=not_run" in row["evidence"]
    assert "identity_not_applicable_without_reference" in row["evidence"]
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_with_identity"] == 0
    assert summary["metrics"]["n_unmapped_tfs"] == 1


def test_min_identity_marks_row_not_checked(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1",
        ]),
        candidates=_candidates([
            _candidate(gene="fnr", diamond_tf="yes", pident="30.0"),
        ]),
    )
    result = _run(root, tmp_path, min_identity=50.0)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert row["reference_tf"] == "Fnr"
    assert row["effector"] == "Oxygen"
    assert row["identity"] == "30.0"
    assert "identity_below_min=30.0<50" in row["evidence"]
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_transferred"] == 0
    assert summary["metrics"]["n_not_checked"] == 1


def test_coverage_and_evalue_are_used_when_present(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1",
        ]),
        candidates=_candidates([
            _candidate(gene="fnr", diamond_tf="yes", pident="88.0",
                       coverage="0.82", evalue="1e-45"),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["identity"] == "88.0"
    assert row["coverage"] == "0.82"
    assert row["evalue"] == "1e-45"
    assert "coverage_from=coverage" in row["evidence"]
    assert "evalue_from=diamond_evalue" in row["evidence"]
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_with_coverage"] == 1
    assert summary["metrics"]["n_with_evalue"] == 1

    result = _run(root, tmp_path, min_coverage=0.90)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert "coverage_below_min=0.82<0.9" in row["evidence"]


def test_same_tf_name_in_two_organisms_is_flagged(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1",
            "PRODORIC\tBacillus subtilis\tFnr\t7\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t2",
        ]),
        candidates=_candidates([_candidate(gene="fnr")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 2
    assert {row["organism"] for row in rows} == {
        "Escherichia coli", "Bacillus subtilis"}
    assert all(row["status"] == "transferred" for row in rows)
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_multi_organism_tfs"] == 1
    assert any("más de un organismo" in warning
               for warning in result.warnings)


def test_reference_sign_conflict_is_preserved(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "activated\t\t1",
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t2",
        ]),
        candidates=_candidates([_candidate(gene="fnr")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["sign"] == ""
    assert "sign:+|-" in rows[0]["conflict"]


# ---------------------------------------------------------------------------
# Filtros y selección de genoma
# ---------------------------------------------------------------------------
def test_non_candidates_and_source_organism_filter(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tBacillus subtilis\tResD\t9\tprotein\tResE\t\t"
            "activated\tResE\t3",
        ]),
        candidates=_candidates([
            _candidate(gene="resD", candidate="no", status="not_candidate"),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    assert _rows(_output(tmp_path)) == []
    summary = json.loads(_output(tmp_path, "summary.json").read_text())
    assert summary["metrics"]["n_candidates"] == 0
    assert any("No hay candidatos" in warning for warning in result.warnings)

    result = _run(root, tmp_path, include_non_candidates=True,
                  source_organism="Bacillus")
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["tf"] == "resD"
    assert row["organism"] == "Bacillus subtilis"
    assert row["status"] == "transferred"

    result = _run(root, tmp_path, include_non_candidates=True,
                  source_organism="Escherichia")
    assert result.ok is False
    assert "no coincide" in result.error


def test_selection_of_single_genome(tmp_path):
    root = _make_root(
        tmp_path,
        prodoric=_prodoric([
            "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
            "repressed\t\t1",
        ]),
        candidates=_candidates([_candidate(gene="fnr")]),
    )
    result = _run(root, tmp_path, genome=None)
    assert result.ok, result.error
    assert _output(tmp_path).exists()


def test_missing_inputs_are_reported(tmp_path):
    root = tmp_path / "data"
    status = eo.status_fn(root)
    assert status.available is False
    assert len(status.reasons) == 2
    result = _run(root, tmp_path)
    assert result.ok is False
    assert "effectors_prodoric" in result.error

    # Con referencia pero sin tf_candidates, el error nombra el archivo que
    # falta para ese genoma; no se inventa una tabla vacía.
    root = _make_root(tmp_path, prodoric=_prodoric([
        "PRODORIC\tEscherichia coli\tFnr\t4\tcondition\tOxygen\tOxygen\t"
        "repressed\t\t1",
    ]))
    result = _run(root, tmp_path)
    assert result.ok is False
    assert "tf_candidates.tsv" in result.error


def test_safe_genome_rejects_traversal():
    with pytest.raises(ValueError):
        eo.safe_genome("../fuera")
    with pytest.raises(ValueError):
        eo.safe_genome("")
    assert eo.safe_genome("GCF_000006685.1_ASM668v1") == \
        "GCF_000006685.1_ASM668v1"


# ---------------------------------------------------------------------------
# Helpers puros
# ---------------------------------------------------------------------------
def test_helpers_do_not_infer():
    assert eo.clean_markup("Zn<SUP>2+</SUP>") == "Zn2+"
    assert eo.normalize_name(" NhaR ") == "nhar"
    assert eo.ion_from_text("Zn<SUP>2+</SUP>") == "Zn2+"
    assert eo.ion_from_text("sodium nitrate") == ""
    assert eo.sign_from_regulation("activated") == "+"
    assert eo.sign_from_regulation("repressed") == "-"
    assert eo.pmid_tokens("1;2;3") == ()
    assert eo.pmid_tokens("PMID:1234567") == ("1234567",)

    fields = eo.alignment_fields({
        "diamond_tf": "yes", "diamond_pident": "77.0",
        "coverage": "0.75", "diamond_evalue": "1e-30",
    })
    assert fields["identity"] == "77.0"
    assert fields["coverage"] == "0.75"
    assert fields["evalue"] == "1e-30"
    assert fields["identity_col"] == "diamond_pident"

    # Si diamond_tf=no, el pident no se presenta como identidad de ortología.
    fields = eo.alignment_fields({
        "diamond_tf": "no", "diamond_pident": "77.0",
    })
    assert fields["identity"] == ""
    assert fields["identity_col"] == ""
