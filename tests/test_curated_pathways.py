"""Pruebas de ``modules.curated_pathways`` con datos temporales.

No usan red, no ejecutan DIAMOND real y no dependen de ``data/`` del proyecto.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.curated_pathways import module as cp

GENOME = "g1"
ROOT = Path(__file__).resolve().parents[1]

TARGET_HEADER = (
    "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec"
)
GENES_HEADER = "gene_id\tlocus_tag\tec\tacc"
RHEA_HEADER = "RHEA_ID\tDIRECTION\tMASTER_ID\tID"


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _step(
    target_id: str = "mapX::x",
    *,
    map_id: str = "mapX",
    pathway: str = "Ruta X",
    target: str = "x",
    priority: str = "P1",
    rhea: str = "RHEA:1",
    ec: str = "1.1.1.1",
    tier: str = "core",
    taxon: str | None = None,
) -> str:
    fields = [target_id, map_id, pathway, target, tier, priority, rhea, ec]
    if taxon is not None:
        fields.append(taxon)
    return "\t".join(fields)


def _make_root(
    tmp_path: Path,
    *,
    steps: list[str],
    proteins: str,
    genes: str | None = None,
    rhea_map: str | None = None,
    taxon_header: bool = False,
    db: bool = False,
    genome: str = GENOME,
) -> Path:
    root = tmp_path / "data"
    header = TARGET_HEADER + ("\ttemplate_taxon" if taxon_header else "")
    body = header + "\n"
    if steps:
        body += "\n".join(steps) + "\n"
    _write(root / "metabolism" / "targets" / "targets.tsv", body)
    _write(root / "annotations_ab_initio" / genome / "proteins.faa", proteins)
    if genes is not None:
        _write(root / "regulation" / genome / "genes.tsv", genes)
    if rhea_map is not None:
        _write(root / "metabolism" / "rhea2uniprot_sprot.tsv", rhea_map)
    if db:
        _write(root / "db" / "swissprot.dmnd", "")
    return root


def _run(root: Path, out: Path, *, genome: str | None = GENOME, **overrides):
    module = get("curated_pathways")
    assert module is not None
    config = {**module.defaults(), **overrides}
    ctx = RunContext(data_root=root, out_root=out / "out", config=config,
                     log=lambda _msg: None)
    return module.run(ctx, genome)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _output(out: Path, name: str = "curated_pathways.tsv") -> Path:
    return out / "out" / "curated_pathways" / GENOME / name


def _hit(
    *,
    query: str = "p1",
    acc: str = "P999",
    identity: float = 88.0,
    coverage: float = 0.90,
    subject: str = "sp|P999|REF",
) -> cp.DiamondHit:
    return cp.DiamondHit(
        query=query, subject=subject, acc=acc, identity=identity,
        coverage=coverage, evalue=1e-30, bitscore=200.0,
    )


def _diamond_ok(monkeypatch, hits: tuple[cp.DiamondHit, ...],
                calls: list[tuple] | None = None) -> None:
    monkeypatch.setattr(cp, "_diamond_available", lambda: "/usr/bin/diamond")

    def fake(query: Path, database: Path, threads: int):
        if calls is not None:
            calls.append((query, database, threads))
        return hits

    monkeypatch.setattr(cp, "_run_diamond", fake)


@pytest.fixture(autouse=True)
def _forbid_real_diamond(monkeypatch):
    """Por defecto no hay DIAMOND; si se llama, la prueba falla."""
    monkeypatch.setattr(cp, "_diamond_available", lambda: None)

    def fail(*_args, **_kwargs):
        raise AssertionError("no se permite ejecutar DIAMOND real en tests")

    monkeypatch.setattr(cp, "_run_diamond", fail)


# ---------------------------------------------------------------------------
# Registro y autoprueba
# ---------------------------------------------------------------------------
def test_module_registered_and_selftest():
    module = get("curated_pathways")
    assert module is not None
    assert module.id == "curated_pathways"
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert "OK" in module.selftest() or "sin DIAMOND" in module.selftest()


def test_output_columns_are_canonical():
    assert cp.OUTPUT_COLUMNS == (
        "genome", "pathway_id", "pathway", "target_id", "target", "priority",
        "step_ec", "step_rhea", "candidate_gene", "candidate_protein",
        "identity", "coverage", "template_taxon", "status", "evidence",
        "source",
    )
    assert {"complete", "partial", "no_homolog", "not_checked"} <= \
        cp._VALID_STATUSES
    assert cp._clean_acc("sp|P12345|NAME") == "P12345"
    assert cp._clean_acc("sp|P12345.2|NAME") == "P12345"
    assert cp._norm_rhea("16793") == "RHEA:16793"


# ---------------------------------------------------------------------------
# Evidencia directa
# ---------------------------------------------------------------------------
def test_direct_ec_completes_one_step_and_summary_is_partial(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[
            _step("mapX::a", target="a", ec="1.1.1.1", rhea="RHEA:1"),
            _step("mapX::b", target="b", ec="2.2.2.2", rhea="RHEA:2"),
        ],
        proteins=">p1\nMKV\n>p2\nMKV\n",
        genes=GENES_HEADER + "\np1\t\t1.1.1.1\t\np2\t\t9.9.9.9\t\n",
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    assert res.outputs["tsv"] == res.outputs["steps"]
    assert res.outputs["summary"] == res.outputs["pathways"]
    rows = _rows(_output(tmp_path))
    assert len(rows) == 2
    assert list(rows[0]) == list(cp.OUTPUT_COLUMNS)

    assert rows[0]["genome"] == GENOME
    assert rows[0]["candidate_gene"] == "p1"
    assert rows[0]["candidate_protein"] == "p1"
    assert rows[0]["identity"] == "-"
    assert rows[0]["coverage"] == "-"
    assert rows[0]["status"] == "complete"
    assert "ec=1.1.1.1" in rows[0]["evidence"]
    assert rows[0]["step_ec"] == "1.1.1.1"
    assert rows[0]["step_rhea"] == "RHEA:1"
    assert rows[0]["template_taxon"] == "taxon_not_annotated"

    # No se rellena el paso sin evidencia.
    assert rows[1]["candidate_gene"] == ""
    assert rows[1]["candidate_protein"] == ""
    assert rows[1]["status"] == "not_checked"
    assert rows[1]["evidence"] == "no_reference_for_rhea=RHEA:2"

    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))
    assert len(summary) == 1
    assert summary[0]["n_steps"] == "2"
    assert summary[0]["n_complete"] == "1"
    assert summary[0]["n_partial"] == "0"
    assert summary[0]["n_missing"] == "1"
    assert summary[0]["coverage_fraction"] == "0.5"
    assert summary[0]["status"] == "partial"
    assert res.metrics["coverage_fraction"] == 0.5
    assert res.metrics["status"] == "partial"


def test_direct_rhea_via_uniprot_accession(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="16793")],
        proteins=">p1\nMKV\n",
        genes=GENES_HEADER + "\np1\t\t\tP12345\n",
        rhea_map=RHEA_HEADER + "\n16793\tUN\t16793\tP12345\t\n",
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["step_rhea"] == "RHEA:16793"
    assert row["candidate_gene"] == "p1"
    assert row["candidate_protein"] == "p1"
    assert row["status"] == "complete"
    assert "rhea=RHEA:16793" in row["evidence"]
    assert "method=direct_rhea" in row["evidence"]
    assert "rhea2uniprot_sprot.tsv" in row["source"]
    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))[0]
    assert summary["status"] == "complete"
    assert summary["coverage_fraction"] == "1.0"


def test_ec_in_protein_header_works_without_genes(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="2.7.1.1", rhea="RHEA:9")],
        proteins=">p1 [EC:2.7.1.1]\nMKV\n",
        genes=None,
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["candidate_gene"] == ""
    assert row["candidate_protein"] == "p1"
    assert row["status"] == "complete"
    assert "method=direct_ec" in row["evidence"]
    assert any("Sin genes.tsv" in w for w in res.warnings)


def test_gene_links_by_protein_id_column(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="1.1.1.1")],
        proteins=">p1\nMKV\n",
        genes=("gene_id\tlocus_tag\tec\tacc\tprotein_id\n"
               "gene1\t\t1.1.1.1\t\tp1\n"),
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["candidate_gene"] == "gene1"
    assert row["candidate_protein"] == "p1"
    assert row["status"] == "complete"


def test_template_taxon_column_is_propagated(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="1.1.1.1", rhea="RHEA:1", taxon="Firmicutes")],
        proteins=">p1\nMKV\n",
        genes=GENES_HEADER + "\np1\t\t1.1.1.1\t\n",
        taxon_header=True,
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["template_taxon"] == "Firmicutes"


# ---------------------------------------------------------------------------
# Ausencia de DIAMOND: not_checked, nunca no_homolog
# ---------------------------------------------------------------------------
def test_without_diamond_unresolved_steps_are_not_checked(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:1")],
        proteins=">p1\nMKV\n",
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert row["candidate_protein"] == ""
    assert row["evidence"] == "diamond=unavailable_binary"
    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))[0]
    assert summary["status"] == "not_checked"
    assert summary["n_no_homolog"] == "0"
    assert summary["n_not_checked"] == "1"
    assert any("no_homolog" in w for w in res.warnings)


def test_missing_reference_for_rhea_is_not_absence(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:777")],
        proteins=">p1\nMKV\n",
        # Rhea válida en la tabla, pero sin accesiones para RHEA:777.
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert "no_reference_for_rhea=RHEA:777" in row["evidence"]
    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))[0]
    assert summary["status"] == "not_checked"
    assert summary["n_no_homolog"] == "0"


# ---------------------------------------------------------------------------
# DIAMOND simulado: umbrales y transferencia
# ---------------------------------------------------------------------------
def test_strong_diamond_hit_transfers_identity_and_coverage(tmp_path, monkeypatch):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:1")],
        proteins=">p1\nMKV\n",
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
        db=True,
    )
    calls: list[tuple] = []
    _diamond_ok(monkeypatch, (_hit(),), calls)
    res = _run(root, tmp_path, min_identity=50.0, min_coverage=0.5,
               threads=2)
    assert res.ok, res.error
    assert len(calls) == 1
    assert calls[0][0].name == "proteins.faa"
    assert calls[0][1].name == "swissprot.dmnd"
    assert calls[0][2] == 2

    row = _rows(_output(tmp_path))[0]
    assert row["candidate_gene"] == ""
    assert row["candidate_protein"] == "p1"
    assert row["identity"] == "88.00"
    assert row["coverage"] == "0.9000"
    assert row["status"] == "complete"
    assert "method=homology" in row["evidence"]
    assert "rhea=RHEA:1" in row["evidence"]
    assert "weak" not in row["evidence"]
    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))[0]
    assert summary["status"] == "complete"

    manifest = json.loads(_output(tmp_path, name="run.json").read_text())
    assert manifest["diamond"]["status"] == "ran"
    assert manifest["parameters"]["min_identity"] == 50.0


def test_weak_coverage_is_partial_not_functional(tmp_path, monkeypatch):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:1")],
        proteins=">p1\nMKV\n",
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
        db=True,
    )
    _diamond_ok(monkeypatch, (_hit(identity=90.0, coverage=0.20),))
    res = _run(root, tmp_path, min_identity=50.0, min_coverage=0.50)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "partial"
    assert row["identity"] == "90.00"
    assert row["coverage"] == "0.2000"
    assert "weak=below_threshold" in row["evidence"]
    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))[0]
    assert summary["status"] == "partial"
    assert summary["n_complete"] == "0"
    assert summary["n_partial"] == "1"
    assert summary["n_missing"] == "0"
    assert summary["coverage_fraction"] == "0.0"


def test_weak_identity_is_partial(tmp_path, monkeypatch):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:1")],
        proteins=">p1\nMKV\n",
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
        db=True,
    )
    _diamond_ok(monkeypatch, (_hit(identity=20.0, coverage=0.95),))
    res = _run(root, tmp_path, min_identity=30.0, min_coverage=0.70)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "partial"
    assert "weak=below_threshold" in row["evidence"]


def test_diamond_no_hit_is_no_homolog_not_absence(tmp_path, monkeypatch):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:1")],
        proteins=">p1\nMKV\n",
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
        db=True,
    )
    _diamond_ok(monkeypatch, ())
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "no_homolog"
    assert row["candidate_protein"] == ""
    assert row["evidence"] == "diamond=no_hit"
    summary = _rows(_output(tmp_path, name="pathway_summary.tsv"))[0]
    assert summary["status"] == "no_homolog"
    assert summary["n_missing"] == "1"
    assert any("no prueba ausencia" in w for w in res.warnings)


def test_diamond_failure_returns_not_checked(tmp_path, monkeypatch):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="", rhea="RHEA:1")],
        proteins=">p1\nMKV\n",
        rhea_map=RHEA_HEADER + "\n1\tUN\t1\tP999\n",
        db=True,
    )
    monkeypatch.setattr(cp, "_diamond_available", lambda: "/usr/bin/diamond")

    def boom(*_args, **_kwargs):
        raise RuntimeError("db corrupta")

    monkeypatch.setattr(cp, "_run_diamond", boom)
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["status"] == "not_checked"
    assert row["evidence"] == "diamond=failed"
    assert any("DIAMOND falló" in w for w in res.warnings)


# ---------------------------------------------------------------------------
# Plantillas, límites y selección de genoma
# ---------------------------------------------------------------------------
def test_require_template_true_fails_without_templates(tmp_path):
    root = _make_root(tmp_path, steps=[], proteins=">p1\nMKV\n")
    res = _run(root, tmp_path, require_template=True)
    assert not res.ok
    assert "plantilla" in (res.error or "").lower()


def test_require_template_false_writes_empty_outputs(tmp_path):
    root = _make_root(tmp_path, steps=[], proteins=">p1\nMKV\n")
    res = _run(root, tmp_path, require_template=False)
    assert res.ok, res.error
    assert _rows(_output(tmp_path)) == []
    assert _rows(_output(tmp_path, name="pathway_summary.tsv")) == []
    assert _output(tmp_path, name="run.json").exists()
    assert res.metrics["n_steps"] == 0
    assert res.metrics["status"] == "not_checked"


def test_priority_p3_is_processed(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(priority="P3", ec="1.1.1.1")],
        proteins=">p1\nMKV\n",
        genes=GENES_HEADER + "\np1\t\t1.1.1.1\t\n",
    )
    res = _run(root, tmp_path)
    assert res.ok, res.error
    row = _rows(_output(tmp_path))[0]
    assert row["priority"] == "P3"
    assert row["status"] == "complete"


def test_max_steps_truncates_and_warns(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[
            _step("mapX::a", target="a", ec="1.1.1.1"),
            _step("mapX::b", target="b", ec="1.1.1.1"),
            _step("mapX::c", target="c", ec="1.1.1.1"),
        ],
        proteins=">p1\nMKV\n",
        genes=GENES_HEADER + "\np1\t\t1.1.1.1\t\n",
    )
    res = _run(root, tmp_path, max_steps=2)
    assert res.ok, res.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 2
    assert res.metrics["n_steps"] == 2
    assert any("max_steps=2" in w for w in res.warnings)


def test_genome_none_uses_single_proteome(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="1.1.1.1")],
        proteins=">p1\nMKV\n",
        genes=GENES_HEADER + "\np1\t\t1.1.1.1\t\n",
    )
    res = _run(root, tmp_path, genome=None)
    assert res.ok, res.error
    assert res.metrics["n_steps"] == 1
    assert (tmp_path / "out" / "curated_pathways" / GENOME
            / "curated_pathways.tsv").exists()


def test_genome_traversal_is_rejected(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="1.1.1.1")],
        proteins=">p1\nMKV\n",
    )
    res = _run(root, tmp_path, genome="../fuera")
    assert not res.ok
    assert "no válido" in (res.error or "").lower()


def test_status_checks_targets_and_proteome(tmp_path):
    root = _make_root(
        tmp_path,
        steps=[_step(ec="1.1.1.1")],
        proteins=">p1\nMKV\n",
    )
    status = cp.MODULE.status(root)
    assert status.available is True
    assert status.detail["n_proteomes"] == 1
    assert status.detail["diamond"] == ""

    empty = tmp_path / "vacio"
    empty.mkdir()
    missing = cp.MODULE.status(empty)
    assert missing.available is False
    assert any("targets.tsv" in reason for reason in missing.reasons)
    assert any("proteins.faa" in reason for reason in missing.reasons)


def test_run_fails_without_targets(tmp_path):
    root = tmp_path / "data"
    _write(root / "annotations_ab_initio" / GENOME / "proteins.faa",
           ">p1\nMKV\n")
    res = _run(root, tmp_path)
    assert not res.ok
    assert "targets.tsv" in (res.error or "")


def test_real_targets_tsv_format_if_present():
    """La plantilla real debe parsearse; si no está, la prueba se omite."""
    path = ROOT / "data" / "metabolism" / "targets" / "targets.tsv"
    if not path.exists():
        pytest.skip("sin targets.tsv del proyecto")
    steps = cp._load_templates(path)
    assert len(steps) >= 17
    assert {s.priority for s in steps} <= {"P1", "P2", "P3"}
    assert all(s.rheas or s.ecs for s in steps)
    assert all(s.template_taxon for s in steps)
