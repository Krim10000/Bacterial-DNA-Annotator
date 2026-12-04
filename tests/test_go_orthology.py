"""Pruebas del productor GO por ortología.

No usan red ni el binario DIAMOND: el panel GOA y los proteomas son fixtures
temporales y los hits se inyectan como objetos :class:`DiamondHit`.
"""
from __future__ import annotations

import csv
import json
import sqlite3
from pathlib import Path

import pytest

from modules.base import RunContext
from modules.go_orthology import module as G

GOA_COLUMNS = (
    "acc", "go_id", "go_name", "aspect", "namespace", "evidence",
    "evidence_class", "source", "taxon", "assigned_by",
)


def _make_goa(path: Path, rows: list[tuple[str, ...]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(path)
    try:
        con.execute(
            "CREATE TABLE go(acc TEXT, go_id TEXT, go_name TEXT, aspect TEXT, "
            "namespace TEXT, evidence TEXT, evidence_class TEXT, source TEXT, "
            "taxon TEXT, assigned_by TEXT, "
            "PRIMARY KEY(acc, go_id, evidence, source))")
        con.executemany(
            "INSERT INTO go VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
        con.commit()
    finally:
        con.close()
    return path


def _row(acc: str, go_id: str, name: str, evidence: str = "IDA",
         evidence_class: str = "experimental", source: str = "ref.gaf",
         taxon: str = "83333", assigned_by: str = "UniProt") -> tuple[str, ...]:
    return (acc, go_id, name, "F", "molecular_function", evidence,
            evidence_class, source, taxon, assigned_by)


def _write_proteome(root: Path, genome: str, entries: list[tuple[str, str]]) -> Path:
    faa = root / "annotations_ab_initio" / genome / "proteins.faa"
    faa.parent.mkdir(parents=True, exist_ok=True)
    with faa.open("w", encoding="utf-8") as fh:
        for protein_id, seq in entries:
            fh.write(f">{protein_id}\n{seq}\n")
    return faa


def _write_genes(root: Path, genome: str,
                 rows: list[dict[str, str]]) -> Path:
    path = root / "regulation" / genome / "genes.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ("gene_id", "gene_name", "acc")
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return path


def _fixture(tmp_path: Path, *, goa_rows: list[tuple[str, ...]] | None = None,
             with_diamond_db: bool = False) -> Path:
    root = tmp_path / "data"
    rows = goa_rows if goa_rows is not None else [
        _row("P11111", "GO:0000001", "direct activity"),
        _row("P22222", "GO:0000002", "transferred activity", "ISS", "curated",
             "ref2.gaf", "511145", "GO_Central"),
        _row("P22222", "GO:0000003", "transferred electronic", "IEA",
             "electronic", "ref2.gaf", "511145", "InterPro"),
        _row("P33333", "GO:0000004", "only electronic", "IEA", "electronic",
             "ref3.gaf", "511145", "InterPro"),
    ]
    _make_goa(root / "labels" / "go_mf_cc" / "goa.sqlite", rows)
    if with_diamond_db:
        db = root / "db" / "swissprot.dmnd"
        db.parent.mkdir(parents=True, exist_ok=True)
        db.write_bytes(b"fake-diamond-index")
    _write_proteome(root, "nuevo", [
        ("gene_direct", "MKVAA"),
        ("gene_transfer", "MKVBB"),
        ("gene_iea_only", "MKVCC"),
        ("gene_no_go", "MKVDD"),
        ("gene_nohit", "MKVEE"),
    ])
    _write_genes(root, "nuevo", [
        {"gene_id": "gene_direct", "gene_name": "directGene", "acc": "P11111"},
        {"gene_id": "gene_transfer", "gene_name": "transferGene", "acc": ""},
        {"gene_id": "gene_iea_only", "gene_name": "ieaGene", "acc": ""},
        {"gene_id": "gene_no_go", "gene_name": "noGoGene", "acc": "P44444"},
        {"gene_id": "gene_nohit", "gene_name": "noHitGene", "acc": ""},
    ])
    return root


def _read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_contrato_del_modulo() -> None:
    assert G.MODULE.id == "go_orthology"
    assert G.MODULE.input_kind == "genome"
    assert G.MODULE.run_fn is G.run_fn
    assert G.MODULE.status_fn is G.status_fn
    assert G.MODULE.selftest_fn is G.selftest_fn
    assert G.MODULE.produces == ("go_orthology",)
    assert "proteins" in G.MODULE.consumes
    assert {o.key for o in G.MODULE.options} == {
        "min_identity", "min_coverage", "allow_iea", "max_targets", "threads"}
    assert G.CANONICAL_COLUMNS == (
        "genome", "gene_id", "gene_name", "protein_id", "go_id", "go_name",
        "aspect", "namespace", "evidence", "evidence_class", "source",
        "source_taxon", "source_genome", "identity", "coverage", "with_from",
        "assignment", "assigned_by")


def test_selftest_es_rapida_y_sin_datos() -> None:
    assert "OK" in G.MODULE.selftest()


def test_status_exige_goa(tmp_path: Path) -> None:
    root = tmp_path / "data"
    root.mkdir()
    st = G.status_fn(root)
    assert st.available is False
    assert any("goa.sqlite" in reason for reason in st.reasons)

    _make_goa(root / "labels" / "go_mf_cc" / "goa.sqlite", [
        _row("P11111", "GO:0000001", "x")])
    st = G.status_fn(root)
    assert st.available is True
    assert st.detail["goa_present"] is True
    assert st.detail["swissprot_present"] is False
    assert st.detail["notes"]


def test_carga_del_indice_goa(tmp_path: Path) -> None:
    db = _make_goa(tmp_path / "goa.sqlite", [
        _row("sp|P11111|A", "GO:0000001", "x"),
        _row("P11111.2", "GO:0000002", "y", "IEA", "electronic"),
    ])
    index = G.load_go_index(db)
    assert set(index) == {"P11111"}
    assert [a.go_id for a in index["P11111"]] == ["GO:0000001", "GO:0000002"]
    assert index["P11111"][1].evidence == "IEA"

    with pytest.raises(G.GoaError):
        G.load_go_index(tmp_path / "no_existe.sqlite")

    bad = tmp_path / "bad.sqlite"
    con = sqlite3.connect(bad)
    con.execute("CREATE TABLE otra(x TEXT)")
    con.commit()
    con.close()
    with pytest.raises(G.GoaError):
        G.load_go_index(bad)


def test_lee_proteoma_y_genes(tmp_path: Path) -> None:
    root = _fixture(tmp_path)
    targets, meta = G.load_targets(root, "nuevo")
    by_id = {t.gene_id: t for t in targets}
    assert meta["n_targets"] == 5
    assert by_id["gene_direct"].accession == "P11111"
    assert by_id["gene_direct"].gene_name == "directGene"
    assert by_id["gene_direct"].sequence == "MKVAA"
    assert by_id["gene_transfer"].accession == ""
    assert by_id["gene_transfer"].sequence == "MKVBB"


def test_empareja_gen_y_fasta_por_accesion(tmp_path: Path) -> None:
    root = tmp_path / "data"
    faa = root / "annotations_ab_initio" / "mezcla" / "proteins.faa"
    faa.parent.mkdir(parents=True)
    faa.write_text(">sp|P11111|A GN=nombre\nMKV\n", encoding="utf-8")
    _write_genes(root, "mezcla", [
        {"gene_id": "gen_1", "gene_name": "nombreGen", "acc": "P11111"}])
    targets, _ = G.load_targets(root, "mezcla")
    assert len(targets) == 1
    assert targets[0].gene_id == "gen_1"
    assert targets[0].accession == "P11111"
    assert targets[0].sequence == "MKV"


def test_fasta_sin_genes_usa_accesion_del_encabezado(tmp_path: Path) -> None:
    root = tmp_path / "data"
    faa = root / "annotations_ab_initio" / "solo_faa" / "proteins.faa"
    faa.parent.mkdir(parents=True)
    faa.write_text(">sp|P00561|AK1H_ECOLI GN=thrA\nMKV\n", encoding="utf-8")
    targets, _ = G.load_targets(root, "solo_faa")
    assert len(targets) == 1
    assert targets[0].accession == "P00561"
    assert targets[0].gene_name == "thrA"


def test_rbh_y_limite_de_dianas() -> None:
    hits = [
        G.DiamondHit("q1", "sp|P1|A", 90.0, 0.9, bitscore=100),
        G.DiamondHit("q1", "sp|P2|B", 80.0, 0.8, bitscore=90),
        G.DiamondHit("q2", "sp|P1|A", 70.0, 0.7, bitscore=80),
        G.DiamondHit("q2", "sp|P2|B", 60.0, 0.6, bitscore=70),
    ]
    rbh = G.reciprocal_best_hits(hits)
    assert [(h.query_id, h.subject_id) for h in rbh] == [("q1", "sp|P1|A")]
    assert G.reciprocal_best_hits(hits, max_targets=1) == rbh
    # q1→P1 y q2→P2 son RBH cuando cada uno es mejor en su propia consulta.
    hits2 = [
        G.DiamondHit("q1", "sp|P1|A", 90.0, 0.9, bitscore=100),
        G.DiamondHit("q2", "sp|P2|B", 80.0, 0.8, bitscore=95),
    ]
    assert len(G.reciprocal_best_hits(hits2)) == 2


def test_parsea_salida_diamond(tmp_path: Path) -> None:
    tsv = tmp_path / "hits.tsv"
    tsv.write_text(
        # Formato real: 14 columnas, sin staxids; taxón en OX= del stitle.
        "q1\tsp|P11111|A\t88.5\t90\t10\t0\t1\t90\t1\t90\t1e-20\t120\t100\t"
        "sp|P11111|A protein OS=Test OX=83333\n"
        # Compatibilidad: staxids delante de stitle.
        "q2\tsp|P22222|B\t75.0\t80\t10\t0\t1\t80\t1\t80\t1e-10\t90\t100\t"
        "511145;83333\tsp|P22222|B protein\n",
        encoding="utf-8")
    hits = G._parse_diamond_tsv(tsv)
    assert len(hits) == 2
    first, second = hits
    assert first.query_id == "q1"
    assert first.identity == pytest.approx(88.5)
    assert first.coverage == pytest.approx(0.90)
    assert first.taxon == "83333"
    assert first.source_genome == "swissprot"
    assert second.query_id == "q2"
    assert second.taxon == "511145"


def test_build_direct_transferido_y_estados(tmp_path: Path) -> None:
    root = _fixture(tmp_path)
    out = tmp_path / "out"
    hits = [
        G.DiamondHit("gene_transfer", "sp|P22222|B", 80.0, 0.90,
                     bitscore=200, evalue=1e-50, taxon="511145"),
        G.DiamondHit("gene_iea_only", "sp|P33333|C", 65.0, 0.80,
                     bitscore=150, evalue=1e-30, taxon="511145"),
    ]
    result = G.build_for_genome(
        root, "nuevo", out, config={"allow_iea": True}, diamond_hits=hits)
    rows = _read_rows(Path(result["tsv"]))
    assert rows and tuple(rows[0].keys()) == G.CANONICAL_COLUMNS
    assert result["summary"]["is_local_curation"] is False
    assert result["summary"]["kind"] == "go_orthology_transfer"

    by_gene: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_gene.setdefault(row["gene_id"], []).append(row)

    direct = by_gene["gene_direct"]
    assert len(direct) == 1
    assert direct[0]["go_id"] == "GO:0000001"
    assert direct[0]["assignment"] == "direct"
    assert direct[0]["evidence"] == "IDA"
    assert direct[0]["evidence_class"] == "experimental"
    assert direct[0]["assigned_by"] == "UniProt"
    assert direct[0]["source"] == "ref.gaf"
    assert direct[0]["source_taxon"] == "83333"

    transferred = by_gene["gene_transfer"]
    assert {row["go_id"] for row in transferred} == {
        "GO:0000002", "GO:0000003"}
    assert all(row["assignment"] == "transferred" for row in transferred)
    assert all(row["assigned_by"] == "go_orthology" for row in transferred)
    assert all(row["source_genome"] == "swissprot" for row in transferred)
    assert all(row["source_taxon"] == "511145" for row in transferred)
    assert all(row["identity"] == "80.0" for row in transferred)
    assert all(row["coverage"] == "0.900" for row in transferred)
    assert all(row["with_from"] == "UniProtKB:P22222"
               for row in transferred)
    evidence = {row["go_id"]: row["evidence"] for row in transferred}
    assert evidence["GO:0000002"] == "ISS"
    assert evidence["GO:0000003"] == "IEA"
    classes = {row["go_id"]: row["evidence_class"] for row in transferred}
    assert classes["GO:0000002"] == "transferred"
    assert classes["GO:0000003"] == "electronic"

    assert by_gene["gene_iea_only"][0]["assignment"] == "transferred"
    assert all(row["go_id"] == "GO:0000004" for row in by_gene["gene_iea_only"])

    no_go = by_gene["gene_no_go"][0]
    assert no_go["assignment"] == "no_data"
    assert no_go["go_id"] == ""

    no_hit = by_gene["gene_nohit"][0]
    assert no_hit["assignment"] == "not_checked"
    assert no_hit["go_id"] == ""

    summary = result["summary"]
    assert summary["assignments"] == {
        "direct": 1, "transferred": 2, "not_checked": 1, "no_data": 1}
    assert summary["metrics"]["n_go_terms"] == 4
    assert summary["metrics"]["n_rows"] == len(rows)
    assert summary["diamond_status"] == "injected"
    assert (out / "go_orthology.tsv").exists()
    assert (out / "go_orthology_summary.json").exists()
    json.loads((out / "go_orthology_summary.json").read_text())


def test_allow_iea_false_no_transfiere_electronica(tmp_path: Path) -> None:
    root = _fixture(tmp_path)
    out = tmp_path / "out"
    hit = G.DiamondHit("gene_iea_only", "sp|P33333|C", 90.0, 0.95,
                       bitscore=200, taxon="511145")
    result = G.build_for_genome(
        root, "nuevo", out, config={"allow_iea": False},
        diamond_hits=[hit])
    rows = _read_rows(Path(result["tsv"]))
    by_gene: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_gene.setdefault(row["gene_id"], []).append(row)
    row = by_gene["gene_iea_only"][0]
    assert row["assignment"] == "no_data"
    assert row["go_id"] == ""
    assert row["with_from"] == "UniProtKB:P33333"
    assert row["identity"] == "90.0"
    # La accesión propia conserva IEA original aunque allow_iea sea False.
    assert by_gene["gene_direct"][0]["evidence"] == "IDA"


def test_umbrales_dejan_el_gen_not_checked(tmp_path: Path) -> None:
    root = _fixture(tmp_path)
    out = tmp_path / "out"
    hit = G.DiamondHit("gene_transfer", "sp|P22222|B", 30.0, 0.20,
                       bitscore=50, taxon="511145")
    result = G.build_for_genome(
        root, "nuevo", out,
        config={"min_identity": 40.0, "min_coverage": 0.70},
        diamond_hits=[hit])
    rows = _read_rows(Path(result["tsv"]))
    transfer = [row for row in rows if row["gene_id"] == "gene_transfer"]
    assert len(transfer) == 1
    assert transfer[0]["assignment"] == "not_checked"
    assert transfer[0]["go_id"] == ""
    assert result["summary"]["metrics"]["n_hits_below_threshold"] == 1


def test_sin_diamond_los_sin_accesion_quedan_not_checked(tmp_path: Path) -> None:
    root = _fixture(tmp_path)
    result = G.build_for_genome(
        root, "nuevo", tmp_path / "out",
        run_diamond_if_available=False)
    assert result["summary"]["diamond_run"] is False
    assert result["summary"]["diamond_status"] == "disabled"
    assert result["summary"]["assignments"]["transferred"] == 0
    assert result["summary"]["assignments"]["direct"] == 1
    rows = _read_rows(Path(result["tsv"]))
    assert any(row["assignment"] == "not_checked" for row in rows)
    assert any(row["assignment"] == "no_data" for row in rows)


def test_modulo_run_publica_salidas(tmp_path: Path) -> None:
    root = _fixture(tmp_path)
    ctx = RunContext(data_root=root, out_root=tmp_path / "out",
                     config=G.MODULE.config({"allow_iea": True}))
    result = G.MODULE.run(ctx, "nuevo")
    assert result.ok is True, result.error
    assert result.module == "go_orthology"
    assert result.outputs["tsv"].exists()
    assert result.outputs["summary"].exists()
    assert result.metrics["n_targets"] == 5
    assert any("ortología" in warning for warning in result.warnings)
