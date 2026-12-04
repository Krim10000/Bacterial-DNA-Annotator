"""Pruebas sintéticas de ``modules.pocket_catalog``.

No usan red, no leen ``data/`` ni ``results/`` reales y no ejecutan P2Rank ni
fpocket. Construyen un proyecto mínimo en ``tmp_path`` y comprueban contrato,
normalización, pLDDT local, identidad estricta y que ``data/`` no se toca.
"""
from __future__ import annotations

import csv
import json
import socket
from pathlib import Path

import pytest

from modules.base import RunContext
from modules.pocket_catalog import module as pc

GENOME = "ecoli_k12"

POCKET_HEADER = (
    "structure\tp2rank_pocket\tp2rank_rank\tp2rank_score\tprobability\t"
    "residues\tfpocket_id\tjaccard\tfpocket_score\tdruggability\tvolume\t"
    "sasa_total\thydrophobicity\tcharge"
)

GENE_HEADER = "genome\tacc\tgene_id\tgene_name\tlocus_tag"


# ---------------------------------------------------------------------------
# Utilidades sintéticas
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _table(header: str, rows: list[str]) -> str:
    return header + "\n" + ("\n".join(rows) + "\n" if rows else "")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _atom(serial: int, resseq: int, bfactor: float, chain: str = "A") -> str:
    return (
        f"ATOM  {serial:>5d}  CA  ALA {chain:1s}{resseq:>4d}    "
        f"{0.0:>8.3f}{0.0:>8.3f}{0.0:>8.3f}"
        f"{1.0:>6.2f}{bfactor:>6.2f}           C\n"
    )


def _pdb(path: Path, residues: list[tuple[int, float]],
         chain: str = "A") -> Path:
    lines = [_atom(i, resseq, bfactor, chain)
             for i, (resseq, bfactor) in enumerate(residues, 1)]
    return _write(path, "".join(lines) + "END\n")


def _pocket_row(accession: str, rank: str, score: str, probability: str,
                residues: str, pocket: str = "pocket1") -> str:
    return "\t".join([
        accession, pocket, rank, score, probability, residues,
        "1", "0.5", "0.4", "0.9", "100.0", "50.0", "1.0", "0.0",
    ])


def _tree_bytes(root: Path) -> dict[str, bytes]:
    """Contenido de todos los archivos bajo ``root`` (para probar no-escritura)."""
    return {
        str(path.relative_to(root)): path.read_bytes()
        for path in sorted(root.rglob("*")) if path.is_file()
    }


def _dataset(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Proyecto mínimo: 7 pockets válidos, 1 inválido y 7 estructuras AFDB."""
    data = tmp_path / "data"
    results = tmp_path / "results"
    out = tmp_path / "out"

    _write(data / "regulation" / GENOME / "genes.tsv", _table(GENE_HEADER, [
        "ecoli_k12\tP1\tNP_1\tg1\tb0001",
        "ecoli_k12\tP2\tNP_2\tg2\tb0002",
        "ecoli_k12\tP3\tNP_3\tg3\tb0003",
        "ecoli_k12\tORPHAN\tNP_9\tg9\tb0009",
        "other\tGOTHER\tNP_10\tg10\tb0010",
        "ecoli_k12\tAMBI\tNP_A\tgA\tb0011",
        "ecoli_k12\tAMBI\tNP_B\tgB\tb0012",
    ]))

    afdb = data / "structures" / "afdb" / GENOME
    _pdb(afdb / "P1.pdb", [(1, 90.0), (2, 80.0), (3, 70.0)])
    _pdb(afdb / "P2.pdb", [(1, 60.0), (2, 65.0)])
    _pdb(afdb / "ORPHAN.pdb", [(1, 85.0)])
    _pdb(afdb / "GOTHER.pdb", [(1, 85.0)])
    _pdb(afdb / "AMBI.pdb", [(1, 85.0)])

    _write(
        results / "pockets_k12_priority" / "pockets" / "pockets.tsv",
        _table(POCKET_HEADER, [
            _pocket_row("P1", "1", "25.61", "0.908", "A_1 A_2 A_3"),
            _pocket_row("P1", "2", "2.41", "0.065", "A_1 A_9", "pocket2"),
            _pocket_row("P1", "3", " 3.30 ", " 0.116 ", "B_1", "pocket3"),
            _pocket_row("P2", " 1.0 ", " 10.00 ", "0.5", "A_1"),
            _pocket_row("P3", "1", "8.0", "0.4", "A_2"),
            _pocket_row("UNMAPPED", "1", "7.0", "0.3", "A_1"),
            _pocket_row("BAD", "1", "not_a_score", "0.1", "A_1"),
        ]),
    )
    _write(
        results / "pockets_k12" / "pockets" / "pockets.tsv",
        _table(POCKET_HEADER, [
            # Duplicado del priority con datos de P2Rank distintos: gana priority.
            _pocket_row("P1", "1", "99.0", "0.9", "A_1"),
            # Duplicado idéntico: se descarta sin conflicto.
            _pocket_row("P1", "2", "2.41", "0.065", "A_1 A_9", "pocket2"),
            # Pocket que solo está en la tabla base k12.
            _pocket_row("P2", "2", "5.5", "0.2", "A_2", "pocket2"),
        ]),
    )
    return data, results, out


def _build(tmp_path: Path, **kwargs):
    data, _results, out = _dataset(tmp_path)
    kwargs.setdefault("project_root", tmp_path)
    return pc.build(data, out, GENOME, **kwargs)


# ---------------------------------------------------------------------------
# Contrato
# ---------------------------------------------------------------------------
def test_module_contract_and_columns():
    mod = pc.MODULE
    assert mod.id == "pocket_catalog"
    assert mod.scope == "catalog"
    assert mod.modes == ("catalog",)
    assert mod.consumes == ("pockets",)
    assert mod.produces == ("pocket_catalog",)
    assert mod.run_fn is not None and mod.status_fn is not None
    assert mod.selftest_fn is not None and mod.estimate_fn is not None
    assert mod.docs == "modules/pocket_catalog/README.md"
    assert pc.POCKET_COLUMNS == (
        "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
        "probability", "residues", "ligand", "foldseek_top",
        "uniprot_feature_types", "evidence", "confidence", "status",
        "local_plddt_mean", "local_plddt_min", "local_plddt_max",
        "local_class", "local_n_found",
    )
    assert pc.IDENTITY_COLUMNS == (
        "accession", "genome", "protein_id", "identity", "coverage",
        "curated_join_allowed", "source", "evidence",
    )
    assert Path(mod.docs).exists()


def test_columns_are_exactly_the_enriched_catalog_contract():
    assert len(pc.POCKET_COLUMNS) == 19
    assert len(set(pc.POCKET_COLUMNS)) == 19
    assert pc.POCKET_COLUMNS[:14] == (
        "accession", "tier", "genome", "protein_id", "pocket_rank", "score",
        "probability", "residues", "ligand", "foldseek_top",
        "uniprot_feature_types", "evidence", "confidence", "status",
    )


# ---------------------------------------------------------------------------
# Build: normalización, deduplicación y pLDDT local
# ---------------------------------------------------------------------------
def test_build_writes_normalized_contract(tmp_path):
    result = _build(tmp_path)
    summary = result["summary"]
    assert summary["written"] is True
    assert summary["genome"] == GENOME
    assert summary["n_pockets"] == 7
    assert summary["n_structures_with_pockets"] == 4
    assert summary["n_duplicates_skipped"] == 2
    assert summary["n_conflicting_duplicates"] == 1
    assert summary["n_invalid_rows"] == 1
    assert summary["invalid_reasons"] == {"score_no_numerico": 1}
    assert summary["n_tiers"] == {"k12": 1, "priority": 6}
    assert summary["n_unmapped_pockets"] == 1

    pockets_path = result["paths"]["pockets"]
    identity_path = result["paths"]["identity"]
    summary_path = result["paths"]["summary"]
    assert pockets_path == (tmp_path / "out" / "pocket_catalog" / GENOME
                            / "pockets.tsv")
    assert identity_path == (tmp_path / "out" / "pocket_catalog" / GENOME
                             / "structure_identity.tsv")
    assert summary_path == (tmp_path / "out" / "pocket_catalog" / "summary.json")
    for path in (pockets_path, identity_path, summary_path):
        assert path.is_file()

    with pockets_path.open(encoding="utf-8", newline="") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    assert tuple(header) == pc.POCKET_COLUMNS
    rows = _read(pockets_path)
    assert len(rows) == 7
    by_key = {(row["accession"], row["pocket_rank"]): row for row in rows}

    # Declaración central de la capa: geometría, no función.
    assert all(row["evidence"] == "p2rank" for row in rows)
    assert all(row["status"] == "pocket_only" for row in rows)
    assert all(row["ligand"] == pc.NA for row in rows)
    assert all(row["foldseek_top"] == pc.NA for row in rows)
    assert all(row["uniprot_feature_types"] == pc.NA for row in rows)
    assert all(row["confidence"] == "low" for row in rows)
    assert all(isinstance(float(row["score"]), float) for row in rows)

    # rank " 1.0 " -> "1"; score " 10.00 " -> "10.0"; protein_id desde genes.
    p2 = by_key[("P2", "1")]
    assert p2["tier"] == "priority"
    assert p2["genome"] == GENOME
    assert p2["protein_id"] == "NP_2"
    assert float(p2["score"]) == 10.0
    assert float(p2["probability"]) == 0.5

    # priority gana el duplicado conflictivo.
    p1 = by_key[("P1", "1")]
    assert float(p1["score"]) == 25.61
    # el pocket que solo existe en k12 se conserva con su tier.
    k12 = by_key[("P2", "2")]
    assert k12["tier"] == "k12"
    assert float(k12["score"]) == 5.5
    # la fila inválida no se escribe.
    assert ("BAD", "1") not in by_key
    # accesión sin genes: se conserva, sin inventar protein_id.
    unmapped = by_key[("UNMAPPED", "1")]
    assert unmapped["protein_id"] == ""

    # pLDDT local desde el B-factor del PDB AFDB.
    assert p1["local_plddt_mean"] == "80.0"
    assert p1["local_plddt_min"] == "70.0"
    assert p1["local_plddt_max"] == "90.0"
    assert p1["local_class"] == "high"
    assert p1["local_n_found"] == "3"
    assert by_key[("P1", "2")]["local_n_found"] == "1"
    assert by_key[("P1", "3")]["local_class"] == pc.NA
    assert by_key[("P1", "3")]["local_n_found"] == "0"
    assert by_key[("P3", "1")]["local_class"] == pc.NA
    p2_r1 = by_key[("P2", "1")]
    assert p2_r1["local_plddt_mean"] == "60.0"
    assert p2_r1["local_class"] == "low"

    assert summary["local_plddt"] == {
        "enabled": True,
        "n_with_values": 4,
        "n_without_values": 3,
        "by_class": {"high": 2, "low": 2, "not_available": 3},
    }

    payload = json.loads(summary_path.read_text(encoding="utf-8"))
    assert payload["module"] == "pocket_catalog"
    assert payload["version"] == pc.VERSION
    assert payload["n_pockets"] == 7
    assert payload["sources"][0]["key"] == "priority"
    assert payload["sources"][0]["n_used"] == 6
    assert payload["sources"][1]["n_duplicates"] == 2
    assert payload["identity"]["n_verified"] == 3
    assert payload["identity"]["n_not_allowed"] == 4
    assert payload["inputs"]["afdb"]["n_pdb"] == 5
    assert payload["warnings"]


def test_identity_is_exact_only_with_afdb_and_genes(tmp_path):
    result = _build(tmp_path)
    identity = {row["accession"]: row for row in result["identity"]}
    assert set(identity) == {
        "P1", "P2", "P3", "UNMAPPED", "ORPHAN", "GOTHER", "AMBI",
    }

    exact = identity["P1"]
    assert exact["genome"] == GENOME
    assert exact["protein_id"] == "NP_1"
    assert exact["identity"] == "1.0"
    assert exact["coverage"] == "1.0"
    assert exact["curated_join_allowed"] == "yes"
    assert exact["source"] == "afdb_k12"
    assert exact["evidence"] == "accession_gene_exact"

    # Gen existe pero no hay PDB AFDB: identidad vacía y join negado.
    no_pdb = identity["P3"]
    assert no_pdb["protein_id"] == "NP_3"
    assert no_pdb["identity"] == ""
    assert no_pdb["coverage"] == ""
    assert no_pdb["curated_join_allowed"] == "no"
    assert no_pdb["evidence"] == "sin_pdb_afdb_k12"

    # Accesión sin gen: no se inventa proteína ni identidad.
    orphan_gene = identity["UNMAPPED"]
    assert orphan_gene["protein_id"] == ""
    assert orphan_gene["identity"] == ""
    assert orphan_gene["curated_join_allowed"] == "no"
    assert orphan_gene["evidence"] == "accession_ausente_en_genes"

    # El gen está en otro genoma.
    other = identity["GOTHER"]
    assert other["protein_id"] == ""
    assert other["identity"] == ""
    assert other["curated_join_allowed"] == "no"
    assert other["evidence"] == "genoma_no_coincide"

    # Dos protein_id para la misma accesión: ambiguo, no se elige uno.
    ambiguous = identity["AMBI"]
    assert ambiguous["protein_id"] == ""
    assert ambiguous["identity"] == ""
    assert ambiguous["curated_join_allowed"] == "no"
    assert ambiguous["evidence"] == "protein_id_ambiguo"

    # La tabla de identidad no trae metal/ligando: solo claves y permisos.
    for row in result["identity"]:
        assert set(row) == set(pc.IDENTITY_COLUMNS)
        assert row["identity"] in {"", "1.0"}
        assert row["curated_join_allowed"] in {"yes", "no"}


def test_identity_includes_afdb_pdb_without_pockets(tmp_path):
    """ORPHAN no tiene pocket P2Rank, pero su estructura sí queda registrada."""
    result = _build(tmp_path)
    identity = {row["accession"]: row for row in result["identity"]}
    assert identity["ORPHAN"]["identity"] == "1.0"
    assert identity["ORPHAN"]["curated_join_allowed"] == "yes"
    assert "ORPHAN" not in {row["accession"] for row in result["pockets"]}


def test_dry_run_writes_nothing(tmp_path):
    result = _build(tmp_path, write=False)
    assert result["summary"]["written"] is False
    assert not (tmp_path / "out").exists()
    assert result["summary"]["n_pockets"] == 7


def test_rerun_is_deterministic_and_does_not_touch_data(tmp_path):
    data, _results, out = _dataset(tmp_path)
    before = _tree_bytes(data)
    first = pc.build(data, out, GENOME, project_root=tmp_path)
    pockets_bytes = first["paths"]["pockets"].read_bytes()
    identity_bytes = first["paths"]["identity"].read_bytes()
    summary_bytes = first["paths"]["summary"].read_bytes()
    second = pc.build(data, out, GENOME, project_root=tmp_path)
    assert second["paths"]["pockets"].read_bytes() == pockets_bytes
    assert second["paths"]["identity"].read_bytes() == identity_bytes
    assert second["paths"]["summary"].read_bytes() == summary_bytes
    assert _tree_bytes(data) == before


def test_out_inside_data_is_rejected(tmp_path):
    data, _results, _out = _dataset(tmp_path)
    with pytest.raises(ValueError, match="data/"):
        pc.build(data, data / "out", GENOME, project_root=tmp_path)
    assert not (data / "out").exists()


def test_missing_sources_and_genes_fail(tmp_path):
    data = tmp_path / "data"
    _write(data / "regulation" / GENOME / "genes.tsv",
           _table(GENE_HEADER, ["ecoli_k12\tP1\tNP_1\tg1\tb1"]))
    with pytest.raises(FileNotFoundError, match="fuente de pockets"):
        pc.build(data, tmp_path / "out", GENOME, project_root=tmp_path)
    source = _write(
        tmp_path / "pockets.tsv",
        _table(POCKET_HEADER, [_pocket_row("P1", "1", "1.0", "0.5", "A_1")]))
    no_genes = tmp_path / "data2"
    no_genes.mkdir()
    with pytest.raises(FileNotFoundError, match="genes.tsv"):
        pc.build(no_genes, tmp_path / "out2", GENOME,
                 project_root=tmp_path, sources=[source])


def test_no_network_is_used(tmp_path, monkeypatch):
    def _boom(*args, **kwargs):
        raise AssertionError("el módulo no debe abrir red")

    monkeypatch.setattr(socket, "socket", _boom)
    result = _build(tmp_path)
    assert result["summary"]["n_pockets"] == 7


# ---------------------------------------------------------------------------
# API, estado y selftest
# ---------------------------------------------------------------------------
def test_run_fn_status_and_results(tmp_path):
    data, _results, out = _dataset(tmp_path)
    ctx = RunContext(data_root=data, out_root=out, config={})
    result = pc.run_fn(ctx, GENOME)
    assert result.ok is True
    assert Path(result.outputs["pockets"]).is_file()
    assert Path(result.outputs["identity"]).is_file()
    assert Path(result.outputs["summary"]).is_file()
    assert result.metrics["pockets"] == 7
    assert result.metrics["identity_verified"] == 3
    assert result.metrics["written"] is True
    assert ctx.results["pocket_catalog"]
    assert any("geometría" in warning for warning in result.warnings)

    status = pc.status_fn(data)
    assert status.available is True
    assert status.detail["genome"] == GENOME

    assert "sin red" in pc.selftest_fn()
    assert pc.MODULE.selftest() == pc.selftest_fn()


def test_run_fn_dry_run_and_missing_status(tmp_path):
    data, _results, out = _dataset(tmp_path)
    ctx = RunContext(data_root=data, out_root=out,
                     config={"dry_run": True, "local_plddt": False})
    result = pc.run_fn(ctx, GENOME)
    assert result.ok is True
    assert result.outputs == {}
    assert result.metrics["written"] is False
    assert not out.exists()

    missing = pc.status_fn(tmp_path / "empty" / "data")
    assert missing.available is False
    assert missing.reasons


def test_empty_genome_is_rejected(tmp_path):
    data, _results, _out = _dataset(tmp_path)
    with pytest.raises(ValueError, match="genoma inválido"):
        pc.build(data, tmp_path / "out", "../escape", project_root=tmp_path)


# ---------------------------------------------------------------------------
# Funciones puras
# ---------------------------------------------------------------------------
def test_rank_and_number_normalization():
    assert pc.normalize_rank(" 1.0 ") == "1"
    assert pc.normalize_rank("2") == "2"
    assert pc.normalize_rank("no") == "no"
    assert pc.normalize_rank("inf") == "inf"
    assert pc.normalize_rank(" nan ") == ""
    assert pc.parse_residues("A_1 A_2,B_3") == [("A", 1), ("A", 2), ("B", 3)]
    assert pc.parse_residues("basura A_x") == []


def test_local_plddt_scales_and_missing_values():
    assert pc.classify_local([]) == pc.NA
    assert pc.classify_local([0.90, 0.60]) == "medium"
    assert pc.classify_local([85.0, 90.0]) == "high"
    assert pc.classify_local([65.0, 68.0]) == "low"

    local = pc.local_plddt("A_1 A_2", {("A", 1): 0.9, ("A", 2): 0.6})
    # El valor se conserva en su escala original (como 108); la clase sí
    # normaliza 0-1 para decidir high/medium/low.
    assert local["local_plddt_mean"] == "0.75"
    assert local["local_class"] == "medium"
    assert local["local_n_found"] == 2

    missing = pc.local_plddt("A_1", {("B", 1): 90.0})
    assert missing["local_plddt_mean"] == pc.NA
    assert missing["local_plddt_min"] == pc.NA
    assert missing["local_plddt_max"] == pc.NA
    assert missing["local_class"] == pc.NA
    assert missing["local_n_found"] == 0


def test_parse_ca_bfactors_ignores_bad_lines():
    text = (
        "ATOM  " + " " * 53 + "\n"  # línea corta: se ignora
        f"ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00\n"
        f"ATOM      2  N   ALA A   2       0.000   0.000   0.000  1.00 55.00\n"
    )
    bf = pc.parse_ca_bfactors(text)
    assert bf[("A", 1)] == 85.0
    assert bf[("A", 2)] == 55.0


def test_parse_pocket_row_rejects_non_finite_numbers():
    base = {
        "structure": "P1", "p2rank_rank": "1", "p2rank_score": "25.0",
        "probability": "0.9", "residues": "A_1",
    }
    genes = {"P1": [{"genome": "g", "gene_id": "NP_1"}]}
    row, reason = pc.parse_pocket_row(base, tier="t", genome="g",
                                      genes=genes)
    assert reason == "" and row is not None
    assert row["protein_id"] == "NP_1"

    for bad in ("nan", "inf", "-inf", ""):
        raw = dict(base, p2rank_score=bad)
        row, reason = pc.parse_pocket_row(raw, tier="t", genome="g",
                                          genes=genes)
        assert row is None
        assert reason == "score_no_numerico"
    raw = dict(base, p2rank_rank="inf")
    row, reason = pc.parse_pocket_row(raw, tier="t", genome="g", genes=genes)
    assert row is None and reason == "rank_no_numerico"
    raw = dict(base, probability="nan")
    row, _reason = pc.parse_pocket_row(raw, tier="t", genome="g",
                                       genes=genes)
    assert row is not None and row["probability"] == pc.NA


def test_resolve_gene_is_strict():
    index = {
        "P1": [{"genome": "g", "gene_id": "NP_1"}],
        "P2": [{"genome": "other", "gene_id": "NP_2"}],
        "P3": [{"genome": "g", "gene_id": "NP_A"},
               {"genome": "g", "gene_id": "NP_B"}],
        "P4": [{"genome": "g", "gene_id": ""}],
        "P5": [{"genome": "g", "gene_id": "NP_5"},
               {"genome": "g", "gene_id": "NP_5"}],
    }
    assert pc.resolve_gene(index, "P1", "g") == ("NP_1",
                                                 "accession_gene_exact")
    assert pc.resolve_gene(index, "P2", "g")[1] == "genoma_no_coincide"
    assert pc.resolve_gene(index, "P3", "g")[1] == "protein_id_ambiguo"
    assert pc.resolve_gene(index, "P4", "g")[1] == "sin_protein_id"
    assert pc.resolve_gene(index, "P5", "g") == ("NP_5",
                                                 "accession_gene_exact")
    assert pc.resolve_gene(index, "PX", "g")[1] == "accession_ausente_en_genes"
