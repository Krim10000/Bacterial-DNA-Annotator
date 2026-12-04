"""Pruebas sintéticas de ``modules.structure_fetch``.

No usan red: el fixture autouse prohíbe ``urlopen`` y las descargas se prueban
con un ``fetcher`` inyectado o con ``dry_run``. Todo vive en ``tmp_path``.
"""
from __future__ import annotations

import csv
import io
import json
import urllib.error
import urllib.request
from pathlib import Path

import pytest

from modules.base import RunContext
from modules.structure_fetch import module as fetch_module

PDB_BYTES = (
    b"HEADER    TEST PROTEIN\n"
    b"TITLE     ALPHAFOLD MONOMER V2.0 PREDICTION\n"
    b"ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 85.00"
    b"           C\n"
    b"END\n"
)

CATALOG_COLUMNS = [
    "genome", "protein_id", "accession", "source", "path", "format",
    "has_pdb", "plddt", "residues", "status", "fingerprint",
]


@pytest.fixture(autouse=True)
def _forbid_network(monkeypatch):
    def boom(*_args, **_kwargs):
        raise AssertionError("esta prueba no debe abrir red")
    monkeypatch.setattr(urllib.request, "urlopen", boom)


def _write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _case(tmp_path: Path) -> tuple[Path, Path]:
    """Proyecto sintético con genes.tsv, tf_candidates.tsv y un mapeo."""
    data = tmp_path / "project" / "data"
    out = tmp_path / "project" / "out"
    _write_tsv(
        data / "regulation" / "g1" / "genes.tsv",
        ["genome", "protein_id", "gene_id", "acc"],
        [
            {"genome": "g1", "protein_id": "P1", "gene_id": "gene_1",
             "acc": "A1"},
            {"genome": "g1", "protein_id": "P2", "gene_id": "gene_2",
             "acc": "A2"},
            {"genome": "g1", "protein_id": "P3", "gene_id": "gene_3",
             "acc": "A3"},
        ],
    )
    _write_tsv(
        data / "tf_candidates" / "g1" / "tf_candidates.tsv",
        ["genome", "protein_id", "tf_candidate"],
        [
            {"genome": "g1", "protein_id": "P2", "tf_candidate": "yes"},
            {"genome": "g1", "protein_id": "P3", "tf_candidate": "yes"},
            {"genome": "g1", "protein_id": "P4", "tf_candidate": "no"},
        ],
    )
    _write_tsv(
        data / "structures" / "g1_tf_candidate_structures.tsv",
        ["genome", "protein_id", "accession", "structure", "status", "source"],
        [{"genome": "g1", "protein_id": "P5", "accession": "A4",
          "structure": str(data / "structures" / "afdb" / "g1" / "A4.pdb"),
          "status": "pending", "source": "AlphaFoldDB"}],
    )
    return data, out


def _catalog_row(acc: str, path: Path, *, has_pdb: str = "true",
                 status: str = "ok") -> dict:
    return {
        "genome": "g1", "protein_id": acc, "accession": acc,
        "source": "afdb", "path": str(path), "format": "pdb",
        "has_pdb": has_pdb, "plddt": "0.850", "residues": "1",
        "status": status, "fingerprint": "abc",
    }


def _write_catalog(out: Path, rows: list[dict]) -> Path:
    path = out / "structure_catalog" / "structures.tsv"
    _write_tsv(path, CATALOG_COLUMNS, rows)
    return path


def _summary(out: Path, genome: str = "g1") -> dict:
    path = out / "structure_fetch" / genome / "fetch_summary.json"
    assert path.is_file()
    return json.loads(path.read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# Contrato y entradas
# ---------------------------------------------------------------------------


def test_module_contract():
    mod = fetch_module.MODULE
    assert mod.id == "structure_fetch"
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.run_fn is not None
    assert mod.status_fn is not None
    assert mod.selftest_fn is not None
    assert mod.estimate_fn is not None
    assert mod.docs == "modules/structure_fetch/README.md"
    assert mod.input_kind == "genome"
    assert mod.needs_active_species is True
    assert mod.needs_catalog is False
    assert "structures" in mod.produces
    assert fetch_module.AFDB_URL_TEMPLATE == (
        "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v6.pdb")
    assert "URL v6" in mod.selftest()


def test_load_accessions_joins_genes_and_tf_candidates(tmp_path: Path):
    data, _out = _case(tmp_path)
    assert fetch_module.load_accessions(data, "g1") == [
        "A1", "A2", "A3", "A4"]
    # Sin genes, tf_candidates se une por protein_id y conserva el mapeo.
    assert fetch_module.load_accessions(
        data, "g1", include_genes=False) == ["A2", "A3", "A4"]
    with pytest.raises(ValueError):
        fetch_module.load_accessions(data, "../fuera")


def test_safe_accession_and_genome():
    assert fetch_module.safe_genome("ecoli_k12") == "ecoli_k12"
    assert fetch_module.safe_accession("P00579") == "P00579"
    with pytest.raises(ValueError):
        fetch_module.safe_genome("../fuera")
    with pytest.raises(ValueError):
        fetch_module.safe_accession("../fuera")


# ---------------------------------------------------------------------------
# Dry-run, caché y no-sobrescritura
# ---------------------------------------------------------------------------


def test_dry_run_plans_without_network(tmp_path: Path):
    data, out = _case(tmp_path)

    def boom(*_args, **_kwargs):
        raise AssertionError("dry-run no debe descargar")

    summary = fetch_module.fetch_accessions(
        "g1", ["A1", "A2"], data, out, dry_run=True, fetcher=boom,
        retry_delay=0,
    )
    assert summary["requested"] == 2
    assert summary["planned"] == 2
    assert summary["downloaded"] == 0
    assert summary["network_attempts"] == 0
    assert summary["dry_run"] is True
    assert [item["status"] for item in summary["items"]] == [
        "planned", "planned"]
    assert not (data / "structures" / "afdb" / "g1").exists()
    stored = _summary(out)
    assert stored["schema"] == "structure_fetch/1"
    assert stored["planned"] == 2
    assert stored["items"][0]["url"].endswith(
        "AF-A1-F1-model_v6.pdb")


def test_download_writes_once_and_second_run_is_cache(tmp_path: Path):
    data, out = _case(tmp_path)
    calls: list[tuple[str, int]] = []

    def fake(url: str, timeout: int) -> bytes:
        calls.append((url, timeout))
        return PDB_BYTES

    first = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, timeout=7, retries=2, retry_delay=0,
        fetcher=fake,
    )
    target = data / "structures" / "afdb" / "g1" / "A1.pdb"
    assert first["downloaded"] == 1
    assert first["failed"] == 0
    assert target.read_bytes() == PDB_BYTES
    assert calls == [(fetch_module.AFDB_URL_TEMPLATE.format(acc="A1"), 7)]
    item = first["items"][0]
    assert item["status"] == "downloaded"
    assert item["attempts"] == 1
    assert item["bytes"] == len(PDB_BYTES)
    assert item["sha256"]

    calls.clear()
    second = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, retries=2, retry_delay=0, fetcher=fake)
    assert second["cached"] == 1
    assert second["downloaded"] == 0
    assert second["network_attempts"] == 0
    assert calls == []
    assert target.read_bytes() == PDB_BYTES


def test_existing_target_is_never_overwritten(tmp_path: Path):
    data, out = _case(tmp_path)
    target = data / "structures" / "afdb" / "g1" / "A1.pdb"
    target.parent.mkdir(parents=True)
    target.write_bytes(b"ORIGINAL")

    def boom(*_args, **_kwargs):
        raise AssertionError("no debe descargar si el destino existe")

    summary = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, fetcher=boom)
    assert summary["cached"] == 1
    assert summary["items"][0]["status"] == "cached"
    assert target.read_bytes() == b"ORIGINAL"


def test_catalog_cache_hit_skips_download(tmp_path: Path):
    data, out = _case(tmp_path)
    cached = data / "structures" / "catalog_only" / "A1.pdb"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(PDB_BYTES)
    _write_catalog(out, [_catalog_row("A1", cached)])

    def boom(*_args, **_kwargs):
        raise AssertionError("el catálogo ya tiene la estructura")

    summary = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, fetcher=boom)
    item = summary["items"][0]
    assert summary["cached"] == 1
    assert item["status"] == "catalog_cached"
    assert Path(item["path"]) == cached
    assert summary["network_attempts"] == 0


def test_alternate_cache_hit_skips_download(tmp_path: Path):
    data, out = _case(tmp_path)
    cached = data / "sigma" / "structures" / "sigma_afdb" / "A2.pdb"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(PDB_BYTES)

    def boom(*_args, **_kwargs):
        raise AssertionError("la caché secundaria ya tiene la estructura")

    summary = fetch_module.fetch_accessions(
        "g1", ["A2"], data, out, fetcher=boom)
    item = summary["items"][0]
    assert summary["cached"] == 1
    assert item["status"] == "cache_hit"
    assert item["cache_source"] == "sigma_afdb"
    assert not (data / "structures" / "afdb" / "g1" / "A2.pdb").exists()


# ---------------------------------------------------------------------------
# Fallos, reintentos y validación
# ---------------------------------------------------------------------------


def test_retry_then_success(tmp_path: Path):
    data, out = _case(tmp_path)
    calls = {"n": 0}

    def fake(url: str, timeout: int) -> bytes:
        calls["n"] += 1
        if calls["n"] == 1:
            raise urllib.error.HTTPError(
                url, 503, "temporal", {}, io.BytesIO(b""))
        return PDB_BYTES

    summary = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, retries=3, retry_delay=0, fetcher=fake)
    item = summary["items"][0]
    assert summary["downloaded"] == 1
    assert item["attempts"] == 2
    assert calls["n"] == 2
    assert (data / "structures" / "afdb" / "g1" / "A1.pdb").is_file()


def test_404_is_permanent_and_not_retried(tmp_path: Path):
    data, out = _case(tmp_path)
    calls = {"n": 0}

    def fake(url: str, timeout: int) -> bytes:
        calls["n"] += 1
        raise urllib.error.HTTPError(url, 404, "not found", {},
                                     io.BytesIO(b""))

    summary = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, retries=4, retry_delay=0, fetcher=fake)
    item = summary["items"][0]
    assert summary["failed"] == 1
    assert item["status"] == "failed"
    assert item["attempts"] == 1
    assert calls["n"] == 1
    assert "HTTP 404" in item["error"]
    assert not (data / "structures" / "afdb" / "g1" / "A1.pdb").exists()


def test_invalid_response_is_not_published(tmp_path: Path):
    data, out = _case(tmp_path)

    def fake(_url: str, _timeout: int) -> bytes:
        return b"<html>error de la base</html>"

    summary = fetch_module.fetch_accessions(
        "g1", ["A1"], data, out, retries=1, retry_delay=0, fetcher=fake)
    item = summary["items"][0]
    assert summary["failed"] == 1
    assert item["status"] == "failed"
    assert "PDB" in item["error"]
    assert not (data / "structures" / "afdb" / "g1" / "A1.pdb").exists()


def test_curl_backend_uses_subprocess_without_network(tmp_path: Path,
                                                       monkeypatch):
    data, _out = _case(tmp_path)
    dest = data / "structures" / "afdb" / "g1" / "A1.pdb"
    calls: list[list[str]] = []

    class Proc:
        returncode = 0
        stdout = PDB_BYTES
        stderr = b""

    def fake_run(command, **_kwargs):
        calls.append(list(command))
        return Proc()

    monkeypatch.setattr(fetch_module.subprocess, "run", fake_run)
    result = fetch_module.download_accession(
        "A1", dest, backend="curl", retries=1, retry_delay=0)
    assert result["status"] == "downloaded"
    assert dest.read_bytes() == PDB_BYTES
    assert calls and "curl" in calls[0]
    assert "--max-time" in calls[0]
    assert fetch_module.AFDB_URL_TEMPLATE.format(acc="A1") in calls[0]


def test_limit_defers_new_downloads_but_not_cache_hits(tmp_path: Path):
    data, out = _case(tmp_path)
    cached = data / "sigma" / "structures" / "sigma_afdb" / "A1.pdb"
    cached.parent.mkdir(parents=True)
    cached.write_bytes(PDB_BYTES)
    calls = {"n": 0}

    def fake(_url: str, _timeout: int) -> bytes:
        calls["n"] += 1
        return PDB_BYTES

    summary = fetch_module.fetch_accessions(
        "g1", ["A1", "A2", "A3"], data, out, limit=1, retry_delay=0,
        fetcher=fake,
    )
    statuses = [item["status"] for item in summary["items"]]
    assert statuses[0] == "cache_hit"
    assert statuses.count("downloaded") == 1
    assert statuses.count("deferred") == 1
    assert calls["n"] == 1
    assert summary["deferred"] == 1


# ---------------------------------------------------------------------------
# Orquestación del módulo
# ---------------------------------------------------------------------------


def test_module_run_dry_run_and_status(tmp_path: Path):
    data, out = _case(tmp_path)
    mod = fetch_module.MODULE
    ctx = RunContext(
        data_root=data, out_root=out,
        config=mod.config({
            "dry_run": True, "timeout": 5, "retries": 1, "retry_delay": 0,
        }),
    )
    result = mod.run(ctx, "g1")
    assert result.ok, result.error
    assert result.metrics["requested"] == 4
    assert result.metrics["planned"] == 4
    assert result.metrics["downloaded"] == 0
    assert result.outputs["summary"].is_file()
    assert _summary(out)["dry_run"] is True

    assert mod.status(data).available is True
    assert mod.status(tmp_path / "missing").available is False
    bad = mod.run(ctx, "../fuera")
    assert bad.ok is False
    assert "inválido" in (bad.error or "")


def test_module_run_reports_failure(tmp_path: Path):
    data, out = _case(tmp_path)
    mod = fetch_module.MODULE
    ctx = RunContext(
        data_root=data, out_root=out,
        config=mod.config({
            "timeout": 5, "retries": 1, "retry_delay": 0,
        }),
    )

    def fake(_url: str, _timeout: int) -> bytes:
        raise urllib.error.HTTPError(
            "https://afdb.test", 404, "not found", {}, io.BytesIO(b""))

    # El módulo no acepta un fetcher: se sustituye la capa HTTP real.
    original = fetch_module._fetch_bytes
    fetch_module._fetch_bytes = lambda url, timeout, backend, fetcher: fake(
        url, timeout)
    try:
        result = mod.run(ctx, "g1")
    finally:
        fetch_module._fetch_bytes = original
    assert result.ok is False
    assert "fallaron" in (result.error or "")
    assert result.outputs["summary"].is_file()
    assert _summary(out)["failed"] == 4


def test_cli_dry_run_json(tmp_path: Path, capsys):
    data, out = _case(tmp_path)
    rc = fetch_module.main([
        "--genome", "g1",
        "--data-root", str(data),
        "--out-root", str(out),
        "--dry-run", "--json",
    ])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["genome"] == "g1"
    assert payload["requested"] == 4
    assert payload["planned"] == 4
    assert payload["dry_run"] is True
    assert _summary(out)["planned"] == 4


def test_missing_accessions_and_find_cached(tmp_path: Path):
    data, out = _case(tmp_path)
    target = data / "structures" / "afdb" / "g1" / "A1.pdb"
    target.parent.mkdir(parents=True)
    target.write_bytes(PDB_BYTES)
    assert fetch_module.find_cached("A1", "g1", data) == {
        "path": str(target), "source": "target"}
    assert fetch_module.missing_accessions(
        data, "g1", accessions=["A1", "A2"]) == ["A2"]
    assert fetch_module.find_cached("NO_EXISTE", "g1", data) is None
    assert not (out / "structure_fetch").exists()
