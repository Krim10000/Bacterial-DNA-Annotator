"""Pruebas del inventario de datos trackeados (política Git/licencias)."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from tools import audit_data_tracking as adt


@pytest.fixture()
def repo(tmp_path: Path) -> Path:
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    subprocess.run(["git", "-C", str(tmp_path), "config", "user.name", "Test"],
                   check=True)
    subprocess.run(["git", "-C", str(tmp_path), "config", "user.email",
                    "test@example.com"], check=True)
    return tmp_path


def _write(path: Path, content: str = "x") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content, encoding="utf-8")


def test_clasificacion_por_politica():
    assert adt.classify("data/README.md") == "redistribuible"
    assert adt.classify("data/annotations/demo.gff") == "redistribuible"
    assert adt.classify("data/doric/DoriC14.csv") == "licencia"
    assert adt.classify("data/kegg/pathway_reactions.tsv") == "licencia"
    assert adt.classify("data/db/uniprot_sprot.fasta") == "publico_descargable"
    assert adt.classify("data/annotations/GCF_1.faa.gz") == "publico_descargable"
    assert adt.classify("data/metabolism/tsv/rhea2ec.tsv") == "generado"
    assert adt.classify("data/regulation/x/genes.tsv") == "desconocido"


def test_inventario_de_data_en_git(repo: Path):
    _write(repo / "data" / "README.md")
    _write(repo / "data" / "doric" / "x.csv")
    _write(repo / "data" / "metabolism" / "x.tsv")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-qm", "datos"],
                   check=True)

    entries, summaries, _large = adt.scan(repo)
    categories = {entry.path: entry.category for entry in entries}
    assert categories == {
        "data/README.md": "redistribuible",
        "data/doric/x.csv": "licencia",
        "data/metabolism/x.tsv": "generado",
    }
    total = {summary.category: summary.n_files for summary in summaries}
    assert total["licencia"] == 1
    assert total["generado"] == 1


def test_informe_menciona_licencias_y_comando(repo: Path):
    _write(repo / "data" / "doric" / "x.csv")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    report = adt.render_report(repo)
    assert "Auditoría de datos trackeados" in report
    assert "webapp/licenses.py" in report
    assert "check_repo_hygiene" in report
    destination = repo / "docs" / "DATA_TRACKING_AUDIT.md"
    destination.parent.mkdir()
    destination.write_text(report, encoding="utf-8")
    assert destination.is_file()


def test_json_serializable(repo: Path, capsys: pytest.CaptureFixture[str]):
    _write(repo / "data" / "README.md")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    assert adt.main(["--project", str(repo), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["entries"][0]["path"] == "data/README.md"
    assert payload["summary"]
