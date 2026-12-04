"""Pruebas del guard de higiene de Git (datos y archivos >100 MB)."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from tools import check_repo_hygiene as guard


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


def _commit(repo: Path, message: str = "test") -> None:
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo), "commit", "-qm", message],
                   check=True)


def test_falla_con_data_trackeada(repo: Path):
    _write(repo / "data" / "metabolism" / "x.tsv")
    _write(repo / "data" / "README.md")
    _commit(repo)
    kinds = {violation.kind for violation in guard.check(repo)}
    assert "data_tracked" in kinds
    assert guard.main(["--project", str(repo)]) == 1


def test_permite_solo_readme_de_data(repo: Path):
    _write(repo / "data" / "README.md")
    _commit(repo)
    assert guard.check(repo) == []
    assert guard.main(["--project", str(repo)]) == 0


def test_falla_con_archivo_demasiado_grande(repo: Path):
    target = repo / "assets" / "grande.bin"
    target.parent.mkdir(parents=True)
    target.write_bytes(b"x" * (2 * 1024 * 1024))
    _commit(repo)
    violations = guard.check(repo, max_mb=1)
    assert any(v.kind == "too_large" for v in violations)
    assert all(v.kind != "too_large" for v in guard.check(repo, max_mb=10))


def test_falla_con_ignorado_trackeado(repo: Path):
    _write(repo / ".gitignore", "*.bin\n")
    _write(repo / "restos.bin", "x")
    subprocess.run(["git", "-C", str(repo), "add", "-f", "restos.bin"],
                   check=True)
    _commit(repo)
    kinds = {violation.kind for violation in guard.check(repo)}
    assert "ignored_tracked" in kinds
    # Tras destrackearlo, el guard queda limpio.
    subprocess.run(["git", "-C", str(repo), "rm", "--cached", "-q",
                    "restos.bin"], check=True)
    assert guard.check(repo) == []


def test_staged_solo_mira_lo_preparado(repo: Path):
    _write(repo / "data" / "metabolism" / "x.tsv")
    subprocess.run(["git", "-C", str(repo), "add", "-A"], check=True)
    violations = guard.check(repo, staged=True)
    assert any(v.kind == "data_tracked" for v in violations)


def test_json_y_limpieza(repo: Path, capsys: pytest.CaptureFixture[str]):
    _write(repo / "data" / "README.md")
    _commit(repo)
    assert guard.main(["--project", str(repo), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["ok"] is True
    assert payload["violations"] == []


def test_fuera_de_git_no_revienta(tmp_path: Path):
    assert guard.main(["--project", str(tmp_path)]) == 2
