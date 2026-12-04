"""Consistencia de versión del proyecto y del CHANGELOG.

La versión vive en cuatro sitios (``VERSION``, ``pyproject.toml``,
``webapp/__init__.py`` y ``CITATION.cff``) y el CHANGELOG debe tener una
entrada para ella. Este test evita que vuelvan a desincronizarse.
"""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _version_file() -> str:
    return (ROOT / "VERSION").read_text(encoding="utf-8").strip()


def test_version_consistente_entre_archivos():
    version = _version_file()
    assert re.fullmatch(r"\d+\.\d+\.\d+", version), version

    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    match = re.search(r'^version\s*=\s*"([^"]+)"', pyproject, re.MULTILINE)
    assert match is not None
    assert match.group(1) == version

    from webapp import __version__ as app_version

    assert app_version == version

    citation = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    match = re.search(r"^version:\s*([0-9.]+)$", citation, re.MULTILINE)
    assert match is not None
    assert match.group(1) == version


def test_changelog_tiene_la_version_actual():
    version = _version_file()
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    assert f"## [{version}]" in changelog, (
        f"CHANGELOG.md no tiene entrada para {version}")
