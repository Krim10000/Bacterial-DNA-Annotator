"""Caché de TSV/JSON de la GUI (Fase 4, rendimiento del navegador)."""
from __future__ import annotations

import time
from pathlib import Path

import pytest

import data_cache


@pytest.fixture(autouse=True)
def _clean():
    data_cache.clear()
    yield
    data_cache.clear()


def _write(path: Path, text: str, mtime: int | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    if mtime is not None:
        import os

        os.utime(path, (mtime, mtime))


def test_read_tsv_caches_by_mtime(tmp_path, monkeypatch):
    path = tmp_path / "x.tsv"
    _write(path, "a\tb\n1\t2\n")
    calls = {"n": 0}
    real = data_cache.pd.read_csv

    def counting(*args, **kwargs):
        calls["n"] += 1
        return real(*args, **kwargs)

    monkeypatch.setattr(data_cache.pd, "read_csv", counting)
    first = data_cache.read_tsv(path)
    second = data_cache.read_tsv(path)
    assert first.equals(second)
    assert calls["n"] == 1  # segunda lectura: caché
    assert data_cache.stats()["hits"] == 1
    time.sleep(0.01)
    _write(path, "a\tb\n1\t3\n")
    third = data_cache.read_tsv(path)
    assert calls["n"] == 2
    assert third["b"].iloc[0] == "3"


def test_read_tsv_distinguishes_kwargs(tmp_path):
    path = tmp_path / "x.tsv"
    _write(path, "a\tb\n1\t2\n")
    full = data_cache.read_tsv(path)
    only = data_cache.read_tsv(path, usecols=["a"])
    assert list(full.columns) == ["a", "b"]
    assert list(only.columns) == ["a"]


def test_missing_or_broken_file_is_empty_and_cached(tmp_path, monkeypatch):
    missing = tmp_path / "no.tsv"
    assert data_cache.read_tsv(missing).empty
    calls = {"n": 0}
    real = data_cache.pd.read_csv

    def counting(*args, **kwargs):
        calls["n"] += 1
        return real(*args, **kwargs)

    monkeypatch.setattr(data_cache.pd, "read_csv", counting)
    data_cache.read_tsv(missing)
    data_cache.read_tsv(missing)
    assert calls["n"] == 0  # ausente no llega a pandas


def test_memo_invalidates_and_copies(tmp_path):
    path = tmp_path / "x.tsv"
    _write(path, "a\n1\n")
    calls = {"n": 0}

    def load():
        calls["n"] += 1
        return data_cache.read_tsv(path)

    first = data_cache.memo(path, "derived", load)
    second = data_cache.memo(path, "derived", load)
    assert calls["n"] == 1
    first.loc[0, "a"] = "mutado"
    assert second.loc[0, "a"] == "1"  # copia: no comparte con la caché
    time.sleep(0.01)
    _write(path, "a\n2\n")
    third = data_cache.memo(path, "derived", load)
    assert calls["n"] == 2 and third.loc[0, "a"] == "2"


def test_read_json_and_clear(tmp_path):
    path = tmp_path / "x.json"
    path.write_text('{"a": 1}', encoding="utf-8")
    assert data_cache.read_json(path) == {"a": 1}
    assert data_cache.stats()["hits"] == 0
    data_cache.read_json(path)
    assert data_cache.stats()["hits"] == 1
    data_cache.clear()
    assert data_cache.stats()["hits"] == 0
