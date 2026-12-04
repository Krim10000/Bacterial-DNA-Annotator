"""Pruebas sintéticas del agregado y la validación P2Rank de baja CPU.

No tocan ``data/``: construyen una ``p2rank_lowcpu`` mínima en ``tmp_path`` y
comprueban que (a) las estructuras sin cavidad cuentan como ``without_pocket``
y (b) el validador detecta corrupción, huecos y filas fantasma en el TSV.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(
        name, ROOT / "scripts" / "sigma" / filename)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


AGG = _load("aggregate_lowcpu", "115_aggregate_lowcpu.py")
VAL = _load("validate_lowcpu", "122_validate_lowcpu_pockets.py")

HEADER = ("name     ,  rank,   score, probability, sas_points, surf_atoms,"
          "   center_x,   center_y,   center_z, residue_ids, surf_atom_ids\n")


def _pocket(idx: int, residues: int = 3) -> str:
    res = " ".join(f"A_{100 + i}" for i in range(residues))
    atoms = " ".join(str(10 * idx + i) for i in range(4))
    return (f" pocket{idx}  ,     {idx},   {20 - idx:5.2f},       0.{9 - idx},"
            f"         80,          4,    -1.0000,    -2.0000,    -3.0000,"
            f" {res}, {atoms}\n")


def _make_root(tmp: Path, n_pockets: dict[str, int]) -> Path:
    root = tmp / "p2rank_lowcpu"
    root.mkdir()
    with (root / "queue.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "pdb", "origin", "out"],
                           delimiter="\t")
        w.writeheader()
        for acc in n_pockets:
            w.writerow({"accession": acc, "pdb": f"/data/{acc}.pdb",
                        "origin": "AFDB", "out": str(root / acc)})
    for acc, n in n_pockets.items():
        d = root / acc
        d.mkdir()
        text = HEADER + "".join(_pocket(i) for i in range(1, n + 1))
        (d / f"{acc}.pdb_predictions.csv").write_text(text, encoding="utf-8")
    return root


def _write_aggregate(root: Path, res: dict) -> None:
    with (root / "p2rank_lowcpu_pockets.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=VAL.TSV_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(res["rows"])
    (root / "p2rank_lowcpu_summary.json").write_text(
        json.dumps(res["summary"], indent=1), encoding="utf-8")


@pytest.fixture()
def root(tmp_path: Path) -> Path:
    r = _make_root(tmp_path, {"P1": 3, "P2": 0})
    _write_aggregate(r, AGG.aggregate(r))
    return r


def test_aggregate_cuenta_sin_cavidad(root: Path):
    res = AGG.aggregate(root)
    assert res["summary"]["with_pocket"] == 1
    assert res["summary"]["without_pocket"] == 1
    assert res["summary"]["pocket_rows"] == 3
    assert res["with_pocket"] == ["P1"]
    assert res["without_pocket"] == ["P2"]


def test_validacion_ok(root: Path):
    rep = VAL.validate(root)
    assert rep["ok"], rep["errors"]
    assert rep["structures"]["with_pocket"] == 1
    assert rep["structures"]["without_pocket"] == 1
    assert rep["aggregate"]["matches_files"] is True


def test_validacion_detecta_rank_roto(root: Path):
    p = root / "P1" / "P1.pdb_predictions.csv"
    p.write_text(p.read_text().replace(",     3,", ",     7,"), encoding="utf-8")
    _write_aggregate(root, AGG.aggregate(root))
    rep = VAL.validate(root)
    assert not rep["ok"]
    assert any("rank" in e for e in rep["errors"])


def test_validacion_detecta_estructura_sin_directorio(root: Path):
    import shutil
    shutil.rmtree(root / "P2")
    rep = VAL.validate(root)
    assert not rep["ok"]
    assert any("sin directorio" in e for e in rep["errors"])


def test_validacion_detecta_fila_fantasma(root: Path):
    with (root / "p2rank_lowcpu_pockets.tsv").open("a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=VAL.TSV_COLS, delimiter="\t")
        w.writerow({"accession": "GHOST", "origin": "AFDB", "pdb": "/data/GHOST.pdb",
                    "pocket_id": "pocket1", "pocket_rank": "1", "score": "1.00",
                    "probability": "0.100", "sas_points": "80", "surf_atoms": "4",
                    "residues": "A_1 A_2 A_3"})
    rep = VAL.validate(root)
    assert not rep["ok"]
    assert any("no están en los CSV" in e for e in rep["errors"])


def test_validacion_detecta_surf_atoms_incoherente(root: Path):
    p = root / "P1" / "P1.pdb_predictions.csv"
    text = p.read_text().replace("         80,          4,", "         80,          9,")
    p.write_text(text, encoding="utf-8")
    _write_aggregate(root, AGG.aggregate(root))
    rep = VAL.validate(root)
    assert not rep["ok"]
    assert any("surf_atom_ids" in e for e in rep["errors"])
