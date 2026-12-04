"""Pruebas del orquestador de bloques Kaggler (``146_kaggler_block.py``).

Sólo se prueban las funciones puras: FASTA desde el proteoma deducido, unión
de pockets, extensión del cruce catalítico y fusión de predicciones. Nada de
esto lanza P2Rank, LMetalSite ni la cadena v3.
"""
from __future__ import annotations

import csv
import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "kaggler_block", ROOT / "scripts" / "sigma" / "146_kaggler_block.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules[SPEC.name] = MOD
SPEC.loader.exec_module(MOD)


def _proteome(tmp: Path, genome: str, records: dict[str, str]) -> Path:
    d = tmp / "annotations_ab_initio" / genome
    d.mkdir(parents=True)
    (d / "proteins.faa").write_text(
        "".join(f">{pid}\n{seq}\n" for pid, seq in records.items()), encoding="utf-8")
    return d / "proteins.faa"


def test_build_fasta_quita_parada(tmp_path: Path):
    _proteome(tmp_path, "g1", {"p1": "MKV*", "p2": "AAA*"})
    rows = [{"accession": "A1", "genome": "g1", "protein_id": "p1"},
            {"accession": "A2", "genome": "g1", "protein_id": "p2"}]
    out = tmp_path / "x.fa"
    n, missing = MOD.build_fasta(rows, tmp_path, out)
    assert n == 2 and missing == []
    text = out.read_text()
    assert ">A1\nMKV\n" in text and "*" not in text


def test_build_fasta_reporta_sin_secuencia(tmp_path: Path):
    _proteome(tmp_path, "g1", {"p1": "MKV"})
    rows = [{"accession": "A1", "genome": "g1", "protein_id": "p1"},
            {"accession": "A2", "genome": "g1", "protein_id": "no_existe"},
            {"accession": "A3", "genome": "gX", "protein_id": "p1"}]
    n, missing = MOD.build_fasta(rows, tmp_path, tmp_path / "y.fa")
    assert n == 1
    assert missing == ["A2", "A3"]


def test_union_pockets_junta_los_tres_tiers(tmp_path: Path):
    for tier, n in (("a", 2), ("b", 1), ("c", 3)):
        d = tmp_path / f"p2rank_tier_{tier}"
        d.mkdir()
        with (d / "pockets.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["accession", "tier", "pocket_rank",
                                               "score", "residue_ids"], delimiter="\t")
            w.writeheader()
            for i in range(n):
                w.writerow({"accession": f"{tier}{i}", "tier": tier.upper(),
                            "pocket_rank": i + 1, "score": 1.0, "residue_ids": "A_1"})
    total = MOD.union_pockets(tmp_path, tmp_path / "u.tsv")
    assert total == 6
    rows = list(csv.DictReader(open(tmp_path / "u.tsv"), delimiter="\t"))
    assert {r["tier"] for r in rows} == {"A", "B", "C"}


def test_extend_cross_no_duplica(tmp_path: Path):
    base = tmp_path / "cross.tsv"
    with base.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "tier", "pocket_rank",
                                           "score", "residues"], delimiter="\t")
        w.writeheader()
        w.writerow({"accession": "old", "tier": "A", "pocket_rank": 1,
                    "score": 5, "residues": "A_1 A_2"})
    d = tmp_path / "p2rank_tier_a"
    d.mkdir()
    with (d / "pockets.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "tier", "pocket_rank",
                                           "score", "residue_ids"], delimiter="\t")
        w.writeheader()
        w.writerow({"accession": "old", "tier": "A", "pocket_rank": 1,
                    "score": 5, "residue_ids": "A_1 A_2"})   # ya estaba
        w.writerow({"accession": "new", "tier": "A", "pocket_rank": 2,
                    "score": 7, "residue_ids": "A_9"})
        w.writerow({"accession": "sinres", "tier": "A", "pocket_rank": 1,
                    "score": 1, "residue_ids": ""})          # sin residuos
    total = MOD.extend_cross(base, tmp_path, tmp_path / "ext.tsv")
    rows = list(csv.DictReader(open(tmp_path / "ext.tsv"), delimiter="\t"))
    assert total == 2
    assert {r["accession"] for r in rows} == {"old", "new"}
    assert [r["residues"] for r in rows if r["accession"] == "new"] == ["A_9"]


def test_merge_predictions_sin_duplicar(tmp_path: Path):
    cols = ["ID", "Sequence", "ZN_prob", "ZN_pred"]
    master = tmp_path / "master.csv"
    with master.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerow({"ID": "A1", "Sequence": "MKV", "ZN_prob": "0", "ZN_pred": ""})
    new = tmp_path / "new.csv"
    with new.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerow({"ID": "A1", "Sequence": "MKV", "ZN_prob": "0", "ZN_pred": ""})
        w.writerow({"ID": "A2", "Sequence": "AAA", "ZN_prob": "1", "ZN_pred": "1"})
    assert MOD.merge_predictions(master, new) == 1
    rows = list(csv.DictReader(open(master)))
    assert [r["ID"] for r in rows] == ["A1", "A2"]
    # reejecutar no añade nada (idempotente)
    assert MOD.merge_predictions(master, new) == 0


def test_p2rank_missing_detecta_huecos(tmp_path: Path):
    d = tmp_path / "p2rank" / "A1"
    d.mkdir(parents=True)
    (d / "A1.pdb_predictions.csv").write_text("name,rank\n", encoding="utf-8")
    assert MOD.p2rank_missing(tmp_path, ["A1", "A2"]) == ["A2"]


def test_metal_max_prioriza_lo_mas_nuevo(tmp_path: Path, monkeypatch):
    """Con --metal-max se atienden los bloques nuevos primero."""
    rows = [{"accession": f"A{i}", "genome": "g1", "protein_id": f"p{i}",
             "block": f"set_{block:03d}.zip"}
            for i, block in enumerate((10, 46, 46))]
    _proteome(tmp_path, "g1", {f"p{i}": "MKV" for i in range(3)})
    monkeypatch.setattr(MOD, "MASTER_PRED", tmp_path / "vacio.csv")
    res = MOD.metal_step(rows, tmp_path, tmp_path / "w", [r["accession"] for r in rows],
                         1, True, max_n=2)
    assert res["pending"] == 2
    # dry-run: no ejecuta LMetalSite pero sí informa cuántas quedan
    assert res["added"] == 0


def test_pending_targets_lista_las_que_faltan(tmp_path: Path):
    tdir = tmp_path / "metabolism" / "targets"
    tdir.mkdir(parents=True)
    (tdir / "UNCHAR_UNIQUE_3931.tsv").write_text(
        "uniprot\tgenome\tprotein_id\tdescription\tclusters\tpdb\n"
        "A1\tg1\tp1\tdesc A1\t1\t\n"
        "A2\tg1\tp2\tdesc A2\t1\t/tmp/no_existe.pdb\n", encoding="utf-8")
    _proteome(tmp_path, "g1", {"p1": "MKV" * 10 + "*", "p2": "AAA*"})
    struct = tmp_path / "structures"
    struct.mkdir()
    with (struct / "kaggler_catalog.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "block"], delimiter="\t")
        w.writeheader()
        w.writerow({"accession": "A2", "block": "set_001.zip"})   # A2 ya tiene
    rows = MOD.pending_targets(tmp_path, struct)
    assert [r["uniprot"] for r in rows] == ["A1"]
    assert rows[0]["length"] == 30          # sin el codón de parada
