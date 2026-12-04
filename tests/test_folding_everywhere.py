"""Backend ESMFold1 CPU (Folding Everywhere) y análisis de aminoácidos."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import pytest

from webapp import folding_everywhere as FE

SEQ = ("MKKMQSIVLALSLVLVAPMAAQAAEITLVPSVKLQIGDRDNRGYYWDGGHWRDHGWWKQHYEWRGNRWHLH"
       "GPPPPPRHHKKAPHDHHGGHGPGKHHR")


def test_analysis_local_de_aminoacidos():
    data = FE.aa_analysis(SEQ)
    assert data["length"] == 98
    assert sum(data["composition"].values()) == 98
    assert 10 < data["mw_kda"] < 13
    assert 0 <= data["gravy"] <= 5 or -5 <= data["gravy"] < 0
    assert len(data["hydrophobicity"]) == 98
    assert data["positive"] >= 1 and data["negative"] >= 1
    with pytest.raises(ValueError):
        FE.aa_analysis("MKK 123")


def test_limites_y_estimacion():
    seq, error = FE.validate_sequence("M" * 49)
    assert seq == "M" * 49 and error and "corta" in error
    seq, error = FE.validate_sequence("M" * 401)
    assert error and "larga" in error
    seq, error = FE.validate_sequence("M" * 50)
    assert error is None
    assert FE.estimate_minutes(50) < FE.estimate_minutes(98) < FE.estimate_minutes(200)


def test_fasta_varias_secuencias():
    rows = FE.fasta_sequences(">a desc\n" + "M" * 60 + "\n>b\n" + "A" * 55 + "\n")
    assert [name for name, _ in rows] == ["a", "b"]
    assert len(rows[0][1]) == 60


def test_parseo_pdb_y_salida_del_cli():
    pdb = (
        "ATOM      1  N   MET A   1       0.000   0.000   0.000  1.00 80.00           N\n"
        "ATOM      2  CA  MET A   1       1.000   0.000   0.000  1.00 70.00           C\n"
        "ATOM      3  CA  ALA A   2       2.000   0.000   0.000  1.00 90.00           C\n"
    )
    metrics = FE.pdb_metrics(pdb)
    assert metrics["atoms"] == 3
    assert metrics["per_residue"][1] == {"resnum": 2, "aa": "ALA", "plddt": 90.0}
    assert metrics["plddt_mean"] == 80.0
    parsed = FE.parse_fold_output(
        "protein: L=98 time=765.0s plddt_mean=57.83 ptm=0.338")
    assert parsed == {"length": 98, "seconds": 765.0, "plddt": 57.83,
                      "ptm": 0.338}


def _fake_install(tmp_path: Path) -> FE.FoldInstall:
    binary = tmp_path / "fold"
    binary.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args=sys.argv[1:]\n"
        "seq=args[args.index('--seq')+1]\n"
        "out=args[args.index('-o')+1]\n"
        "with open(out,'w') as fh:\n"
        "    for i in range(len(seq)):\n"
        "        fh.write(f'ATOM  {i+1:5d}  CA  ALA A{i+1:4d}       0.000   0.000   0.000  1.00 80.00           C\\n')\n"
        "print(f'protein: L={len(seq)} time=1.5s plddt_mean=80.00 ptm=0.500', file=sys.stderr)\n",
        encoding="utf-8")
    binary.chmod(0o755)
    weights = tmp_path / "weights.bin"
    weights.write_bytes(b"fake")
    return FE.FoldInstall(
        base=tmp_path, binary=binary, weights=weights,
        binary_ok=True, weights_ok=True,
        binary_size=binary.stat().st_size,
        weights_size=weights.stat().st_size)


def test_plegado_con_binario_simulado_y_cache(tmp_path):
    install = _fake_install(tmp_path)
    out = tmp_path / "out"
    result = FE.fold_sequence(SEQ, out_root=out, install=install, timeout=30)
    assert result["ok"] is True
    assert result["plddt"] == 80.0 and result["ptm"] == 0.5
    assert Path(result["pdb"]).is_file()
    assert len(result["per_residue"]) == 98
    cached = FE.fold_sequence(SEQ, out_root=out, install=install, timeout=30)
    assert cached["ok"] is True and cached["cached"] is True


def test_install_state_con_pesos_pequenos(monkeypatch, tmp_path):
    base = tmp_path / "fe"
    (base / "weights").mkdir(parents=True)
    (base / "fold").write_bytes(b"#!bin")
    (base / "weights" / "pytorch_model.bin").write_bytes(b"x" * 200)
    monkeypatch.setattr(FE, "WEIGHTS_SIZE", 100)
    state = FE.install_state(base)
    assert state.available and state.binary_ok and state.weights_ok
    assert state.missing == []


def test_terminos_locales(tmp_path):
    assert FE.terms_accepted(tmp_path) is False
    FE.record_terms(tmp_path)
    assert FE.terms_accepted(tmp_path) is True
    data = json.loads(FE.terms_path(tmp_path).read_text(encoding="utf-8"))
    assert data["terms_version"] == FE.TERMS_VERSION


def test_creditos_mencionan_folding_everywhere():
    from webapp import credits

    names = {item.get("name") for item in credits.CREDITS}
    assert any("Folding Everywhere" in str(name) for name in names)
    item = next(item for item in credits.CREDITS
                if "Folding Everywhere" in str(item.get("name")))
    assert item["license"].startswith("Código MIT")
    assert "no comercial" in item["license"]
