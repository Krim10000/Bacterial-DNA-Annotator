"""Pruebas del criterio de identidad estructura↔UniProt (125_structure_identity)."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "structure_identity",
    ROOT / "scripts" / "sigma" / "125_structure_identity.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def _write(path: Path, header: tuple[str, ...], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(k, "")) for k in header) + "\n")


_AA1_3 = {"A": "ALA", "M": "MET", "W": "TRP", "C": "CYS", "H": "HIS"}


def _pdb(path: Path, sequence: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for index, residue in enumerate(sequence, 1):
        name = _AA1_3.get(residue, "ALA")
        lines.append(
            f"ATOM  {index:>5}  CA  {name:>3} A{index:>4}    "
            f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.90           C")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_selftest():
    assert "OK" in MOD.selftest()


def test_classify_thresholds():
    assert MOD.classify_identity(0.99, 0.95)["identity_class"] == "positional"
    assert MOD.classify_identity(0.95, 0.90)["identity_class"] == "positional"
    assert MOD.classify_identity(0.94, 0.95)["identity_class"] == "homology"
    assert MOD.classify_identity(0.30, 0.50)["identity_class"] == "homology"
    assert MOD.classify_identity(0.29, 0.99)["identity_class"] == "none"
    assert MOD.classify_identity(0.99, 0.89)["identity_class"] == "homology"
    assert MOD.classify_identity(0.99, 0.95, kaggler_exact=False)[
        "identity_class"] == "mismatch"
    assert MOD.classify_identity(None, None)["identity_class"] == "unknown"


def test_permissions_follow_class():
    pos = MOD.classify_identity(0.99, 0.95)
    assert pos["positional_join_allowed"] and pos["curated_join_allowed"]
    hom = MOD.classify_identity(0.60, 0.80)
    assert not hom["positional_join_allowed"]
    assert hom["homology_transfer_allowed"] and not hom["curated_join_allowed"]


def test_pdb_sequence(tmp_path: Path):
    _pdb(tmp_path / "X.pdb", "MA")
    assert MOD.pdb_sequence(tmp_path / "X.pdb") == "MA"


def test_kaggler_index(tmp_path: Path):
    _write(tmp_path / "set_001.tsv",
           ("uniprot", "genome", "protein_id", "length", "sequence"),
           [{"uniprot": "P1", "protein_id": "ORF1", "length": "2",
             "sequence": "MA"}])
    index = MOD.kaggler_index(str(tmp_path / "set_*.tsv"))
    assert index["P1"]["sequence"] == "MA"
    assert index["P1"]["protein_id"] == "ORF1"


def test_build_classes(tmp_path: Path):
    catalog = tmp_path / "catalog.tsv"
    mapping = tmp_path / "map.tsv"
    _write(catalog,
           ("accession", "protein_id", "genome", "origin", "length"),
           [{"accession": "P1", "protein_id": "ORF1", "genome": "g",
             "origin": "self_folded_kaggle", "length": "2"},
            {"accession": "P2", "protein_id": "ORF2", "genome": "g",
             "origin": "self_folded_kaggle", "length": "2"},
            {"accession": "P3", "protein_id": "ORF3", "genome": "g",
             "origin": "self_folded_kaggle", "length": "2"},
            {"accession": "P4", "protein_id": "ORF4", "genome": "g",
             "origin": "self_folded_kaggle", "length": "2"}])
    _write(mapping,
           ("accession", "identity", "uniprot_len", "n_mapped"),
           [{"accession": "P1", "identity": "1.0", "uniprot_len": "2",
             "n_mapped": "2"},
            {"accession": "P2", "identity": "0.6", "uniprot_len": "2",
             "n_mapped": "2"},
            {"accession": "P3", "identity": "0.2", "uniprot_len": "2",
             "n_mapped": "2"},
            {"accession": "P4", "identity": "0.99", "uniprot_len": "2",
             "n_mapped": "2"}])
    sets = tmp_path / "set_001.tsv"
    _write(sets, ("uniprot", "genome", "protein_id", "length", "sequence"),
           [{"uniprot": "P1", "protein_id": "ORF1", "length": "2",
             "sequence": "MA"},
            {"uniprot": "P2", "protein_id": "ORF2", "length": "2",
             "sequence": "MA"},
            {"uniprot": "P3", "protein_id": "ORF3", "length": "2",
             "sequence": "MA"},
            {"uniprot": "P4", "protein_id": "ORF4", "length": "2",
             "sequence": "MW"}])
    pdb_dir = tmp_path / "pdb"
    for name in ("P1", "P2", "P3"):
        _pdb(pdb_dir / f"{name}.pdb", "MA")
    _pdb(pdb_dir / "P4.pdb", "MA")  # != Kaggler "MW" -> mismatch
    rows, summary = MOD.build(catalog, mapping, str(tmp_path / "set_*.tsv"),
                              pdb_dir)
    by = {row["accession"]: row for row in rows}
    assert by["P1"]["identity_class"] == "positional"
    assert by["P1"]["kaggler_exact"] is True
    assert by["P2"]["identity_class"] == "homology"
    assert by["P3"]["identity_class"] == "none"
    assert by["P4"]["identity_class"] == "mismatch"
    assert summary["n_positional"] == 1
    assert summary["n_homology"] == 1
    assert summary["n_none"] == 1
    assert summary["n_mismatch"] == 1
