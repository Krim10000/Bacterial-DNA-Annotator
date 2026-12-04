"""Pruebas del StructureStore y enriquecimiento."""
from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "structure_store", ROOT / "scripts" / "sigma" / "structure_store.py")
MOD = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MOD)


def test_store_reads_pdb(tmp_path: Path):
    s = MOD.StructureStore(cache_dir=tmp_path)
    assert len(s) > 0
    acc = sorted(s._by_acc)[0]
    text = s.read_pdb(acc)
    assert text and len(text) > 100
    out = s.extract(acc)
    assert out and out.exists()


def test_features_keys():
    s = MOD.StructureStore()
    acc = sorted(s._by_acc)[0]
    f = s.features(acc)
    for k in ("tier", "plddt", "alpha_fill_ligands", "p2rank_pockets"):
        assert k in f
