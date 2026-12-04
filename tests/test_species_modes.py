"""Backends de especie con cache-first (pocket_metals/allostery/targets/complexes)."""
from __future__ import annotations

import csv
from pathlib import Path

from modules import get
from modules.base import RunContext


def write(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader(); w.writerows(rows)


def run(module_id: str, data: Path, out: Path, genome: str, **cfg):
    mod = get(module_id)
    assert mod is not None
    values = {"mode": "species", **cfg}
    if "mode" not in {o.key for o in mod.options}:
        values.pop("mode")
    ctx = RunContext(data_root=data, out_root=out,
                     config=mod.config(values))
    return mod.run(ctx, genome)


def test_pocket_metals_species_cache(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "sigma/structures/pocket_metal_curated.tsv", [
        {"accession": "A", "pocket_rank": "1", "n_sources": "1",
         "n_metal_overlap": "2", "ions": "ZN", "metal_residues": "A_1",
         "sources": "MetalPDB", "max_confidence": "high",
         "n_residues_pocket": "5", "pocket_type": "catalytic"},
        {"accession": "B", "pocket_rank": "1", "n_sources": "1",
         "n_metal_overlap": "0", "ions": "", "metal_residues": "",
         "sources": "", "max_confidence": "", "n_residues_pocket": "5",
         "pocket_type": "unknown"},
    ])
    write(data / "sigma/structures/pocket_candidates_enriched.tsv", [
        {"accession": "A", "pocket_rank": "1", "genome": "g1",
         "protein_id": "p1", "score": "10", "pocket_type": "catalytic"},
        {"accession": "B", "pocket_rank": "1", "genome": "g2",
         "protein_id": "p2", "score": "9", "pocket_type": "unknown"},
    ])
    write(data / "sigma/structures/pocket_metal_predictions_by_pocket.tsv", [
        {"accession": "A", "pocket_rank": "1", "n_sites": "1",
         "tool": "biometall"},
    ])
    res = run("pocket_metals", data, out, "g1")
    assert res.ok, res.error
    lines = (out / "pocket_metals/g1_pocket_metal_labels.tsv").read_text().splitlines()
    assert len(lines) == 2
    assert lines[1].split("\t")[0] == "A"
    assert "metal" in lines[1]


def test_pocket_metals_species_miss_blocks(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "sigma/structures/pocket_metal_curated.tsv", [
        {"accession": "A", "pocket_rank": "1", "n_sources": "0",
         "n_metal_overlap": "0", "ions": "", "metal_residues": "",
         "sources": "", "max_confidence": "", "n_residues_pocket": "5",
         "pocket_type": "unknown"},
    ])
    write(data / "sigma/structures/pocket_candidates_enriched.tsv", [
        {"accession": "A", "pocket_rank": "1", "genome": "g1",
         "protein_id": "p1", "score": "10", "pocket_type": "unknown"},
    ])
    res = run("pocket_metals", data, out, "missing", allow_denovo=False)
    assert not res.ok
    assert "cache" in (res.error or "").lower() or "pockets" in (res.error or "").lower()


def test_pocket_allostery_species_cache(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "sigma/structures/pocket_allosteric_prior.tsv", [
        {"accession": "A", "pocket_rank": "1", "genome": "g1",
         "protein_id": "p1", "pocket_type": "catalytic", "score": "10",
         "allosteric_prior": "high", "passer_prob": "0.9",
         "passer_jaccard": "0.8", "catalytic_overlap": "1"},
    ])
    write(data / "sigma/structures/pocket_allosteric_allopred.tsv", [
        {"accession": "A", "pocket_rank": "1", "allosteric_prior": "high",
         "allopred_score": "1.2"},
    ])
    write(data / "sigma/structures/allosteric_consensus.tsv", [
        {"accession": "A", "status": "ok"},
    ])
    res = run("pocket_allostery", data, out, "g1")
    assert res.ok, res.error
    assert (out / "pocket_allostery/g1_pocket_allostery.tsv").exists()


def test_pocket_allostery_species_miss_blocks(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "sigma/structures/pocket_allosteric_prior.tsv", [
        {"accession": "A", "pocket_rank": "1", "genome": "g1",
         "protein_id": "p1", "pocket_type": "catalytic", "score": "10",
         "allosteric_prior": "high", "passer_prob": "0.9",
         "passer_jaccard": "0.8", "catalytic_overlap": "1"},
    ])
    res = run("pocket_allostery", data, out, "missing")
    assert not res.ok
    assert "cache" in (res.error or "").lower()


def test_target_map_species_cache(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "metabolism/targets/target_candidates.tsv", [
        {"target_id": "t1", "genome": "g1", "protein_id": "p1",
         "score": "1.0"},
        {"target_id": "t2", "genome": "g2", "protein_id": "p2",
         "score": "0.5"},
    ])
    res = run("target_map", data, out, "g1")
    assert res.ok, res.error
    text = (out / "target_map/g1_target_candidates.tsv").read_text()
    assert "t1" in text and "t2" not in text


def test_target_map_miss_blocks_without_denovo(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    res = run("target_map", data, out, "g1", allow_denovo=False)
    assert not res.ok
    assert "no hay" in (res.error or "").lower() or "cache" in (res.error or "").lower()


def test_complexes_species_cache(tmp_path: Path):
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "complexes/g1.complexes.tsv", [
        {"name": "c1", "status": "complex_complete", "confidence": "high"},
        {"name": "c2", "status": "partial", "confidence": "low"},
    ])
    res = run("complexes", data, out, "g1")
    assert res.ok, res.error
    assert (out / "complexes/g1_complexes_summary.json").exists()


def test_mode_status_and_input_kind():
    metals = get("pocket_metals")
    assert metals.config({})["allow_denovo"] is False
    assert metals.config({})["mode"] == "species"
    assert get("target_map").config({})["allow_denovo"] is False
    assert get("pocket_pipeline").input_kind is None
    assert get("pocket_evidence").input_kind is None
    st = metals.status(Path("data"), "species")
    assert "de_novo_lmetalsite" in st.detail


def test_target_map_denovo_isolated_env(tmp_path: Path, monkeypatch):
    import modules.target_map.module as tm
    data, out = tmp_path / "data", tmp_path / "out"

    def fake_run(cmd, **kwargs):
        env = kwargs["env"]
        assert env["TARGET_GENOMES"] == "g1"
        target_dir = Path(env["TARGET_DIR"])
        write(target_dir / "target_candidates.tsv", [
            {"target_id": "t1", "genome": "g1", "protein_id": "p1",
             "score": "1.0"},
        ])
        class R:
            returncode = 0
            stdout = ""
            stderr = ""
        return R()

    monkeypatch.setattr(tm.subprocess, "run", fake_run)
    res = run("target_map", data, out, "g1", allow_denovo=True)
    assert res.ok, res.error
    assert "t1" in (out / "target_map/g1_target_candidates.tsv").read_text()


def test_pocket_metals_denovo_uses_lmetalsite(tmp_path: Path, monkeypatch):
    import modules.pocket_metals.module as pm
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "sigma/structures/pocket_metal_curated.tsv", [
        {"accession": "A", "pocket_rank": "1", "n_sources": "0",
         "n_metal_overlap": "0", "ions": "", "metal_residues": "",
         "sources": "", "max_confidence": "", "n_residues_pocket": "5",
         "pocket_type": "unknown"},
    ])
    write(data / "sigma/structures/pocket_candidates_enriched.tsv", [
        {"accession": "A", "pocket_rank": "1", "genome": "g2",
         "protein_id": "p1", "score": "10", "pocket_type": "unknown"},
    ])
    def fake_denovo(ctx, genome, max_proteins):
        return ([{"accession": "A", "pocket_rank": "1", "n_sources": "0",
                  "n_metal_overlap": "0", "ions": "", "metal_residues": "",
                  "sources": "", "max_confidence": "",
                  "n_residues_pocket": "5", "pocket_type": "unknown"}],
                {("A", "1"): {"has_lmetalsite_site": "True",
                              "lmetalsite_residues": "A_3",
                              "lmetalsite_metals": "ZN",
                              "lmetalsite_max_prob": "0.9"}})

    monkeypatch.setattr(pm, "_denovo_lmetalsite", fake_denovo)
    res = run("pocket_metals", data, out, "g1", allow_denovo=True)
    assert res.ok, res.error
    assert "metal_weak" in (out / "pocket_metals/g1_pocket_metal_labels.tsv").read_text()


def test_pocket_allostery_denovo_uses_backend(tmp_path: Path, monkeypatch):
    import modules.pocket_allostery.module as pa
    data, out = tmp_path / "data", tmp_path / "out"
    write(data / "sigma/structures/pocket_allosteric_prior.tsv", [
        {"accession": "A", "pocket_rank": "1", "genome": "other",
         "protein_id": "px", "pocket_type": "catalytic", "score": "1",
         "allosteric_prior": "low", "passer_prob": "0.1",
         "passer_jaccard": "0.1", "catalytic_overlap": "0"},
    ])

    def fake_denovo(ctx, genome, max_structures):
        return ([{"accession": "A", "pocket_rank": "1", "genome": "g1",
                  "protein_id": "p1", "pocket_type": "catalytic",
                  "score": "10", "allosteric_prior": "high",
                  "passer_prob": "0.9", "passer_jaccard": "0.8",
                  "catalytic_overlap": "1"}],
                [{"accession": "A", "pocket_rank": "1",
                  "allosteric_prior": "high", "allopred_score": "1.2"}],
                [{"accession": "A", "status": "ok"}])

    monkeypatch.setattr(pa, "_denovo_allostery", fake_denovo)
    res = run("pocket_allostery", data, out, "g1", allow_denovo=True)
    assert res.ok, res.error
    assert "allosteric" in (out / "pocket_allostery/g1_pocket_allostery.tsv").read_text()
