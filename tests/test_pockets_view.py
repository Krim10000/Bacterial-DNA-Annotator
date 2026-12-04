"""Pruebas puras de ``webapp/pockets_view.py`` (sin runtime de Streamlit).

Cubre, con datos sintéticos en ``tmp_path``:

- carga defensiva de ``pockets.tsv`` (ausente, vacío, sin catálogo);
- cruce con ``kaggler_catalog.tsv`` y filtros por genoma/tier;
- filtros por probabilidad, score, accesión y texto;
- resumen, tabla legible y formato de residuos;
- cruce y filtro de pLDDT local (``local_class``);
- descubrimiento de ``.pml``/``.cxc``/``points.pdb.gz`` y ZIP de descarga;
- que ``render`` y ``app.py`` estén cableados sin ejecutar Streamlit.
"""
from __future__ import annotations

import inspect
import zipfile
from io import BytesIO
from pathlib import Path

import pandas as pd

import pockets_view

ROOT = Path(__file__).resolve().parents[1]
POCKET_HEADER = (
    "accession", "tier", "pocket_rank", "score", "probability",
    "sas_points", "surf_atoms", "residue_ids", "status",
)
LOCAL_HEADER = (
    "accession", "pocket_rank", "n_found", "local_plddt_mean",
    "local_plddt_min", "local_plddt_max", "local_class",
)
TYPE_HEADER = (
    "accession", "pocket_rank", "pocket_type", "catalytic_overlap",
    "evidence_strength",
)


def _write_tsv(path: Path, rows: list[dict], columns: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=list(columns)).to_csv(
        path, sep="\t", index=False)


def _rows() -> list[dict]:
    return [
        {"accession": "P1", "tier": "A", "pocket_rank": "1",
         "score": "85.89", "probability": "0.995", "sas_points": "248",
         "surf_atoms": "126",
         "residue_ids": "A_1 A_107 A_108", "status": "p2rank_ok"},
        {"accession": "P1", "tier": "A", "pocket_rank": "2",
         "score": "3.32", "probability": "0.117", "sas_points": "32",
         "surf_atoms": "25",
         "residue_ids": "A_178 A_179", "status": "p2rank_ok"},
        {"accession": "P2", "tier": "B", "pocket_rank": "1",
         "score": "10.0", "probability": "0.700", "sas_points": "50",
         "surf_atoms": "40",
         "residue_ids": "B_5 B_6 B_7 B_8", "status": "p2rank_ok"},
        {"accession": "P3", "tier": "A", "pocket_rank": "1",
         "score": "1.0", "probability": "0.010", "sas_points": "10",
         "surf_atoms": "9", "residue_ids": "", "status": "p2rank_ok"},
    ]


def _catalog_rows() -> list[dict]:
    return [
        {"accession": "P1", "genome": "G1", "protein_id": "prot_1",
         "description": "Methyltransferase, probable"},
        {"accession": "P2", "genome": "G2", "protein_id": "prot_2",
         "description": "tRNA methyltransferase"},
    ]


def _dataset(tmp_path: Path, *, with_catalog: bool = True) -> Path:
    _write_tsv(
        tmp_path / "sigma" / "structures" / "p2rank_tier_a" / "pockets.tsv",
        _rows(), POCKET_HEADER)
    if with_catalog:
        _write_tsv(
            tmp_path / "sigma" / "structures" / "kaggler_catalog.tsv",
            _catalog_rows(),
            ("accession", "genome", "protein_id", "description"))
    return tmp_path


def _local_rows() -> list[dict]:
    return [
        {"accession": "P1", "pocket_rank": "1", "n_found": "3",
         "local_plddt_mean": "0.86", "local_plddt_min": "0.80",
         "local_plddt_max": "0.92", "local_class": "high"},
        {"accession": "P1", "pocket_rank": "2", "n_found": "2",
         "local_plddt_mean": "0.74", "local_plddt_min": "0.70",
         "local_plddt_max": "0.78", "local_class": "medium"},
        {"accession": "P2", "pocket_rank": "1", "n_found": "4",
         "local_plddt_mean": "0.55", "local_plddt_min": "0.40",
         "local_plddt_max": "0.65", "local_class": "low"},
    ]


def _with_local_plddt(tmp_path: Path, *, enriched: bool = False) -> Path:
    root = _dataset(tmp_path)
    name = ("pocket_candidates_enriched.tsv" if enriched
            else "pocket_local_plddt.tsv")
    _write_tsv(root / "sigma" / "structures" / name, _local_rows(),
               LOCAL_HEADER)
    return root


def _type_rows() -> list[dict]:
    return [
        {"accession": "P1", "pocket_rank": "1", "pocket_type": "catalytic",
         "catalytic_overlap": "3", "evidence_strength": "strong"},
        {"accession": "P1", "pocket_rank": "2", "pocket_type": "unknown",
         "catalytic_overlap": "0", "evidence_strength": "none"},
        {"accession": "P2", "pocket_rank": "1", "pocket_type": "unknown",
         "catalytic_overlap": "0", "evidence_strength": "none"},
    ]


def _with_pocket_types(tmp_path: Path) -> Path:
    root = _dataset(tmp_path)
    _write_tsv(root / "sigma" / "structures" / "pocket_catalytic_cross.tsv",
               _type_rows(), TYPE_HEADER)
    return root


# ------------------------------------------------------------------ carga
def test_missing_pockets_returns_stable_empty_frame(tmp_path: Path):
    df = pockets_view.load_pockets(tmp_path)
    assert df.empty
    assert list(df.columns) == list(pockets_view.POCKET_COLUMNS)
    assert df.attrs["pockets_available"] is False
    assert "No hay resultados P2Rank" in df.attrs["pockets_warning"]
    assert df.attrs["pockets_sources"] == []


def test_load_pockets_normalizes_and_joins_catalog(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))
    assert len(df) == 4
    assert df.attrs["pockets_available"] is True
    assert df.attrs["pockets_warning"] == ""
    assert df.attrs["pockets_sources"]

    p1 = df[(df["accession"] == "P1") & (df["pocket_rank"] == 1)].iloc[0]
    assert p1["score"] == 85.89
    assert p1["probability"] == 0.995
    assert p1["sas_points"] == 248
    assert p1["surf_atoms"] == 126
    assert p1["n_residues"] == 3
    assert p1["genome"] == "G1"
    assert p1["protein_id"] == "prot_1"
    assert "Methyltransferase" in p1["description"]

    # Sin catálogo la carga sigue funcionando: solo no atribuye genoma.
    no_catalog = pockets_view.load_pockets(
        _dataset(tmp_path / "sin_catalogo", with_catalog=False))
    assert len(no_catalog) == 4
    assert (no_catalog["genome"] == "").all()


def test_load_pockets_filters_by_genome_and_tier(tmp_path: Path):
    root = _dataset(tmp_path)
    g1 = pockets_view.load_pockets(root, genome="G1")
    assert set(g1["accession"]) == {"P1"}
    assert len(g1) == 2

    unknown = pockets_view.load_pockets(root, genome="NO_EXISTE")
    assert unknown.empty
    assert unknown.attrs["pockets_available"] is True
    assert "NO_EXISTE" in unknown.attrs["pockets_warning"]

    tier_b = pockets_view.load_pockets(root, tier="B")
    assert set(tier_b["accession"]) == {"P2"}


def test_empty_pockets_file_does_not_break(tmp_path: Path):
    path = (tmp_path / "sigma" / "structures" / "p2rank_tier_a"
            / "pockets.tsv")
    path.parent.mkdir(parents=True)
    path.write_text("", encoding="utf-8")
    df = pockets_view.load_pockets(tmp_path)
    assert df.empty
    assert df.attrs["pockets_available"] is False
    assert "p2rank_tier_a" in df.attrs["pockets_warning"]


def test_load_pockets_joins_local_plddt(tmp_path: Path):
    root = _with_local_plddt(tmp_path)
    df = pockets_view.load_pockets(root)
    assert len(df) == 4
    assert df.attrs["pockets_local_plddt_available"] is True
    assert df.attrs["pockets_local_plddt_source"].endswith(
        "pocket_local_plddt.tsv")

    p1 = df[(df["accession"] == "P1") & (df["pocket_rank"] == 1)].iloc[0]
    assert p1["local_class"] == "high"
    assert p1["local_plddt_mean"] == 0.86
    assert p1["local_plddt_min"] == 0.80
    assert p1["local_plddt_max"] == 0.92
    assert p1["local_n_found"] == 3

    p3 = df[df["accession"] == "P3"].iloc[0]
    assert p3["local_class"] == "not_available"
    assert pd.isna(p3["local_plddt_mean"])
    assert p3["local_n_found"] == 0


def test_local_plddt_prefers_enriched_table(tmp_path: Path):
    root = _dataset(tmp_path)
    structures = root / "sigma" / "structures"
    raw = [dict(row) for row in _local_rows()]
    raw[0]["local_class"] = "low"
    _write_tsv(structures / "pocket_local_plddt.tsv", raw, LOCAL_HEADER)
    enriched = [dict(row) for row in _local_rows()]
    enriched[0]["local_class"] = "high"
    enriched[0]["local_n_found"] = "3"
    _write_tsv(
        structures / "pocket_candidates_enriched.tsv", enriched,
        ("accession", "pocket_rank", "local_n_found",
         "local_plddt_mean", "local_plddt_min", "local_plddt_max",
         "local_class"))

    df = pockets_view.load_pockets(root)
    assert df.attrs["pockets_local_plddt_source"].endswith(
        "pocket_candidates_enriched.tsv")
    p1 = df[(df["accession"] == "P1") & (df["pocket_rank"] == 1)].iloc[0]
    assert p1["local_class"] == "high"
    assert p1["local_n_found"] == 3


def test_without_local_plddt_table_columns_stay_empty(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))
    assert df.attrs["pockets_local_plddt_available"] is False
    assert (df["local_class"] == "").all()
    assert pockets_view.resumen(df)["by_local_class"] == {}
    assert pockets_view.filter_pockets(df, local_class="high").empty
    # La tabla y las descargas no dependen de la capa local.
    assert "pLDDT local" in pockets_view.table_view(df).columns
    assert "local_class" in pockets_view._download_frame(df).columns


# ------------------------------------------------------------------ filtros
def test_filter_pockets_by_local_class(tmp_path: Path):
    df = pockets_view.load_pockets(_with_local_plddt(tmp_path))

    high = pockets_view.filter_pockets(df, local_class=["high"])
    assert len(high) == 1
    assert high.iloc[0]["accession"] == "P1"
    assert high.iloc[0]["pocket_rank"] == 1

    combined = pockets_view.filter_pockets(
        df, tier="A", local_class="high")
    assert len(combined) == 1
    assert combined.iloc[0]["accession"] == "P1"

    assert pockets_view.filter_pockets(
        df, local_class=["low"]).iloc[0]["accession"] == "P2"
    assert pockets_view.filter_pockets(
        df, local_class="no_existe").empty


def test_resumen_and_table_include_local_class(tmp_path: Path):
    df = pockets_view.load_pockets(_with_local_plddt(tmp_path))
    stats = pockets_view.resumen(df)
    assert stats["by_local_class"] == {
        "high": 1, "medium": 1, "low": 1, "not_available": 1}
    view = pockets_view.table_view(df)
    assert "pLDDT local" in view.columns
    assert "pLDDT local (media)" in view.columns
    assert view.loc[0, "pLDDT local"] == "high"
    assert len(pockets_view.filter_pockets(df, query="high")) == 1
    download = pockets_view._download_frame(df)
    assert {"local_class", "local_plddt_mean",
            "local_n_found"} <= set(download.columns)
    assert len(download) == len(df)


# ------------------------------------------------------------------ filtros
def test_filter_pockets_by_tier_probability_score_and_accession(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))

    only_a = pockets_view.filter_pockets(df, tier=["A"])
    assert set(only_a["accession"]) == {"P1", "P3"}

    high = pockets_view.filter_pockets(df, min_probability=0.5)
    assert len(high) == 2
    assert set(high["accession"]) == {"P1", "P2"}

    scored = pockets_view.filter_pockets(df, min_score=10)
    assert len(scored) == 2
    assert set(scored["pocket_rank"]) == {1}

    by_acc = pockets_view.filter_pockets(df, accessions="P2")
    assert list(by_acc["accession"]) == ["P2"]

    by_genome = pockets_view.filter_pockets(df, genome=["G1"])
    assert len(by_genome) == 2

    assert pockets_view.filter_pockets(None).empty
    assert pockets_view.filter_pockets(pd.DataFrame()).empty


def test_filter_pockets_text_searches_residues_and_description(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))
    assert len(pockets_view.filter_pockets(df, query="A_178")) == 1
    assert set(pockets_view.filter_pockets(df, query="methyl").index) == {0, 1, 2}
    assert len(pockets_view.filter_pockets(df, query="G2")) == 1
    assert pockets_view.filter_pockets(df, query="no-existe").empty


# ---------------------------------------------------------------- resumen
def test_resumen_counts_and_limits(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))
    stats = pockets_view.resumen(df)
    assert stats["total"] == 4
    assert stats["structures"] == 3
    assert stats["genomes"] == 2
    assert stats["by_tier"] == {"A": 3, "B": 1}
    assert stats["high_probability"] == 2
    assert stats["median_probability"] == 0.408
    assert stats["max_score"] == 85.89
    assert stats["total_residues"] == 9

    empty = pockets_view.resumen(None)
    assert empty["total"] == 0
    assert empty["by_tier"] == {}
    assert empty["median_probability"] is None


# ------------------------------------------------------------------ tabla
def test_table_view_columns_and_residue_format(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))
    view = pockets_view.table_view(df)
    assert list(view.columns) == [dst for _, dst in pockets_view.TABLE_COLUMNS]
    assert {"Pocket", "Score", "Probabilidad", "Residuos (primeros)",
            "Tier"} <= set(view.columns)
    assert view.loc[0, "Pocket"] == 1
    assert view.loc[0, "Residuos (primeros)"] == "A_1 A_107 A_108"
    assert view.loc[3, "Residuos (primeros)"] == "—"

    long_value = " ".join(f"A_{i}" for i in range(1, 20))
    shortened = pockets_view.format_residues(long_value, max_items=5)
    assert shortened.startswith("A_1 A_2 A_3 A_4 A_5")
    assert "(+14)" in shortened
    assert pockets_view.format_residues("") == "—"

    empty = pockets_view.table_view(None)
    assert empty.empty
    assert list(empty.columns) == [
        dst for _, dst in pockets_view.TABLE_COLUMNS]


# --------------------------------------------------------------- descargas
def _write_assets(root: Path, acc: str = "P1") -> None:
    vis = (root / "sigma" / "structures" / "p2rank" / acc
           / "visualizations")
    (vis / "data").mkdir(parents=True, exist_ok=True)
    (vis / f"{acc}.pdb_pymol.pml").write_text("load data/P1.pdb\n",
                                               encoding="utf-8")
    (vis / f"{acc}.pdb_chimerax.cxc").write_text("open data/P1.pdb\n",
                                                  encoding="utf-8")
    (vis / "data" / f"{acc}.pdb").write_text("ATOM\n", encoding="utf-8")
    (vis / "data" / f"{acc}.pdb_points.pdb.gz").write_bytes(b"puntos")


def test_pocket_asset_paths_detects_existing_files(tmp_path: Path):
    _write_assets(tmp_path)
    assets = pockets_view.pocket_asset_paths(tmp_path, "P1")
    assert assets["pml"].name == "P1.pdb_pymol.pml"
    assert assets["cxc"].name == "P1.pdb_chimerax.cxc"
    assert assets["points"].name == "P1.pdb_points.pdb.gz"
    assert assets["structure"].name == "P1.pdb"

    missing = pockets_view.pocket_asset_paths(tmp_path, "NO_EXISTE")
    assert set(missing) == set(pockets_view.ASSET_KEYS)
    assert all(value is None for value in missing.values())

    traversal = pockets_view.pocket_asset_paths(tmp_path, "../P1")
    assert all(value is None for value in traversal.values())


def test_bundle_bytes_contains_scripts_structure_and_points(tmp_path: Path):
    _write_assets(tmp_path)
    payload = pockets_view.bundle_bytes(tmp_path, "P1")
    assert payload is not None
    with zipfile.ZipFile(BytesIO(payload)) as archive:
        names = set(archive.namelist())
    assert {
        "P1.pdb_pymol.pml", "P1.pdb_chimerax.cxc",
        "data/P1.pdb", "data/P1.pdb_points.pdb.gz",
    } <= names
    assert pockets_view.bundle_bytes(tmp_path, "NO_EXISTE") is None


# ------------------------------------------------------------------- tipos
def test_load_pockets_joins_pocket_type(tmp_path: Path):
    df = pockets_view.load_pockets(_with_pocket_types(tmp_path))
    assert df.attrs["pockets_type_available"] is True
    assert df.attrs["pockets_type_source"].endswith(
        "pocket_catalytic_cross.tsv")

    p1 = df[(df["accession"] == "P1") & (df["pocket_rank"] == 1)].iloc[0]
    assert p1["pocket_type"] == "catalytic"
    assert p1["catalytic_overlap"] == 3
    assert p1["evidence_strength"] == "strong"

    p1_2 = df[(df["accession"] == "P1") & (df["pocket_rank"] == 2)].iloc[0]
    assert p1_2["pocket_type"] == "unknown"
    assert p1_2["catalytic_overlap"] == 0

    # Accesión ausente del cruce: no se inventa un tipo.
    p3 = df[df["accession"] == "P3"].iloc[0]
    assert p3["pocket_type"] == "not_available"
    assert pd.isna(p3["catalytic_overlap"])


def test_without_type_table_columns_stay_empty(tmp_path: Path):
    df = pockets_view.load_pockets(_dataset(tmp_path))
    assert df.attrs["pockets_type_available"] is False
    assert (df["pocket_type"] == "").all()
    assert pockets_view.resumen(df)["by_pocket_type"] == {}
    assert pockets_view.resumen(df)["catalytic_pockets"] == 0
    assert pockets_view.filter_pockets(df, pocket_type="catalytic").empty
    assert "Tipo" in pockets_view.table_view(df).columns
    assert "pocket_type" in pockets_view._download_frame(df).columns


def test_filter_pockets_by_pocket_type(tmp_path: Path):
    df = pockets_view.load_pockets(_with_pocket_types(tmp_path))

    catalytic = pockets_view.filter_pockets(df, pocket_type="catalytic")
    assert len(catalytic) == 1
    assert catalytic.iloc[0]["accession"] == "P1"
    assert catalytic.iloc[0]["pocket_rank"] == 1

    assert len(pockets_view.filter_pockets(
        df, pocket_type=["unknown", "not_available"])) == 3
    assert pockets_view.filter_pockets(
        df, pocket_type="no_existe").empty
    assert len(pockets_view.filter_pockets(
        df, tier="A", pocket_type="unknown")) == 1
    assert len(pockets_view.filter_pockets(df, query="catalytic")) == 1


def test_resumen_and_table_include_pocket_type(tmp_path: Path):
    df = pockets_view.load_pockets(_with_pocket_types(tmp_path))
    stats = pockets_view.resumen(df)
    assert stats["by_pocket_type"] == {
        "catalytic": 1, "unknown": 2, "not_available": 1}
    assert stats["catalytic_pockets"] == 1
    view = pockets_view.table_view(df)
    assert "Tipo" in view.columns
    assert "Solape M-CSA" in view.columns
    assert view.loc[0, "Tipo"] == "catalytic"
    assert view.loc[0, "Solape M-CSA"] == 3


# ---------------------------------------------------------- cableado GUI
def test_render_source_has_pocket_type_controls():
    render_src = inspect.getsource(pockets_view.render)
    for token in ("pocket_type", "POCKET_TYPE_ORDER",
                  "pockets_pocket_type_filter", "catalytic",
                  "no evalúa alostería"):
        assert token in render_src, token


# ---------------------------------------------------------- cableado GUI
def test_render_source_has_table_downloads_and_limits():
    render_src = inspect.getsource(pockets_view.render)
    for token in ("load_pockets", "filter_pockets", "table_view",
                  "download_button", "P2Rank", "no es una función"):
        assert token in render_src, token

    assets_src = inspect.getsource(pockets_view._render_assets)
    for token in ("pml", "cxc", "points", "bundle_bytes", "pymol",
                  "chimerax"):
        assert token in assets_src, token


def test_render_source_has_local_plddt_controls():
    render_src = inspect.getsource(pockets_view.render)
    for token in ("local_class", "pLDDT local", "LOCAL_CLASS_ORDER",
                  "pockets_local_class_filter"):
        assert token in render_src, token
    # El visor 3D y las descargas por accesión siguen cableados.
    for token in ("_render_assets", "pockets_3d_rank", "download_button"):
        assert token in render_src, token


def test_app_wires_pockets_tab_inside_structure():
    # Fase 2: Estructura es una página consolidada con subvistas.
    app_src = (ROOT / "webapp" / "app.py").read_text(encoding="utf-8")
    assert 'if mode_key == "structure"' in app_src
    assert "section_structure.render(" in app_src
    src = (ROOT / "webapp" / "section_structure.py").read_text(encoding="utf-8")
    assert "import pockets_view" in src
    assert 'chosen == "pockets"' in src
    assert "pockets_view.render(Path(data_root), genome)" in src
    assert "Pockets (P2Rank)" in src
    for subview in ("metales", "mecanico", "3d"):
        assert f'("{subview}",' in src, subview


# ------------------------------------------------- evidencia metálica v3 (134)
METAL_HEADER = (
    "accession", "pocket_rank", "metal_evidence_level", "candidate_priority",
    "candidate_class", "functional_support", "lmetalsite_n_residues",
    "lmetalsite_metals", "lmetalsite_max_prob", "metal_curated_overlap",
)


def _with_metal_v3(tmp_path: Path) -> Path:
    root = _dataset(tmp_path)
    rows = [
        {"accession": "P1", "pocket_rank": "1", "metal_evidence_level": "strong",
         "candidate_priority": "P2", "candidate_class": "metal_catalytic",
         "functional_support": "catalytic_strong", "lmetalsite_n_residues": "3",
         "lmetalsite_metals": "ZN", "lmetalsite_max_prob": "0.98",
         "metal_curated_overlap": "0"},
        {"accession": "P1", "pocket_rank": "2", "metal_evidence_level": "moderate",
         "candidate_priority": "P3", "candidate_class": "metal_only",
         "functional_support": "none", "lmetalsite_n_residues": "1",
         "lmetalsite_metals": "MN", "lmetalsite_max_prob": "0.91",
         "metal_curated_overlap": "0"},
        {"accession": "P2", "pocket_rank": "1", "metal_evidence_level": "none",
         "candidate_priority": "none", "candidate_class": "none",
         "functional_support": "none", "lmetalsite_n_residues": "0",
         "lmetalsite_metals": "", "lmetalsite_max_prob": "",
         "metal_curated_overlap": "0"},
    ]
    _write_tsv(root / "sigma" / "structures" / "pocket_multievidence_v3.tsv",
               rows, METAL_HEADER)
    return root


def test_load_pockets_joins_metal_v3(tmp_path: Path):
    df = pockets_view.load_pockets(_with_metal_v3(tmp_path))
    p1 = df[(df["accession"] == "P1") & (df["pocket_rank"] == 1)].iloc[0]
    assert p1["metal_evidence_level"] == "strong"
    assert p1["candidate_priority"] == "P2"
    assert p1["candidate_class"] == "metal_catalytic"
    assert p1["lmetalsite_n_residues"] == 3
    assert p1["lmetalsite_metals"] == "ZN"
    assert p1["lmetalsite_max_prob"] == 0.98
    p2 = df[df["accession"] == "P2"].iloc[0]
    assert p2["metal_evidence_level"] == "none"
    assert p2["candidate_priority"] == "none"


def test_filter_pockets_by_metal_and_priority(tmp_path: Path):
    df = pockets_view.load_pockets(_with_metal_v3(tmp_path))
    strong = pockets_view.filter_pockets(df, metal_level="strong")
    assert len(strong) == 1
    assert strong.iloc[0]["accession"] == "P1"
    p2 = pockets_view.filter_pockets(df, candidate_priority=["P2"])
    assert len(p2) == 1
    assert p2.iloc[0]["pocket_rank"] == 1
    combined = pockets_view.filter_pockets(
        df, metal_level=["strong", "moderate"], candidate_priority=["P2", "P3"])
    assert len(combined) == 2
    assert pockets_view.filter_pockets(
        df, metal_level="no_existe").empty


def test_resumen_and_table_include_metal(tmp_path: Path):
    df = pockets_view.load_pockets(_with_metal_v3(tmp_path))
    stats = pockets_view.resumen(df)
    assert stats["by_metal_level"]["strong"] == 1
    assert stats["by_metal_level"]["moderate"] == 1
    assert stats["metal_pockets"] == 2
    assert stats["p2_pockets"] == 1
    view = pockets_view.table_view(df)
    assert "Metal" in view.columns
    assert "Prioridad metal" in view.columns
    assert "Clase metal" in view.columns


def test_render_source_has_metal_controls():
    source = inspect.getsource(pockets_view.render)
    assert "Evidencia metálica" in source
    assert "Prioridad metálica" in source
    assert "p2_pockets" in source


def test_load_pockets_drops_malformed_accession(tmp_path: Path):
    root = _dataset(tmp_path)
    path = root / "sigma" / "structures" / "p2rank_tier_a" / "pockets.tsv"
    rows = _rows()
    rows.append({"accession": "A_1 A_2 A_3", "tier": "p2rank_ok",
                 "pocket_rank": "", "score": "", "probability": "",
                 "sas_points": "", "surf_atoms": "", "residue_ids": "",
                 "status": ""})
    _write_tsv(path, rows, POCKET_HEADER)
    df = pockets_view.load_pockets(root)
    assert len(df) == 4
    assert not df["accession"].astype(str).str.contains(" ").any()
    assert "accesión inválida" in df.attrs["pockets_warning"]
