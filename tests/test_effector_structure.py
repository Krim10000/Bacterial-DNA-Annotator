"""Pruebas sintéticas de ``modules.effector_structure``.

No usan red, no leen ``data/`` del proyecto y no ejecutan P2Rank, BioMetAll,
LMetalSite, AlphaFill ni docking.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.effector_structure import module as es

GENOME = "g1"
CANDIDATE_HEADER = (
    "accession\tgenome\tprotein_id\tpocket_rank\tscore\tligand\tevidence\t"
    "status"
)
CURATED_HEADER = (
    "accession\tpocket_rank\tions\tmetal_residues\tsources\t"
    "n_metal_overlap\tn_sources"
)
PREDICTED_HEADER = "accession\tpocket_rank\tn_sites\ttool"
LMETALSITE_HEADER = (
    "accession\tpocket_rank\thas_lmetalsite_site\tn_lmetalsite_residues\t"
    "lmetalsite_metals\tlmetalsite_max_prob"
)
IDENTITY_HEADER = (
    "accession\tsequence_id\tgenome\torigin\tidentity\tcoverage\t"
    "identity_class\tcurated_join_allowed"
)
TF_HEADER = "genome\tprotein_id\tgene\ttf_candidate"
CATALOG_HEADER = (
    "accession\ttier\tgenome\tprotein_id\tpocket_rank\tscore\tprobability\t"
    "residues\tligand\tfoldseek_top\tuniprot_feature_types\tevidence\t"
    "confidence\tstatus\tlocal_plddt_mean\tlocal_plddt_min\tlocal_plddt_max\t"
    "local_class\tlocal_n_found"
)
CATALOG_IDENTITY_HEADER = (
    "accession\tgenome\tprotein_id\tidentity\tcoverage\t"
    "curated_join_allowed\tsource\tevidence"
)


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _table(header: str, rows: list[str]) -> str:
    return header + "\n" + ("\n".join(rows) + "\n" if rows else "")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _dataset(tmp_path: Path) -> Path:
    """Genoma g1 con todas las combinaciones de evidencia, más un no-TF."""
    root = tmp_path / "data"
    _write(root / es.CANDIDATES, _table(CANDIDATE_HEADER, [
        # p1: cuatro bolsillos con evidencia distinta.
        "A1\tg1\tp1\t1\t50\tnot_available\tp2rank\tpocket_only",
        "A1\tg1\tp1\t2\t40\tnot_available\tp2rank\tpocket_only",
        "A1\tg1\tp1\t3\t30\tZN(1ABC);POA(2DEF)\t"
        "p2rank;ligand:alphafill\tpocket_ligand",
        "A1\tg1\tp1\t4\t20\tnot_available\tp2rank\tpocket_only",
        # p2: metal curado sin identidad + predicción.
        "A2\tg1\tp2\t1\t40\tnot_available\tp2rank\tpocket_only",
        # p4: curado con identidad pero join curado no permitido.
        "A4\tg1\tp4\t1\t10\tnot_available\tp2rank\tpocket_only",
        # p5: solo geometría (se filtra con include_geometry=False).
        "A5\tg1\tp5\t1\t5\tnot_available\tp2rank\tpocket_only",
        # p6: TF unknown (se filtra por defecto).
        "A6\tg1\tp6\t1\t4\tnot_available\tp2rank\tpocket_only",
        # p9: proteína que no es TF; nunca debe aparecer.
        "A9\tg1\tp9\t1\t3\tnot_available\tp2rank\tpocket_only",
    ]))
    _write(root / es.CURATED, _table(CURATED_HEADER, [
        "A1\t1\tZn\tA_1 A_2\tuniprot\t2\t1",
        "A2\t1\tMg\tA_3\tuniprot\t1\t1",
        "A4\t1\tCu\tA_4\tuniprot\t1\t1",
    ]))
    _write(root / es.PREDICTED, _table(PREDICTED_HEADER, [
        "A1\t2\t2\tbiometall",
        "A2\t1\t1\tbiometall",
    ]))
    _write(root / es.LMETALSITE, _table(LMETALSITE_HEADER, [
        "A2\t1\tTrue\t2\tCA;MG\t0.88",
    ]))
    _write(root / es.IDENTITY, _table(IDENTITY_HEADER, [
        "A1\tp1\tg1\tself_folded_kaggle\t0.95\t0.90\tpositional\tTrue",
        "A4\tp4\tg1\tself_folded_kaggle\t0.90\t0.80\thomology\tFalse",
    ]))
    _write(root / es.TF_DIR / GENOME / "tf_candidates.tsv",
           _table(TF_HEADER, [
               "g1\tp1\ttf1\tyes",
               "g1\tp2\ttf2\tyes",
               "g1\tp3\ttf3\tyes",
               "g1\tp4\ttf4\tyes",
               "g1\tp5\ttf5\tyes",
               "g1\tp6\ttf6\tunknown",
               "g1\tp9\tnon_tf\tno",
           ]))
    return root


def _write_pocket_catalog(out: Path, genome: str = GENOME) -> Path:
    """Catálogo nuevo sintético: dos bolsillos para p1 y uno para p2.

    Usa accesiones A7/A8, ausentes del catálogo antiguo, para que la prueba
    demuestre que el módulo prefiere ``pocket_catalog`` y no mezcla metales
    curados del catálogo viejo.
    """
    base = out / es.POCKET_CATALOG_DIR / genome
    _write(base / es.POCKET_CATALOG_TABLE, _table(CATALOG_HEADER, [
        "A7\tk12\tg1\tp1\t1\t12.5\t0.90\tA_1 A_2\tnot_available\t"
        "not_available\tnot_available\tp2rank\tlow\tpocket_only\t0.90\t"
        "0.80\t0.95\thigh\t2",
        "A7\tk12\tg1\tp1\t2\t4.0\t0.20\tA_3\tnot_available\t"
        "not_available\tnot_available\tp2rank\tlow\tpocket_only\t0.70\t"
        "0.60\t0.80\tmedium\t1",
        "A8\tk12\tg1\tp2\t1\t8.0\t0.70\tA_4 A_5\tnot_available\t"
        "not_available\tnot_available\tp2rank\tlow\tpocket_only\t0.85\t"
        "0.75\t0.90\thigh\t2",
    ]))
    _write(base / es.POCKET_CATALOG_IDENTITY,
           _table(CATALOG_IDENTITY_HEADER, [
               "A7\tg1\tp1\t1.0\t1.0\tyes\tafdb_k12\taccession_gene_exact",
               "A8\tg1\tp2\t1.0\t1.0\tno\tafdb_k12\taccession_gene_exact",
           ]))
    return base


def _build(data: Path, out: Path | None = None, genome: str = GENOME,
           **config) -> dict:
    return es.build(data, genome, out, **config)


def _by_key(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    return {(row["tf"], row["pocket_id"]): row for row in rows}


# ---------------------------------------------------------------------------
# Contrato y descubrimiento
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("effector_structure")
    assert mod is not None
    assert mod.id == "effector_structure"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.category == "estructura"
    assert mod.docs == "modules/effector_structure/README.md"
    assert {option.key for option in mod.options} == {
        "use_pocket_catalog", "include_no_data", "include_unknown_tf",
        "include_geometry", "include_alphafill", "require_identity",
        "require_curated_join", "min_identity",
    }
    assert es.CONTRACT_COLUMNS == (
        "genome", "tf", "protein_id", "pocket_id", "ligand", "metal",
        "metal_evidence_level", "pocket_score", "identity", "coverage",
        "structure_source", "evidence", "claim_level", "status",
    )
    assert set(es.STATES) == {
        "curated_pocket", "predicted_metal", "structural_candidate",
        "pocket_only", "no_data", "not_checked",
    }
    assert isinstance(mod.selftest(), str)
    assert "effector_structure" in mod.selftest()

    missing = mod.status(tmp_path / "no_existe")
    assert not missing.available
    assert missing.reasons

    root = _dataset(tmp_path)
    status = mod.status(root)
    assert status.available
    assert status.detail["curated"] is True
    assert status.detail["predicted"] is True


# ---------------------------------------------------------------------------
# Prioridad y contrato de columnas
# ---------------------------------------------------------------------------
def test_priority_curated_predicted_alphafill_geometry(tmp_path: Path):
    root = _dataset(tmp_path)
    result = _build(root)
    rows = result["rows"]
    assert len(rows) == 8
    assert list(rows[0]) == list(es.CONTRACT_COLUMNS)
    by_key = _by_key(rows)

    # 1) metal curado con identidad: gana a todo.
    curated = by_key[("tf1", "A1:p1")]
    assert curated["status"] == "curated_pocket"
    assert curated["claim_level"] == "curated_pocket"
    assert curated["metal_evidence_level"] == "curated"
    assert curated["metal"] == "Zn"
    assert curated["ligand"] == "Zn"
    assert curated["identity"] == "0.95"
    assert curated["coverage"] == "0.90"
    assert curated["structure_source"] == "self_folded_kaggle"
    assert "metal curado" in curated["evidence"]
    assert "no demuestra union in vivo" in curated["evidence"]

    # 2) BioMetAll sin ion declarado: predicted_metal, sin ligando inventado.
    predicted = by_key[("tf1", "A1:p2")]
    assert predicted["status"] == "predicted_metal"
    assert predicted["claim_level"] == "predicted_metal"
    assert predicted["metal_evidence_level"] == "predicted"
    assert predicted["metal"] == ""
    assert predicted["ligand"] == ""
    assert "no declarado" in predicted["evidence"]

    # 3) AlphaFill: ligando estructural, no unión.
    alpha = by_key[("tf1", "A1:p3")]
    assert alpha["status"] == "structural_candidate"
    assert alpha["claim_level"] == "structural_candidate"
    assert alpha["metal_evidence_level"] == "alphafill"
    assert alpha["ligand"] == "ZN;POA"
    assert alpha["metal"] == "Zn"
    assert "no es union medida" in alpha["evidence"]

    # 4) Solo geometría: pocket_only, nunca predicted_metal.
    geometry = by_key[("tf1", "A1:p4")]
    assert geometry["status"] == "pocket_only"
    assert geometry["claim_level"] == "pocket_only"
    assert geometry["metal_evidence_level"] == "geometry"
    assert geometry["ligand"] == ""
    assert geometry["metal"] == ""
    assert "sin metal ni ligando" in geometry["evidence"]

    # 5) Curado sin identidad: se degrada; LMetalSite se conserva en evidence.
    no_identity = by_key[("tf2", "A2:p1")]
    assert no_identity["status"] == "predicted_metal"
    assert no_identity["metal_evidence_level"] == "predicted"
    assert no_identity["metal"] == "Mg"
    assert "degradado a predicted_metal" in no_identity["evidence"]
    assert "lmetalsite" in no_identity["evidence"]
    assert "Ca" in no_identity["evidence"]

    # 6) curated_join_allowed=False impide elevar a curated_pocket.
    blocked = by_key[("tf4", "A4:p1")]
    assert blocked["status"] == "predicted_metal"
    assert blocked["metal_evidence_level"] == "predicted"
    assert "curated_join_allowed=False" in blocked["evidence"]

    # 7) El TF sin bolsillo queda no_data, no "sin unión".
    no_pocket = by_key[("tf3", "")]
    assert no_pocket["status"] == "no_data"
    assert no_pocket["claim_level"] == ""
    assert no_pocket["ligand"] == ""

    # 8) TF unknown y proteína no-TF excluidos por defecto.
    tfs = {row["tf"] for row in rows}
    assert "tf6" not in tfs
    assert "non_tf" not in tfs
    summary = result["summary"]
    assert summary["n_candidate_rows_non_tf"] == 1
    assert summary["n_curated_metal_linked"] == 3
    assert summary["n_curated_upgraded"] == 1
    assert summary["n_curated_downgraded"] == 2
    assert summary["n_alphafill_rows"] == 1
    assert summary["n_geometry_rows"] == 2
    assert summary["by_status"] == {
        "curated_pocket": 1, "no_data": 1, "predicted_metal": 3,
        "pocket_only": 2, "structural_candidate": 1,
    }
    assert summary["catalog"]["mode"] == "sigma_structures"
    assert summary["inputs"]["pocket_catalog"]["present"] is False
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["columns"] == list(es.CONTRACT_COLUMNS)


# ---------------------------------------------------------------------------
# Opciones
# ---------------------------------------------------------------------------
def test_geometry_can_be_excluded(tmp_path: Path):
    root = _dataset(tmp_path)
    result = _build(root, include_geometry=False)
    rows = _by_key(result["rows"])
    assert ("tf1", "A1:p4") not in rows
    assert ("tf5", "A5:p1") not in rows
    assert rows[("tf5", "")]["status"] == "no_data"
    assert "geometria excluida" in rows[("tf5", "")]["evidence"]
    assert result["summary"]["by_status"]["structural_candidate"] == 1
    assert result["summary"]["n_rows"] == 7


def test_alphafill_can_be_excluded(tmp_path: Path):
    root = _dataset(tmp_path)
    result = _build(root, include_alphafill=False)
    row = _by_key(result["rows"])[("tf1", "A1:p3")]
    assert row["status"] == "pocket_only"
    assert row["metal_evidence_level"] == "geometry"
    assert row["ligand"] == ""
    assert row["metal"] == ""
    assert result["summary"]["n_alphafill_rows"] == 0


def test_unknown_tf_can_be_included(tmp_path: Path):
    root = _dataset(tmp_path)
    default = _build(root)
    assert "tf6" not in {row["tf"] for row in default["rows"]}
    with_unknown = _build(root, include_unknown_tf=True)
    rows = _by_key(with_unknown["rows"])
    assert rows[("tf6", "A6:p1")]["status"] == "pocket_only"
    assert with_unknown["summary"]["n_tfs"] == 6


def test_require_identity_can_be_relaxed(tmp_path: Path):
    root = _dataset(tmp_path)
    row = _by_key(_build(root, require_identity=False)["rows"])[("tf2", "A2:p1")]
    assert row["status"] == "curated_pocket"
    assert row["metal_evidence_level"] == "curated"
    assert row["identity"] == ""


def test_min_identity_downgrades_curated(tmp_path: Path):
    root = _dataset(tmp_path)
    row = _by_key(_build(root, min_identity=0.99)["rows"])[("tf1", "A1:p1")]
    assert row["status"] == "predicted_metal"
    assert row["metal_evidence_level"] == "predicted"
    assert "min_identity" in row["evidence"]


def test_include_no_data_false_hides_state_rows(tmp_path: Path):
    root = _dataset(tmp_path)
    result = _build(root, include_no_data=False)
    assert all(row["pocket_id"] for row in result["rows"])
    assert "tf3" not in {row["tf"] for row in result["rows"]}
    assert result["summary"]["by_status"].get("no_data", 0) == 0


# ---------------------------------------------------------------------------
# no_data versus not_checked
# ---------------------------------------------------------------------------
def test_genome_without_pockets_is_not_checked(tmp_path: Path):
    root = _dataset(tmp_path)
    _write(root / es.TF_DIR / "g2" / "tf_candidates.tsv",
           _table(TF_HEADER, ["g2\tp7\ttf7\tyes"]))
    result = _build(root, genome="g2")
    rows = result["rows"]
    assert len(rows) == 1
    assert rows[0]["status"] == "not_checked"
    assert rows[0]["claim_level"] == ""
    assert "no se comprobo" in rows[0]["evidence"]
    assert result["summary"]["n_candidate_rows_genome"] == 0
    assert any("not_checked" in warning for warning in result["summary"]["warnings"])


# ---------------------------------------------------------------------------
# Catálogo nuevo (out/pocket_catalog/<genoma>/...)
# ---------------------------------------------------------------------------
def test_pocket_catalog_present_prefers_pockets_and_identity(tmp_path: Path):
    root = _dataset(tmp_path)
    out = tmp_path / "out"
    _write_pocket_catalog(out)
    result = _build(root, out)
    rows = _by_key(result["rows"])

    # Los tres bolsillos del catálogo nuevo son solo geometría.
    for tf, pocket in (("tf1", "A7:p1"), ("tf1", "A7:p2"),
                       ("tf2", "A8:p1")):
        row = rows[(tf, pocket)]
        assert row["status"] == "pocket_only", row
        assert row["claim_level"] == "pocket_only"
        assert row["metal_evidence_level"] == "geometry"
        assert row["metal"] == ""
        assert row["ligand"] == ""
        assert "pocket_catalog" in row["evidence"]
        assert "no demuestra union in vivo" in row["evidence"]

    # Identidad/cobertura salen del structure_identity.tsv del catálogo.
    first = rows[("tf1", "A7:p1")]
    assert first["identity"] == "1.0"
    assert first["coverage"] == "1.0"
    assert first["structure_source"] == "afdb_k12"
    assert "probability=0.90" in first["evidence"]
    assert "residuos=2" in first["evidence"]
    assert "status_catalogo=pocket_only" in first["evidence"]
    assert "join_curado=no" in rows[("tf2", "A8:p1")]["evidence"]

    # Sin bolsillo en el catálogo nuevo: no_data, no not_checked.
    no_pocket = rows[("tf3", "")]
    assert no_pocket["status"] == "no_data"
    assert "pocket_catalog" in no_pocket["evidence"]
    assert "not_checked" not in no_pocket["status"]

    summary = result["summary"]
    assert summary["catalog"] == {
        "mode": "pocket_catalog", "requested": True, "present": True,
        "available": True, "cache_first": True, "n_rows": 3,
        "identity_source": "pocket_catalog",
    }
    assert summary["inputs"]["candidates"]["source"] == "pocket_catalog"
    assert summary["inputs"]["candidates"]["path"].endswith(
        "pocket_catalog/g1/pockets.tsv")
    assert summary["inputs"]["pocket_catalog"]["present"] is True
    assert summary["inputs"]["identity"]["source"] == "pocket_catalog"
    assert summary["inputs"]["identity"]["path"].endswith(
        "pocket_catalog/g1/structure_identity.tsv")
    assert summary["n_candidate_rows"] == 3
    assert summary["n_candidate_rows_genome"] == 3
    assert summary["by_status"] == {"no_data": 3, "pocket_only": 3}
    assert summary["by_status"].get("predicted_metal", 0) == 0
    assert summary["n_tfs_with_pocket"] == 2
    assert any("pocket_catalog cache-first" in warning
               for warning in summary["warnings"])


def test_pocket_catalog_works_without_legacy_candidates(tmp_path: Path):
    root = _dataset(tmp_path)
    (root / es.CANDIDATES).unlink()
    out = tmp_path / "out"
    _write_pocket_catalog(out)
    result = _build(root, out)
    rows = _by_key(result["rows"])
    assert rows[("tf1", "A7:p1")]["status"] == "pocket_only"
    assert rows[("tf2", "A8:p1")]["status"] == "pocket_only"
    assert rows[("tf3", "")]["status"] == "no_data"
    assert result["summary"]["catalog"]["mode"] == "pocket_catalog"


def test_pocket_catalog_absent_uses_legacy_catalog(tmp_path: Path):
    root = _dataset(tmp_path)
    out = tmp_path / "out"
    result = _build(root, out)
    summary = result["summary"]
    assert summary["catalog"]["mode"] == "sigma_structures"
    assert summary["catalog"]["present"] is False
    assert summary["inputs"]["candidates"]["source"] == "sigma_structures"
    assert summary["inputs"]["pocket_catalog"]["available"] is False
    rows = _by_key(result["rows"])
    assert rows[("tf1", "A1:p1")]["status"] == "curated_pocket"
    assert summary["inputs"]["identity"]["source"] == "sigma_structures"


def test_use_pocket_catalog_false_ignores_existing_catalog(tmp_path: Path):
    root = _dataset(tmp_path)
    out = tmp_path / "out"
    _write_pocket_catalog(out)
    result = _build(root, out, use_pocket_catalog=False)
    summary = result["summary"]
    assert summary["catalog"]["mode"] == "sigma_structures"
    assert summary["catalog"]["available"] is True
    assert summary["catalog"]["present"] is False
    assert summary["inputs"]["pocket_catalog"]["requested"] is False
    rows = _by_key(result["rows"])
    assert rows[("tf1", "A1:p1")]["status"] == "curated_pocket"
    assert ("tf1", "A7:p1") not in rows
    assert any("use_pocket_catalog=False" in warning
               for warning in summary["warnings"])


def test_pocket_catalog_without_identity_does_not_invent_identity(
        tmp_path: Path):
    root = _dataset(tmp_path)
    out = tmp_path / "out"
    base = _write_pocket_catalog(out)
    (base / es.POCKET_CATALOG_IDENTITY).unlink()
    result = _build(root, out)
    row = _by_key(result["rows"])[("tf1", "A7:p1")]
    assert row["status"] == "pocket_only"
    assert row["identity"] == ""
    assert row["coverage"] == ""
    summary = result["summary"]
    assert summary["inputs"]["identity"]["source"] == "sigma_structures_fallback"
    assert any("sin structure_identity.tsv propio" in warning
               for warning in summary["warnings"])


# ---------------------------------------------------------------------------
# Ejecución, archivos y consenso opcional
# ---------------------------------------------------------------------------
def test_run_writes_table_and_summary(tmp_path: Path):
    root = _dataset(tmp_path)
    out = tmp_path / "out"
    _write(out / es.CONSENSUS_DIR / GENOME / "tf_effector_edges.tsv",
           "genome\ttf\teffector\tclaim_level\tstatus\n"
           "g1\ttf1\tX\tstructural_candidate\tconsensus\n")
    mod = get("effector_structure")
    assert mod is not None
    ctx = RunContext(data_root=root, out_root=out, config=mod.defaults())
    result = mod.run(ctx, GENOME)
    assert result.ok, result.error
    table = result.outputs["table"]
    summary_path = result.outputs["summary"]
    assert table == (out / "effector_structure" / GENOME /
                     "tf_effector_structure.tsv")
    assert summary_path.exists()
    rows = _read(table)
    assert len(rows) == 8
    assert list(rows[0]) == list(es.CONTRACT_COLUMNS)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["module"] == "effector_structure"
    assert summary["inputs"]["consensus"]["present"] is True
    assert summary["inputs"]["consensus"]["n_tfs_matched"] == 1
    # El consenso no cambia el claim ni se usa como evidencia estructural.
    curated = _by_key(rows)[("tf1", "A1:p1")]
    assert curated["status"] == "curated_pocket"
    assert "X" not in curated["evidence"]
    assert any("no se usa como evidencia estructural" in warning
               for warning in summary["warnings"])


def test_run_rejects_empty_genome(tmp_path: Path):
    root = _dataset(tmp_path)
    mod = get("effector_structure")
    assert mod is not None
    ctx = RunContext(data_root=root, out_root=tmp_path / "out",
                     config=mod.defaults())
    result = mod.run(ctx, "")
    assert not result.ok
    assert "genoma" in (result.error or "").casefold()


def test_missing_inputs_are_errors(tmp_path: Path):
    with pytest.raises(FileNotFoundError):
        es.build(tmp_path / "data", GENOME)
    root = _dataset(tmp_path)
    (root / es.TF_DIR / GENOME / "tf_candidates.tsv").unlink()
    with pytest.raises(FileNotFoundError):
        es.build(root, GENOME)
    with pytest.raises(ValueError):
        es.build(root, "../g1")


# ---------------------------------------------------------------------------
# Normalización de iones
# ---------------------------------------------------------------------------
def test_sodium_is_not_confused_with_missing_value():
    # "NA" puede ser sodio; "n/a" puede ser dato faltante. En metales/ligandos
    # el código químico tiene prioridad y no se descarta.
    assert es._format_metals("NA;ZN;CA") == "Na;Zn;Ca"
    assert es._parse_ligands("NA(1ABC);ZN(2DEF);POA(3GHI)") == [
        "NA", "ZN", "POA"]
    assert es._format_metals("not_available") == ""
