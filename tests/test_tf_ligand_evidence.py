"""Pruebas sintéticas de ``modules.tf_ligand_evidence``.

No usan red, no leen ``data/`` ni ``out/`` reales y no ejecutan P2Rank,
BioMetAll, LMetalSite, AlphaFill ni docking. Construyen un proyecto mínimo en
``tmp_path`` y comprueban prioridad, contrato, degradación de metal curado,
``pocket_only``, ``ligand_candidate``, ``no_data``/``not_checked`` y que
``data/`` no se toca.
"""
from __future__ import annotations

import csv
import json
import socket
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.tf_ligand_evidence import module as tle

GENOME = "g1"

ES_HEADER = (
    "genome\ttf\tprotein_id\tpocket_id\tligand\tmetal\t"
    "metal_evidence_level\tpocket_score\tidentity\tcoverage\t"
    "structure_source\tevidence\tclaim_level\tstatus"
)
CONSENSUS_HEADER = (
    "genome\ttf\teffector\teffector_type\tclaim_level\tstatus\tconflict\t"
    "sources\tn_sources"
)
CATALOG_HEADER = (
    "accession\tgenome\tprotein_id\tpocket_rank\tscore\tprobability\t"
    "residues\tligand\tstatus"
)
CURATED_HEADER = (
    "accession\tpocket_rank\tions\tmetal_residues\tsources\t"
    "n_metal_overlap\tn_sources"
)
PREDICTED_HEADER = (
    "accession\tpocket_rank\tn_sites\ttool\tconfidence_rank"
)
IDENTITY_HEADER = (
    "accession\tsequence_id\tgenome\torigin\tidentity\tcoverage\t"
    "identity_class\tcurated_join_allowed"
)
GENES_HEADER = "genome\tgene_id\tgene_name"
HOLO_HEADER = (
    "genome\ttf\tprotein_id\tligand\tligand_type\taccession\tidentity\t"
    "coverage\tcurated_join_allowed\tsource"
)


# ---------------------------------------------------------------------------
# Utilidades sintéticas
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


def _tree_bytes(root: Path) -> dict[str, bytes]:
    """Contenido de todos los archivos bajo ``root`` (para probar no-escritura)."""
    return {
        str(path.relative_to(root)): path.read_bytes()
        for path in sorted(root.rglob("*")) if path.is_file()
    }


def _es_row(tf: str, protein_id: str, pocket_id: str = "",
            ligand: str = "", metal: str = "", level: str = "",
            score: str = "", identity: str = "", coverage: str = "",
            source: str = "", evidence: str = "", claim: str = "",
            status: str = "", genome: str = GENOME) -> str:
    return "\t".join([
        genome, tf, protein_id, pocket_id, ligand, metal, level, score,
        identity, coverage, source, evidence, claim, status,
    ])


def _consensus_row(tf: str, effector: str, effector_type: str = "",
                   claim: str = "", status: str = "", conflict: str = "no",
                   sources: str = "", n_sources: str = "",
                   genome: str = GENOME) -> str:
    return "\t".join([
        genome, tf, effector, effector_type, claim, status, conflict,
        sources, n_sources,
    ])


def _catalog_row(accession: str, protein_id: str, rank: str = "1",
                 score: str = "10", probability: str = "0.5",
                 residues: str = "A_1 A_2", ligand: str = "not_available",
                 status: str = "pocket_only",
                 genome: str = GENOME) -> str:
    return "\t".join([
        accession, genome, protein_id, rank, score, probability, residues,
        ligand, status,
    ])


def _curated_row(accession: str, rank: str = "1", ions: str = "",
                 residues: str = "", sources: str = "uniprot",
                 overlap: str = "0", n_sources: str = "0") -> str:
    return "\t".join([
        accession, rank, ions, residues, sources, overlap, n_sources,
    ])


def _predicted_row(accession: str, rank: str = "1", n_sites: str = "0",
                   tool: str = "biometall",
                   confidence_rank: str = "") -> str:
    return "\t".join([accession, rank, n_sites, tool, confidence_rank])


def _identity_row(accession: str, sequence_id: str, genome: str = GENOME,
                  origin: str = "self_folded_kaggle", identity: str = "1.0",
                  coverage: str = "1.0",
                  identity_class: str = "positional",
                  curated_join_allowed: str = "True") -> str:
    return "\t".join([
        accession, sequence_id, genome, origin, identity, coverage,
        identity_class, curated_join_allowed,
    ])


def _genes_row(gene_id: str, gene_name: str, genome: str = GENOME) -> str:
    return "\t".join([genome, gene_id, gene_name])


def _holo_row(tf: str, protein_id: str, ligand: str,
              ligand_type: str = "", accession: str = "",
              identity: str = "", coverage: str = "",
              curated_join_allowed: str = "", source: str = "holo_db",
              genome: str = GENOME) -> str:
    return "\t".join([
        genome, tf, protein_id, ligand, ligand_type, accession, identity,
        coverage, curated_join_allowed, source,
    ])


def _dataset(tmp_path: Path, *, with_holo: bool = False) -> tuple[Path, Path]:
    """Proyecto mínimo con las cinco evidencias y dos degradaciones."""
    data = tmp_path / "data"
    out = tmp_path / "out"

    _write(
        out / tle.EFFECTOR_STRUCTURE_DIR / GENOME
        / tle.EFFECTOR_STRUCTURE_TABLE,
        _table(ES_HEADER, [
            # tf1: bolsillo sin ligando + consenso → ligand_candidate.
            _es_row("tf1", "p1", "A1:p1", level="geometry", score="10",
                    identity="1.0", coverage="1.0", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
            # tf2: bolsillo sin consenso → pocket_only.
            _es_row("tf2", "p2", "A2:p1", level="geometry", score="9",
                    identity="1.0", coverage="1.0", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
            # tf3: el catálogo trae ligando estructural → ligand_alpha_fill.
            _es_row("tf3", "p3", "A3:p1", level="geometry", score="8",
                    identity="1.0", coverage="1.0", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
            # tf4: metal curado con identidad → metal_curated.
            _es_row("tf4", "p4", "A4:p1", level="geometry", score="7",
                    identity="0.95", coverage="0.90", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
            # tf5: predicción BioMetAll → metal_predicted.
            _es_row("tf5", "p5", "A5:p1", level="geometry", score="6",
                    identity="1.0", coverage="1.0", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
            # tf6: sin bolsillo → no_data aunque tenga consenso.
            _es_row("tf6", "p6", identity="", coverage="",
                    evidence="la proteina no tiene bolsillo",
                    status="no_data"),
            # tf7: metal curado con curated_join_allowed=False → degradado.
            _es_row("tf7", "p7", "A7:p1", level="geometry", score="5",
                    identity="1.0", coverage="1.0", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
            # tf9: metal curado sin identidad → degradado.
            _es_row("tf9", "p9", "A9:p1", level="geometry", score="4",
                    identity="", coverage="", source="afdb_k12",
                    evidence="geometria p2rank", claim="pocket_only",
                    status="pocket_only"),
        ]),
    )
    _write(
        out / tle.CONSENSUS_DIR / GENOME / tle.CONSENSUS_TABLE,
        _table(CONSENSUS_HEADER, [
            _consensus_row("tf1", "Arabinose", "metabolite",
                           "curated_reference", "consensus", "no",
                           "PRODORIC", "1"),
            _consensus_row("tf6", "X", "metabolite", "curated_reference",
                           "consensus", "no", "PRODORIC", "1"),
            # Un efector vacío no debe convertir un bolsillo en candidato.
            _consensus_row("tf2", "", "", "", "not_checked", "no",
                           "effector_orthology", "1"),
        ]),
    )
    _write(
        out / tle.POCKET_CATALOG_DIR / GENOME / tle.POCKET_CATALOG_TABLE,
        _table(CATALOG_HEADER, [
            _catalog_row("A1", "p1", score="10", probability="0.7",
                         residues="A_1 A_2"),
            _catalog_row("A2", "p2", score="9", probability="0.6",
                         residues="A_1"),
            _catalog_row("A3", "p3", score="8", probability="0.5",
                         residues="A_1 A_2 A_3",
                         ligand="ZN(1ABC);POA(2DEF)"),
            _catalog_row("A4", "p4", score="7", probability="0.4"),
            _catalog_row("A5", "p5", score="6", probability="0.3"),
            _catalog_row("A7", "p7", score="5", probability="0.2"),
            _catalog_row("A9", "p9", score="4", probability="0.1"),
        ]),
    )
    _write(data / tle.CURATED, _table(CURATED_HEADER, [
        _curated_row("A4", ions="Zn", residues="A_4", overlap="2",
                     n_sources="1"),
        _curated_row("A7", ions="Cu", residues="A_7", overlap="1",
                     n_sources="1"),
        _curated_row("A9", ions="Mg", residues="A_9", overlap="1",
                     n_sources="1"),
    ]))
    _write(data / tle.PREDICTED, _table(PREDICTED_HEADER, [
        _predicted_row("A1", n_sites="0"),
        _predicted_row("A5", n_sites="2", tool="biometall",
                       confidence_rank="1"),
    ]))
    _write(data / tle.IDENTITY, _table(IDENTITY_HEADER, [
        _identity_row("A4", "p4", identity="0.95", coverage="0.90",
                      curated_join_allowed="True"),
        _identity_row("A7", "p7", identity="0.99", coverage="0.95",
                      curated_join_allowed="False"),
    ]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(GENES_HEADER, [
        _genes_row("p1", "tf1"),
        _genes_row("p2", "tf2"),
        _genes_row("p3", "tf3"),
        _genes_row("p4", "tf4"),
        _genes_row("p5", "tf5"),
        _genes_row("p6", "tf6"),
        _genes_row("p7", "tf7"),
        _genes_row("p9", "tf9"),
    ]))
    if with_holo:
        _write(data / tle.TF_LIGANDS, _table(HOLO_HEADER, [
            # holo con identidad: compite con metal_curated.
            _holo_row("tf4", "p4", "FAD", "cofactor", accession="A4",
                      identity="0.95", coverage="0.90",
                      curated_join_allowed="True"),
            # holo sin identidad: no se eleva y se informa.
            _holo_row("tf2", "p2", "FAD", "cofactor"),
        ]))
    return data, out


def _build(data: Path, out: Path, genome: str = GENOME, **config) -> dict:
    return tle.build(data, genome, out, **config)


def _by_key(rows: list[dict[str, str]]) -> dict[tuple[str, str],
                                                dict[str, str]]:
    return {(row["tf"], row["pocket_id"]): row for row in rows}


# ---------------------------------------------------------------------------
# Contrato y descubrimiento
# ---------------------------------------------------------------------------
def test_module_contract_and_status(tmp_path: Path):
    mod = get("tf_ligand_evidence")
    assert mod is not None
    assert mod.id == "tf_ligand_evidence"
    assert mod.scope == "catalog_species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert mod.category == "estructura"
    assert mod.docs == "modules/tf_ligand_evidence/README.md"
    assert {option.key for option in mod.options} == {
        "include_no_data", "include_pocket_only", "include_consensus",
        "include_alpha_fill", "include_holo", "require_curated_join",
        "min_identity",
    }
    assert tle.CONTRACT_COLUMNS == (
        "genome", "tf", "protein_id", "pocket_id", "ligand", "ligand_type",
        "metal", "source", "evidence", "claim_level", "status",
    )
    assert tle.STATES == (
        "holo_structure", "metal_curated", "metal_predicted",
        "ligand_alpha_fill", "ligand_candidate", "pocket_only", "no_data",
        "not_checked",
    )
    assert isinstance(mod.selftest(), str)
    assert "tf_ligand_evidence" in mod.selftest()

    missing = mod.status(tmp_path / "no_existe")
    assert not missing.available
    assert missing.reasons

    data, _ = _dataset(tmp_path)
    status = mod.status(data)
    assert status.available
    assert status.detail["metal_curated"] is True
    assert status.detail["metal_predictions"] is True
    assert status.detail["structure_identity"] is True
    assert status.detail["tf_ligands"] is False


# ---------------------------------------------------------------------------
# Prioridad y contrato de columnas
# ---------------------------------------------------------------------------
def test_priority_and_contract(tmp_path: Path):
    data, out = _dataset(tmp_path)
    result = _build(data, out)
    rows = result["rows"]
    assert len(rows) == 8
    assert list(rows[0]) == list(tle.CONTRACT_COLUMNS)
    by_key = _by_key(rows)

    # 1) consenso + bolsillo → ligand_candidate, no unión.
    candidate = by_key[("tf1", "A1:p1")]
    assert candidate["status"] == "ligand_candidate"
    assert candidate["claim_level"] == "ligand_candidate"
    assert candidate["ligand"] == "Arabinose"
    assert candidate["ligand_type"] == "metabolite"
    assert candidate["metal"] == ""
    assert "effector_consensus" in candidate["source"]
    assert "co-ocurrencia" in candidate["evidence"]
    assert "no demuestra union in vivo" in candidate["evidence"]

    # 5) solo geometría: pocket_only, sin ligando inventado.
    geometry = by_key[("tf2", "A2:p1")]
    assert geometry["status"] == "pocket_only"
    assert geometry["claim_level"] == "pocket_only"
    assert geometry["ligand"] == ""
    assert geometry["metal"] == ""
    assert geometry["ligand_type"] == ""
    assert "sin efector de consenso" in geometry["evidence"]

    # 3) ligando estructural del bolsillo → ligand_alpha_fill.
    alpha = by_key[("tf3", "A3:p1")]
    assert alpha["status"] == "ligand_alpha_fill"
    assert alpha["ligand"] == "ZN;POA"
    assert alpha["metal"] == "Zn"
    assert alpha["ligand_type"] == "mixed"
    assert "no es union medida" in alpha["evidence"]

    # 1) metal curado con identidad → metal_curated.
    curated = by_key[("tf4", "A4:p1")]
    assert curated["status"] == "metal_curated"
    assert curated["metal"] == "Zn"
    assert curated["ligand"] == "Zn"
    assert curated["ligand_type"] == "metal"
    assert "metal curado" in curated["evidence"]

    # 2) predicción → metal_predicted, ion no declarado no se inventa.
    predicted = by_key[("tf5", "A5:p1")]
    assert predicted["status"] == "metal_predicted"
    assert predicted["metal"] == ""
    assert predicted["ligand"] == ""
    assert predicted["ligand_type"] == "metal"
    assert "n_sites=2" in predicted["evidence"]
    assert "biometall" in predicted["evidence"]

    # 6) sin bolsillo → no_data; el consenso queda como contexto.
    no_pocket = by_key[("tf6", "")]
    assert no_pocket["status"] == "no_data"
    assert no_pocket["claim_level"] == ""
    assert no_pocket["ligand"] == ""
    assert "X" in no_pocket["evidence"]
    assert "no se eleva a ligand_candidate" in no_pocket["evidence"]
    assert no_pocket["source"] == (
        "effector_structure;pocket_catalog;effector_consensus")

    summary = result["summary"]
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["by_status"] == {
        "ligand_alpha_fill": 1,
        "ligand_candidate": 1,
        "metal_curated": 1,
        "metal_predicted": 3,
        "no_data": 1,
        "pocket_only": 1,
    }
    assert summary["n_rows"] == 8
    assert summary["n_tfs"] == 8
    assert summary["n_tfs_with_pocket"] == 7
    assert summary["n_tfs_with_ligand"] == 5
    assert summary["n_tfs_with_metal"] == 4
    assert summary["n_consensus_tfs"] == 2
    assert summary["n_consensus_without_pocket"] == 1
    assert summary["columns"] == list(tle.CONTRACT_COLUMNS)
    assert summary["priority"] == list(tle.STATES)


# ---------------------------------------------------------------------------
# Reglas de pocket_only, metal curado y consenso
# ---------------------------------------------------------------------------
def test_pocket_only_never_becomes_candidate_without_effector(
        tmp_path: Path):
    data, out = _dataset(tmp_path)
    rows = _by_key(_build(data, out)["rows"])
    row = rows[("tf2", "A2:p1")]
    assert row["status"] == "pocket_only"
    assert row["ligand"] == ""
    assert "efector_consensus" not in row["source"]
    assert "efector_consensus" not in row["evidence"]
    # Un efector vacío no cuenta como efector.
    assert all(
        candidate["pocket_id"]
        for candidate in _build(data, out)["rows"]
        if candidate["status"] == "ligand_candidate")


def test_curated_metal_requires_identity_and_join(tmp_path: Path):
    data, out = _dataset(tmp_path)
    result = _build(data, out)
    rows = _by_key(result["rows"])

    curated = rows[("tf4", "A4:p1")]
    assert curated["status"] == "metal_curated"
    assert curated["metal"] == "Zn"

    # curated_join_allowed=False impide elevar.
    blocked = rows[("tf7", "A7:p1")]
    assert blocked["status"] == "metal_predicted"
    assert blocked["metal"] == "Cu"
    assert "curated_join_allowed=False" in blocked["evidence"]
    assert "degradado a metal_predicted" in blocked["evidence"]

    # Sin identidad tampoco se eleva.
    no_identity = rows[("tf9", "A9:p1")]
    assert no_identity["status"] == "metal_predicted"
    assert no_identity["metal"] == "Mg"
    assert "sin identidad" in no_identity["evidence"]
    assert "degradado a metal_predicted" in no_identity["evidence"]

    assert result["summary"]["n_curated_downgraded"] == 2

    # min_identity degrada tf4; relajar el join curado eleva tf7.
    strict = _by_key(_build(data, out, min_identity=0.99)["rows"])
    assert strict[("tf4", "A4:p1")]["status"] == "metal_predicted"
    relaxed = _by_key(
        _build(data, out, require_curated_join=False)["rows"])
    assert relaxed[("tf7", "A7:p1")]["status"] == "metal_curated"


def test_alpha_fill_and_options(tmp_path: Path):
    data, out = _dataset(tmp_path)
    assert _by_key(_build(data, out)["rows"])[
        ("tf3", "A3:p1")]["status"] == "ligand_alpha_fill"

    without_alpha = _by_key(
        _build(data, out, include_alpha_fill=False)["rows"])
    assert without_alpha[("tf3", "A3:p1")]["status"] == "pocket_only"

    without_consensus = _by_key(
        _build(data, out, include_consensus=False)["rows"])
    assert without_consensus[("tf1", "A1:p1")]["status"] == "pocket_only"

    without_geometry = _build(data, out, include_pocket_only=False)
    assert "tf2" not in {row["tf"] for row in without_geometry["rows"]
                         if row["status"] == "pocket_only"}
    # El TF sin filas visibles pasa a no_data, no desaparece por defecto.
    by_key = _by_key(without_geometry["rows"])
    assert by_key[("tf2", "")]["status"] == "no_data"
    assert "geometria excluida" in by_key[("tf2", "")]["evidence"]

    without_state = _build(data, out, include_no_data=False)
    assert "tf6" not in {row["tf"] for row in without_state["rows"]}


# ---------------------------------------------------------------------------
# no_data versus not_checked
# ---------------------------------------------------------------------------
def test_no_data_and_not_checked(tmp_path: Path):
    data, out = _dataset(tmp_path)
    rows = _by_key(_build(data, out)["rows"])
    assert rows[("tf6", "")]["status"] == "no_data"

    # g2 no tiene effector_structure con cobertura: queda not_checked.
    _write(
        out / tle.EFFECTOR_STRUCTURE_DIR / "g2"
        / tle.EFFECTOR_STRUCTURE_TABLE,
        _table(ES_HEADER, [
            _es_row("tf7", "p7", "", evidence="sin cobertura",
                    status="not_checked", genome="g2"),
        ]),
    )
    g2 = _build(data, out, genome="g2")
    assert g2["rows"][0]["status"] == "not_checked"
    assert g2["rows"][0]["claim_level"] == ""
    assert "no se comprobó" in g2["rows"][0]["evidence"]


# ---------------------------------------------------------------------------
# Catálogo holo opcional
# ---------------------------------------------------------------------------
def test_holo_structure_optional(tmp_path: Path):
    data, out = _dataset(tmp_path, with_holo=True)
    result = _build(data, out)
    holo = [row for row in result["rows"]
            if row["status"] == "holo_structure"]
    assert len(holo) == 1
    assert holo[0]["tf"] == "tf4"
    assert holo[0]["ligand"] == "FAD"
    assert holo[0]["ligand_type"] == "cofactor"
    assert holo[0]["metal"] == ""
    assert "tf_ligands" in holo[0]["source"]
    assert result["summary"]["by_status"].get("holo_structure") == 1

    # El holo sin identidad no se eleva; el bolsillo se conserva.
    tf2 = _by_key(result["rows"])[("tf2", "A2:p1")]
    assert tf2["status"] == "pocket_only"
    assert "holo curado sin identidad" in tf2["evidence"]
    assert result["summary"]["n_holo_degraded"] == 1

    without_holo = _build(data, out, include_holo=False)
    assert "holo_structure" not in without_holo["summary"]["by_status"]


# ---------------------------------------------------------------------------
# Ejecución, archivos y red
# ---------------------------------------------------------------------------
def test_run_writes_table_and_summary_without_touching_data(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    data, out = _dataset(tmp_path)
    mod = get("tf_ligand_evidence")
    assert mod is not None
    before = _tree_bytes(data)

    def no_network(*args, **kwargs):
        raise AssertionError("el módulo no debe abrir red")

    monkeypatch.setattr(socket, "socket", no_network)

    ctx = RunContext(data_root=data, out_root=out, config=mod.defaults())
    result = mod.run(ctx, GENOME)
    assert result.ok, result.error
    table = result.outputs["table"]
    summary_path = result.outputs["summary"]
    assert table == out / "tf_ligand_evidence" / GENOME \
        / "tf_ligand_edges.tsv"
    assert summary_path.exists()
    rows = _read(table)
    assert len(rows) == 8
    assert list(rows[0]) == list(tle.CONTRACT_COLUMNS)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["module"] == "tf_ligand_evidence"
    assert summary["inputs"]["effector_structure"]["present"] is True
    assert summary["inputs"]["tf_ligands"]["present"] is False
    assert result.metrics["n_ligand_candidate"] == 1
    assert result.metrics["n_pocket_only"] == 1
    assert _tree_bytes(data) == before


def test_build_rejects_missing_inputs(tmp_path: Path):
    data, out = _dataset(tmp_path)
    with pytest.raises(ValueError):
        _build(data, out, genome="")
    with pytest.raises(ValueError):
        _build(data, out, genome="../fuera")
    with pytest.raises(FileNotFoundError):
        _build(data, out, genome="no_existe")
    with pytest.raises(FileNotFoundError):
        tle.build(data, GENOME, None)


def test_parsers_and_identity_status():
    assert tle.format_metals("ZN;FE2+") == "Zn;Fe"
    assert tle.format_metals("zinc;magnesium") == "Zn;Mg"
    assert tle.format_metals("not_available") == ""
    assert tle.parse_ligand_codes("ZN(1ABC);POA(2DEF)") == [
        ("ZN", "1ABC"), ("POA", "2DEF")]
    assert tle.parse_ligand_codes("HOH;ZN") == [("ZN", "")]
    assert tle.parse_ligand_codes("not_available") == []
    assert tle.normalize_ligand_type("Metabolite") == "metabolite"
    assert tle.normalize_ligand_type("") == "unknown"
    assert tle.identity_status(
        {"identity": "0.95", "curated_join_allowed": "True"})[0] is True
    ok, reason = tle.identity_status(
        {"identity": "", "curated_join_allowed": "True"})
    assert ok is False and "sin identidad" in reason
    ok, reason = tle.identity_status(
        {"identity": "0.0", "curated_join_allowed": "True"})
    assert ok is False and "no utilizable" in reason
    ok, reason = tle.identity_status(
        {"identity": "0.95", "curated_join_allowed": "False"})
    assert ok is False and "curated_join_allowed=False" in reason
    ok, reason = tle.identity_status(
        {"identity": "0.50", "curated_join_allowed": "True"},
        min_identity=0.90)
    assert ok is False and "min_identity" in reason
