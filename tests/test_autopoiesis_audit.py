"""Pruebas del módulo ``modules/autopoiesis_audit``.

Todas las pruebas sintéticas usan ``tmp_path``: no tocan ``data/`` ni ``out/``
del proyecto ni usan red. Hay un smoke opcional de K-12 y B. subtilis que se
omite si faltan los datos locales.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.autopoiesis_audit import build_audit

GENOME = "g1"
PROJECT_ROOT = Path(__file__).resolve().parents[1]

SUBSYSTEMS = (
    "precursor_metabolism",
    "energy_redox",
    "membrane_transport",
    "information",
    "regulation_homeostasis",
    "repair_replication",
)
STATUSES = ("self_maintaining", "partial", "requires_environment", "unknown")
SUBSYSTEM_COLUMNS = ("genome", "subsystem", "component", "status",
                     "missing", "evidence")
SUMMARY_COLUMNS = ("genome", "subsystem", "n_components", "n_present",
                   "n_missing", "status", "notes")
FORBIDDEN_WORDS = ("no_autopoi", "no autopoi", "no_autopoietic", "absent",
                   "closed", "confirmed", "cerrado")

#: Cobertura GO sintética mínima para que ``information`` sea
#: ``self_maintaining``: (término, nº de genes únicos).
INFORMATION_GO = (
    ("GO:0006260", 10),   # dna_replication (mín. 10)
    ("GO:0006351", 10),   # rna_transcription (mín. 10)
    ("GO:0006412", 10),   # translation_ribosome (mín. 10)
    ("GO:0006418", 3),    # trna_aminoacylation (mín. 3)
    ("GO:0006457", 5),    # protein_folding (mín. 5)
)

ESSENTIAL_COLUMNS = ("map_id", "pathway", "tier",
                     "biosynthesis_vs_degradation", "exception",
                     "medium_dependence")
TARGET_COLUMNS = ("map_id", "pathway", "tier", "target", "rhea", "ec",
                  "known_exception", "transport")
EDGE_COLUMNS = ("genome", "gene", "protein_id", "ec", "rhea_id",
                "reaction_id", "direction", "metabolite", "role", "source",
                "evidence", "status")
GENE_COLUMNS = ("genome", "gene_id", "gene_name", "product", "ec")
GO_COLUMNS = ("genome", "gene_id", "protein_id", "source", "evidence",
              "aspect", "term_id", "term_name")
TRANSPORT_COLUMNS = ("genome", "gene", "protein_id", "metabolite",
                     "direction", "transporter_family", "score", "reasons",
                     "source", "evidence", "claim_level", "status")
CURATED_TRANSPORT_COLUMNS = ("genome", "metabolite", "chebi",
                             "transport_status", "transport_rhea",
                             "transporter_acc", "gene", "organism", "source",
                             "evidence", "confidence")
KEGG_COLUMNS = ("pathway_id", "pathway_name", "rhea")
PARTICIPANT_COLUMNS = ("# RHEA_ID", "DIRECTION_TYPE", "ROLE", "CHEBI_ID",
                       "TRANSPORT", "MASTER_ID")


# ---------------------------------------------------------------------------
# Utilidades de fixture
# ---------------------------------------------------------------------------
def _write_tsv(path: Path, columns, rows) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _pathway(map_id: str = "map00230", name: str = "Purine metabolism",
             bvd: str = "biosynthesis", tier: str = "core",
             exception: str = "") -> dict[str, str]:
    return {"map_id": map_id, "pathway": name, "tier": tier,
            "biosynthesis_vs_degradation": bvd, "exception": exception,
            "medium_dependence": "defined_mineral"}


def _target(target: str = "dATP", rhea: str = "RHEA:900",
            ec: str = "", map_id: str = "map00230",
            name: str = "Purine metabolism", tier: str = "core",
            exception: str = "") -> dict[str, str]:
    return {"map_id": map_id, "pathway": name, "tier": tier,
            "target": target, "rhea": rhea, "ec": ec,
            "known_exception": exception, "transport": ""}


def _edge(rhea: str = "RHEA:900", gene: str = "purA",
          ec: str = "") -> dict[str, str]:
    return {"genome": GENOME, "gene": gene, "protein_id": f"{gene}_P",
            "ec": ec, "rhea_id": rhea, "reaction_id": rhea,
            "direction": "UN", "metabolite": "dATP", "role": "products",
            "source": "test", "evidence": "test", "status": "ok"}


def _gene(name: str = "neutral_1", product: str = "unknown protein",
          ec: str = "") -> dict[str, str]:
    return {"genome": GENOME, "gene_id": f"{GENOME}_{name}",
            "gene_name": name, "product": product, "ec": ec}


def _go_row(gene_id: str, term_id: str) -> dict[str, str]:
    return {"genome": GENOME, "gene_id": gene_id,
            "protein_id": gene_id, "source": "test.gaf", "evidence": "IEA",
            "aspect": "F", "term_id": term_id, "term_name": "test term"}


def _information_go_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    counter = 0
    for term, count in INFORMATION_GO:
        for _ in range(count):
            counter += 1
            rows.append(_go_row(f"go_gene_{counter}", term))
    # Sufijo "_transcribed": no debe duplicar el mismo gen.
    for index in (1, 2, 3):
        rows.append(_go_row(f"go_gene_{index}_transcribed", "GO:0006260"))
    return rows


def _transport_row(metabolite: str, direction: str = "import_candidate",
                   gene: str = "transport_gene") -> dict[str, str]:
    return {"genome": GENOME, "gene": gene, "protein_id": f"{gene}_P",
            "metabolite": metabolite, "direction": direction,
            "transporter_family": "MFS", "score": "0.9",
            "reasons": "test", "source": "test", "evidence": "test",
            "claim_level": "soft_inference", "status": "ok"}


def _project(tmp_path: Path, *,
             pathways: list[dict[str, str]] | None = None,
             targets: list[dict[str, str]] | None = None,
             edges: list[dict[str, str]] | None = None,
             genes: list[dict[str, str]] | None = None,
             go: list[dict[str, str]] | None = None,
             transport: list[dict[str, str]] | None = None,
             kegg: list[dict[str, str]] | None = None,
             boundaries: dict | None = None,
             curated_transport: list[dict[str, str]] | None = None,
             participants: list[dict[str, str]] | None = None,
             chebi_names: list[tuple[str, str]] | None = None,
             genome: str = GENOME) -> tuple[Path, Path]:
    """Crea un proyecto sintético; devuelve ``(data_root, out_root_proyecto)``."""
    project = tmp_path / "proj"
    data = project / "data"
    catalog = project / "out"
    if pathways is not None:
        _write_tsv(data / "metabolism" / "essential"
                   / "essential_pathways.tsv", ESSENTIAL_COLUMNS, pathways)
    if targets is not None:
        _write_tsv(data / "metabolism" / "essential"
                   / "essential_priority_targets.tsv", TARGET_COLUMNS, targets)
    if edges is not None:
        _write_tsv(catalog / "metabolic_edges" / genome
                   / "reaction_metabolite.tsv", EDGE_COLUMNS, edges)
    if genes is not None:
        _write_tsv(data / "regulation" / genome / "genes.tsv",
                   GENE_COLUMNS, genes)
    if go is not None:
        _write_tsv(data / "labels" / "gene_evidence" / f"{genome}.tsv",
                   GO_COLUMNS, go)
    if transport is not None:
        _write_tsv(catalog / "transport_inference" / genome
                   / "transport_inference.tsv", TRANSPORT_COLUMNS, transport)
    if kegg is not None:
        _write_tsv(data / "kegg" / "pathway_reactions.tsv", KEGG_COLUMNS, kegg)
    if boundaries is not None:
        path = data / "metabolism" / "boundaries.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(boundaries, ensure_ascii=False, indent=2),
                        encoding="utf-8")
    if curated_transport is not None:
        _write_tsv(data / "metabolism" / "transport_curated.tsv",
                   CURATED_TRANSPORT_COLUMNS, curated_transport)
    if participants is not None:
        _write_tsv(data / "metabolism" / "tsv" / "rhea_participants.tsv",
                   PARTICIPANT_COLUMNS, participants)
    if chebi_names is not None:
        path = data / "metabolism" / "tsv" / "chebiId_name.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("\n".join(f"{chebi}\t {name}"
                                  for chebi, name in chebi_names) + "\n",
                        encoding="utf-8")
    return data, catalog


def _context(data: Path, out: Path, config: dict | None = None) -> RunContext:
    return RunContext(data_root=data, out_root=out, config=dict(config or {}),
                      log=lambda _message: None)


def _run(tmp_path: Path, *, config: dict | None = None,
         out_name: str = "run", **fixture) -> tuple:
    """Crea un proyecto sintético, ejecuta el módulo y devuelve las rutas."""
    module = get("autopoiesis_audit")
    assert module is not None
    data, _catalog = _project(tmp_path, **fixture)
    out = tmp_path / out_name
    ctx = _context(data, out, module.config(config or {}))
    result = module.run(ctx, GENOME)
    folder = out / "autopoiesis_audit" / GENOME
    return result, folder, data


def _component_rows(folder: Path) -> list[dict[str, str]]:
    return _read_tsv(folder / "autopoiesis_subsystems.tsv")


def _summary_rows(folder: Path) -> list[dict[str, str]]:
    return _read_tsv(folder / "autopoiesis_summary.tsv")


def _summary_by_subsystem(folder: Path) -> dict[str, dict[str, str]]:
    return {row["subsystem"]: row for row in _summary_rows(folder)}


# ---------------------------------------------------------------------------
# 1. Contrato, autoprueba y estado
# ---------------------------------------------------------------------------
def test_modulo_registrado_y_contrato_exacto() -> None:
    module = get("autopoiesis_audit")
    assert module is not None
    assert module.id == "autopoiesis_audit"
    assert module.name == "Auditoría de autopoiesis"
    assert module.order == 94
    assert module.category == "metabolismo"
    assert module.scope == "species"
    assert module.modes == ("species",)
    assert module.version == "0.1.0"
    assert module.experimental is True
    assert module.input_kind == "genome"
    assert module.deliverable == "autopoiesis_subsystems"
    assert module.docs == "modules/autopoiesis_audit/README.md"
    assert module.consumes == (
        "genes", "metabolic_edges", "transport_inference",
        "regulatory_network", "tf_candidates", "membrane",
    )
    assert module.produces == ("autopoiesis_subsystems",
                               "autopoiesis_summary")
    assert module.deliverable in module.produces
    options = {option.key: option for option in module.options}
    assert set(options) == {"include_go", "include_environment",
                            "max_components"}
    assert options["include_go"].kind == "bool"
    assert options["include_go"].default is True
    assert options["include_environment"].kind == "bool"
    assert options["include_environment"].default is True
    assert options["max_components"].kind == "int"
    assert options["max_components"].default == 0
    assert options["max_components"].min == 0
    assert options["max_components"].max == 10000
    assert module.contract()["deliverable"] == "autopoiesis_subsystems"
    # Autoprueba rápida y sin datos del proyecto.
    message = module.selftest()
    assert isinstance(message, str) and message
    assert "OK" in message
    # status_fn no falla sin datos: el módulo puede degradar a unknown.
    status = module.status(Path("/ruta/que/no/existe"))
    assert status.available is False
    status = module.status(Path(__file__).resolve().parent)
    assert hasattr(status, "available")


# ---------------------------------------------------------------------------
# 2. Columnas exactas, rutas de salida y seis subsistemas
# ---------------------------------------------------------------------------
def test_columnas_exactas_y_seis_subsistemas(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        pathways=[_pathway()],
        targets=[_target()],
        edges=[_edge()],
        genes=[_gene()],
    )
    assert result.ok, result.error
    assert result.outputs["subsystems"] == folder / "autopoiesis_subsystems.tsv"
    assert result.outputs["summary"] == folder / "autopoiesis_summary.tsv"
    assert result.outputs["json"].exists()
    assert folder == tmp_path / "run" / "autopoiesis_audit" / GENOME
    assert folder.is_dir()

    with (folder / "autopoiesis_subsystems.tsv").open(encoding="utf-8") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    assert tuple(header) == SUBSYSTEM_COLUMNS
    with (folder / "autopoiesis_summary.tsv").open(encoding="utf-8") as fh:
        header = next(csv.reader(fh, delimiter="\t"))
    assert tuple(header) == SUMMARY_COLUMNS

    components = _component_rows(folder)
    summary = _summary_rows(folder)
    assert {row["subsystem"] for row in components} == set(SUBSYSTEMS)
    assert [row["subsystem"] for row in summary] == list(SUBSYSTEMS)
    assert len(summary) == len(SUBSYSTEMS)
    for row in summary:
        subset = [component for component in components
                  if component["subsystem"] == row["subsystem"]]
        assert int(row["n_components"]) == len(subset)
        assert int(row["n_present"]) == sum(
            1 for component in subset
            if component["status"] == "self_maintaining")
        assert int(row["n_missing"]) == (int(row["n_components"])
                                         - int(row["n_present"]))
        assert row["status"] in STATUSES
    assert result.metrics["n_components"] == len(components)


# ---------------------------------------------------------------------------
# 3. Subsistema completo (precursor y información)
# ---------------------------------------------------------------------------
def test_subsistema_completo_self_maintaining(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        pathways=[_pathway()],
        targets=[_target(target="dATP", rhea="RHEA:900")],
        edges=[_edge(rhea="RHEA:900")],
        go=_information_go_rows(),
    )
    assert result.ok, result.error
    summary = _summary_by_subsystem(folder)
    assert summary["precursor_metabolism"]["status"] == "self_maintaining"
    assert summary["precursor_metabolism"]["n_present"] == "1"
    assert summary["information"]["status"] == "self_maintaining"
    assert summary["information"]["n_present"] == "5"
    components = {row["component"]: row for row in _component_rows(folder)}
    assert components["dna_replication"]["status"] == "self_maintaining"
    assert components["dna_replication"]["missing"] == ""
    # El sufijo ``_transcribed`` no duplica genes en el conteo GO.
    assert "genes_with_terms=10" in components["dna_replication"]["evidence"]
    assert "genes_with_terms=3" in components["trna_aminoacylation"]["evidence"]


# ---------------------------------------------------------------------------
# 4. Subsistema parcial
# ---------------------------------------------------------------------------
def test_subsistema_parcial_sin_suministro(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        pathways=[_pathway()],
        targets=[
            _target(target="dATP", rhea="RHEA:1"),
            _target(target="GTP", rhea="RHEA:2"),
            _target(target="CTP", rhea="RHEA:3"),
        ],
        edges=[_edge(rhea="RHEA:1"), _edge(rhea="RHEA:2", gene="purB")],
        genes=[_gene()],
    )
    assert result.ok, result.error
    components = [row for row in _component_rows(folder)
                  if row["subsystem"] == "precursor_metabolism"]
    assert len(components) == 1
    component = components[0]
    assert component["status"] == "partial"
    assert "CTP" in component["missing"]
    assert "no_demostrado=true" in component["missing"]
    summary = _summary_by_subsystem(folder)["precursor_metabolism"]
    assert summary["status"] == "partial"
    assert summary["n_components"] == "1"
    assert summary["n_present"] == "0"
    assert summary["n_missing"] == "1"


# ---------------------------------------------------------------------------
# 5. requires_environment por transporte inferido
# ---------------------------------------------------------------------------
def test_requires_environment_por_transporte_inferido(tmp_path: Path) -> None:
    fixture = dict(
        pathways=[_pathway()],
        targets=[_target(target="L-alanine", rhea="RHEA:10")],
        edges=[],
        genes=[_gene()],
        transport=[_transport_row("L-alanine")],
    )
    result, folder, _data = _run(tmp_path, **fixture)
    assert result.ok, result.error
    component = _component_rows(folder)[0]
    assert component["status"] == "requires_environment"
    assert "cubiertas_por_entorno" in component["missing"]
    assert "L-alanine" in component["missing"]
    summary = _summary_by_subsystem(folder)["precursor_metabolism"]
    assert summary["status"] == "requires_environment"

    # Con include_environment=false no se usa el suministro del entorno.
    module = get("autopoiesis_audit")
    data, _catalog = _project(tmp_path / "sin_entorno", **fixture)
    out = tmp_path / "sin_entorno" / "run"
    result = module.run(
        _context(data, out, module.config({"include_environment": False})),
        GENOME)
    assert result.ok, result.error
    component = [row for row in _component_rows(out / "autopoiesis_audit"
                                                / GENOME)
                 if row["subsystem"] == "precursor_metabolism"][0]
    assert component["status"] == "unknown"
    assert "requires_environment" not in component["status"]
    assert "environment=off" in component["evidence"]


# ---------------------------------------------------------------------------
# 6. requires_environment por medio declarado (sin filas de transporte)
# ---------------------------------------------------------------------------
def test_requires_environment_por_medio_declarado(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        pathways=[_pathway()],
        targets=[_target(target="L-alanine", rhea="RHEA:10")],
        edges=[],
        genes=[_gene()],
        boundaries={"sources": ["L-alanine", "D-Glucose", "Ammonium"],
                    "targets": {}},
    )
    assert result.ok, result.error
    component = _component_rows(folder)[0]
    assert component["status"] == "requires_environment"
    assert "boundaries" in component["evidence"]
    summary = _summary_by_subsystem(folder)["precursor_metabolism"]
    assert summary["status"] == "requires_environment"
    assert "mineral_definido" in summary["notes"]
    assert "no_validada_experimentalmente" in summary["notes"]


# ---------------------------------------------------------------------------
# 7. Sin datos: ok=False; solo genes: unknown sin negar función
# ---------------------------------------------------------------------------
def test_sin_fuentes_no_hay_nada_que_auditar(tmp_path: Path) -> None:
    module = get("autopoiesis_audit")
    data = tmp_path / "data_vacio"
    data.mkdir()
    result = module.run(_context(data, tmp_path / "out"), GENOME)
    assert result.ok is False
    assert result.error and "Nada que auditar" in result.error


def test_solo_genes_reporta_unknown_sin_negar(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        genes=[_gene("neutral_1"), _gene("neutral_2")],
    )
    assert result.ok, result.error
    summary = _summary_rows(folder)
    assert [row["subsystem"] for row in summary] == list(SUBSYSTEMS)
    assert {row["status"] for row in summary} == {"unknown"}
    components = _component_rows(folder)
    assert {row["status"] for row in components} == {"unknown"}
    text = ((folder / "autopoiesis_summary.tsv").read_text(encoding="utf-8")
            + (folder / "autopoiesis_subsystems.tsv").read_text(
                encoding="utf-8"))
    lowered = text.casefold()
    for word in FORBIDDEN_WORDS:
        assert word not in lowered, f"el estado niega la función: {word!r}"
    assert result.outputs["json"].exists()


# ---------------------------------------------------------------------------
# 8. Sin score global y vocabulario cerrado
# ---------------------------------------------------------------------------
def test_sin_score_global_ni_vocabulario_abierto(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        pathways=[_pathway()],
        targets=[_target(target="dATP", rhea="RHEA:1"),
                 _target(target="GTP", rhea="RHEA:2")],
        edges=[_edge(rhea="RHEA:1")],
        genes=[_gene()],
    )
    assert result.ok, result.error
    components = _component_rows(folder)
    summary = _summary_rows(folder)
    for row in components + summary:
        assert "score" not in " ".join(row).casefold()
        assert row["status"] in STATUSES
        assert row["subsystem"] in SUBSYSTEMS
    assert [row["subsystem"] for row in summary] == list(SUBSYSTEMS)
    # No hay fila agregada de genoma con un estado global.
    assert all(row["subsystem"] for row in summary)
    assert len(summary) == len(SUBSYSTEMS)
    payload = json.loads(result.outputs["json"].read_text(encoding="utf-8"))
    assert payload["global_status"] == "not_declared_without_condition"
    assert payload["n_subsystems"] == len(SUBSYSTEMS)
    assert set(payload["subsystems"]) == set(SUBSYSTEMS)
    as_text = json.dumps(payload, ensure_ascii=False).casefold()
    assert "autopoietic_score" not in as_text
    assert '"score"' not in as_text
    # Celdas acotadas y sin tabs/saltos.
    for row in components:
        assert len(row["evidence"]) <= 300
        assert len(row["missing"]) <= 300
        for value in row.values():
            assert "\t" not in value and "\n" not in value


# ---------------------------------------------------------------------------
# 9. Toda ausencia es partial/requires_environment/unknown
# ---------------------------------------------------------------------------
def test_ausencias_nunca_se_declaran_cerradas(tmp_path: Path) -> None:
    result, folder, _data = _run(
        tmp_path,
        pathways=[_pathway()],
        targets=[_target(target="dATP", rhea="RHEA:1"),
                 _target(target="GTP", rhea="RHEA:2")],
        edges=[_edge(rhea="RHEA:1")],
        genes=[_gene()],
    )
    assert result.ok, result.error
    components = _component_rows(folder)
    non_self = [row for row in components
                if row["status"] != "self_maintaining"]
    assert non_self
    for row in non_self:
        assert row["status"] in {"partial", "requires_environment", "unknown"}
    for row in components:
        assert row["status"] in STATUSES
    text = (folder / "autopoiesis_subsystems.tsv").read_text(
        encoding="utf-8").casefold()
    for word in FORBIDDEN_WORDS:
        assert word not in text, word
    # ``missing`` nunca dice «confirmado»/«cerrado»: es «no demostrado» o una
    # cobertura del entorno declarada.
    for row in non_self:
        missing = row["missing"].casefold()
        assert any(token in missing for token in (
            "no_demostrado", "ausencia_no_demostrada", "cubiertas_por_entorno",
            "not_checked")), row


# ---------------------------------------------------------------------------
# 10. Genoma inválido
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("genome", ["", "..", "../x", "a/b", "a\\b",
                                    "x" * 129, "a b", ".oculto"])
def test_genoma_invalido_es_error(tmp_path: Path, genome: str) -> None:
    module = get("autopoiesis_audit")
    data = tmp_path / "data"
    data.mkdir()
    result = module.run(_context(data, tmp_path / "out"), genome)
    assert result.ok is False
    assert result.error


# ---------------------------------------------------------------------------
# 11. Determinismo
# ---------------------------------------------------------------------------
def test_determinismo_mismos_bytes(tmp_path: Path) -> None:
    module = get("autopoiesis_audit")
    fixture = dict(
        pathways=[_pathway()],
        targets=[_target(target="dATP", rhea="RHEA:1"),
                 _target(target="GTP", rhea="RHEA:2")],
        edges=[_edge(rhea="RHEA:1")],
        genes=[_gene()],
        go=_information_go_rows(),
        transport=[_transport_row("GTP")],
        boundaries={"sources": ["D-Glucose", "Ammonium", "Sulfate"],
                    "targets": {}},
    )
    data, _catalog = _project(tmp_path / "determinismo", **fixture)
    outputs = []
    for name in ("run_a", "run_b"):
        out = tmp_path / "determinismo" / name
        result = module.run(_context(data, out, module.config({})), GENOME)
        assert result.ok, result.error
        outputs.append(out / "autopoiesis_audit" / GENOME)
    for filename in ("autopoiesis_subsystems.tsv", "autopoiesis_summary.tsv",
                     "summary.json"):
        first = (outputs[0] / filename).read_bytes()
        second = (outputs[1] / filename).read_bytes()
        assert first == second, f"{filename} no es determinista"


# ---------------------------------------------------------------------------
# 12. Opción max_components: trunca y avisa
# ---------------------------------------------------------------------------
def test_max_components_trunca_y_avisa(tmp_path: Path) -> None:
    module = get("autopoiesis_audit")
    pathways = [
        _pathway("map00230", "Purine metabolism"),
        _pathway("map00240", "Pyrimidine metabolism"),
        _pathway("map00790", "Folate biosynthesis"),
    ]
    targets = [
        _target(map_id="map00230", target="dATP", rhea="RHEA:1"),
        _target(map_id="map00240", target="CTP", rhea="RHEA:2"),
        _target(map_id="map00790", target="folate", rhea="RHEA:3"),
    ]
    edges = [_edge(rhea="RHEA:1"), _edge(rhea="RHEA:2"),
             _edge(rhea="RHEA:3")]
    data, _catalog = _project(tmp_path, pathways=pathways, targets=targets,
                              edges=edges, genes=[_gene()])
    out = tmp_path / "run"
    result = module.run(
        _context(data, out, module.config({"max_components": 1})), GENOME)
    assert result.ok, result.error
    folder = out / "autopoiesis_audit" / GENOME
    summary = _summary_rows(folder)
    assert all(int(row["n_components"]) <= 1 for row in summary)
    assert any("max_components=1" in warning for warning in result.warnings)
    payload = json.loads(result.outputs["json"].read_text(encoding="utf-8"))
    assert payload["truncated_subsystems"]
    assert "precursor_metabolism" in payload["truncated_subsystems"]


def test_config_estricta_rechaza_desconocidas_y_bools_raros(tmp_path: Path):
    module = get("autopoiesis_audit")
    with pytest.raises(ValueError):
        module.config({"no_existe": 1})
    bad_bool = module.run(
        RunContext(tmp_path, tmp_path / "out",
                   {**module.config({}), "include_go": "quizá"},
                   log=lambda _message: None), GENOME)
    assert bad_bool.ok is False
    assert "booleano" in (bad_bool.error or "")
    unknown = module.run(
        RunContext(tmp_path, tmp_path / "out",
                   {**module.config({}), "no_existe": 1},
                   log=lambda _message: None), GENOME)
    assert unknown.ok is False
    assert "opciones desconocidas" in (unknown.error or "")


# ---------------------------------------------------------------------------
# Smoke opcional con datos reales (K-12 y B. subtilis)
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("genome", ["ecoli_k12", "subtilis"])
def test_smoke_real_k12_y_subtilis(tmp_path: Path, genome: str) -> None:
    data = PROJECT_ROOT / "data"
    if not (data / "regulation" / genome / "genes.tsv").is_file():
        pytest.skip(f"faltan datos locales de {genome}")
    module = get("autopoiesis_audit")
    out = tmp_path / "out"
    result = module.run(
        RunContext(data_root=data, out_root=out, config=module.config({}),
                   log=lambda _message: None), genome)
    assert result.ok, result.error
    folder = out / "autopoiesis_audit" / genome
    for key in ("subsystems", "summary", "json"):
        assert result.outputs[key].exists(), key
    summary = _summary_rows(folder)
    components = _component_rows(folder)
    assert [row["subsystem"] for row in summary] == list(SUBSYSTEMS)
    assert {row["subsystem"] for row in components} == set(SUBSYSTEMS)
    assert all(row["status"] in STATUSES for row in summary + components)
    # Las salidas van siempre al out_root dado (aquí tmp_path), no al proyecto.
    for path in result.outputs.values():
        assert str(path).startswith(str(tmp_path))
