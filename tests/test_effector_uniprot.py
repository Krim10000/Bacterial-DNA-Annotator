"""Pruebas sintéticas de ``modules.effector_uniprot``.

No usan red, no leen ``data/`` del proyecto y no ejecutan alineamientos,
docking ni CASES. Construyen sus propios TSV en ``tmp_path``.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.effector_uniprot import module as eu

UNIPROT_HEADER = (
    "taxid\torganismo\ttf\tefector\tconfianza\taccesion\tsnippet\tfuente"
)
CANDIDATE_HEADER = (
    "genome\tprotein_id\tgene\ttf_candidate\tstatus\tdiamond_tf\t"
    "diamond_pident\tdiamond_target\tcomponent_evidence"
)
GENOME = "g1"


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _uniprot(rows: list[str]) -> str:
    return UNIPROT_HEADER + "\n" + "\n".join(rows) + "\n"


def _candidates(rows: list[str]) -> str:
    return CANDIDATE_HEADER + "\n" + "\n".join(rows) + "\n"


def _candidate(
    *,
    genome: str = GENOME,
    protein_id: str = "p1",
    gene: str = "argR",
    candidate: str = "yes",
    status: str = "candidate",
    diamond_tf: str = "no",
    pident: str = "",
    diamond_target: str = "",
    component_evidence: str = "",
) -> str:
    return "\t".join([
        genome, protein_id, gene, candidate, status, diamond_tf, pident,
        diamond_target, component_evidence,
    ])


def _row(
    *,
    taxid: str = "83558",
    organism: str = "Chlamydia pneumoniae TW-183",
    tf: str = "argR",
    effector: str = "arginine",
    confidence: str = "media",
    accession: str = "Q9Z8Z1",
    snippet: str = "FUNCTION: Regulates arginine biosynthesis genes.",
    source: str = "uniprot_text",
) -> str:
    return "\t".join([
        taxid, organism, tf, effector, confidence, accession, snippet, source,
    ])


def _make_root(
    tmp_path: Path,
    *,
    uniprot: str | None = None,
    candidates: str | None = None,
    functional: str | None = None,
    go: dict[str, str] | None = None,
    genome: str = GENOME,
) -> Path:
    root = tmp_path / "data"
    if uniprot is not None:
        _write(root / eu.UNIPROT_PATH, uniprot)
    if candidates is not None:
        _write(root / "tf_candidates" / genome / "tf_candidates.tsv",
               candidates)
    if functional is not None:
        _write(root / "annotations_ab_initio" / genome / "functional.tsv",
               functional)
    for relative, text in (go or {}).items():
        _write(root / "labels" / relative, text)
    return root


def _run(root: Path, out: Path, genome: str | None = GENOME, **overrides):
    module = get("effector_uniprot")
    assert module is not None
    config = {**module.defaults(), **overrides}
    ctx = RunContext(data_root=root, out_root=out / "out", config=config,
                     log=lambda _msg: None)
    return module.run(ctx, genome)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _output(out: Path, name: str = "effector_uniprot.tsv",
            genome: str = GENOME) -> Path:
    return out / "out" / "effector_uniprot" / genome / name


def _summary(out: Path, genome: str = GENOME) -> dict:
    return json.loads(_output(out, "summary.json", genome).read_text(
        encoding="utf-8"))


def _go_bp(name: str, go_id: str, *, gene: str = "argR",
           gene_id: str = "p1", acc: str = "Q9Z8Z1") -> str:
    return "\t".join([
        GENOME, gene_id, gene, acc, go_id, name, "direct_gaf", "IEA",
        "TEST-uniprot.gaf.gz",
    ])


GO_HEADER = (
    "genome\tgene_id\tgene_name\tacc\tbp_go_id\tbp_go_name\torigin\t"
    "evidence\tsource"
)


# ---------------------------------------------------------------------------
# Registro, contrato y opciones
# ---------------------------------------------------------------------------
def test_module_registered_and_selftest():
    module = get("effector_uniprot")
    assert module is not None
    assert module.id == "effector_uniprot"
    assert module.scope == "reference_species"
    assert module.modes == ("species",)
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert module.selftest_fn is not None
    assert {"use_go", "match_description", "min_confidence",
            "include_non_candidates"} <= {option.key for option in
                                          module.options}
    assert "OK" in module.selftest()


def test_canonical_contract_and_statuses():
    assert eu.CANONICAL_COLUMNS == eu.COLUMNS
    assert eu.CANONICAL_COLUMNS == (
        "genome", "tf", "reference_tf", "organism", "source_taxon",
        "effector", "effector_type", "ion", "condition", "sign", "mechanism",
        "source", "pmid", "identity", "coverage", "evalue", "evidence",
        "claim_level", "status", "n_sources", "sources", "conflict",
    )
    assert eu.CLAIM_LEVEL == "functional_prior"
    assert eu.STATUSES == ("candidate",)


def test_option_validation():
    module = get("effector_uniprot")
    assert module is not None
    with pytest.raises(ValueError):
        module.config({"min_confidence": "altísima"})
    with pytest.raises(ValueError):
        module.config({"opcion_inexistente": True})
    assert module.config({"min_confidence": "media"})["min_confidence"] == \
        "media"


# ---------------------------------------------------------------------------
# Mención literal del efector/condición
# ---------------------------------------------------------------------------
def test_mentions_literal_and_no_abbreviation_expansion():
    assert eu.mentions("Regulates arginine biosynthesis genes.", "arginine")
    assert eu.mentions("FUNCTION: Regulates L-arginine biosynthesis.",
                       "arginine")
    assert not eu.mentions("Regulates Arg biosynthesis.", "arginine")
    assert not eu.mentions("arginine", "Arg")
    assert not eu.mentions("arginine", "arginina")
    assert not eu.mentions("", "arginine")


def test_snippet_must_mention_effector(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([
            _row(tf="argR", effector="arginine",
                 snippet="FUNCTION: Regulates arginine biosynthesis genes."),
            _row(tf="argR", effector="arginine",
                 snippet="FUNCTION: Regulates Arg biosynthesis."),
        ]),
        candidates=_candidates([_candidate(gene="argR")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["effector"] == "arginine"
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_skipped_not_mentioned"] == 1
    assert any("no menciona literalmente" in warning
               for warning in summary["warnings"])


# ---------------------------------------------------------------------------
# Mapeo por nombre/descripción y contrato de fila
# ---------------------------------------------------------------------------
def test_name_mapping_emits_canonical_row(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=_candidates([_candidate(gene="argR", protein_id="p1")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert list(row) == list(eu.CANONICAL_COLUMNS)
    assert row["genome"] == GENOME
    assert row["tf"] == "argR"
    assert row["reference_tf"] == "argR"
    assert row["organism"] == "Chlamydia pneumoniae TW-183"
    assert row["source_taxon"] == "Chlamydia pneumoniae TW-183"
    assert row["effector"] == "arginine"
    assert row["effector_type"] == ""
    assert row["ion"] == ""
    assert row["condition"] == ""
    assert row["claim_level"] == "functional_prior"
    assert row["status"] == "candidate"
    assert row["n_sources"] == "1"
    assert row["sources"] == "uniprot_text"
    assert "match=name" in row["evidence"]
    assert "mention=effector" in row["evidence"]
    assert "taxid=83558" in row["evidence"]
    assert "uniprot=Q9Z8Z1" in row["evidence"]
    assert "effector_from=uniprot_text" in row["evidence"]

    summary = _summary(tmp_path)
    assert summary["module"] == "effector_uniprot"
    assert summary["claim_level"] == "functional_prior"
    assert summary["status"] == "candidate"
    assert summary["uses_cases"] is False
    assert summary["is_local_curation"] is False
    assert summary["experimental_validation"] is False
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] == "no_gold"
    assert summary["columns"] == list(eu.CANONICAL_COLUMNS)
    assert summary["metrics"]["n_rows"] == 1
    assert summary["metrics"]["n_by_match_tier"] == {"name": 1}
    assert summary["mapped_reference_tfs"] == {"argR": ["argR"]}
    assert Path(result.outputs["tsv"]).exists()
    assert Path(result.outputs["summary"]).exists()


def test_description_mapping_is_marked_weak(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(tf="argR")]),
        candidates=_candidates([_candidate(
            gene="ahrC",
            protein_id="BSGatlas-gene-2847",
            component_evidence=(
                "sp|P17893|ARGR_BACSU Arginine repressor OS=Bacillus subtilis "
                "(strain 168) OX=224308 GN=argR PE=1 SV=1"),
        )]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert row["tf"] == "ahrC"
    assert row["reference_tf"] == "argR"
    assert "match=description" in row["evidence"]
    assert "description_from=component_evidence" in row["evidence"]
    assert "description_hit=GN=argR" in row["evidence"]
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_by_match_tier"] == {"description": 1}
    assert any("descripción" in warning for warning in summary["warnings"])


def test_family_and_homolog_descriptions_are_not_mapped(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(tf="AraC", effector="arabinose",
                        snippet="Regulates arabinose biosynthesis genes.")]),
        candidates=_candidates([
            _candidate(
                gene="ypdC", protein_id="p1",
                component_evidence=(
                    "sp|P0A9X9|YPCD_ECOLI putative AraC-type DNA-binding "
                    "transcriptional regulator OS=Escherichia coli GN=ypdC"),
            ),
            _candidate(
                gene="hom1", protein_id="p2",
                component_evidence=(
                    "sp|P0A9X8|HOM1_ECOLI homolog of AraC OS=Escherichia coli"),
            ),
        ]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert rows == []
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_unmapped_reference_tfs"] == 1
    assert any("sin candidato local" in warning
               for warning in summary["warnings"])


def test_functional_tsv_headerless_description(tmp_path):
    functional = "\t".join([
        "NP_1", "sp|P0A9X9|ARGR_ECOLI", "100", "156", "0", "0", "1", "156",
        "1", "156", "1e-50", "300",
        "sp|P0A9X9|ARGR_ECOLI Arginine repressor OS=Escherichia coli "
        "GN=argR PE=1 SV=1",
    ]) + "\n"
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(tf="argR")]),
        candidates=_candidates([_candidate(
            gene="b3237", protein_id="NP_1")]),
        functional=functional,
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["tf"] == "b3237"
    assert "match=description" in rows[0]["evidence"]
    assert "description_from=functional.tsv" in rows[0]["evidence"]
    summary = _summary(tmp_path)
    assert summary["inputs"]["functional_present"] is True
    assert summary["inputs"]["functional_has_header"] is False
    assert summary["metrics"]["n_local_with_functional"] == 1


# ---------------------------------------------------------------------------
# GO: solo condición/proceso
# ---------------------------------------------------------------------------
def test_go_is_condition_not_ligand(tmp_path):
    go = {
        f"go_bp/{GENOME}/gene_bp.tsv": GO_HEADER + "\n" + "\n".join([
            _go_bp("L-arginine biosynthetic process", "GO:0006526"),
            _go_bp("arginine metabolic process", "GO:0006525"),
            _go_bp("regulation of DNA-templated transcription", "GO:0006355"),
            _go_bp("protein complex oligomerization", "GO:0051259"),
        ]) + "\n",
    }
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=_candidates([_candidate(gene="argR", protein_id="p1")]),
        go=go,
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 3
    conditions = {row["condition"] for row in rows}
    assert conditions == {
        "", "L-arginine biosynthetic process", "arginine metabolic process"}
    go_rows = [row for row in rows if "go_condition=" in row["evidence"]]
    assert len(go_rows) == 2
    for row in go_rows:
        assert row["effector"] == "arginine"
        assert row["effector"] != row["condition"]
        assert row["claim_level"] == "functional_prior"
        assert row["status"] == "candidate"
        assert "go_aspect=BP" in row["evidence"]
        assert "go_used_as=condition_not_ligand" in row["evidence"]
        assert row["n_sources"] == "2"
        assert "uniprot_text" in row["sources"]
        assert "go_bp" in row["sources"]
    assert all("DNA-templated" not in row["condition"] for row in rows)
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_with_go_condition"] == 2
    assert summary["metrics"]["n_go_terms_used"] == 2
    assert any("no como ligando físico" in warning
               for warning in summary["warnings"])


def test_go_mf_cc_non_bp_aspects_are_ignored(tmp_path):
    header = ("genome\tgene_id\tgene_name\tacc\tgo_id\tgo_name\taspect\t"
              "evidence\tsource")
    rows = [
        "\t".join([GENOME, "p1", "argR", "Q9Z8Z1", "GO:0005515",
                   "arginine binding", "F", "IEA", "TEST.gaf"]),
        "\t".join([GENOME, "p1", "argR", "Q9Z8Z1", "GO:0006525",
                   "arginine metabolic process", "P", "IEA", "TEST.gaf"]),
    ]
    go = {f"go_mf_cc/{GENOME}/gene_go.tsv": header + "\n"
          + "\n".join(rows) + "\n"}
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=_candidates([_candidate(gene="argR", protein_id="p1")]),
        go=go,
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows_out = _rows(_output(tmp_path))
    assert len(rows_out) == 2
    assert "arginine binding" not in {row["condition"] for row in rows_out}
    assert "arginine metabolic process" in {
        row["condition"] for row in rows_out}
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_with_go_condition"] == 1


def test_go_can_be_disabled(tmp_path):
    go = {f"go_bp/{GENOME}/gene_bp.tsv": GO_HEADER + "\n"
          + _go_bp("arginine metabolic process", "GO:0006525") + "\n"}
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=_candidates([_candidate(gene="argR")]),
        go=go,
    )
    result = _run(root, tmp_path, use_go=False)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["condition"] == ""
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_go_files"] == 0
    assert summary["metrics"]["n_with_go_condition"] == 0


# ---------------------------------------------------------------------------
# Signo, PMID, deduplicación y estados
# ---------------------------------------------------------------------------
def test_sign_and_pmid_come_from_snippet(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(
            snippet="Represses arginine biosynthesis genes "
                    "(PMID: 12345678).")]),
        candidates=_candidates([_candidate(gene="argR")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["sign"] == "-"
    assert row["pmid"] == "12345678"
    assert "sign_from=snippet" in row["evidence"]


def test_dedupe_merges_sources_and_keeps_sign_conflict(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([
            _row(source="uniprot_text",
                 snippet="Activates arginine biosynthesis genes."),
            _row(source="uniprot_alt",
                 snippet="Represses arginine biosynthesis genes."),
        ]),
        candidates=_candidates([_candidate(gene="argR")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    row = rows[0]
    assert row["sign"] == ""
    assert row["conflict"] == "sign:+|-"
    assert row["n_sources"] == "2"
    assert set(row["sources"].split(";")) == {"uniprot_text", "uniprot_alt"}


def test_confidence_filter(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([
            _row(effector="arginine", confidence="baja"),
            _row(effector="ornithine", confidence="alta",
                 snippet="Regulates ornithine biosynthesis genes."),
        ]),
        candidates=_candidates([_candidate(gene="argR")]),
    )
    result = _run(root, tmp_path, min_confidence="media")
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert [row["effector"] for row in rows] == ["ornithine"]
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_skipped_confidence"] == 1


def test_include_non_candidates_option(tmp_path):
    candidates = _candidates([_candidate(
        gene="argR", candidate="no", status="not_candidate")])
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=candidates,
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    assert _rows(_output(tmp_path)) == []

    result = _run(root, tmp_path, include_non_candidates=True)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["tf"] == "argR"


def test_unmapped_reference_does_not_create_a_row(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(tf="argR")]),
        candidates=_candidates([_candidate(gene="other", protein_id="p2")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert rows == []
    summary = _summary(tmp_path)
    assert summary["unmapped_reference_tfs"] == ["argR"]
    assert summary["metrics"]["n_unmapped_reference_tfs"] == 1
    assert any("no es ausencia" in warning
               for warning in summary["warnings"])


def test_status_fn_requires_uniprot_and_candidates(tmp_path):
    empty = tmp_path / "empty"
    empty.mkdir()
    status = eu.status_fn(empty)
    assert status.available is False
    assert any("uniprot_effectors.tsv" in reason
               for reason in status.reasons)

    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=_candidates([_candidate(gene="argR")]),
    )
    status = eu.status_fn(root)
    assert status.available is True
    assert status.detail["n_genomes"] == 1


def test_run_requires_genome_when_several_are_available(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row()]),
        candidates=_candidates([_candidate(gene="argR")]),
    )
    _write(root / "tf_candidates" / "g2" / "tf_candidates.tsv",
           _candidates([_candidate(genome="g2", gene="argR")]))
    result = _run(root, tmp_path, genome=None)
    assert result.ok is False
    assert "Selecciona un genoma" in (result.error or "")


def test_condition_column_and_go_condition_stay_separate(tmp_path):
    header = UNIPROT_HEADER + "\tcondicion"
    row = "\t".join([
        "83558", "Chlamydia pneumoniae TW-183", "argR", "arginine", "media",
        "Q9Z8Z1", "Regulates arginine biosynthesis genes under anaerobic "
        "conditions.", "uniprot_text", "anaerobic",
    ])
    go = {f"go_bp/{GENOME}/gene_bp.tsv": GO_HEADER + "\n"
          + _go_bp("arginine metabolic process", "GO:0006525") + "\n"}
    root = _make_root(
        tmp_path,
        uniprot=header + "\n" + row + "\n",
        candidates=_candidates([_candidate(gene="argR", protein_id="p1")]),
        go=go,
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 2
    assert {row["condition"] for row in rows} == {
        "anaerobic", "arginine metabolic process"}
    go_row = next(row for row in rows if "go_condition=" in row["evidence"])
    assert go_row["condition"] == "arginine metabolic process"
    assert "base_condition=anaerobic" in go_row["evidence"]


def test_condition_mention_can_support_a_row(tmp_path):
    header = UNIPROT_HEADER + "\tcondicion"
    row = "\t".join([
        "83558", "Chlamydia pneumoniae TW-183", "argR", "arginine", "media",
        "Q9Z8Z1", "FUNCTION: Acts under anaerobic conditions.",
        "uniprot_text", "anaerobic",
    ])
    root = _make_root(
        tmp_path,
        uniprot=header + "\n" + row + "\n",
        candidates=_candidates([_candidate(gene="argR", protein_id="p1")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    rows = _rows(_output(tmp_path))
    assert len(rows) == 1
    assert rows[0]["condition"] == "anaerobic"
    assert rows[0]["effector"] == "arginine"
    assert "mention=condition" in rows[0]["evidence"]


def test_literal_ion_fills_ion_and_type(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(
            tf="zur", effector="Zn2+",
            snippet="FUNCTION: Regulates Zn2+ uptake genes.")]),
        candidates=_candidates([_candidate(gene="zur")]),
    )
    result = _run(root, tmp_path)
    assert result.ok, result.error
    row = _rows(_output(tmp_path))[0]
    assert row["effector"] == "Zn2+"
    assert row["ion"] == "Zn2+"
    assert row["effector_type"] == "ion"


def test_match_description_can_be_disabled(tmp_path):
    root = _make_root(
        tmp_path,
        uniprot=_uniprot([_row(tf="argR")]),
        candidates=_candidates([_candidate(
            gene="ahrC",
            component_evidence=(
                "sp|P17893|ARGR_BACSU Arginine repressor GN=argR PE=1 SV=1"),
        )]),
    )
    result = _run(root, tmp_path, match_description=False)
    assert result.ok, result.error
    assert _rows(_output(tmp_path)) == []
    summary = _summary(tmp_path)
    assert summary["metrics"]["n_unmapped_reference_tfs"] == 1
