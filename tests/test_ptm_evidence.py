"""Pruebas sintéticas del módulo ``ptm_evidence``.

No usan CASES ni genomas reales: construyen un ``data_root`` temporal con
genes, proteínas, candidatos TF y una tabla mínima de dominios. El objetivo es
verificar que el prior detecta REC en secuencias tipo Spo0A/AgrA/PhoP y que no
convierte la ausencia de dominio o de secuencia en un negativo.
"""
from __future__ import annotations

import csv
import shutil
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.ptm_evidence import module as ptm

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

# Secuencias de referencia usadas solo como material sintético de prueba.
SPO0A = (
    "MEKIKVCVADDNRELVSLLSEYIEGQEDMEVIGVAYNGQECLSLFKEKDPDVLVLDIIMPHLD"
    "GLAVLERLRESDLKKQPNVIMLTAFGQEDVTKKAVDLGASYFILKPFDMENLVGHIRQVSGNA"
    "SSVTHRAPSSQSSIIRSSQPEPKKKNLDASITSIIHEIGVPAHIKGYLYLREAISMVYNDIEL"
    "LGSITKVLYPDIAKKFNTTASRVERAIRHAIEVAWSRGNIDSISSLFGYTVSMTKAKPTNSEF"
    "IAMVADKL"
)
AGRA = (
    "MKIFICEDDPKQRENMVTIIKNYIMIEEKPMEIALATDNPYEVLEQAKNMNDIGCYFLDIQLS"
    "TDINGIKLGSEIRKHDPVGNIIFVTSHSELTYLTFVYKVAAMDFIFKDDPAELRTRIIDCLET"
    "AHTRLQLLSKDNSVETIELKRGSNSVYVQYDDIMFFESSTKSHRLIAHLDNRQI"
)
PHOP = (
    "MNKKILVVDDEESIVTLLQYNLERSGYDVITASDGEEALKKAETEKPDLIVLDVMLPKLDGI"
    "EVCKQLRQQKLMFPILMLTAKDEEFDKVLGLELGADDYMTKPFSPREVNARVKAILRRSEIA"
    "APSSEMKNDEMEGQIVIGDLKILPDHYEAYFKESQLELTPKEFELLLYLGRHKGRVLTRDLLL"
    "SAVWNYDFAGDTRIVDVHISHLRDKIENNTKKPIYIKTIRGLGYKLEEPKMNE"
)
NO_DOMAIN = (
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALP"
    "DAQFEVVHSLAKWKR"
)
PHOR = (
    "MKKLLLFLIIVLLGFLTLSLLLSLYFFYQKQKLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQL"
    "LQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQQQLLQ"
)


def _write_tsv(path: Path, header: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=header, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _write_fasta(path: Path, sequences: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for name, sequence in sequences.items():
            fh.write(f">{name}\n{sequence}\n")


def _minimal_domains() -> str:
    return (
        "domain\tfamily\tresidue\tpfam\tsource\tevidence\n"
        "REC\tresponse_regulator\tD\tPF00072\tPfam\tDominio receptor respuesta.\n"
        "CheY\tresponse_regulator\tD\tPF00072\tPfam\tFamilia CheY.\n"
        "HisKA\thistidine_kinase\tH\tPF00512\tPfam\tH-box conservado.\n"
        "HAMP\tlinker\t-\tPF00672\tPfam\tConector, sin aceptor.\n"
        "PAS\tsensor\t-\tPF00989\tPfam\tSensor, sin aceptor.\n"
        "GAF\tsensor\t-\tPF01590\tPfam\tSensor, sin aceptor.\n"
    )


def _synthetic_root(tmp_path: Path) -> Path:
    root = tmp_path / "data"
    genome = "testgenome"
    reg = root / "regulation" / genome
    reg.mkdir(parents=True)

    genes = [
        {"genome": genome, "contig": "ctg", "start": "100", "end": "900",
         "strand": "+", "gene_id": "SPO0A", "locus_tag": "T_0001",
         "gene_name": "spo0A", "product": "Stage 0 sporulation protein A"},
        {"genome": genome, "contig": "ctg", "start": "1000", "end": "1700",
         "strand": "+", "gene_id": "AGRC", "locus_tag": "T_0002",
         "gene_name": "agrC", "product": "sensor histidine kinase AgrC"},
        {"genome": genome, "contig": "ctg", "start": "1800", "end": "2500",
         "strand": "+", "gene_id": "AGRA", "locus_tag": "T_0003",
         "gene_name": "agrA", "product": "accessory gene regulator protein A"},
        {"genome": genome, "contig": "ctg", "start": "2600", "end": "3300",
         "strand": "+", "gene_id": "PHOR", "locus_tag": "T_0004",
         "gene_name": "phoR", "product": "sensor histidine kinase PhoR"},
        {"genome": genome, "contig": "ctg", "start": "3400", "end": "4100",
         "strand": "+", "gene_id": "PHOP", "locus_tag": "T_0005",
         "gene_name": "phoP", "product": "response regulator PhoP"},
        {"genome": genome, "contig": "ctg", "start": "4200", "end": "4800",
         "strand": "+", "gene_id": "NODOM", "locus_tag": "T_0006",
         "gene_name": "yxx", "product": "hypothetical protein"},
        {"genome": genome, "contig": "ctg", "start": "4900", "end": "5500",
         "strand": "+", "gene_id": "NOPROT", "locus_tag": "T_0007",
         "gene_name": "yzz", "product": "hypothetical protein"},
    ]
    _write_tsv(reg / "genes.tsv",
               ["genome", "contig", "start", "end", "strand", "gene_id",
                "locus_tag", "gene_name", "product"], genes)

    _write_fasta(reg / "proteins.faa", {
        "SPO0A": SPO0A,
        "AGRC": PHOR,
        "AGRA": AGRA,
        "PHOR": PHOR,
        "PHOP": PHOP,
        "NODOM": NO_DOMAIN,
    })

    _write_tsv(reg / "operon_genes.tsv",
               ["operon_id", "position", "gene_id", "gene_name"],
               [
                   {"operon_id": "op_agr", "position": "1", "gene_id": "AGRC",
                    "gene_name": "agrC"},
                   {"operon_id": "op_agr", "position": "2", "gene_id": "AGRA",
                    "gene_name": "agrA"},
                   {"operon_id": "op_pho", "position": "1", "gene_id": "PHOR",
                    "gene_name": "phoR"},
                   {"operon_id": "op_pho", "position": "2", "gene_id": "PHOP",
                    "gene_name": "phoP"},
               ])

    tf_header = ["genome", "protein_id", "gene", "tf_candidate", "status",
                 "confidence", "evidence", "tf_family", "architecture",
                 "hmm_dbd", "diamond_tf", "component"]
    tf_rows = [
        {"genome": genome, "protein_id": "SPO0A", "gene": "spo0A",
         "tf_candidate": "yes", "status": "candidate", "confidence": "medium",
         "evidence": "external", "tf_family": "response_regulator",
         "architecture": "tf_like", "hmm_dbd": "", "diamond_tf": "no",
         "component": "sporulation"},
        {"genome": genome, "protein_id": "AGRA", "gene": "agrA",
         "tf_candidate": "yes", "status": "candidate", "confidence": "medium",
         "evidence": "homology", "tf_family": "response_regulator",
         "architecture": "tf_like", "hmm_dbd": "", "diamond_tf": "yes",
         "component": "other"},
        {"genome": genome, "protein_id": "PHOP", "gene": "phoP",
         "tf_candidate": "yes", "status": "candidate", "confidence": "medium",
         "evidence": "homology", "tf_family": "response_regulator",
         "architecture": "tf_like", "hmm_dbd": "", "diamond_tf": "yes",
         "component": "other"},
        {"genome": genome, "protein_id": "NODOM", "gene": "yxx",
         "tf_candidate": "yes", "status": "candidate", "confidence": "low",
         "evidence": "external", "tf_family": "other",
         "architecture": "tf_like", "hmm_dbd": "", "diamond_tf": "no",
         "component": "other"},
        {"genome": genome, "protein_id": "NOPROT", "gene": "yzz",
         "tf_candidate": "yes", "status": "candidate", "confidence": "low",
         "evidence": "external", "tf_family": "other",
         "architecture": "tf_like", "hmm_dbd": "", "diamond_tf": "no",
         "component": "other"},
    ]
    _write_tsv(root / "tf_candidates" / genome / "tf_candidates.tsv",
               tf_header, tf_rows)

    domains_path = root / "regulatory" / "ptm" / "receiver_domains.tsv"
    domains_path.parent.mkdir(parents=True)
    domains_path.write_text(_minimal_domains(), encoding="utf-8")

    # Opcionales: functional.tsv y una etiqueta GO de fosforilación.
    _write_tsv(root / "annotations_ab_initio" / genome / "functional.tsv",
               ["protein_id", "product"],
               [{"protein_id": "SPO0A", "product": "response regulator Spo0A"}])
    _write_tsv(root / "labels" / "go_mf_cc" / genome / "gene_go.tsv",
               ["genome", "gene_id", "gene_name", "go_id", "go_name",
                "term_name", "evidence"],
               [{"genome": genome, "gene_id": "SPO0A", "gene_name": "spo0A",
                 "go_id": "GO:0000156",
                 "go_name": "phosphorelay response regulator activity",
                 "term_name": "phosphorelay response regulator activity",
                 "evidence": "IBA"}])
    return root


def _run(tmp_path: Path, **overrides):
    data_root = _synthetic_root(tmp_path)
    mod = get("ptm_evidence")
    assert mod is not None
    config = {"use_hmmer": False, "use_labels": True, "use_functional": True}
    config.update(overrides)
    ctx = RunContext(data_root=data_root, out_root=tmp_path / "out",
                     config=mod.config(config))
    result = mod.run(ctx, "testgenome")
    assert result.ok, result.error
    rows = list(csv.DictReader(result.outputs["table"].open(encoding="utf-8"),
                               delimiter="\t"))
    return result, rows, data_root


def _by_tf(rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    out: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        out.setdefault(row["tf"], []).append(row)
    return out


def test_module_metadata_and_docs():
    mod = get("ptm_evidence")
    assert mod is not None
    assert mod.scope == "species"
    assert mod.modes == ("species",)
    assert mod.input_kind == "genome"
    assert (ROOT / mod.docs).exists()
    assert (ROOT / "modules" / "ptm_evidence" / "README.md").exists()
    assert (DATA / "regulatory" / "ptm" / "receiver_domains.tsv").exists()


def test_receiver_domains_table():
    path = DATA / "regulatory" / "ptm" / "receiver_domains.tsv"
    rows = list(csv.DictReader(path.open(encoding="utf-8"), delimiter="\t"))
    assert rows
    assert {"domain", "family", "residue", "pfam", "source", "evidence"} == set(rows[0])
    domains = {row["domain"] for row in rows}
    assert {"REC", "CheY", "HisKA", "HAMP", "PAS", "GAF"} <= domains
    assert all(row["source"] and row["evidence"] for row in rows)
    assert all(row["pfam"].startswith("PF") for row in rows)


def test_motif_helpers():
    dd = ptm._find_dd_patch("MEKIKVCVADDNREL")
    assert dd and dd["residue"] == "D10"
    ed = ptm._find_dd_patch("MRVLVVEDNALLR")
    assert ed and ed["residue"] == "D8"
    dxxd = ptm._find_dxxd("MADxxDQ")
    assert dxxd and dxxd[0]["residue"] == "D3"
    hbox = ptm._find_hbox("AALLAHKLL")
    assert hbox and hbox["residue"].startswith("H")
    assert ptm._looks_like_rr({"tf_family": "response_regulator"}, "", [])
    assert not ptm._looks_like_rr({"tf_family": "other"}, "kinase", [])
    assert ptm._looks_like_rr({"gene": "Spo0A~P"}, "", [])
    assert ptm._is_relevant_tf({"tf_candidate": "no", "gene": "Spo0A~P"})
    assert ptm._family_only_eligible(
        {"tf_family": "response_regulator"}, "walI", "")
    assert not ptm._family_only_eligible(
        {"tf_family": "response_regulator"}, "ycgZ",
        "putative two-component system connector protein")
    assert ptm._condition_for("spo0A", "", "") == "esporulación"


def test_status_and_selftest(tmp_path: Path):
    root = _synthetic_root(tmp_path)
    mod = get("ptm_evidence")
    status = mod.status(root)
    assert status.available, status.reasons
    assert status.detail["genomes_with_tf_candidates"] == 1
    assert status.detail["domains_table_present"]
    assert "REC" in mod.selftest()


def test_run_detects_rec_candidates(tmp_path: Path):
    result, rows, _ = _run(tmp_path)
    assert result.metrics["tfs_total"] == 5
    assert result.metrics["candidates"] == 3
    by_tf = _by_tf(rows)

    for tf, residue in (("spo0A", "D10"), ("agrA", "D8"), ("phoP", "D9")):
        candidate_rows = [row for row in by_tf[tf]
                          if row["status"] == "candidate"]
        assert candidate_rows, tf
        row = candidate_rows[0]
        assert row["claim_level"] == "computational_prior"
        assert row["ptm_type"] == "phospho_aspartate"
        assert row["status"] == "candidate"
        assert row["state"] == "phosphorylated_candidate"
        assert row["domain"].startswith(("REC", "CheY"))
        assert row["residue"] == residue
        assert "no demuestra fosforilación in vivo" in row["evidence"]

    # La quinasa se infiere del mismo operón cuando está disponible.
    assert "phor" in by_tf["phoP"][0]["kinase"].lower()
    assert "agrc" in by_tf["agrA"][0]["kinase"].lower()
    # Spo0A no tiene quinasa adyacente en el sintético: queda el prior.
    assert "prior" in by_tf["spo0A"][0]["kinase"].lower()

    summary = result.outputs["summary"].read_text(encoding="utf-8")
    assert '"claim_level": "computational_prior"' in summary
    assert '"reference_status": "no_gold"' in summary
    assert '"status": "partial"' in summary


def test_run_no_domain_and_no_protein_are_not_checked(tmp_path: Path):
    _, rows, _ = _run(tmp_path)
    by_tf = _by_tf(rows)

    no_domain = by_tf["yxx"][0]
    assert no_domain["status"] == "not_checked"
    assert no_domain["state"] == "not_checked"
    assert no_domain["ptm_type"] == "none"
    assert "no comprobado" in no_domain["evidence"]

    no_protein = by_tf["yzz"][0]
    assert no_protein["status"] == "not_checked"
    assert no_protein["state"] == "not_checked"
    assert "sin secuencia" in no_protein["evidence"]
    assert no_protein["residue"] == ""


def test_run_can_omit_not_checked(tmp_path: Path):
    result, rows, _ = _run(tmp_path, include_not_checked=False)
    assert all(row["status"] == "candidate" for row in rows)
    assert result.metrics["not_checked"] == 2
    assert len(rows) == 3


def test_candidates_file_and_columns(tmp_path: Path):
    result, rows, _ = _run(tmp_path)
    candidates = list(csv.DictReader(
        result.outputs["candidates"].open(encoding="utf-8"), delimiter="\t"))
    assert len(candidates) == 3
    assert list(rows[0]) == list(ptm.FIELDS)
    assert all(row["claim_level"] == "computational_prior" for row in rows)
    assert all(row["status"] in {"candidate", "not_checked"} for row in rows)
    assert all(row["state"] in {"phosphorylated_candidate", "not_checked"}
               for row in rows)


def test_missing_tf_table_returns_error(tmp_path: Path):
    data_root = _synthetic_root(tmp_path)
    (data_root / "tf_candidates" / "testgenome" / "tf_candidates.tsv").unlink()
    mod = get("ptm_evidence")
    ctx = RunContext(data_root=data_root, out_root=tmp_path / "out",
                     config=mod.config({"use_hmmer": False}))
    result = mod.run(ctx, "testgenome")
    assert not result.ok
    assert "tf_candidates" in (result.error or "")


@pytest.mark.skipif(shutil.which("hmmsearch") is None,
                    reason="hmmsearch no disponible")
def test_hmmer_path_if_panel_available(tmp_path: Path):
    panel = DATA / "db" / "pfam" / "panel_domain_closure.hmm"
    if not panel.exists():
        pytest.skip("panel HMM local ausente")
    data_root = _synthetic_root(tmp_path)
    target = data_root / "db" / "pfam" / "panel_domain_closure.hmm"
    target.parent.mkdir(parents=True)
    try:
        target.symlink_to(panel)
    except OSError:
        pytest.skip("no se pudo enlazar el panel HMM")
    mod = get("ptm_evidence")
    ctx = RunContext(data_root=data_root, out_root=tmp_path / "out",
                     config=mod.config({"use_hmmer": True,
                                        "use_labels": False,
                                        "use_functional": False}))
    result = mod.run(ctx, "testgenome")
    assert result.ok, result.error
    assert result.metrics["hmmer_used"] is True
    rows = list(csv.DictReader(result.outputs["table"].open(encoding="utf-8"),
                               delimiter="\t"))
    by_tf = _by_tf(rows)
    for tf in ("spo0A", "agrA", "phoP"):
        assert any(row["status"] == "candidate" for row in by_tf[tf]), tf
