"""Pruebas sintéticas de ``dna_binding_proteins``.

Sin red ni datos reales. Comprueban las clases mínimas (TF con DBD, sigma,
NAP, RecA/reparación, ADN polimerasa, ADN ligasa, ssDNA, unknown), que un
nombre de gen no basta, que un ``tf_candidate=yes`` sin DBD no se fuerza a TF,
las subclases TF por ``hmm_dbd``/``tf_family``, la marca estructural opcional
(sin mapear PDB→gen) y que las tablas opcionales (GO/functional) solo elevan
la evidencia a ``functional_prior``.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

from modules import get
from modules.base import RunContext
from modules.dna_binding_proteins.module import (
    CLASSES,
    CLASS_DNA_LIGASE,
    CLASS_DNA_POLYMERASE,
    CLASS_DNA_REPAIR,
    CLASS_HELICASE,
    CLASS_NAP,
    CLASS_NUCLEASE,
    CLASS_RECOMBINASE,
    CLASS_RM,
    CLASS_RNAP,
    CLASS_SIGMA,
    CLASS_SSDNA_BINDING,
    CLASS_TF,
    CLASS_UNKNOWN,
    CLAIM_LEVEL,
    FIELDS,
    STATUS_CANDIDATE,
    classify_protein,
    detect_structure_contacts,
    run_fn,
    selftest_fn,
    status_fn,
)

ROOT = Path(__file__).resolve().parents[1]

HEADER_GENES = (
    "genome\tcontig\tstart\tend\tstrand\tgene_id\tlocus_tag\tgene_name\tproduct\n"
)
HEADER_TF = (
    "genome\tprotein_id\tgene\ttf_candidate\ttf_family\tarchitecture\t"
    "hmm_dbd\tdiamond_tf\tconfidence\tcomponent_evidence\n"
)
HEADER_SIGMA = (
    "genome\tgene_id\tlocus_tag\tgene_name\tproduct\tsigma_type\t"
    "sigma_class\tstatus\tconfidence\tevidence\n"
)


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_data(tmp_path: Path) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    genome = "dbgen"

    genes = [
        ("p_tf", "lysR", "DNA-binding transcriptional regulator LysR family"),
        ("p_tfhth", "yhh", "HTH domain protein"),
        ("p_nodbd", "ytf", "putative transcriptional regulator"),
        ("p_sigma", "rpoD", "RNA polymerase sigma factor RpoD"),
        ("p_hns", "hns", "DNA-binding protein H-NS"),
        ("p_reca", "recA", "DNA recombination/repair protein RecA"),
        ("p_uvr", "uvrB", "UvrABC excision nuclease subunit B"),
        ("p_rnap", "rpoA", "RNA polymerase subunit alpha"),
        ("p_pol", "dnaE", "DNA polymerase III subunit alpha"),
        ("p_lig", "ligA", "NAD-dependent DNA ligase LigA"),
        ("p_ssb", "ssb", "single-stranded DNA-binding protein"),
        ("p_gyr", "gyrA", "DNA gyrase subunit A"),
        ("p_dam", "dam", "DNA adenine methyltransferase"),
        ("p_unk", "yxx", "hypothetical protein"),
        ("p_named", "recA", "hypothetical protein"),
        ("p_func", "yfunc", "hypothetical protein"),
        ("p_go", "ygo", "hypothetical protein"),
    ]
    lines = [HEADER_GENES]
    for index, (pid, gene, product) in enumerate(genes, start=1):
        lines.append(
            f"{genome}\tchr1\t{index * 100}\t{index * 100 + 90}\t1\t"
            f"{pid}\t{pid}_tag\t{gene}\t{product}\n"
        )
    _write(data / "regulation" / genome / "genes.tsv", "".join(lines))

    tf_rows = [
        (genome, "p_tf", "lysR", "yes", "LysR_substrate", "tf_like",
         "HTH_1", "yes", "high", "sp|P1|TF LysR family"),
        (genome, "p_tfhth", "yhh", "yes", "other", "tf_like",
         "HTH_18", "yes", "high", "sp|P3|HTH domain protein"),
        (genome, "p_nodbd", "ytf", "yes", "other", "tf_like",
         "", "no", "medium", "sp|P2|YTF hypothetical"),
    ]
    _write(
        data / "tf_candidates" / genome / "tf_candidates.tsv",
        HEADER_TF + "".join("\t".join(row) + "\n" for row in tf_rows),
    )

    sigma_rows = [
        (genome, "p_sigma", "b0001", "rpoD",
         "RNA polymerase sigma factor RpoD", "sigma70", "housekeeping",
         "validated", "high", "domains:Sigma70_r2"),
        (genome, "p_sigma_orphan", "b0002", "rpoS",
         "RNA polymerase sigma factor RpoS", "sigma38", "stationary",
         "consensus", "medium", "domains:Sigma70_r4"),
    ]
    _write(
        data / "sigma" / genome / "sigma_factors.tsv",
        HEADER_SIGMA + "".join("\t".join(row) + "\n" for row in sigma_rows),
    )

    _write(
        data / "annotations_ab_initio" / genome / "functional.tsv",
        "protein_id\tgene_id\tproduct\n"
        "p_func\tyfunc\tDNA-binding protein Y\n",
    )
    _write(
        data / "labels" / "go_mf_cc" / genome / "gene_go.tsv",
        "gene_id\tgene_name\tgo_id\tgo_name\n"
        "p_go\tygo\tGO:0006281\tDNA repair\n",
    )
    return data, out


def _run(data: Path, out: Path, **config):
    module = get("dna_binding_proteins")
    assert module is not None
    return module.run(RunContext(data, out, module.config(config)), "dbgen")


def test_module_contract_and_selftest():
    module = get("dna_binding_proteins")
    assert module is not None
    assert module.id == "dna_binding_proteins"
    assert module.input_kind == "genome"
    assert module.order == 56
    assert module.scope == "species"
    assert set(module.defaults()) == {
        "include_unknown", "use_go", "use_functional",
    }
    assert "OK" in selftest_fn()
    assert "OK" in module.selftest()


def test_run_writes_table_and_summary(tmp_path: Path):
    data, out = _make_data(tmp_path)
    result = _run(data, out)
    assert result.ok, result.error
    table = out / "dna_binding_proteins" / "dbgen" / \
        "dna_binding_proteins.tsv"
    summary_path = out / "dna_binding_proteins" / "dbgen" / \
        "dna_binding_proteins_summary.json"
    assert table.exists() and summary_path.exists()
    rows = _read(table)
    assert list(rows[0]) == list(FIELDS)
    assert rows
    for row in rows:
        assert row["claim_level"] == CLAIM_LEVEL
        assert row["status"] == STATUS_CANDIDATE
        assert row["confidence"] in {"high", "medium", "low"}
        assert row["class"]
        assert row["subclass"]
        assert row["evidence"]

    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["genome"] == "dbgen"
    assert summary["proteins_total"] == len(rows)
    assert summary["benchmark"]["status"] == "no_gold"
    assert summary["claim_level"] == CLAIM_LEVEL
    assert set(summary["by_class"]) == set(CLASSES)
    assert summary["by_class"][CLASS_TF] >= 1
    assert summary["by_class"][CLASS_SIGMA] >= 1
    assert summary["by_class"][CLASS_NAP] >= 1
    assert summary["by_class"][CLASS_DNA_REPAIR] >= 1
    assert summary["by_class"][CLASS_DNA_POLYMERASE] >= 1
    assert summary["by_class"][CLASS_DNA_LIGASE] >= 1
    assert summary["by_class"][CLASS_SSDNA_BINDING] >= 1
    assert summary["by_class"][CLASS_UNKNOWN] >= 1
    assert summary["structure_contact"] == "absent"
    assert summary["inputs"]["pdb_contacts"] == ""


def test_tf_requires_dbd_and_keeps_family_evidence(tmp_path: Path):
    data, out = _make_data(tmp_path)
    assert _run(data, out).ok
    rows = {row["gene"]: row for row in _read(
        out / "dna_binding_proteins" / "dbgen" /
        "dna_binding_proteins.tsv")}
    assert rows["lysR"]["class"] == CLASS_TF
    assert rows["lysR"]["subclass"] == "LysR_substrate"
    assert "dbd=HTH_1" in rows["lysR"]["evidence"]
    assert rows["yhh"]["class"] == CLASS_TF
    assert rows["yhh"]["subclass"] == "HTH"
    assert "tf_subclass=HTH" in rows["yhh"]["evidence"]
    # tf_candidate=yes sin DBD ni familia específica: no se fuerza a TF.
    assert rows["ytf"]["class"] != CLASS_TF
    assert rows["ytf"]["class"] == CLASS_UNKNOWN
    assert "tf_candidate_without_DBD_not_TF" in rows["ytf"]["evidence"]


def test_sigma_nap_reca_repair_and_unknown(tmp_path: Path):
    data, out = _make_data(tmp_path)
    assert _run(data, out).ok
    all_rows = _read(out / "dna_binding_proteins" / "dbgen" /
                     "dna_binding_proteins.tsv")
    rows = {row["gene"]: row for row in all_rows}
    by_pid = {row["protein_id"]: row for row in all_rows}
    assert rows["rpoD"]["class"] == CLASS_SIGMA
    assert rows["rpoD"]["subclass"] == "sigma70"
    assert rows["rpoS"]["class"] == CLASS_SIGMA  # fila huérfana conservada
    assert rows["hns"]["class"] == CLASS_NAP
    assert rows["hns"]["subclass"] == "H-NS"
    assert by_pid["p_reca"]["class"] == CLASS_DNA_REPAIR
    assert by_pid["p_reca"]["subclass"] == "RecA"
    assert by_pid["p_uvr"]["class"] == CLASS_DNA_REPAIR
    assert by_pid["p_uvr"]["subclass"] == "UvrB"
    assert rows["rpoA"]["class"] == CLASS_RNAP
    assert rows["dnaE"]["class"] == CLASS_DNA_POLYMERASE
    assert rows["dnaE"]["subclass"] == "DNA_polymerase_III"
    assert rows["ligA"]["class"] == CLASS_DNA_LIGASE
    assert rows["ligA"]["subclass"] == "DNA_ligase_NAD"
    assert rows["ssb"]["class"] == CLASS_SSDNA_BINDING
    assert rows["ssb"]["subclass"] == "SSB"
    assert rows["gyrA"]["class"] == CLASS_HELICASE
    assert rows["dam"]["class"] == CLASS_RM
    assert rows["yxx"]["class"] == CLASS_UNKNOWN


def test_gene_name_alone_is_not_evidence(tmp_path: Path):
    data, out = _make_data(tmp_path)
    assert _run(data, out).ok
    all_rows = _read(out / "dna_binding_proteins" / "dbgen" /
                     "dna_binding_proteins.tsv")
    reca_rows = [row for row in all_rows if row["gene"] == "recA"]
    assert len(reca_rows) == 2
    classes = sorted(row["class"] for row in reca_rows)
    assert classes == sorted([CLASS_DNA_REPAIR, CLASS_UNKNOWN])
    by_pid = {row["protein_id"]: row for row in reca_rows}
    assert by_pid["p_reca"]["class"] == CLASS_DNA_REPAIR
    assert by_pid["p_named"]["class"] == CLASS_UNKNOWN
    assert classify_protein(
        gene="recA", product="hypothetical protein")["class"] == CLASS_UNKNOWN


def test_optional_go_and_functional_are_low_confidence(tmp_path: Path):
    data, out = _make_data(tmp_path)
    assert _run(data, out).ok
    rows = {row["gene"]: row for row in _read(
        out / "dna_binding_proteins" / "dbgen" /
        "dna_binding_proteins.tsv")}
    assert rows["yfunc"]["class"] == CLASS_NUCLEASE
    assert rows["yfunc"]["confidence"] == "low"
    assert "functional=" in rows["yfunc"]["evidence"]
    assert rows["ygo"]["class"] == CLASS_DNA_REPAIR
    assert rows["ygo"]["confidence"] == "low"
    assert "go=GO:0006281" in rows["ygo"]["evidence"]


def test_nap_name_in_product_is_functional_evidence():
    # El nombre del factor en producto/función es anotación funcional; el
    # símbolo del gen solo no lo es (ver test_gene_name_alone_is_not_evidence).
    for product, subclass in [
        ("H-NS", "H-NS"), ("Fis", "Fis"), ("IHF", "IHF"),
        ("HU", "HU"), ("StpA", "StpA"), ("Lsr2 family protein", "Lsr2"),
    ]:
        result = classify_protein(product=product)
        assert result["class"] == CLASS_NAP, (product, result)
        assert result["subclass"] == subclass, (product, result)


def test_ambiguous_and_inhibitor_are_unknown():
    assert classify_protein(
        product="DNA gyrase inhibitor YacG")["class"] == CLASS_UNKNOWN
    assert classify_protein(
        product="ATP-dependent RNA helicase RhlE")["class"] == CLASS_UNKNOWN
    assert classify_protein(
        product="endonuclease/exonuclease/phosphatase domain-containing "
                "protein")["class"] == CLASS_UNKNOWN
    # cnu menciona H-NS/StpA pero es una proteína que las une, no una NAP.
    assert classify_protein(
        product="H-NS- and StpA-binding protein")["class"] == CLASS_UNKNOWN


def test_tf_without_dbd_not_forced_even_if_text_says_dna_binding():
    result = classify_protein(
        product="DNA-binding transcriptional regulator LysR family",
        tf_row={"tf_candidate": "yes", "tf_family": "other",
                "architecture": "tf_like"},
    )
    assert result["class"] != CLASS_TF
    assert result["class"] == CLASS_NUCLEASE


def test_tf_family_only_is_dbd_evidence():
    result = classify_protein(
        product="LysR family transcriptional regulator",
        tf_row={"tf_candidate": "yes", "tf_family": "LysR_substrate",
                "architecture": "tf_like"},
    )
    assert result["class"] == CLASS_TF
    assert "dbd=family:LysR_substrate" in result["evidence"]


def test_dna_polymerase_and_dna_ligase_are_fine_classes():
    polymerase = classify_protein(
        gene="dnaE", product="DNA polymerase III subunit alpha")
    assert polymerase["class"] == CLASS_DNA_POLYMERASE
    assert polymerase["subclass"] == "DNA_polymerase_III"
    assert "rule=DNA_polymerase_text" in polymerase["evidence"]
    assert "channels=text" in polymerase["evidence"]

    # RNA polimerasa y sigma no son ADN polimerasa.
    assert classify_protein(
        product="DNA-directed RNA polymerase subunit beta"
    )["class"] == CLASS_RNAP
    assert classify_protein(
        product="RNA polymerase sigma factor RpoD"
    )["class"] == CLASS_SIGMA
    # Una proteína que une la polimerasa no es la polimerasa.
    assert classify_protein(
        product="DNA polymerase III subunit beta-binding protein"
    )["class"] == CLASS_UNKNOWN

    ligase = classify_protein(
        gene="ligA", product="NAD-dependent DNA ligase LigA")
    assert ligase["class"] == CLASS_DNA_LIGASE
    assert ligase["subclass"] == "DNA_ligase_NAD"
    assert "rule=DNA_ligase_text" in ligase["evidence"]
    # RNA ligasa no entra; un inhibidor de ligasa no es la ligasa.
    assert classify_protein(product="RNA ligase")["class"] == CLASS_UNKNOWN
    assert classify_protein(
        product="DNA ligase inhibitor")["class"] == CLASS_UNKNOWN


def test_ssdna_binding_by_text_and_go():
    ssb = classify_protein(
        gene="ssb", product="single-stranded DNA-binding protein")
    assert ssb["class"] == CLASS_SSDNA_BINDING
    assert ssb["subclass"] == "SSB"
    assert "rule=ssDNA_binding_text" in ssb["evidence"]

    by_go = classify_protein(
        product="hypothetical protein",
        go_terms=[{"go_id": "GO:0003697",
                   "go_name": "single-stranded DNA binding"}],
    )
    assert by_go["class"] == CLASS_SSDNA_BINDING
    assert by_go["confidence"] == "low"  # GO solo no eleva confianza
    assert "go=GO:0003697" in by_go["evidence"]

    # dsDNA y un inhibidor de SSB no son la proteína ssDNA.
    assert classify_protein(
        product="double-stranded DNA-binding protein"
    )["class"] != CLASS_SSDNA_BINDING
    assert classify_protein(
        product="single-stranded DNA-binding protein inhibitor"
    )["class"] == CLASS_UNKNOWN


def test_tf_hth_and_family_subclasses():
    cases = [
        # (producto, tf_family, hmm_dbd, subclase esperada)
        ("HTH domain protein", "other", "HTH_18", "HTH"),
        ("winged helix transcriptional regulator", "other", "wHTH",
         "winged_helix"),
        ("LacI family transcriptional regulator", "LacI", "", "LacI"),
        ("TetR family transcriptional regulator", "other", "TetR_N", "TetR"),
        ("response regulator transcription factor", "response_regulator",
         "", "response_regulator"),
        # La familia específica gana sobre el HMM genérico HTH_1.
        ("LysR family transcriptional regulator", "LysR_substrate", "HTH_1",
         "LysR_substrate"),
    ]
    for product, family, dbd, subclass in cases:
        result = classify_protein(
            product=product,
            tf_row={
                "tf_candidate": "yes", "tf_family": family,
                "hmm_dbd": dbd, "diamond_tf": "yes",
                "architecture": "tf_like", "confidence": "high",
            },
        )
        assert result["class"] == CLASS_TF, (product, result)
        assert result["subclass"] == subclass, (product, result)
        assert f"tf_subclass={subclass}" in result["evidence"], result

    # Sin DBD y con familia genérica sigue sin ser TF.
    assert classify_protein(
        product="HTH domain protein",
        tf_row={"tf_candidate": "yes", "tf_family": "other",
                "hmm_dbd": "", "diamond_tf": "no",
                "architecture": "tf_like"},
    )["class"] != CLASS_TF


def test_structure_marker_present_and_absent(tmp_path: Path):
    data, out = _make_data(tmp_path)
    assert detect_structure_contacts(data) is None
    assert _run(data, out).ok
    rows = _read(out / "dna_binding_proteins" / "dbgen" /
                 "dna_binding_proteins.tsv")
    assert rows
    assert all("structure_contact=available" not in row["evidence"]
               for row in rows)

    pdb_dir = data / "structures" / "pdb_contacts"
    pdb_dir.mkdir(parents=True)
    (pdb_dir / "1ABC.pdb").write_text(
        "HEADER    TEST\nATOM      1  CA  ALA A   1       0.000   0.000   0.000\n",
        encoding="utf-8",
    )
    assert detect_structure_contacts(data) == pdb_dir

    result = _run(data, out)
    assert result.ok, result.error
    rows = _read(out / "dna_binding_proteins" / "dbgen" /
                 "dna_binding_proteins.tsv")
    assert rows
    for row in rows:
        assert "structure_contact=available" in row["evidence"]
        assert "structure_scope=dataset_level_no_gene_mapping" in row["evidence"]
        # Disponibilidad de dataset, nunca contacto demostrado ni mapeo.
        assert "structure_contact=yes" not in row["evidence"]
    summary = json.loads(
        (out / "dna_binding_proteins" / "dbgen" /
         "dna_binding_proteins_summary.json").read_text(encoding="utf-8"))
    assert summary["structure_contact"] == "available"
    assert summary["structure_scope"] == "dataset_level_no_gene_mapping"
    assert summary["inputs"]["pdb_contacts"].endswith("pdb_contacts")


def test_confidence_by_channels():
    text_only = classify_protein(
        product="DNA recombination/repair protein RecA")
    assert text_only["class"] == CLASS_DNA_REPAIR
    assert text_only["confidence"] == "medium"
    assert "channels=text" in text_only["evidence"]

    domain_only = classify_protein(
        product="",
        tf_row={"tf_candidate": "yes", "hmm_dbd": "HTH_18",
                "diamond_tf": "yes", "tf_family": "other",
                "architecture": "tf_like"},
    )
    assert domain_only["class"] == CLASS_TF
    assert domain_only["confidence"] == "medium"
    assert "channels=domain" in domain_only["evidence"]

    text_and_domain = classify_protein(
        product="LysR family transcriptional regulator",
        tf_row={"tf_candidate": "yes", "tf_family": "LysR_substrate",
                "architecture": "tf_like"},
    )
    assert text_and_domain["confidence"] == "high"
    assert "channels=text+domain" in text_and_domain["evidence"]

    go_only = classify_protein(
        product="hypothetical protein",
        go_terms=[{"go_id": "GO:0006281", "go_name": "DNA repair"}],
    )
    assert go_only["class"] == CLASS_DNA_REPAIR
    assert go_only["confidence"] == "low"
    assert "channels=go" in go_only["evidence"]

    # GO no sube la confianza por sí solo, ni siquiera con texto.
    text_and_go = classify_protein(
        product="DNA repair protein Y",
        go_terms=[{"go_id": "GO:0006281", "go_name": "DNA repair"}],
    )
    assert text_and_go["confidence"] == "medium"
    assert "channels=text+go" in text_and_go["evidence"]

    with_structure = classify_protein(
        product="DNA polymerase III subunit alpha", structure_contact=True)
    assert with_structure["confidence"] == "high"
    assert "channels=text+structure" in with_structure["evidence"]
    assert "structure_scope=protein_contact" in with_structure["evidence"]

    # unknown siempre low, aunque el producto sea específico.
    unknown = classify_protein(product="putative transcriptional regulator")
    assert unknown["class"] == CLASS_UNKNOWN
    assert unknown["confidence"] == "low"


def test_target_binding_and_inhibitor_controls():
    for product in (
        "DNA polymerase III subunit beta-binding protein",
        "RecA-binding protein",
        "DNA ligase-interacting protein",
        "H-NS- and StpA-binding protein",
    ):
        result = classify_protein(product=product)
        assert result["class"] == CLASS_UNKNOWN, (product, result)
        assert result["subclass"] in {
            "target_binding_protein", "inhibitor_or_antagonist",
        }, (product, result)

    for product in (
        "DNA gyrase inhibitor YacG",
        "RecA inhibitor",
        "DNA ligase inhibitor",
        "single-stranded DNA-binding protein inhibitor",
        "inhibitor of single-stranded DNA-binding protein",
    ):
        assert classify_protein(product=product)["class"] == CLASS_UNKNOWN


def test_recombinase_and_nuclease_classes():
    assert classify_protein(
        product="IS5 transposase and trans-activator"
    )["class"] == CLASS_RECOMBINASE
    assert classify_protein(
        product="putative phage integrase"
    )["subclass"] == "integrase"
    assert classify_protein(
        product="exodeoxyribonuclease VII subunit XseB"
    )["class"] == CLASS_NUCLEASE
    assert classify_protein(
        product="endoribonuclease YbeY")["class"] == CLASS_UNKNOWN


def test_include_unknown_false_filters_output_but_not_summary(tmp_path: Path):
    data, out = _make_data(tmp_path)
    result = _run(data, out, include_unknown=False)
    assert result.ok, result.error
    rows = _read(out / "dna_binding_proteins" / "dbgen" /
                 "dna_binding_proteins.tsv")
    assert rows
    assert all(row["class"] != CLASS_UNKNOWN for row in rows)
    summary = json.loads(
        (out / "dna_binding_proteins" / "dbgen" /
         "dna_binding_proteins_summary.json").read_text(encoding="utf-8"))
    assert summary["unknown"] >= 1
    assert summary["rows_written"] == len(rows)


def test_status_synthetic(tmp_path: Path):
    data, _out = _make_data(tmp_path)
    status = status_fn(data)
    assert status.available
    assert status.detail["genomes_with_genes"] == 1
    assert status.detail["genomes_with_tf_candidates"] == 1
    assert status.detail["genomes_with_sigma_factors"] == 1
    assert status.detail["genomes_with_functional"] == 1
    assert status.detail["pdb_contacts_available"] is False


def test_run_rejects_invalid_genome(tmp_path: Path):
    data, out = _make_data(tmp_path)
    module = get("dna_binding_proteins")
    assert module is not None
    result = run_fn(RunContext(data, out, module.config({})), "../evil")
    assert not result.ok
    assert "inválido" in (result.error or "")


def test_readme_and_docs_declare_date_and_benchmark():
    readme = (ROOT / "modules" / "dna_binding_proteins" / "README.md").read_text(
        encoding="utf-8")
    doc = (ROOT / "docs" / "DNA_BINDING_PROTEINS.md").read_text(
        encoding="utf-8")
    for text in (readme, doc):
        assert "2026-11-30" in text
        assert "no_gold" in text
    assert "Herramientas" in readme
    assert "Créditos" in readme
    assert "partial" in readme
