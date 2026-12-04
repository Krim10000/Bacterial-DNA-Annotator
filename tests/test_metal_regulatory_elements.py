"""Pruebas sintéticas de ``metal_regulatory_elements``.

No usan red, datos reales ni estructuras. Construyen un genoma mínimo con
operones, un TF de cada familia, PWMs sintéticas y motivos colocados a
propósito para verificar:

- escaneo en ambas orientaciones y mapeo de coordenadas;
- p-valor empírico y FDR;
- estados ``curated_motif``/``de_novo_motif``/``predicted_occupancy``/``no_pwm``/
  ``no_evidence``/``not_checked``;
- que FNR quede redox/O2 y no exija metal;
- que un TF sin PWM nunca reciba un sitio inventado;
- que ``pocket_metals`` sea solo apoyo y no evidencia de ADN.
"""
from __future__ import annotations

import csv
import json
import random
import shutil
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.metal_regulatory_elements.module import (
    EFFECTOR_COLUMNS,
    MODULE_ID,
    TFBS_COLUMNS,
    _bh_fdr,
    _empirical_p,
    _promoter_for_site,
    _revcomp,
)
from modules.metal_regulatory_elements.profiles import (
    FAMILIES,
    FAMILY_BY_ID,
    FAMILY_ORDER,
    family_for_alias,
    family_for_product,
)

FUR = "TTATTATTATTA"
FNR = "TTGATATATATCAA"
NIKR = "GATAAGATAAGA"
PLUS_OPERON = "g1:chr:800:+"
MINUS_OPERON = "g1:chr:2100:-"
THIRD_OPERON = "g1:chr:3200:+"


# ---------------------------------------------------------------------------
# Utilidades de dataset
# ---------------------------------------------------------------------------
def _pwm_json(consensus: str) -> str:
    matrix = [[2.0 if base == preferred else -2.0 for base in "ACGT"]
              for preferred in consensus]
    return json.dumps(matrix)


def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _tsv(path: Path, columns: list[str],
         rows: list[dict[str, str]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})
    return path


def _read(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _make_dataset(tmp_path: Path, *, include_tf_pwms: bool = True,
                  include_sequence: bool = True,
                  include_promoter_pwms: bool = True,
                  include_de_novo: bool = False,
                  include_inventory: bool = True,
                  regulon_edges: list[dict[str, str]] | None = None
                  ) -> tuple[Path, Path, Path | None]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    genome = "g1"
    base = data / "regulation" / genome
    base.mkdir(parents=True, exist_ok=True)

    # Genoma sintético de 4000 pb; los motivos se colocan en posiciones
    # conocidas y el resto es aleatorio reproducible.
    rng = random.Random(11)
    sequence = list("".join(rng.choice("ACGT") for _ in range(4000)))

    def put(position: int, motif: str) -> None:
        sequence[position:position + len(motif)] = list(motif)

    if include_sequence:
        put(600, FUR)                 # upstream del operón + (TSS 799)
        put(650, FNR)                 # upstream del operón +
        put(700, NIKR)                # upstream del operón +
        put(730, "TTGACA")            # caja -35 sintética
        put(750, "TATAAT")            # caja -10 sintética
        put(2500, _revcomp(FUR))      # upstream reverso del operón - (TSS 2400)
        fasta = base / "genome.fna"
        _write(fasta, ">chr\n" + "".join(sequence) + "\n")
        seq_source = {"kind": "fasta", "path": str(fasta)}
    else:
        seq_source = {"kind": "fasta",
                      "path": str(base / "missing_genome.fna")}
    _write(base / "genes_meta.json",
           json.dumps({"genome": genome, "contigs": {"chr": 4000},
                       "seq_source": seq_source}, indent=2))

    operons = [
        {"operon_id": PLUS_OPERON, "label": "plusA", "contig": "chr",
         "start": "800", "end": "1100", "strand": "1", "n_genes": "1",
         "genes": "b1", "gene_names": "ftnA"},
        {"operon_id": MINUS_OPERON, "label": "minusB", "contig": "chr",
         "start": "2100", "end": "2400", "strand": "-1", "n_genes": "1",
         "genes": "b2", "gene_names": "znuA"},
        {"operon_id": THIRD_OPERON, "label": "thirdC", "contig": "chr",
         "start": "3200", "end": "3400", "strand": "1", "n_genes": "1",
         "genes": "b3", "gene_names": "mntH"},
    ]
    _tsv(base / "operons.tsv",
         ["operon_id", "label", "contig", "start", "end", "strand",
          "n_genes", "genes", "gene_names"], operons)
    _tsv(base / "operon_genes.tsv",
         ["operon_id", "position", "gene_id", "gene_name", "contig",
          "start", "end", "strand"],
         [{"operon_id": PLUS_OPERON, "position": "1", "gene_id": "b1",
           "gene_name": "ftnA", "contig": "chr", "start": "800",
           "end": "1100", "strand": "1"},
          {"operon_id": MINUS_OPERON, "position": "1", "gene_id": "b2",
           "gene_name": "znuA", "contig": "chr", "start": "2100",
           "end": "2400", "strand": "-1"},
          {"operon_id": THIRD_OPERON, "position": "1", "gene_id": "b3",
           "gene_name": "mntH", "contig": "chr", "start": "3200",
           "end": "3400", "strand": "1"}])

    if include_inventory:
        _tsv(data / "tf_candidates" / genome / "tf_candidates.tsv",
             ["genome", "protein_id", "gene", "tf_candidate", "status",
              "confidence", "diamond_target"],
             [
                 {"genome": genome, "protein_id": "p_fur", "gene": "fur",
                  "tf_candidate": "yes", "status": "candidate",
                  "confidence": "high",
                  "diamond_target": "Ferric uptake regulation protein"},
                 {"genome": genome, "protein_id": "p_fnr", "gene": "fnr",
                  "tf_candidate": "yes", "status": "candidate",
                  "confidence": "high",
                  "diamond_target": "Fumarate and nitrate reduction regulator"},
                 {"genome": genome, "protein_id": "p_cuer", "gene": "cueR",
                  "tf_candidate": "yes", "status": "candidate",
                  "confidence": "high",
                  "diamond_target": "HTH-type transcriptional regulator CueR"},
                 {"genome": genome, "protein_id": "p_nikr", "gene": "nikR",
                  "tf_candidate": "yes", "status": "candidate",
                  "confidence": "high",
                  "diamond_target": "Nickel-responsive regulator"},
                 # TF con dominio MerR pero SIN producto de mercurio: no debe
                 # asignarse a la familia MerR.
                 {"genome": genome, "protein_id": "p_blur", "gene": "bluR",
                  "tf_candidate": "yes", "status": "candidate",
                  "confidence": "high",
                  "diamond_target": "HTH-type transcriptional repressor BluR"},
             ])
        _tsv(base / "genes.tsv",
             ["genome", "contig", "start", "end", "strand", "gene_id",
              "locus_tag", "gene_name", "product", "confidence"],
             [
                 {"genome": genome, "contig": "chr", "start": "1",
                  "end": "100", "strand": "1", "gene_id": "p_fur",
                  "locus_tag": "b0001", "gene_name": "fur",
                  "product": "Ferric uptake regulation protein",
                  "confidence": "high"},
                 {"genome": genome, "contig": "chr", "start": "101",
                  "end": "200", "strand": "1", "gene_id": "p_fnr",
                  "locus_tag": "b0002", "gene_name": "fnr",
                  "product": "Fumarate and nitrate reduction regulator",
                  "confidence": "high"},
                 {"genome": genome, "contig": "chr", "start": "201",
                  "end": "300", "strand": "1", "gene_id": "p_cuer",
                  "locus_tag": "b0003", "gene_name": "cueR",
                  "product": "HTH-type transcriptional regulator CueR",
                  "confidence": "high"},
                 {"genome": genome, "contig": "chr", "start": "301",
                  "end": "400", "strand": "1", "gene_id": "p_nikr",
                  "locus_tag": "b0004", "gene_name": "nikR",
                  "product": "Nickel-responsive regulator",
                  "confidence": "high"},
                 {"genome": genome, "contig": "chr", "start": "401",
                  "end": "500", "strand": "1", "gene_id": "p_blur",
                  "locus_tag": "b0005", "gene_name": "bluR",
                  "product": "HTH-type transcriptional repressor BluR",
                  "confidence": "high"},
             ])
        edges = regulon_edges or []
        _write(base / "regulon.json",
               json.dumps({"genome": genome,
                           "tfs_present": ["Fur", "FNR", "CueR", "NikR"],
                           "tfs_modeled": ["Fur", "FNR"],
                           "edges": edges}, indent=2))

    if include_tf_pwms:
        _tsv(data / "regulondb" / "gt" / "tf_pwms.tsv",
             ["tf", "n_sites", "width", "consensus", "info_bits", "pwm"],
             [
                 {"tf": "Fur", "n_sites": "25", "width": str(len(FUR)),
                  "consensus": FUR, "info_bits": "12.0",
                  "pwm": _pwm_json(FUR)},
                 {"tf": "FNR", "n_sites": "20", "width": str(len(FNR)),
                  "consensus": FNR, "info_bits": "13.0",
                  "pwm": _pwm_json(FNR)},
             ])
    else:
        # Archivo ausente: el módulo debe emitir no_pwm, no inventar sitios.
        (data / "regulondb" / "gt").mkdir(parents=True, exist_ok=True)

    if include_promoter_pwms:
        _tsv(data / "regulondb" / "gt" / "promoter_pwms.tsv",
             ["sigma", "box", "n_sites", "width", "consensus", "info_bits",
              "pwm"],
             [
                 {"sigma": "sigma70", "box": "-10", "n_sites": "100",
                  "width": "6", "consensus": "TATAAT", "info_bits": "8.0",
                  "pwm": _pwm_json("TATAAT")},
                 {"sigma": "sigma70", "box": "-35", "n_sites": "100",
                  "width": "6", "consensus": "TTGACA", "info_bits": "8.0",
                  "pwm": _pwm_json("TTGACA")},
             ])

    motif_table: Path | None = None
    if include_de_novo:
        motif_table = (data / "metal_regulatory_elements" / genome /
                       "de_novo_motifs.tsv")
        _tsv(motif_table, ["tf", "n_sites", "width", "consensus", "info_bits",
                           "pwm"],
             [{"tf": "NikR", "n_sites": "12", "width": str(len(NIKR)),
               "consensus": NIKR, "info_bits": "10.0",
               "pwm": _pwm_json(NIKR)}])
    return data, out, motif_table


def _run(data: Path, out: Path, **config):
    module = get(MODULE_ID)
    assert module is not None
    values = {"null_windows": 200, "seed": 7}
    values.update(config)
    ctx = RunContext(data_root=data, out_root=out,
                     config=module.config(values))
    return module, module.run(ctx, "g1")


def _find(rows: list[dict[str, str]], **criteria: str) -> dict[str, str]:
    for row in rows:
        if all(row.get(key) == value for key, value in criteria.items()):
            return row
    raise AssertionError(f"No hay fila con {criteria}; filas={len(rows)}")


# ---------------------------------------------------------------------------
# Contrato y catálogo
# ---------------------------------------------------------------------------
def test_module_contract():
    module = get(MODULE_ID)
    assert module is not None
    assert module.scope == "species"
    assert module.modes == ("species",)
    assert module.input_kind == "genome"
    assert module.experimental is True
    assert module.docs == "modules/metal_regulatory_elements/README.md"
    keys = [option.key for option in module.options]
    assert len(keys) == len(set(keys))
    defaults = module.defaults()
    assert defaults["upstream_bp"] == 300
    assert defaults["fdr_max"] == 0.10
    assert defaults["promoter_sigma"] == "sigma70"
    with pytest.raises(ValueError):
        module.config({"upstream_bp": 5})
    assert "8 familias" in module.selftest()


def test_profiles_catalog_has_no_motifs():
    assert set(FAMILY_ORDER) == {
        "Fur", "Zur", "NikR", "MerR", "CueR", "ArsR", "DtxR/IdeR", "FNR"}
    assert len(FAMILIES) == 8
    fnr = FAMILY_BY_ID["FNR"]
    assert fnr.signal_type == "redox"
    assert fnr.metal == ""
    assert fnr.metal_required == "no"
    assert "O2" in fnr.signal
    fur = FAMILY_BY_ID["Fur"]
    assert fur.metal == "Fe2+"
    assert "fe" in fur.allowed_metals
    for family in FAMILIES:
        assert family.reference
        assert not hasattr(family, "matrix")
        assert not hasattr(family, "pwm")
    assert family_for_alias("fur") is FAMILY_BY_ID["Fur"]
    assert family_for_alias("cueR") is FAMILY_BY_ID["CueR"]
    assert family_for_product("Nickel-responsive regulator") \
        is FAMILY_BY_ID["NikR"]
    assert family_for_product("MerR family transcriptional regulator") is None


def test_status_reports_regulation_and_warns_without_tf_pwms(tmp_path: Path):
    module = get(MODULE_ID)
    assert module is not None
    missing = module.status(tmp_path)
    assert missing.available is False
    (tmp_path / "regulation" / "g1").mkdir(parents=True)
    available = module.status(tmp_path)
    assert available.available is True
    assert any("tf_pwms" in reason for reason in available.reasons)
    assert module.status(tmp_path, "species").available is True
    assert module.status(tmp_path, "catalog").available is False


# ---------------------------------------------------------------------------
# Escaneo sintético
# ---------------------------------------------------------------------------
def test_synthetic_scan_outputs_and_orientation(tmp_path: Path):
    data, out, _ = _make_dataset(tmp_path)
    _module, result = _run(data, out)
    assert result.ok, result.error
    tfbs_path = result.outputs["tfbs"]
    effectors_path = result.outputs["effectors"]
    summary_path = result.outputs["summary"]
    assert tfbs_path.exists() and effectors_path.exists() and summary_path.exists()

    tfbs = _read(tfbs_path)
    assert {tuple(row) for row in tfbs} == {tuple(TFBS_COLUMNS)}
    effectors = _read(effectors_path)
    assert {tuple(row) for row in effectors} == {tuple(EFFECTOR_COLUMNS)}

    # Fur directo en el operón +: posición 601-612 (1-based inclusive).
    fur_plus = _find(tfbs, family="Fur", operon_id=PLUS_OPERON)
    assert fur_plus["site_start"] == "601"
    assert fur_plus["site_end"] == "612"
    assert fur_plus["site_sequence"] == FUR
    assert fur_plus["site_strand"] == "+"
    assert fur_plus["orientation"] == "same"
    assert fur_plus["status"] == "curated_motif"
    assert fur_plus["claim_level"] == "predicted_occupancy"
    assert fur_plus["motif_source"] == "regulondb_gt_tf_pwms"
    assert float(fur_plus["pvalue"]) <= 0.05
    assert float(fur_plus["fdr"]) <= 0.10
    assert float(fur_plus["dist_to_tss"]) > 0

    # Fur en el operón -: el motivo está en la hebra reversa y la orientación
    # relativa al operón es la misma.
    fur_minus = _find(tfbs, family="Fur", operon_id=MINUS_OPERON)
    assert fur_minus["site_start"] == "2501"
    assert fur_minus["site_end"] == "2512"
    assert fur_minus["site_sequence"] == FUR
    assert fur_minus["site_strand"] == "-"
    assert fur_minus["orientation"] == "same"

    fnr = _find(tfbs, family="FNR", operon_id=PLUS_OPERON)
    assert fnr["site_sequence"] == FNR
    assert fnr["claim_level"] == "predicted_occupancy"

    for row in tfbs:
        assert row["claim_level"] == "predicted_occupancy"
        assert row["status"] in {"curated_motif", "de_novo_motif"}
        assert "ChIP" not in row["claim_level"]
    assert len({row["rank"] for row in tfbs}) == len(tfbs)

    fur_eff = _find(effectors, family="Fur")
    assert fur_eff["present"] == "yes"
    assert fur_eff["status"] == "curated_motif"
    assert fur_eff["claim_level"] == "predicted_occupancy"
    assert int(fur_eff["n_sites"]) >= 1
    assert fur_eff["metal"] == "Fe2+"
    assert fur_eff["metal_claimed_by"] == "family_reference"
    assert fur_eff["metal_required"] == "yes"

    fnr_eff = _find(effectors, family="FNR")
    assert fnr_eff["status"] == "curated_motif"
    assert fnr_eff["signal_type"] == "redox"
    assert fnr_eff["metal"] == ""
    assert fnr_eff["metal_required"] == "no"
    assert "O2" in fnr_eff["signal"]

    cuer = _find(effectors, family="CueR")
    assert cuer["present"] == "yes"
    assert cuer["pwm_available"] == "no"
    assert cuer["motif_status"] == "no_pwm"
    assert cuer["status"] == "no_pwm"
    assert not [row for row in tfbs if row["family"] == "CueR"]

    zur = _find(effectors, family="Zur")
    assert zur["present"] == "no"
    assert zur["status"] == "no_evidence"
    assert not [row for row in effectors if row["tf"] == "bluR"]

    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["not_chip"] is True
    assert summary["claim_level"] == "predicted_occupancy"
    assert "ChIP" in summary["never_claims"]
    assert summary["inputs"]["tf_pwms"]["present"] is True
    assert summary["inputs"]["sequence"]["present"] is True
    assert summary["counts"]["n_sites"] == len(tfbs)
    assert summary["by_status"]["curated_motif"] >= 1
    assert summary["by_status"]["no_pwm"] >= 1
    assert summary["by_status"]["no_evidence"] >= 1
    assert summary["by_family"]["Fur"]["n_sites"] >= 1


def test_no_pwm_never_invents_sites(tmp_path: Path):
    data, out, _ = _make_dataset(tmp_path, include_tf_pwms=False)
    _module, result = _run(data, out)
    assert result.ok, result.error
    tfbs = _read(result.outputs["tfbs"])
    assert tfbs == []
    effectors = _read(result.outputs["effectors"])
    for family in ("Fur", "FNR", "CueR", "NikR"):
        row = _find(effectors, family=family)
        assert row["pwm_available"] == "no"
        assert row["motif_status"] == "no_pwm"
        assert row["status"] == "no_pwm"
        assert row["n_sites"] == "0"
        assert row["best_site"] == ""
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_sites"] == 0
    assert summary["inputs"]["tf_pwms"]["present"] is False
    assert any("no_pwm" in warning for warning in summary["warnings"])


def test_missing_sequence_marks_not_checked(tmp_path: Path):
    data, out, _ = _make_dataset(tmp_path, include_sequence=False)
    _module, result = _run(data, out)
    assert result.ok, result.error
    assert _read(result.outputs["tfbs"]) == []
    effectors = _read(result.outputs["effectors"])
    fur = _find(effectors, family="Fur")
    assert fur["pwm_available"] == "yes"
    assert fur["status"] == "not_checked"
    assert fur["motif_status"] == "not_checked"
    cuer = _find(effectors, family="CueR")
    assert cuer["status"] == "no_pwm"  # sin PWM no hace falta secuencia
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["sequence"]["present"] is False
    assert any("secuencia" in warning for warning in summary["warnings"])


def test_missing_inventory_marks_not_checked(tmp_path: Path):
    data, out, _ = _make_dataset(tmp_path)
    for path in (data / "tf_candidates", data / "regulation" / "g1" /
                 "genes.tsv", data / "regulation" / "g1" / "regulon.json"):
        if path.is_dir():
            shutil.rmtree(path)
        elif path.exists():
            path.unlink()
    _module, result = _run(data, out)
    assert result.ok, result.error
    effectors = _read(result.outputs["effectors"])
    assert effectors
    assert all(row["status"] == "not_checked" for row in effectors)
    assert all(row["present"] == "unknown" for row in effectors)
    assert _read(result.outputs["tfbs"]) == []


def test_de_novo_table_uses_declared_motif(tmp_path: Path):
    data, out, motif_table = _make_dataset(
        tmp_path, include_tf_pwms=False, include_de_novo=True)
    assert motif_table is not None
    _module, result = _run(data, out, motif_table=str(motif_table))
    assert result.ok, result.error
    tfbs = _read(result.outputs["tfbs"])
    nikr_site = _find(tfbs, family="NikR", operon_id=PLUS_OPERON)
    assert nikr_site["status"] == "de_novo_motif"
    assert nikr_site["motif_status"] == "de_novo_motif"
    assert nikr_site["motif_source"] == "de_novo_table"
    assert nikr_site["claim_level"] == "predicted_occupancy"
    effectors = _read(result.outputs["effectors"])
    nikr = _find(effectors, family="NikR")
    assert nikr["status"] == "de_novo_motif"
    assert nikr["motif_status"] == "de_novo_motif"
    fur = _find(effectors, family="Fur")
    assert fur["status"] == "no_pwm"
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["de_novo_motifs"]["present"] is True
    assert summary["counts"]["n_pwm_de_novo"] >= 1


# ---------------------------------------------------------------------------
# Efectores, regulón y pocket_metals
# ---------------------------------------------------------------------------
def _write_effector_consensus(out: Path, rows: list[dict[str, str]]) -> Path:
    columns = ["genome", "tf", "effector", "effector_type", "ion", "sign",
               "source", "pmid", "evidence", "claim_level", "status"]
    return _tsv(out / "effector_consensus" / "g1" /
                "tf_effector_edges.tsv", columns, rows)


def _write_pocket_metals(out: Path, rows: list[dict[str, str]]) -> Path:
    columns = ["accession", "pocket_rank", "genome", "protein_id",
               "metal_label", "ions", "notes"]
    return _tsv(out / "pocket_metals" / "g1_pocket_metal_labels.tsv",
                columns, rows)


def test_effector_consensus_and_pocket_support(tmp_path: Path):
    data, out, _ = _make_dataset(tmp_path)
    _write_effector_consensus(out, [
        {"genome": "g1", "tf": "Fur", "effector": "Fe2+",
         "effector_type": "metal", "ion": "Fe2+", "sign": "-",
         "source": "PRODORIC", "pmid": "111", "evidence": "curated_metal",
         "claim_level": "curated_reference", "status": "curated"},
        {"genome": "g1", "tf": "CueR", "effector": "Cu+",
         "effector_type": "metal", "ion": "Cu+", "sign": "+",
         "source": "PRODORIC", "pmid": "222", "evidence": "curated_metal",
         "claim_level": "curated_reference", "status": "curated"},
        {"genome": "g1", "tf": "FNR", "effector": "O2",
         "effector_type": "redox", "ion": "", "sign": "-",
         "source": "PRODORIC", "pmid": "333", "evidence": "redox",
         "claim_level": "curated_reference", "status": "curated"},
    ])
    _write_pocket_metals(out, [
        {"accession": "x", "pocket_rank": "1", "genome": "g1",
         "protein_id": "p_fur", "metal_label": "metal", "ions": "Fe2+",
         "notes": "bolsillo"},
    ])
    _module, result = _run(data, out)
    assert result.ok, result.error
    effectors = _read(result.outputs["effectors"])

    fur = _find(effectors, family="Fur")
    assert fur["metal"] == "Fe2+"
    assert fur["metal_declared"] == "Fe2+"
    assert "effector_consensus" in fur["metal_claimed_by"]
    assert fur["metal_conflict"] == "no"
    assert fur["effector_source"] == "PRODORIC"
    assert fur["pocket_metal_support"] == "metal"
    assert "Fe2+" in fur["pocket_metal_ions"]

    cuer = _find(effectors, family="CueR")
    assert cuer["metal"] == "Cu+"
    assert "effector_consensus" in cuer["metal_claimed_by"]
    assert cuer["status"] == "no_pwm"  # un efector no es un sitio de ADN

    fnr = _find(effectors, family="FNR")
    assert fnr["signal_type"] == "redox"
    assert fnr["metal"] == ""
    assert fnr["metal_required"] == "no"

    # La fila de sitio también refleja la fuente específica, pero sigue siendo
    # predicted_occupancy y nunca ChIP.
    tfbs = _read(result.outputs["tfbs"])
    fur_site = _find(tfbs, family="Fur", operon_id=PLUS_OPERON)
    assert fur_site["metal"] == "Fe2+"
    assert "effector_consensus" in fur_site["metal_claimed_by"]
    assert fur_site["claim_level"] == "predicted_occupancy"

    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["inputs"]["effector_consensus"]["present"] is True
    assert summary["inputs"]["pocket_metals"]["present"] is True
    assert summary["inputs"]["pocket_metals"]["role"] == "efector_support_only"
    assert any("pocket_metals" in warning for warning in summary["warnings"])


def test_metal_conflict_is_visible(tmp_path: Path):
    data, out, _ = _make_dataset(tmp_path)
    _write_effector_consensus(out, [
        {"genome": "g1", "tf": "Fur", "effector": "Ni2+",
         "effector_type": "metal", "ion": "Ni2+", "sign": "-",
         "source": "PRODORIC", "pmid": "444", "evidence": "curated_metal",
         "claim_level": "curated_reference", "status": "curated"},
    ])
    _module, result = _run(data, out)
    assert result.ok, result.error
    fur = _find(_read(result.outputs["effectors"]), family="Fur")
    assert fur["metal"] == "Ni2+"
    assert fur["metal_family"] == "Fe2+"
    assert fur["metal_conflict"] == "yes"
    assert "Conflicto" in fur["warnings"]


def test_regulon_gives_predicted_occupancy_without_pwm(tmp_path: Path):
    data, out, _ = _make_dataset(
        tmp_path, include_tf_pwms=False,
        regulon_edges=[{"tf": "CueR", "target_operon": PLUS_OPERON,
                        "effector": "Cu+", "source": "documented",
                        "site": ""}])
    _module, result = _run(data, out)
    assert result.ok, result.error
    cuer = _find(_read(result.outputs["effectors"]), family="CueR")
    assert cuer["status"] == "predicted_occupancy"
    assert cuer["claim_level"] == "predicted_occupancy"
    assert cuer["motif_status"] == "no_pwm"
    assert cuer["pwm_available"] == "no"
    assert cuer["n_sites"] == "0"
    assert PLUS_OPERON in cuer["regulon_targets"]
    assert "regulon_effector" in cuer["metal_claimed_by"]
    assert cuer["metal"] == "Cu+"
    assert _read(result.outputs["tfbs"]) == []


# ---------------------------------------------------------------------------
# Estadística y utilidades
# ---------------------------------------------------------------------------
def test_bh_and_empirical_p():
    qvalues = _bh_fdr([0.01, 0.02, 0.03, 0.04])
    assert qvalues == pytest.approx([0.04, 0.04, 0.04, 0.04])
    assert _bh_fdr([]) == []
    assert _empirical_p(10.0, [1.0, 2.0, 3.0]) == pytest.approx(0.25)
    assert _empirical_p(2.0, [1.0, 2.0, 3.0]) == pytest.approx(0.75)
    assert _empirical_p(1.0, []) == 1.0


def test_promoter_overlap_helper():
    boxes = [
        {"box": "-35", "start": 100, "end": 106, "score": 10.0,
         "consensus": "TTGACA"},
        {"box": "-10", "start": 120, "end": 126, "score": 9.0,
         "consensus": "TATAAT"},
    ]
    overlap = _promoter_for_site(118, 128, boxes)
    assert overlap["promoter_box_overlap"] == "yes"
    assert overlap["promoter_box_distance"] == "0"
    assert "-10" in overlap["promoter_box"]
    far = _promoter_for_site(10, 20, boxes)
    assert far["promoter_box_overlap"] == "no"
    assert float(far["promoter_box_distance"]) > 0
    empty = _promoter_for_site(10, 20, [])
    assert empty["promoter_box_overlap"] == ""


def test_deterministic_with_same_seed(tmp_path: Path):
    data, out1, _ = _make_dataset(tmp_path / "one")
    _data2, out2, _ = _make_dataset(tmp_path / "two")
    _module, first = _run(data, out1, seed=99)
    _module, second = _run(_data2, out2, seed=99)
    assert first.ok and second.ok
    assert first.outputs["tfbs"].read_text() == second.outputs["tfbs"].read_text()
    assert (first.outputs["effectors"].read_text()
            == second.outputs["effectors"].read_text())


def test_empty_inputs_still_writes_not_checked_outputs(tmp_path: Path):
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    _module, result = _run(data, out)
    assert result.ok, result.error
    assert result.outputs["tfbs"].exists()
    assert result.outputs["effectors"].exists()
    assert result.outputs["summary"].exists()
    effectors = _read(result.outputs["effectors"])
    assert len(effectors) == len(FAMILIES)
    assert all(row["status"] == "not_checked" for row in effectors)
    summary = json.loads(result.outputs["summary"].read_text(encoding="utf-8"))
    assert summary["counts"]["n_sites"] == 0
    assert summary["inputs"]["regulation"]["n_used"] == 0
