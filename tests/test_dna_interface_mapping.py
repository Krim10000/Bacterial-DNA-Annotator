"""Pruebas sintéticas de ``dna_interface_mapping``.

No usan datos reales, red ni DIAMOND. Construyen PDB mínimos de proteína + ADN,
un proteoma de dos proteínas, genes, candidatos a TF y un ``contacts.tsv``
mínimo. Verifican:

* mapeo exacto de un péptido PDB a su gen/TF;
* que un hit por debajo de 80 % de identidad no se publique;
* que un gen declarado no-TF no se publique;
* que sin PDB la salida sea explícita (cabecera vacía, ``no_data``);
* que sin ``tf_candidates.tsv`` el estado sea ``not_checked`` y ``tf`` vacío.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules.base import RunContext
from modules.dna_interface_mapping import module as mod
from modules.dna_interface_mapping.module import (
    CLAIM_LEVEL,
    FIELDS,
    STATUS_CANDIDATE,
    STATUS_NOT_CHECKED,
    ChainSequence,
    ContactAggregate,
    align_sequence_kmer,
    classify_tf,
    passes_thresholds,
    parse_pdb_protein_chains,
    run_fn,
    selftest_fn,
    status_fn,
)


# ---------------------------------------------------------------------------
# Utilidades de PDB sintético
# ---------------------------------------------------------------------------


def _atom_line(serial: int, atom: str, resname: str, chain: str,
               resseq: int, x: float, y: float, z: float,
               element: str) -> str:
    """Línea ATOM con columnas PDB fijas (0-based: chain=21, resseq=22:26)."""
    return (
        f"{'ATOM':<6}{serial:>5} {atom:<4} {resname:>3} "
        f"{chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.0:>6.2f}{0.0:>6.2f}"
        f"          {element:>2}"
    )


def _pdb_text(pdb_id: str, sequence: str) -> str:
    lines = [
        f"HEADER    {'':52}{pdb_id:>4}",
        "SOURCE    MOL_ID: 1;",
        "SOURCE   2 ORGANISM_SCIENTIFIC: ESCHERICHIA COLI;",
    ]
    serial = 1
    for index, aa in enumerate(sequence, start=1):
        resname = next(key for key, value in mod.AA_3TO1.items()
                       if value == aa and len(key) == 3 and key not in
                       {"ASX", "GLX", "UNK", "SEC", "PYL"})
        lines.append(_atom_line(serial, "CA", resname, "A", index,
                                float(index), 0.0, 0.0, "C"))
        serial += 1
    # Cadena de ADN: el parser debe ignorarla por no ser aminoácido.
    for index, resname in enumerate(("DA", "DC", "DG", "DT"), start=1):
        lines.append(_atom_line(serial, "P", resname, "B", index,
                                float(index), 2.0, 0.0, "P"))
        serial += 1
    lines.append("END")
    return "\n".join(lines) + "\n"


def _write_tsv(path: Path, fields: list[str], rows: list[list[str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


TF1 = "MKRISTTITTTITITTGNGAG"
NONTF1 = "MPEPTIDEKLAW"
LOW = "MKRISTAAAAAV"          # 6/12 = 50 % contra TF1
PEPTIDE = "MKRISTTITTTI"       # 100 % de la cadena, contenida en TF1


def _fixture(tmp_path: Path, *, with_tf: bool = True) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    pdb_dir = data / "structures" / "pdb_contacts_expanded"
    pdb_dir.mkdir(parents=True)

    (pdb_dir / "TST1.pdb").write_text(_pdb_text("TST1", PEPTIDE),
                                      encoding="utf-8")
    (pdb_dir / "TST2.pdb").write_text(_pdb_text("TST2", LOW),
                                      encoding="utf-8")
    (pdb_dir / "TST3.pdb").write_text(_pdb_text("TST3", NONTF1),
                                      encoding="utf-8")

    reg = data / "regulation" / "ecoli_k12"
    reg.mkdir(parents=True)
    (reg / "proteins.faa").write_text(
        f">TF1\n{TF1}\n>NONTF1\n{NONTF1}\n>OTHER\nMPEPTIDEQQQQ\n",
        encoding="utf-8")
    _write_tsv(
        reg / "genes.tsv",
        ["genome", "gene_id", "locus_tag", "gene_name", "product"],
        [
            ["ecoli_k12", "TF1", "b0001", "tfx", "test transcription factor"],
            ["ecoli_k12", "NONTF1", "b0002", "non", "test enzyme"],
        ],
    )
    if with_tf:
        tf_dir = data / "tf_candidates" / "ecoli_k12"
        _write_tsv(
            tf_dir / "tf_candidates.tsv",
            ["genome", "protein_id", "gene", "tf_candidate", "status",
             "tf_family", "confidence"],
            [
                ["ecoli_k12", "TF1", "tfx", "yes", "candidate", "sigma",
                 "high"],
                ["ecoli_k12", "NONTF1", "non", "no", "not_candidate",
                 "other", "low"],
            ],
        )

    contacts = out / "dna_interface_dictionary_expanded" / "contacts.tsv"
    _write_tsv(
        contacts,
        ["pdb_id", "protein_chain", "interface_signature", "kmer",
         "kmer_valid", "contact_type", "distance"],
        [
            ["TST1", "A", "ARG:1|LYS:1", "ACG", "True", "base", "3.2"],
            ["TST1", "A", "ARG:1|LYS:1", "CGT", "True", "phosphate", "3.4"],
            ["TST2", "A", "ARG:2", "ACG", "True", "base", "3.1"],
            ["TST3", "A", "LEU:1", "TTA", "True", "sugar", "3.3"],
        ],
    )
    return data, out


def _run(data: Path, out: Path, **overrides) -> mod.ModuleResult:
    config = {
        "genomes": "ecoli_k12",
        "min_identity": 80.0,
        "min_coverage": 0.6,
        "alignment": "kmer",
        "kmer": 3,
        "min_chain_length": 5,
        "workers": 1,
    }
    config.update(overrides)
    ctx = RunContext(data_root=data, out_root=out, config=config,
                     log=lambda _message: None)
    return run_fn(ctx, None)


# ---------------------------------------------------------------------------
# Contrato y unidades
# ---------------------------------------------------------------------------


def test_fields_and_claim_contract():
    assert FIELDS == [
        "genome", "tf", "protein_id", "gene", "pdb_id", "chain", "identity",
        "coverage", "pdb_organism", "interface_signature", "kmers",
        "n_contacts", "claim_level", "status",
    ]
    assert CLAIM_LEVEL == "structural_match"
    assert STATUS_CANDIDATE == "candidate"
    assert STATUS_NOT_CHECKED == "not_checked"


def test_classify_tf_does_not_force():
    assert classify_tf({"tf_candidate": "yes", "tf_family": "other"})[0] is True
    assert classify_tf({"tf_candidate": "no", "tf_family": "sigma"})[0] is True
    assert classify_tf({"tf_candidate": "no", "tf_family": "other"})[0] is False
    assert classify_tf({"tf_candidate": "", "tf_family": "other"})[0] is False
    assert classify_tf(None)[0] is None


def test_parse_pdb_protein_chain_only():
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        chains, error = parse_pdb_protein_chains(Path(tmp) / "no_existe.pdb")
        assert chains == [] and error

        path = Path(tmp) / "TST9.pdb"
        path.write_text(_pdb_text("TST9", PEPTIDE), encoding="utf-8")
        chains, error = parse_pdb_protein_chains(path)
        assert error == ""
        assert len(chains) == 1
        chain: ChainSequence = chains[0]
        assert chain.pdb_id == "TST9"
        assert chain.chain == "A"
        assert chain.sequence == PEPTIDE
        assert chain.organism == "ESCHERICHIA COLI"


def test_kmer_fallback_exact_and_below_threshold():
    proteome = {"TF1": TF1, "NONTF1": NONTF1}
    hit = align_sequence_kmer(PEPTIDE, proteome, k=3)
    assert hit is not None
    assert hit.protein_id == "TF1"
    assert hit.identity == pytest.approx(100.0)
    assert hit.coverage == pytest.approx(1.0)
    assert passes_thresholds(hit, 80.0, 0.6)

    low = align_sequence_kmer(LOW, proteome, k=3)
    assert low is not None
    assert low.protein_id == "TF1"
    assert low.identity < 80.0
    assert not passes_thresholds(low, 80.0, 0.6)


def test_contact_aggregate_signature_and_kmers():
    aggregate = ContactAggregate(n_contacts=2)
    aggregate.signatures["ARG:1|LYS:1"] += 2
    aggregate.kmers.update({"ACG", "CGT"})
    assert aggregate.signature() == "ARG:1|LYS:1"
    assert aggregate.signature_conflict() is False
    assert sorted(aggregate.kmers) == ["ACG", "CGT"]


# ---------------------------------------------------------------------------
# Integración: mapeo exacto, hit bajo, gen no TF, sin PDB, sin tabla TF
# ---------------------------------------------------------------------------


def test_exact_pdb_peptide_maps_to_tf(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = _run(data, out)
    assert result.ok, result.error

    tsv = out / "dna_interface_mapping" / "ecoli_k12" / "tf_interface_map.tsv"
    rows = _read_tsv(tsv)
    assert len(rows) == 1, rows
    row = rows[0]
    assert row["genome"] == "ecoli_k12"
    assert row["tf"] == "tfx"
    assert row["protein_id"] == "TF1"
    assert row["gene"] == "tfx"
    assert row["pdb_id"] == "TST1"
    assert row["chain"] == "A"
    assert float(row["identity"]) == pytest.approx(100.0)
    assert float(row["coverage"]) == pytest.approx(1.0)
    assert row["pdb_organism"] == "ESCHERICHIA COLI"
    assert row["interface_signature"] == "ARG:1|LYS:1"
    assert row["kmers"] == "ACG;CGT"
    assert row["n_contacts"] == "2"
    assert row["claim_level"] == "structural_match"
    assert row["status"] == "candidate"

    summary = json.loads((out / "dna_interface_mapping" / "ecoli_k12" /
                          "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == "candidate"
    assert summary["counts"]["below_threshold"] >= 1
    assert summary["counts"]["excluded_non_tf"] == 1
    assert summary["benchmark"]["level"] == "partial"
    assert summary["benchmark"]["gold"] is False


def test_low_identity_hit_is_not_published(tmp_path: Path):
    data, out = _fixture(tmp_path)
    _run(data, out)
    rows = _read_tsv(out / "dna_interface_mapping" / "ecoli_k12" /
                     "tf_interface_map.tsv")
    assert [row["pdb_id"] for row in rows] == ["TST1"]


def test_non_tf_gene_is_not_published(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = _run(data, out)
    rows = _read_tsv(out / "dna_interface_mapping" / "ecoli_k12" /
                     "tf_interface_map.tsv")
    assert all(row["protein_id"] != "NONTF1" for row in rows)
    assert all(row["pdb_id"] != "TST3" for row in rows)
    sizes = result.metrics["genomes_detail"]["ecoli_k12"]["counts"]
    assert sizes["excluded_non_tf"] == 1


def test_without_tf_table_marks_not_checked(tmp_path: Path):
    data, out = _fixture(tmp_path, with_tf=False)
    result = _run(data, out)
    assert result.ok, result.error
    rows = _read_tsv(out / "dna_interface_mapping" / "ecoli_k12" /
                     "tf_interface_map.tsv")
    # Sin tabla TF no se puede distinguir TF de no-TF: todas las filas
    # mapeadas quedan not_checked, con tf vacío. No se fuerza ninguna.
    assert len(rows) == 2
    assert {row["protein_id"] for row in rows} == {"TF1", "NONTF1"}
    assert all(row["tf"] == "" for row in rows)
    assert all(row["status"] == "not_checked" for row in rows)
    assert all(row["claim_level"] == "structural_match" for row in rows)
    summary = json.loads((out / "dna_interface_mapping" / "ecoli_k12" /
                          "summary.json").read_text(encoding="utf-8"))
    assert "tf_candidates.tsv" in " ".join(summary["warnings"])


def test_without_pdb_writes_explicit_no_data(tmp_path: Path):
    data = tmp_path / "data"
    reg = data / "regulation" / "ecoli_k12"
    reg.mkdir(parents=True)
    (reg / "proteins.faa").write_text(f">TF1\n{TF1}\n", encoding="utf-8")
    _write_tsv(reg / "genes.tsv", ["genome", "gene_id", "gene_name"],
               [["ecoli_k12", "TF1", "tfx"]])
    out = tmp_path / "out"

    result = _run(data, out)
    assert not result.ok
    tsv = out / "dna_interface_mapping" / "ecoli_k12" / "tf_interface_map.tsv"
    assert tsv.exists()
    with tsv.open(encoding="utf-8") as fh:
        assert fh.readline().strip().split("\t") == FIELDS
        assert fh.readline() == ""
    summary = json.loads((out / "dna_interface_mapping" / "ecoli_k12" /
                          "summary.json").read_text(encoding="utf-8"))
    assert summary["status"] == "no_data"
    assert summary["errors"]


def test_status_and_selftest(tmp_path: Path):
    data, _out = _fixture(tmp_path)
    assert status_fn(data).available is True
    assert status_fn(tmp_path / "vacio").available is False
    assert selftest_fn()
