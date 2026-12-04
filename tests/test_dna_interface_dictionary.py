"""Pruebas sintéticas de ``dna_interface_dictionary``.

No usan datos reales ni red. Construyen PDB mínimos de proteína + ADN con
contactos cercanos y lejanos, y verifican base/fosfato/azúcar, k-mer, firma de
interfaz, estados ``observed``/``not_checked`` y las cuatro salidas.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.dna_interface_dictionary import module as mod
from modules.dna_interface_dictionary.module import (
    AA_RESIDUES,
    CLAIM_LEVEL,
    CONTACT_FIELDS,
    INTERFACE_KMER_FIELDS,
    RESIDUE_PREF_FIELDS,
    STATUS_NOT_CHECKED,
    STATUS_OBSERVED,
    Atom,
    ChainInfo,
    PdbStructure,
    aggregate_interface_kmers,
    aggregate_residue_preferences,
    classify_dna_atom,
    find_contacts,
    nucleic_type,
    parse_pdb,
    parse_pdb_text,
    residue_base,
    run_fn,
    status_fn,
)


# ---------------------------------------------------------------------------
# Utilidades de PDB sintético
# ---------------------------------------------------------------------------


def _atom_line(
    serial: int,
    atom: str,
    resname: str,
    chain: str,
    resseq: int,
    x: float,
    y: float,
    z: float,
    element: str,
    record: str = "ATOM",
    altloc: str = " ",
) -> str:
    """Línea PDB con columnas fijas correctas."""
    return (
        f"{record:<6}{serial:>5} {atom:<4}{altloc}{resname:>3} "
        f"{chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.0:>6.2f}{0.0:>6.2f}"
        f"          {element:>2}"
    )


def _pdb_text(rows: list[tuple], *, header_id: str = "") -> str:
    lines: list[str] = []
    if header_id:
        lines.append(f"HEADER    {'':52}{header_id:>4}")
    for serial, row in enumerate(rows, start=1):
        lines.append(_atom_line(serial, *row))
    lines.append("END")
    return "\n".join(lines) + "\n"


def _dna_rows(resnames: tuple[str, ...] = ("DT", "DG", "DC", "DA")):
    rows: list[tuple] = []
    for idx, resname in enumerate(resnames):
        x = 10.0 * idx
        # Fósfato y azúcar de la cadena; O3' queda cerca del P siguiente.
        rows.extend([
            ("P", resname, "B", idx + 1, x, 10.0, 0.0, "P"),
            ("OP1", resname, "B", idx + 1, x, 11.0, 0.0, "O"),
            ("OP2", resname, "B", idx + 1, x, 9.0, 0.0, "O"),
            ("O5'", resname, "B", idx + 1, x - 1.0, 10.0, 0.0, "O"),
            ("O3'", resname, "B", idx + 1, x + 9.0, 10.0, 0.0, "O"),
            ("C4'", resname, "B", idx + 1, x, 6.0, 0.0, "C"),
            ("O4'", resname, "B", idx + 1, x, 5.0, 0.0, "O"),
            ("N1", resname, "B", idx + 1, x, 0.0, 0.0, "N"),
        ])
        if resname in {"DG", "DA"}:
            rows.append(("N2", resname, "B", idx + 1, x, -1.0, 0.0, "N"))
        if resname == "DG":
            rows.append(("O6", resname, "B", idx + 1, x, 1.0, 0.0, "O"))
        if resname == "DC":
            rows.append(("N4", resname, "B", idx + 1, x, -1.0, 0.0, "N"))
        if resname == "DT":
            rows.append(("C5M", resname, "B", idx + 1, x, -1.0, 0.0, "C"))
    return rows


def _protein_rows() -> list[tuple]:
    return [
        # ARG: NH1 toca la base N1 de DG (3.0 Å); NH2 toca P/OP del fosfato.
        ("NH1", "ARG", "A", 1, 10.0, 0.0, 3.0, "N"),
        ("NH2", "ARG", "A", 1, 10.0, 10.0, 3.0, "N"),
        ("CZ", "ARG", "A", 1, 10.0, -5.0, 3.0, "C"),
        ("N", "ARG", "A", 1, 100.0, 0.0, 0.0, "N"),
        # LYS: NZ toca el azúcar O4'/C4' de DG (3.0/3.16 Å).
        ("NZ", "LYS", "A", 2, 10.0, 5.0, 3.0, "N"),
        ("CE", "LYS", "A", 2, 10.0, 20.0, 3.0, "C"),
    ]


def _complex_rows(
    *,
    dna: bool = True,
    protein: bool = True,
    dna_resnames: tuple[str, ...] = ("DT", "DG", "DC", "DA"),
) -> list[tuple]:
    rows: list[tuple] = []
    if dna:
        rows.extend(_dna_rows(dna_resnames))
    if protein:
        rows.extend(_protein_rows())
    return rows


def _write_pdb(path: Path, rows: list[tuple], *, header_id: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(_pdb_text(rows, header_id=header_id), encoding="utf-8")
    return path


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _run(data_root: Path, out_root: Path, **config):
    ctx = RunContext(
        data_root=data_root,
        out_root=out_root,
        config={"workers": 1, **config},
    )
    return run_fn(ctx)


# ---------------------------------------------------------------------------
# Clasificación y parser
# ---------------------------------------------------------------------------


def test_classify_dna_atom_and_residue_base():
    assert classify_dna_atom("P") == "phosphate"
    assert classify_dna_atom("OP1") == "phosphate"
    assert classify_dna_atom("O2P") == "phosphate"
    assert classify_dna_atom("O5'") == "sugar"
    assert classify_dna_atom("C4'") == "sugar"
    assert classify_dna_atom("O2*") == "sugar"  # PDB antiguo con asterisco
    assert classify_dna_atom("N1") == "base"
    assert classify_dna_atom("C5M") == "base"
    assert residue_base("DA") == "A"
    assert residue_base("DC") == "C"
    assert residue_base("DG") == "G"
    assert residue_base("DT") == "T"
    assert residue_base("U") == "U"
    assert residue_base("XXX") == "N"


def test_nucleic_type_detection():
    assert nucleic_type({"DA", "DC", "DG", "DT"}) == "dna"
    assert nucleic_type({"A", "C", "G", "U"}) == "rna"
    assert nucleic_type({"A", "C", "G", "T"}) == "ambiguous_dna"
    assert nucleic_type({"ALA", "ARG"}) == "none"


def test_parse_pdb_detects_chains_and_header_id(tmp_path: Path):
    path = _write_pdb(
        tmp_path / "1SYN.pdb",
        _complex_rows(),
        header_id="9ZZZ",
    )
    structure = parse_pdb(path)
    assert structure.pdb_id == "9ZZZ"
    assert structure.id_source == "header"
    assert structure.chains["A"].has_protein is True
    assert structure.chains["A"].nucleic_type == "none"
    assert structure.chains["B"].nucleic_type == "dna"
    assert structure.chains["B"].has_dna is True
    assert len(structure.atoms) > 20


def test_parse_pdb_uses_filename_without_header(tmp_path: Path):
    path = _write_pdb(tmp_path / "2FIL.pdb", _complex_rows())
    structure = parse_pdb(path)
    assert structure.pdb_id == "2FIL"
    assert structure.id_source == "filename"


def test_parse_keeps_first_model_only_and_dedupes_altloc(tmp_path: Path):
    lines = ["MODEL        1"]
    lines.append(_atom_line(1, "N1", "DA", "B", 1, 0, 0, 0, "N"))
    lines.append(_atom_line(2, "CA", "ALA", "A", 1, 0, 0, 3, "C"))
    # Alternativa B del mismo átomo: no debe duplicar.
    lines.append(_atom_line(3, "CA", "ALA", "A", 1, 50, 0, 3, "C",
                            altloc="B"))
    lines.append("ENDMDL")
    lines.append("MODEL        2")
    lines.append(_atom_line(4, "N1", "DA", "B", 1, 99, 99, 99, "N"))
    lines.append("ENDMDL")
    path = tmp_path / "3MOD.pdb"
    path.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
    structure = parse_pdb(path)
    assert len(structure.atoms) == 2
    assert all(a.x != 99 for a in structure.atoms)
    ca = [a for a in structure.atoms if a.name == "CA"]
    assert len(ca) == 1 and ca[0].altloc == ""


# ---------------------------------------------------------------------------
# Contactos, k-mer y firma
# ---------------------------------------------------------------------------


def _synthetic_structure():
    return parse_pdb_text(_pdb_text(_complex_rows()), path="1SYN.pdb")


def test_contacts_contact_vs_far_and_contact_types():
    structure = _synthetic_structure()
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
    assert contacts, "el PDB sintético debe producir contactos"
    assert all(c["distance"] < 4.0 for c in contacts)
    assert {c["contact_type"] for c in contacts} == {
        "base", "phosphate", "sugar"
    }
    # El átomo lejano N de ARG (100,0,0) y CE de LYS (10,20,3) no aparecen.
    assert not any(c["protein_atom"] == "N" for c in contacts)
    assert not any(c["protein_atom"] == "CE" for c in contacts)
    # NH1–N1 de DG es un contacto de base a 3.0 Å.
    nh1 = [c for c in contacts if c["protein_atom"] == "NH1"
           and c["dna_atom"] == "N1" and c["dna_resname"] == "DG"]
    assert len(nh1) == 1
    assert nh1[0]["contact_type"] == "base"
    assert nh1[0]["distance"] == 3.0
    # NZ de LYS toca el azúcar O4' de DG.
    nz = [c for c in contacts if c["protein_atom"] == "NZ"
          and c["dna_atom"] == "O4'"]
    assert nz and nz[0]["contact_type"] == "sugar"
    # NH2 toca el fósforo/OP de DG.
    p_contacts = [c for c in contacts if c["protein_atom"] == "NH2"
                  and c["contact_type"] == "phosphate"]
    assert p_contacts


def test_distance_cutoff_is_configurable_and_strict():
    structure = _synthetic_structure()
    assert find_contacts(structure, distance_cutoff=2.0, kmer=3) == []
    # Exactamente 3.0 Å no entra con corte 3.0 (contacto estricto <).
    assert find_contacts(structure, distance_cutoff=3.0, kmer=3) == []


def test_distance_never_rounds_up_to_the_cutoff():
    # 3.99995 Å es un contacto válido; la tabla no debe mostrar 4.000.
    protein = Atom("ATOM", 1, "NH1", "", "ARG", "A", 1, "",
                   0.0, 0.0, 3.99995, "N")
    dna = Atom("ATOM", 2, "N1", "", "DA", "B", 1, "",
               0.0, 0.0, 0.0, "N")
    structure = PdbStructure(
        pdb_id="TEST", path="test.pdb", id_source="input",
        atoms=(protein, dna),
        chains={
            "A": ChainInfo("A", ("ARG",), "none", True, 1),
            "B": ChainInfo("B", ("DA",), "dna", False, 1),
        },
    )
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=1)
    assert len(contacts) == 1
    assert contacts[0]["distance"] < 4.0
    assert contacts[0]["distance"] == 3.9999


def test_kmer_context_and_orientation():
    structure = _synthetic_structure()
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
    center = [c for c in contacts if c["dna_res_seq"] == 2]
    assert center
    assert all(c["kmer"] == "TGC" for c in center)
    assert all(c["kmer_complete"] is True for c in center)
    assert all(c["kmer_valid"] is True for c in center)
    assert all(c["kmer_orientation"] == "inferred_5to3" for c in center)
    # El primer residuo no tiene vecino 5': k-mer con N y no válido.
    first = [c for c in contacts if c["dna_res_seq"] == 1]
    assert first
    assert all(c["kmer"] == "NTG" for c in first)
    assert all(c["kmer_complete"] is False for c in first)
    assert all(c["kmer_valid"] is False for c in first)


def test_interface_signature_and_residue_preferences():
    structure = _synthetic_structure()
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
    signatures = {c["interface_signature"] for c in contacts}
    assert signatures == {"ARG:1|LYS:1"}
    for c in contacts:
        assert c["interface_base_contacts"] >= 1
        assert c["interface_phosphate_contacts"] >= 1
        assert c["interface_sugar_contacts"] >= 1
        assert c["claim_level"] == CLAIM_LEVEL
        assert c["status"] == STATUS_OBSERVED

    prefs = {r["protein_resname"]: r for r in
             aggregate_residue_preferences(contacts)}
    arg = prefs["ARG"]
    assert arg["status"] == STATUS_OBSERVED
    assert arg["n_base"] >= 1
    assert arg["n_phosphate"] >= 1
    assert arg["top_base"] == "G"
    assert arg["top_base_fraction"] == 1.0
    lys = prefs["LYS"]
    assert lys["n_sugar"] == 2
    assert lys["preference"] == "sugar_majority"
    # Los 20 aminoácidos estándar siempre están representados.
    assert set(AA_RESIDUES) & {"ALA", "ARG", "LYS", "TRP"} <= set(prefs)
    for resname in ("ALA", "TRP"):
        assert prefs[resname]["status"] == STATUS_NOT_CHECKED
        assert prefs[resname]["n_contacts"] == 0


def test_interface_kmer_dictionary_frequencies_and_invalid_edges():
    structure = _synthetic_structure()
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
    rows = aggregate_interface_kmers(contacts, kmer_len=3)
    assert rows
    residue_rows = [r for r in rows if r["entry_type"] == "residue"]
    signature_rows = [r for r in rows if r["entry_type"] == "chain_signature"]
    assert residue_rows and signature_rows
    arg_base = [r for r in residue_rows if r["protein_resname"] == "ARG"
                and r["kmer"] == "TGC" and r["contact_type"] == "base"]
    assert len(arg_base) == 1
    assert arg_base[0]["n_contacts"] == 3
    assert arg_base[0]["n_residues"] == 1
    assert 0 < arg_base[0]["frequency"] <= 1
    # El k-mer de borde NTG no entra al diccionario.
    assert not any(r["kmer"] == "NTG" for r in rows)
    # Las frecuencias por clave suman 1.
    by_key: dict[tuple[str, str], float] = {}
    for row in rows:
        key = (row["entry_type"],
               row["protein_resname"] or row["interface_signature"])
        by_key[key] = by_key.get(key, 0.0) + row["frequency"]
    assert all(abs(total - 1.0) < 1e-3 for total in by_key.values())


# ---------------------------------------------------------------------------
# Salidas y estados
# ---------------------------------------------------------------------------


def test_run_writes_four_outputs_and_summary(tmp_path: Path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    _write_pdb(data / "1SYN.pdb", _complex_rows())
    _write_pdb(data / "2NODNA.pdb", _complex_rows(dna=False))
    result = _run(data, out)
    assert result.ok is True
    assert result.error is None
    assert set(result.outputs) == {
        "contacts", "dictionary", "residue_preferences", "summary"
    }
    for path in result.outputs.values():
        assert path.exists()

    contacts = _read_tsv(out / "dna_interface_dictionary" / "contacts.tsv")
    assert contacts
    assert set(CONTACT_FIELDS) <= set(contacts[0])
    assert all(row["claim_level"] == CLAIM_LEVEL for row in contacts)
    assert all(row["status"] == STATUS_OBSERVED for row in contacts)
    assert {row["contact_type"] for row in contacts} == {
        "base", "phosphate", "sugar"
    }

    dictionary = _read_tsv(
        out / "dna_interface_dictionary" / "interface_kmer_dictionary.tsv"
    )
    assert dictionary
    assert set(INTERFACE_KMER_FIELDS) <= set(dictionary[0])
    assert any(row["kmer"] == "TGC" for row in dictionary)

    prefs = _read_tsv(
        out / "dna_interface_dictionary" / "residue_base_preferences.tsv"
    )
    assert prefs
    assert set(RESIDUE_PREF_FIELDS) <= set(prefs[0])
    arg = [row for row in prefs if row["protein_resname"] == "ARG"][0]
    assert arg["status"] == STATUS_OBSERVED
    assert int(arg["n_base"]) >= 1

    summary = json.loads(
        (out / "dna_interface_dictionary" / "summary.json").read_text(
            encoding="utf-8"
        )
    )
    assert summary["claim_level"] == CLAIM_LEVEL
    assert summary["status"] == STATUS_OBSERVED
    assert summary["benchmark"]["status"] == "no_gold"
    assert summary["benchmark"]["reference_status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    counts = summary["counts"]
    assert counts["pdb_files_discovered"] == 2
    assert counts["pdb_files_scanned"] == 2
    assert counts["pdb_files_prefiltered"] == 1
    assert counts["pdb_files_parsed"] == 1
    assert counts["pdb_files_with_dna"] == 1
    assert counts["pdb_files_with_rna"] == 0
    assert counts["pdb_files_with_ambiguous_dna"] == 0
    assert counts["pdb_files_without_dna"] == 0
    assert counts["pdb_files_with_contacts"] == 1
    assert counts["contacts"] == len(contacts)
    assert counts["contacts_base"] >= 1
    assert counts["contacts_phosphate"] >= 1
    assert counts["contacts_sugar"] >= 1
    assert summary["output_rows"]["contacts"] == len(contacts)
    assert summary["output_rows"]["dictionary"] == len(dictionary)
    assert summary["output_rows"]["residue_preferences"] == len(prefs)
    assert summary["pdb_ids_observed"] == ["1SYN"]
    assert "especificidad" in summary["claim"]
    assert any("especificidad" in limit for limit in summary["limits"])
    assert any("in vivo" in limit for limit in summary["limits"])
    assert any("canónica" in limit for limit in summary["limits"])


def test_run_without_dna_is_not_checked(tmp_path: Path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    _write_pdb(data / "2NODNA.pdb", _complex_rows(dna=False))
    result = _run(data, out)
    assert result.ok is True
    summary = result.metrics
    assert summary["status"] == STATUS_NOT_CHECKED
    assert summary["counts"]["contacts"] == 0
    assert summary["counts"]["pdb_files_with_dna"] == 0
    assert summary["counts"]["pdb_files_prefiltered"] == 1
    contacts = _read_tsv(out / "dna_interface_dictionary" / "contacts.tsv")
    assert contacts == []
    prefs = _read_tsv(
        out / "dna_interface_dictionary" / "residue_base_preferences.tsv"
    )
    assert prefs
    assert all(row["status"] == STATUS_NOT_CHECKED for row in prefs)
    dictionary = _read_tsv(
        out / "dna_interface_dictionary" / "interface_kmer_dictionary.tsv"
    )
    assert dictionary == []

    # Sin prefiltro también se parsea el PDB proteico y no hay ADN.
    out2 = tmp_path / "out2"
    parsed = _run(data, out2, prefilter=False)
    assert parsed.metrics["counts"]["pdb_files_prefiltered"] == 0
    assert parsed.metrics["counts"]["pdb_files_parsed"] == 1
    assert parsed.metrics["counts"]["pdb_files_with_dna"] == 0
    assert parsed.metrics["status"] == STATUS_NOT_CHECKED


def test_aggregate_dictionary_accepts_tsv_boolean_strings():
    structure = _synthetic_structure()
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=3)
    tsv_like = []
    for row in contacts:
        copy = dict(row)
        copy["kmer_valid"] = "True" if row["kmer_valid"] else "False"
        tsv_like.append(copy)
    rows = aggregate_interface_kmers(tsv_like, kmer_len=3)
    assert rows
    assert not any(row["kmer"] == "NTG" for row in rows)


def test_run_empty_data_root_returns_error_but_writes_outputs(tmp_path: Path):
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    result = _run(data, out)
    assert result.ok is False
    assert "No se encontraron archivos .pdb" in (result.error or "")
    assert result.metrics["status"] == STATUS_NOT_CHECKED
    for path in result.outputs.values():
        assert path.exists()


def test_status_fn(tmp_path: Path):
    empty = tmp_path / "empty"
    empty.mkdir()
    status = status_fn(empty)
    assert status.available is False
    assert "No hay archivos .pdb" in " ".join(status.reasons)

    data = tmp_path / "data"
    _write_pdb(data / "1SYN.pdb", _complex_rows())
    status = status_fn(data)
    assert status.available is True
    assert status.detail["pdb_files"] == 1


def test_run_parameters_are_applied(tmp_path: Path):
    data = tmp_path / "data"
    out = tmp_path / "out"
    _write_pdb(data / "1SYN.pdb", _complex_rows())
    _write_pdb(data / "2NODNA.pdb", _complex_rows(dna=False))
    result = _run(data, out, max_files=1, distance_cutoff=2.0, kmer=5)
    summary = result.metrics
    assert summary["parameters"]["max_files"] == 1
    assert summary["parameters"]["distance_cutoff"] == 2.0
    assert summary["parameters"]["kmer"] == 5
    assert summary["counts"]["pdb_files_discovered"] == 2
    assert summary["counts"]["pdb_files_scanned"] == 1
    assert summary["counts"]["contacts"] == 0
    assert summary["status"] == STATUS_NOT_CHECKED


def test_ambiguous_dna_and_rna_are_separated(tmp_path: Path):
    # A/C/G/T sin DA/DC/DG/DT: ADN ambiguo, incluido por defecto.
    amb_data = tmp_path / "amb"
    amb_out = tmp_path / "amb_out"
    _write_pdb(
        amb_data / "1AMB.pdb",
        _complex_rows(dna_resnames=("A", "C", "G", "T")),
    )
    amb = _run(amb_data, amb_out)
    amb_contacts = _read_tsv(
        amb_out / "dna_interface_dictionary" / "contacts.tsv"
    )
    assert amb_contacts
    assert {row["dna_polymer"] for row in amb_contacts} == {"ambiguous_dna"}
    assert amb.metrics["counts"]["ambiguous_chain_instances"] == 1
    assert amb.metrics["counts"]["pdb_files_with_ambiguous_dna"] == 1

    # U: ARN; por defecto no se tabula.
    rna_data = tmp_path / "rna"
    rna_out = tmp_path / "rna_out"
    _write_pdb(
        rna_data / "1RNA.pdb",
        _complex_rows(dna_resnames=("U", "U", "U", "U")),
    )
    default = _run(rna_data, rna_out)
    assert default.metrics["status"] == STATUS_NOT_CHECKED
    assert default.metrics["counts"]["rna_chain_instances"] == 1
    assert default.metrics["counts"]["pdb_files_with_rna"] == 1
    assert default.metrics["counts"]["pdb_files_without_dna"] == 1
    assert default.metrics["counts"]["dna_chain_instances"] == 0

    rna_out2 = tmp_path / "rna_out2"
    with_rna = _run(rna_data, rna_out2, include_rna=True)
    rna_contacts = _read_tsv(
        rna_out2 / "dna_interface_dictionary" / "contacts.tsv"
    )
    assert rna_contacts
    assert {row["dna_polymer"] for row in rna_contacts} == {"rna"}
    assert with_rna.metrics["counts"]["dna_chain_instances"] == 1


# ---------------------------------------------------------------------------
# Contrato de módulo
# ---------------------------------------------------------------------------


def test_module_contract_and_registry(tmp_path: Path):
    spec = get("dna_interface_dictionary")
    assert spec is not None
    assert spec.id == mod.MODULE_ID
    assert spec.scope == "catalog"
    assert spec.modes == ("catalog",)
    assert spec.docs == "modules/dna_interface_dictionary/README.md"
    assert Path(spec.docs).exists()
    defaults = spec.defaults()
    assert defaults["distance_cutoff"] == 4.0
    assert defaults["kmer"] == 3
    assert defaults["include_rna"] is False
    assert defaults["include_ambiguous"] is True
    assert spec.config({"distance_cutoff": 3.5, "kmer": 5})[
        "distance_cutoff"
    ] == 3.5
    with pytest.raises(ValueError):
        spec.config({"distance_cutoff": 99.0})
    assert isinstance(spec.selftest(), str)

    data = tmp_path / "data"
    _write_pdb(data / "1SYN.pdb", _complex_rows())
    status = spec.status(data)
    assert status.available is True

    out = tmp_path / "out"
    ctx = RunContext(data_root=data, out_root=out, config={"workers": 1})
    result = spec.run(ctx)
    assert result.ok is True
    assert result.elapsed >= 0
    assert result.outputs["summary"].exists()
