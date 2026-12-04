"""Pruebas sintéticas de ``modules.holo_ligand_evidence``.

No usan red, no tocan ``data/`` ni ``out/`` reales y no ejecutan docking,
P2Rank, AlphaFill ni ninguna herramienta externa. Construyen proyectos mínimos
en ``tmp_path`` con PDB/mmCIF sintéticos y comprueban contrato, filtros de
agua/iones, contactos, mapeos, estados y ausencia de escritura en ``data/``.
"""
from __future__ import annotations

import csv
import json
import socket
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.holo_ligand_evidence import module as hle

GENOME = "g1"
COMPOUND = "2-NITROPHENYL BETA-D-FUCOPYRANOSIDE"


# ---------------------------------------------------------------------------
# Utilidades sintéticas
# ---------------------------------------------------------------------------
def _atom(record: str, serial: int, name: str, res: str, chain: str,
          seq: int, x: float, y: float, z: float, element: str,
          altloc: str = " ", icode: str = " ") -> str:
    return (
        f"{record:<6}{serial:>5} {name:<4}{altloc:1}{res:>3} {chain:1}"
        f"{seq:>4}{icode:1}   {x:8.3f}{y:8.3f}{z:8.3f}"
        f"{1.00:6.2f}{20.00:6.2f}          {element:>2}")


def _pdb(atoms: list[str], *, header: str = "", dbrefs: tuple[str, ...] = (),
         hetnams: tuple[str, ...] = ()) -> str:
    lines: list[str] = []
    if header:
        lines.append(header)
    lines.extend(dbrefs)
    lines.extend(hetnams)
    lines.extend(atoms)
    lines.append("END")
    return "\n".join(lines) + "\n"


def _dbref(pdb_id: str, chain: str, accession: str, start: int = 1,
           end: int = 2) -> str:
    return (f"DBREF  {pdb_id} {chain:1}{start:>5}{end:>6}  UNP    "
            f"{accession:<10} TEST_ECOLI       {start:>5}{end:>6}")


def _protein(chain: str = "A", x: float = 0.0, y: float = 0.0,
             z: float = 0.0, seq: int = 1) -> list[str]:
    return [
        _atom("ATOM", seq, "CA", "ALA", chain, seq, x, y, z, "C"),
        _atom("ATOM", seq + 1, "CB", "ALA", chain, seq, x, y + 1.0, z, "C"),
    ]


def _holo_pdb() -> str:
    return _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
            _atom("HETATM", 11, "C1", "NPF", "A", 101, 0.0, 0.0, 3.5, "C"),
            _atom("HETATM", 12, "O", "HOH", "A", 201, 20.0, 20.0, 20.0, "O"),
            _atom("HETATM", 13, "ZN", "ZN", "A", 301, 0.0, 0.0, 2.5, "ZN"),
        ],
        header="HEADER    TEST                                    01-JAN-00   1AAA",
        dbrefs=(_dbref("1AAA", "A", "P11111"),),
        hetnams=(
            "HETNAM     NPF 2-NITROPHENYL BETA-D-FUCOPYRANOSIDE",
        ),
    )


def _empty_pdb() -> str:
    return _pdb(
        _protein(),
        header="HEADER    TEST                                    01-JAN-00   2BBB",
        dbrefs=(_dbref("2BBB", "A", "P22222"),),
    )


def _far_pdb() -> str:
    return _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 50.0, 50.0, 50.0, "N"),
        ],
        header="HEADER    TEST                                    01-JAN-00   3CCC",
        dbrefs=(_dbref("3CCC", "A", "P33333"),),
    )


TF_HEADER = "genome\tprotein_id\tgene\ttf_candidate"
GENES_HEADER = "genome\tgene_id\tgene_name\tacc"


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
    return {
        str(path.relative_to(root)): path.read_bytes()
        for path in sorted(root.rglob("*")) if path.is_file()
    }


def _base_project(tmp_path: Path, *, structures: bool = True,
                  tf_extra: tuple[str, ...] = (),
                  genes_extra: tuple[str, ...] = ()) -> tuple[Path, Path]:
    data = tmp_path / "data"
    out = tmp_path / "out"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [
            f"{GENOME}\tNP_1\ttf1\tyes",
            f"{GENOME}\tNP_2\ttf2\tyes",
            f"{GENOME}\tNP_3\ttf3\tyes",
            f"{GENOME}\tNP_4\ttf4\tyes",
            *tf_extra,
        ]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [
            f"{GENOME}\tNP_1\ttf1\tP11111",
            f"{GENOME}\tNP_2\ttf2\tP22222",
            f"{GENOME}\tNP_3\ttf3\tP33333",
            f"{GENOME}\tNP_4\ttf4\tP44444",
            *genes_extra,
        ]))
    if structures:
        _write(data / "structures" / "1AAA.pdb", _holo_pdb())
        _write(data / "structures" / "2BBB.pdb", _empty_pdb())
        _write(data / "structures" / "3CCC.pdb", _far_pdb())
    return data, out


@pytest.fixture(autouse=True)
def no_network(monkeypatch: pytest.MonkeyPatch) -> None:
    """Cualquier intento de red falla de forma explícita."""
    def guard(*_args, **_kwargs):
        raise AssertionError("este módulo no debe usar red")

    monkeypatch.setattr(socket, "socket", guard)
    monkeypatch.setattr(socket, "create_connection", guard)


# ---------------------------------------------------------------------------
# Contrato y estados
# ---------------------------------------------------------------------------
def test_contract_columns_exact() -> None:
    assert hle.CONTRACT_COLUMNS == (
        "genome", "tf", "protein_id", "pdb_id", "ligand_code",
        "ligand_name", "chain", "residue_count", "contact_distance",
        "source", "evidence", "claim_level", "status",
    )
    assert hle.STATES == ("holo_ligand", "no_ligand", "not_checked")


def test_holo_no_ligand_and_not_checked(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    result = hle.build(data, GENOME, out)
    rows = {row["tf"]: row for row in result["rows"]}

    assert set(rows) == {"tf1", "tf2", "tf3", "tf4"}
    assert rows["tf1"]["status"] == "holo_ligand"
    assert rows["tf1"]["claim_level"] == "holo_structure"
    assert rows["tf1"]["ligand_code"] == "NPF"
    assert rows["tf1"]["ligand_name"] == COMPOUND
    assert rows["tf1"]["pdb_id"] == "1AAA"
    assert rows["tf1"]["chain"] == "A"
    assert rows["tf1"]["residue_count"] == "1"
    assert rows["tf1"]["contact_distance"] == "3.00"
    assert rows["tf1"]["source"] == "local_pdb"
    assert "no demuestra afinidad, union funcional ni Kd" in rows["tf1"]["evidence"]

    assert rows["tf2"]["status"] == "no_ligand"
    assert rows["tf2"]["claim_level"] == "holo_structure"
    assert rows["tf2"]["pdb_id"] == "2BBB"
    assert "sin HETATM" in rows["tf2"]["evidence"]

    assert rows["tf3"]["status"] == "no_ligand"
    assert "fuera de contacto" in rows["tf3"]["evidence"]

    assert rows["tf4"]["status"] == "not_checked"
    assert rows["tf4"]["claim_level"] == ""
    assert rows["tf4"]["pdb_id"] == ""
    assert "no es ausencia" in rows["tf4"]["evidence"]

    for row in result["rows"]:
        assert set(row) == set(hle.CONTRACT_COLUMNS)
        assert row["status"] in hle.STATES
        assert row["status"] != "no_data"
        assert "Kd" in row["evidence"]
    assert result["summary"]["by_status"] == {
        "holo_ligand": 1, "no_ligand": 2, "not_checked": 1}
    assert result["summary"]["tfs_by_status"] == {
        "holo_ligand": 1, "no_ligand": 2, "not_checked": 1}


def test_water_and_ions_excluded_by_default(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    result = hle.build(data, GENOME, out)
    summary = result["summary"]
    assert summary["ligands"]["excluded"]["water"] == 1
    assert summary["ligands"]["excluded"]["ion"] == 1
    assert summary["ligands"]["included"]["water"] == 0
    assert summary["ligands"]["included"]["ion"] == 0
    assert summary["ligands"]["codes"] == {"NPF": 1}
    assert summary["ligands"]["metals_included"] == []
    statuses = [row["ligand_code"] for row in result["rows"]]
    assert "HOH" not in statuses and "ZN" not in statuses


def test_ion_included_only_when_requested(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)

    result = hle.build(data, GENOME, out, exclude_ions=False)
    ion_rows = [row for row in result["rows"]
                if row["status"] == "holo_ligand" and row["ligand_code"] == "ZN"]
    assert len(ion_rows) == 1
    assert "tipo=ion" in ion_rows[0]["evidence"]
    assert "no es un ligando organico" in ion_rows[0]["evidence"]
    assert result["summary"]["ligands"]["metals_included"] == ["ZN"]

    kept = hle.build(data, GENOME, out, keep_codes="ZN")
    assert any(row["ligand_code"] == "ZN" for row in kept["rows"])


def test_metal_only_structure_is_no_ligand(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "4ZZZ.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "ZN", "ZN", "A", 301, 0.0, 0.0, 2.5, "ZN"),
        ],
        dbrefs=(_dbref("4ZZZ", "A", "P11111"),)))
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "no_ligand"
    assert result["summary"]["ligands"]["excluded"]["ion"] == 1
    assert "solo agua/iones/aditivos excluidos" in row["evidence"]


def test_organomercury_is_classified_as_metal(tmp_path: Path) -> None:
    """EMC (etilmercurio) no debe contarse como ligando orgánico."""
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "8ZZZ.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "C1", "EMC", "A", 101, 0.0, 0.0, 3.0, "C"),
            _atom("HETATM", 11, "HG", "EMC", "A", 101, 0.0, 0.0, 3.4, "HG"),
        ],
        dbrefs=(_dbref("8ZZZ", "A", "P11111"),),
        hetnams=("HETNAM     EMC ETHYL MERCURY ION",)))
    excluded = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in excluded["rows"] if row["tf"] == "tf1")
    assert row["status"] == "no_ligand"
    assert excluded["summary"]["ligands"]["excluded"]["ion"] == 1

    included = hle.build(data, GENOME, tmp_path / "out",
                         exclude_ions=False)
    row = next(row for row in included["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert "tipo=ion" in row["evidence"]


def test_contact_cutoff_changes_status(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "5ZZZ.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 5.0, "N"),
        ],
        dbrefs=(_dbref("5ZZZ", "A", "P11111"),)))
    out = tmp_path / "out"

    strict = hle.build(data, GENOME, out, contact_cutoff=4.0)
    row = next(row for row in strict["rows"] if row["tf"] == "tf1")
    assert row["status"] == "no_ligand"
    assert strict["summary"]["ligands"]["out_of_contact"] == 1

    loose = hle.build(data, GENOME, out, contact_cutoff=6.0)
    row = next(row for row in loose["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert row["contact_distance"] == "5.00"


def test_residue_count_aggregates_copies(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "6ZZZ.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
            _atom("HETATM", 11, "N2", "NPF", "A", 102, 0.0, 0.0, 3.2, "N"),
        ],
        dbrefs=(_dbref("6ZZZ", "A", "P11111"),)))
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert row["residue_count"] == "2"
    assert row["contact_distance"] == "3.00"


# ---------------------------------------------------------------------------
# Mapeo estructura → TF
# ---------------------------------------------------------------------------
def test_chain_specific_contacts(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [
            f"{GENOME}\tNP_1\ttf1\tyes",
            f"{GENOME}\tNP_2\ttf2\tyes",
        ]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [
            f"{GENOME}\tNP_1\ttf1\tP11111",
            f"{GENOME}\tNP_2\ttf2\tP22222",
        ]))
    _write(data / "structures" / "7ZZZ.pdb", _pdb(
        _protein("A", 0.0, 0.0, 0.0) + _protein("B", 20.0, 20.0, 20.0) + [
            _atom("HETATM", 20, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
        ],
        dbrefs=(
            _dbref("7ZZZ", "A", "P11111"),
            _dbref("7ZZZ", "B", "P22222"),
        )))
    result = hle.build(data, GENOME, tmp_path / "out")
    rows = {row["tf"]: row for row in result["rows"]}
    assert rows["tf1"]["status"] == "holo_ligand"
    assert rows["tf2"]["status"] == "no_ligand"
    assert "fuera de contacto" in rows["tf2"]["evidence"]


def test_structure_table_maps_flat_file(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    pdb = _write(data / "structures" / "flat" / "weird.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
        ]))
    _write(data / "structures" / "test_tf_candidate_structures.tsv", _table(
        "genome\tprotein_id\taccession\tstructure\tstatus\tsource", [
            f"{GENOME}\tNP_1\tP11111\t{pdb}\tdownloaded\tlocal",
        ]))
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert row["pdb_id"] == "weird"
    assert "structure_table" in row["evidence"]


def test_filename_accession_maps_tf(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "P11111.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
        ]))
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert "filename" in row["evidence"]


def test_versioned_protein_id_filename(tmp_path: Path) -> None:
    """El sufijo de versión (``NP_1.3``) no debe perderse al quitar ``.pdb``."""
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1.3\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1.3\ttf1\tP11111"]))
    _write(data / "structures" / "NP_1.3.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
        ]))
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert row["pdb_id"] == "NP_1.3"


def test_all_checked_summary_ok(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [
            f"{GENOME}\tNP_1\ttf1\tyes",
            f"{GENOME}\tNP_2\ttf2\tyes",
        ]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [
            f"{GENOME}\tNP_1\ttf1\tP11111",
            f"{GENOME}\tNP_2\ttf2\tP22222",
        ]))
    _write(data / "structures" / "1AAA.pdb", _holo_pdb())
    _write(data / "structures" / "2BBB.pdb", _empty_pdb())
    result = hle.build(data, GENOME, tmp_path / "out")
    assert result["summary"]["status"] == "ok"
    assert result["summary"]["tfs_by_status"] == {
        "holo_ligand": 1, "no_ligand": 1, "not_checked": 0}


# ---------------------------------------------------------------------------
# mmCIF
# ---------------------------------------------------------------------------
def _mmcif() -> str:
    return "\n".join([
        "data_1MMM",
        "_entry.id 1MMM",
        "_struct.title TEST MMCIF",
        "loop_",
        "_struct_ref.id",
        "_struct_ref.db_code",
        "_struct_ref.pdbx_db_accession",
        "_struct_ref.pdbx_strand_id",
        "1 UNP P11111 A",
        "loop_",
        "_chem_comp.id",
        "_chem_comp.name",
        'NPF "2-NITROPHENYL BETA-D-FUCOPYRANOSIDE"',
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.auth_seq_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "ATOM 1 C CA ALA A 1 0.0 0.0 0.0",
        "ATOM 2 C CB ALA A 1 0.0 1.0 0.0",
        "HETATM 3 N N1 NPF A 101 0.0 0.0 3.0",
        "#",
    ]) + "\n"


def test_mmcif_holo(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "1MMM.cif", _mmcif())
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "holo_ligand"
    assert row["pdb_id"] == "1MMM"
    assert row["ligand_code"] == "NPF"
    assert row["ligand_name"] == COMPOUND
    assert row["contact_distance"] == "3.00"
    assert result["summary"]["structures"]["by_format"] == {"mmcif": 1}
    assert result["summary"]["structures"]["scanned"] == 1


def test_parse_mmcif_text_direct() -> None:
    structure = hle.parse_mmcif_text(_mmcif(), "1MMM.cif")
    assert structure.pdb_id == "1MMM"
    assert structure.format == "mmcif"
    assert structure.dbref["A"] == {"P11111"}
    assert structure.names["NPF"] == COMPOUND
    assert len(structure.atoms) == 3


# ---------------------------------------------------------------------------
# Evidencia previa
# ---------------------------------------------------------------------------
def test_prior_evidence_consolidates_without_duplicate(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv", _table(
        "genome\ttf\tligand\tstatus\tclaim_level", [
            f"{GENOME}\ttf1\tNPF\tholo_structure\tholo_structure",
            f"{GENOME}\ttf1\tIPT\tholo_structure\tholo_structure",
            f"{GENOME}\ttf2\tIPT\tholo_structure\tholo_structure",
        ]))
    result = hle.build(data, GENOME, out)
    rows = {row["tf"]: row for row in result["rows"]}
    assert rows["tf1"]["status"] == "holo_ligand"
    assert rows["tf1"]["source"] == "local_pdb;tf_ligand_evidence"
    assert "holo previo" in rows["tf1"]["evidence"]
    assert result["summary"]["prior"]["matched_local"] == 1
    assert result["summary"]["prior"]["only_prior"] == {
        "tf1:NP_1": ["IPT"], "tf2:NP_2": ["IPT"]}
    assert "holo previo no reproducido" in rows["tf2"]["evidence"]


def test_prior_evidence_can_be_disabled(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv", _table(
        "genome\ttf\tligand\tstatus\tclaim_level", [
            f"{GENOME}\ttf1\tNPF\tholo_structure\tholo_structure",
        ]))
    result = hle.build(data, GENOME, out, use_prior_evidence=False)
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["source"] == "local_pdb"
    assert result["summary"]["prior"]["rows"] == 0


def test_prior_evidence_matches_ligand_name(tmp_path: Path) -> None:
    """La evidencia previa puede nombrar el ligando con espacios."""
    data, out = _base_project(tmp_path)
    _write(out / "tf_ligand_evidence" / GENOME / "tf_ligand_edges.tsv", _table(
        "genome\ttf\tligand\tstatus\tclaim_level", [
            f"{GENOME}\ttf1\t{COMPOUND}\tholo_structure\tholo_structure",
        ]))
    result = hle.build(data, GENOME, out)
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["source"] == "local_pdb;tf_ligand_evidence"
    assert result["summary"]["prior"]["matched_local"] == 1
    assert result["summary"]["prior"]["only_prior"] == {}


# ---------------------------------------------------------------------------
# Ausencia de estructuras y de TF
# ---------------------------------------------------------------------------
def test_no_structures_is_not_checked(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path, structures=False)
    result = hle.build(data, GENOME, out)
    assert len(result["rows"]) == 4
    assert all(row["status"] == "not_checked" for row in result["rows"])
    assert all(row["claim_level"] == "" for row in result["rows"])
    assert result["summary"]["status"] == "not_checked"
    assert result["summary"]["by_status"]["not_checked"] == 4
    assert "no hay estructuras locales" in result["rows"][0]["evidence"]
    assert any("not_checked" in warning for warning in
               result["summary"]["warnings"])


def test_unmapped_structures_leave_tf_not_checked(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "tf_candidates" / GENOME / "tf_candidates.tsv", _table(
        TF_HEADER, [f"{GENOME}\tNP_1\ttf1\tyes"]))
    _write(data / "regulation" / GENOME / "genes.tsv", _table(
        GENES_HEADER, [f"{GENOME}\tNP_1\ttf1\tP11111"]))
    _write(data / "structures" / "9ZZZ.pdb", _pdb(
        _protein() + [
            _atom("HETATM", 10, "N1", "NPF", "A", 101, 0.0, 0.0, 3.0, "N"),
        ],
        dbrefs=(_dbref("9ZZZ", "A", "P99999"),)))
    result = hle.build(data, GENOME, tmp_path / "out")
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["status"] == "not_checked"
    assert result["summary"]["structures"]["unassigned"] == 1
    assert result["summary"]["status"] == "not_checked"
    assert "sin estructura local mapeada" in row["evidence"]


def test_include_switches_remove_rows_but_keep_tf_counts(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    result = hle.build(data, GENOME, out, include_no_ligand=False,
                       include_not_checked=False)
    assert [row["status"] for row in result["rows"]] == ["holo_ligand"]
    assert result["summary"]["by_status"] == {
        "holo_ligand": 1, "no_ligand": 0, "not_checked": 0}
    assert result["summary"]["tfs_by_status"] == {
        "holo_ligand": 1, "no_ligand": 2, "not_checked": 1}


def test_no_tf_candidates_is_empty(tmp_path: Path) -> None:
    data = tmp_path / "data"
    _write(data / "structures" / "1AAA.pdb", _holo_pdb())
    result = hle.build(data, GENOME, tmp_path / "out")
    assert result["rows"] == []
    assert result["summary"]["status"] == "empty"
    assert result["summary"]["n_tfs"] == 0
    assert any("tf_candidates" in warning
               for warning in result["summary"]["warnings"])


# ---------------------------------------------------------------------------
# Filtro de TF
# ---------------------------------------------------------------------------
def test_tf_only_filters_non_candidates(tmp_path: Path) -> None:
    data, out = _base_project(
        tmp_path,
        tf_extra=(f"{GENOME}\tNP_5\ttf5\tno",),
        genes_extra=(f"{GENOME}\tNP_5\ttf5\tP55555",))
    default = hle.build(data, GENOME, out)
    assert "tf5" not in {row["tf"] for row in default["rows"]}

    all_rows = hle.build(data, GENOME, out, tf_only=False)
    tf5 = next(row for row in all_rows["rows"] if row["tf"] == "tf5")
    assert tf5["status"] == "not_checked"


# ---------------------------------------------------------------------------
# Nombres de referencia
# ---------------------------------------------------------------------------
def test_reference_ligand_names_and_chebi(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    _write(data / "reference" / "ligand_names.tsv", _table(
        "code\tname\tchebi", ["NPF\tCUSTOM LIGAND\tCHEBI:12345"]))
    result = hle.build(data, GENOME, out)
    row = next(row for row in result["rows"] if row["tf"] == "tf1")
    assert row["ligand_name"] == "CUSTOM LIGAND"
    assert "chebi=CHEBI:12345" in row["evidence"]
    assert result["summary"]["inputs"]["ligand_names"]["exists"] is True


# ---------------------------------------------------------------------------
# Pureza, ejecución y resumen
# ---------------------------------------------------------------------------
def test_build_does_not_write(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    before = _tree_bytes(data)
    hle.build(data, GENOME, out)
    assert _tree_bytes(data) == before
    assert not out.exists()


def test_run_writes_contract_and_summary(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    before = _tree_bytes(data)
    ctx = RunContext(data_root=data, out_root=out,
                     config=hle.MODULE.defaults())
    result = hle.run_fn(ctx, GENOME)
    assert result.ok is True
    assert result.error is None
    table = out / "holo_ligand_evidence" / GENOME / "holo_ligand_evidence.tsv"
    summary_path = out / "holo_ligand_evidence" / GENOME / "summary.json"
    assert table.is_file() and summary_path.is_file()
    assert result.outputs["table"] == table
    assert result.outputs["summary"] == summary_path
    assert result.metrics["n_rows"] == 4
    assert result.metrics["n_holo_ligand"] == 1
    assert _tree_bytes(data) == before

    rows = _read(table)
    assert list(rows[0]) == list(hle.CONTRACT_COLUMNS)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["module"] == "holo_ligand_evidence"
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] is False
    assert summary["contract"] == list(hle.CONTRACT_COLUMNS)
    assert summary["limits"]


def test_build_is_deterministic(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    first = hle.build(data, GENOME, out)
    second = hle.build(data, GENOME, out)
    assert first["rows"] == second["rows"]
    assert first["summary"] == second["summary"]


def test_validation_rejects_bad_genome(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    with pytest.raises(ValueError):
        hle.build(data, "../g1", out)
    with pytest.raises(ValueError):
        hle.build(data, "", out)


def test_module_registered_and_selftest() -> None:
    spec = get("holo_ligand_evidence")
    assert spec is not None
    assert spec.id == "holo_ligand_evidence"
    assert spec.docs.endswith("modules/holo_ligand_evidence/README.md")
    assert spec.input_kind == "genome"
    assert "OK" in spec.selftest()
    describe = spec.defaults()
    assert describe["contact_cutoff"] == 4.0
    assert describe["exclude_water"] is True


def test_summary_metadata(tmp_path: Path) -> None:
    data, out = _base_project(tmp_path)
    result = hle.build(data, GENOME, out)
    summary = result["summary"]
    assert summary["n_rows"] == 4
    assert summary["n_tfs"] == 4
    assert summary["structures"]["discovered"] == 3
    assert summary["structures"]["scanned"] == 3
    assert summary["structures"]["with_target"] == 3
    assert summary["structures"]["unassigned"] == 0
    assert summary["inputs"]["tf_candidates"]["tf_rows"] == 4
    assert summary["benchmark"]["no_gold"] is True
    assert summary["status"] in {"ok", "partial", "not_checked", "empty"}


# ---------------------------------------------------------------------------
# Parser PDB directo
# ---------------------------------------------------------------------------
def test_parse_pdb_text_direct() -> None:
    structure = hle.parse_pdb_text(_holo_pdb(), "1AAA.pdb")
    assert structure.pdb_id == "1AAA"
    assert structure.format == "pdb"
    assert structure.dbref["A"] == {"P11111"}
    assert structure.names["NPF"] == COMPOUND
    protein = hle.protein_atoms(structure)
    assert len(protein) == 2
    ligands = hle.ligand_groups(structure, structure.names)
    codes = {group.code for group in ligands}
    assert codes == {"NPF", "HOH", "ZN"}
    npf = next(group for group in ligands if group.code == "NPF")
    assert npf.kind == "ligand"
    assert next(group for group in ligands if group.code == "HOH").kind == "water"
    assert next(group for group in ligands if group.code == "ZN").kind == "ion"
