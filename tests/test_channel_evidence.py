#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Pruebas del precalculador de evidencia por canal.

No ejecutan DIAMOND, HMMER ni P2Rank reales: se monkeypatchea
:func:`tools.metabolism.precompute_channel_evidence.run_command` para escribir
salidas recortadas de ``domtblout``/``predictions.csv``/DIAMOND en los paths
que pide el productor. El *smoke* real es opcional y queda gateado por la
variable de entorno ``DNA_POC_CHANNEL_SMOKE=1`` (además de ``skipif`` si faltan
binarios o datos).
"""

from __future__ import annotations

import csv
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from tools.metabolism import precompute_channel_evidence as pce

# ---------------------------------------------------------------------------
# Fixtures de texto (recortadas de salidas reales de las herramientas)
# ---------------------------------------------------------------------------
def _domtbl_line(protein: str, domain: str, full_evalue: float,
                 i_evalue: float, description: str = "hit") -> str:
    """Una fila ``--domtblout`` con las 23 columnas de HMMER3."""
    return (
        f"{protein} - 100 {domain} PF00000.1 200 {full_evalue:g} 100.0 0.1 "
        f"1 1 {full_evalue:g} {i_evalue:g} 90.0 0.0 1 100 5 90 5 90 0.98 "
        f"{description}"
    )


DOMTBL_HEADER = (
    "# hmmsearch :: search profile(s) against a sequence database\n"
    "# HMMER 3.3.2 (Nov 2020); http://hmmer.org/\n"
    "# target name        accession  tlen query name accession qlen "
    "E-value score bias # of c-Evalue i-Evalue score bias from to from to "
    "from to acc description\n"
    "#\n"
)

DOMTBL_ECOLI_PANEL = DOMTBL_HEADER + "\n".join([
    _domtbl_line("P1", "AAA_26", 1e-30, 1e-28),
    _domtbl_line("P1", "AAA_26", 2e-20, 2e-19, "peor copia del mismo dominio"),
    _domtbl_line("P1", "MTHFR", 1e-3, 1e-2, "sobre umbral"),
    _domtbl_line("P2", "MTHFR", 1e-6, 5e-6, "entra por i-Evalue"),
]) + "\n#\n[ok]\n"

DOMTBL_ECOLI_CLOSURE = DOMTBL_HEADER + "\n".join([
    _domtbl_line("P1", "AAA_26", 5e-35, 1e-33, "mejor que el panel base"),
    _domtbl_line("P2", "MTHFR", 1e-2, 1e-1, "sobre umbral"),
]) + "\n"

DOMTBL_ECOLI_FOCUS = DOMTBL_HEADER + "# sin hits en el panel de foco\n"

DOMTBL_SUBTILIS_PANEL = DOMTBL_HEADER + "\n".join([
    _domtbl_line("S1", "AAA_26", 1e-25, 1e-24),
    _domtbl_line("S2", "MTHFR", 1e-6, 9e-6),
]) + "\n"

DOMTBL_SUBTILIS_CLOSURE = DOMTBL_HEADER + "\n".join([
    _domtbl_line("S1", "AAA_26", 1e-32, 1e-30),
]) + "\n"

DOMTBL = {
    ("ecoli_k12", "panel.hmm"): DOMTBL_ECOLI_PANEL,
    ("ecoli_k12", "panel_domain_closure.hmm"): DOMTBL_ECOLI_CLOSURE,
    ("ecoli_k12", "panel_focus.hmm"): DOMTBL_ECOLI_FOCUS,
    ("subtilis", "panel.hmm"): DOMTBL_SUBTILIS_PANEL,
    ("subtilis", "panel_domain_closure.hmm"): DOMTBL_SUBTILIS_CLOSURE,
    ("subtilis", "panel_focus.hmm"): DOMTBL_ECOLI_FOCUS,
}

DIAMOND_ECOLI = "\n".join([
    "P1\tsp|A1ACC|PROT1\t99.0\t100\t1\t0\t1\t100\t1\t100\t1e-50\t200.0\t"
    "sp|A1ACC|PROT1 Title one",
    "P1\tsp|Q9XYZ|OTHER\t40.0\t100\t10\t1\t1\t100\t1\t100\t1e-10\t60.0\t"
    "sp|Q9XYZ|OTHER Other hit",
    "P2\tsp|A2ACC|PROT2\t95.0\t100\t2\t1\t1\t100\t1\t100\t1e-40\t180.0\t"
    "sp|A2ACC|PROT2 Title two",
    "P3\tsp|SLOW|X\t10.0\t100\t90\t5\t1\t100\t1\t100\t0.5\t20.0\t"
    "sp|SLOW|X sobre umbral",
]) + "\n"

DIAMOND_SUBTILIS = "\n".join([
    "S1\tsp|SACC1|S1P\t98.0\t90\t1\t0\t1\t90\t1\t90\t1e-45\t170.0\t"
    "sp|SACC1|S1P Title S1",
    "S2\tsp|SACC2|S2P\t97.0\t90\t2\t0\t1\t90\t1\t90\t1e-42\t160.0\t"
    "sp|SACC2|S2P Title S2",
]) + "\n"

DIAMOND = {"ecoli_k12": DIAMOND_ECOLI, "subtilis": DIAMOND_SUBTILIS}

#: Predictions CSV recortado de P2Rank 2.5.1 (BOM real, rank desordenado y 6
#: bolsillos para comprobar el corte top-5).
P2RANK_CSV = (
    "\ufeffname     ,  rank,   score, probability, sas_points, surf_atoms, "
    "  center_x,   center_y,   center_z, residue_ids, surf_atom_ids\n"
    "pocket5  ,     5,    1.44,       0.100,         24,         13, "
    "   10.2979,   -11.0847,     4.2815, A_203 A_204, 1 2\n"
    "pocket1  ,     1,   25.61,       0.908,         67,         45, "
    "    1.6355,     5.7944,    -2.1978, A_1 A_2 A_3, 11 12 13\n"
    "pocket3  ,     3,    2.12,       0.500,         26,         14, "
    "   -1.0828,    18.5247,    14.6272, A_336 A_337, 31 32\n"
    "pocket6  ,     6,    1.00,       0.900,         10,          5, "
    "    0.0000,     0.0000,     0.0000, A_9, 91\n"
    "pocket2  ,     2,    2.41,       0.065,         35,         15, "
    "   -0.9425,    15.7736,    -4.9816, A_138 A_141, 21 22\n"
    "pocket4  ,     4,    1.53,       0.400,         32,         16, "
    "   -1.4652,    -9.8245,   -20.2085, A_1 A_14, 41 42\n"
)

P2RANK_LEGACY_CSV = (
    "pocket,score,probability,residues\n"
    "pocket2,2.41,0.065,A_2 A_3\n"
    "pocket1,25.61,0.908,A_1\n"
)


#: Dominios de las referencias SwissProt sintéticas para expected_domains.
#: Clave ``(panel, accesión)`` → dominios; REF1/REF2 soportan AAA_26 (2 refs de
#: RHEA:10000) mientras REF3 queda con soporte 1 y se filtra.
REF_HITS: dict[tuple[str, str], list[str]] = {
    ("panel.hmm", "REF1"): ["AAA_26"],
    ("panel.hmm", "REF2"): ["AAA_26"],
    ("panel.hmm", "REF3"): ["MTHFR"],
    ("panel.hmm", "UNUSED"): ["AAA_26"],
}

# ---------------------------------------------------------------------------
# Doble de herramientas externas
# ---------------------------------------------------------------------------
class FakeTools:
    """Doble de ``run_command`` que escribe salidas fixture en los paths.

    No lanza ningún binario real: inspecciona ``argv`` y escribe el fichero
    que el productor espera leer (``--domtblout``, ``stdout`` de DIAMOND o
    ``<pdb>_predictions.csv`` dentro de ``-o``).
    """

    def __init__(self, *, domtbl: dict | None = None,
                 diamond: dict | None = None,
                 p2rank_csv: str = P2RANK_CSV,
                 p2rank_fail: set[str] | None = None,
                 ref_hits: dict | None = None) -> None:
        self.domtbl = dict(domtbl or DOMTBL)
        self.diamond = dict(diamond or DIAMOND)
        self.p2rank_csv = p2rank_csv
        self.p2rank_fail = set(p2rank_fail or ())
        self.ref_hits = dict(REF_HITS if ref_hits is None else ref_hits)
        self.calls: list[list[str]] = []

    # -- helpers ---------------------------------------------------------
    @staticmethod
    def _completed(argv: list[str], returncode: int = 0,
                   stdout: str = "", stderr: str = ""):
        return subprocess.CompletedProcess(argv, returncode, stdout, stderr)

    def _version(self, argv: list[str], binary: str):
        option = argv[1]
        if binary == "hmmsearch":
            if option != "-h":
                return self._completed(
                    argv, 1, "",
                    "Failed to parse command line: No such option "
                    f"{option!r}.")
            return self._completed(
                argv, 0,
                "# hmmsearch :: search profile(s) against a sequence database\n"
                "# HMMER 3.3.2 (Nov 2020); http://hmmer.org/\n")
        if binary == "diamond":
            return self._completed(argv, 0, "diamond version 2.1.11\n")
        return self._completed(argv, 0, "P2Rank 2.5.1\n")

    def __call__(self, argv, *, timeout=None, cwd=None):
        command = [str(arg) for arg in argv]
        self.calls.append(command)
        binary = Path(command[0]).name
        if (len(command) == 2 and command[1].startswith("-")
                and binary in {"hmmsearch", "diamond", "p2rank"}):
            return self._version(command, binary)
        if binary == "hmmsearch":
            domtbl_path = Path(command[command.index("--domtblout") + 1])
            panel = Path(command[-2]).name
            fasta = Path(command[-1])
            if fasta.name == "proteins.faa":
                genome = fasta.parent.name
                content = self.domtbl.get((genome, panel), "")
            else:
                # Subset FASTA de referencias para expected_domains.
                content = DOMTBL_HEADER
                accessions = [
                    line[1:].strip()
                    for line in fasta.read_text(encoding="utf-8").splitlines()
                    if line.startswith(">")
                ] if fasta.is_file() else []
                for accession in accessions:
                    for domain in self.ref_hits.get((panel, accession), ()):
                        content += _domtbl_line(accession, domain, 1e-20,
                                                1e-18) + "\n"
            domtbl_path.write_text(content, encoding="utf-8")
            return self._completed(command)
        if binary == "diamond":
            genome = Path(command[command.index("--query") + 1]).parent.name
            return self._completed(command, 0, self.diamond.get(genome, ""))
        if binary == "p2rank":
            pdb = Path(command[command.index("-f") + 1])
            out_dir = Path(command[command.index("-o") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            if pdb.stem in self.p2rank_fail:
                return self._completed(command, 1, "", "p2rank falló")
            (out_dir / f"{pdb.name}_predictions.csv").write_text(
                self.p2rank_csv, encoding="utf-8")
            return self._completed(command)
        return self._completed(command, 1, "", f"binario inesperado {binary}")


# ---------------------------------------------------------------------------
# Árbol de datos sintético
# ---------------------------------------------------------------------------
def _write(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


@pytest.fixture
def synthetic_tree(tmp_path: Path) -> dict[str, Path]:
    """``data/`` sintético con paneles, DB, dos genomas y estructuras AFDB."""
    data = tmp_path / "data"
    for panel in ("metabolism/targets/panel.hmm",
                  "db/pfam/panel_domain_closure.hmm",
                  "db/pfam/panel_focus.hmm"):
        _write(data / panel, "HMMER3/f\n")
    _write(data / "db/swissprot.dmnd", "fake-diamond-db\n")
    _write(data / "db/uniprot_sprot.fasta",
           ">sp|REF1|PROT1 referencia uno\nMREF1AAA\n"
           ">sp|REF2|PROT2 referencia dos\nMREF2BBB\n"
           ">sp|REF3|PROT3 referencia tres\nMREF3CCC\n"
           ">sp|UNUSED|PROT4 fuera de ruta\nMUNUSED\n")
    _write(data / "kegg/pathway_reactions.tsv",
           "pathway_id\tpathway_name\trhea\n"
           "map00010\tGlycolysis\tRHEA:10000\n"
           "map00010\tGlycolysis\tRHEA:10001\n"
           "map00020\tTCA\tRHEA:10002\n")
    _write(data / "metabolism/tsv/rhea2uniprot_sprot.tsv",
           "RHEA_ID\tDIRECTION\tMASTER_ID\tID\n"
           "10000\tUN\t10000\tREF1\n"
           "10000\tUN\t10000\tREF2\n"
           "10001\tUN\t10001\tREF3\n"
           "10002\tUN\t10002\tREF1\n"
           "99999\tUN\t99999\tUNUSED\n")
    _write(data / "regulation/ecoli_k12/proteins.faa",
           ">P1\nMAAA\n>P2\nMBBB\n")
    _write(data / "regulation/ecoli_k12/genes.tsv",
           "genome\tcontig\tstart\tend\tstrand\tgene_id\tlocus_tag\tacc\n"
           "ecoli_k12\tc1\t1\t10\t1\tP1\tb0001\tA1ACC\n"
           "ecoli_k12\tc1\t20\t30\t1\tP2\tb0002\tA2ACC\n")
    for accession in ("A1ACC", "A2ACC", "A3ACC"):
        _write(data / "structures/afdb/ecoli_k12" / f"{accession}.pdb",
               "ATOM      1  CA  ALA A   1\nEND\n")
    _write(data / "regulation/subtilis/proteins.faa",
           ">S1\nMSSS\n>S2\nMTTT\n")
    _write(data / "regulation/subtilis/genes.tsv",
           "genome\tcontig\tstart\tend\tstrand\tgene_id\tlocus_tag\tacc\n"
           "subtilis\tc1\t1\t10\t+\tS1\tBSU_00010\t\n"
           "subtilis\tc1\t20\t30\t+\tS2\tBSU_00020\t\n")
    for accession in ("SACC1", "SACC2"):
        _write(data / "structures/afdb/subtilis" / f"{accession}.pdb",
               "ATOM      1  CA  ALA A   1\nEND\n")
    return {"root": tmp_path, "data": data, "out": tmp_path / "out"}


@pytest.fixture
def install_tools(monkeypatch):
    """Instala el doble de ``run_command`` y un ``shutil.which`` controlado."""

    def _install(tools: FakeTools, *, missing: tuple[str, ...] = ()) -> FakeTools:
        monkeypatch.setattr(pce, "run_command", tools)

        def fake_which(name: str) -> str | None:
            if name in missing:
                return None
            return f"/fake/bin/{name}"

        monkeypatch.setattr(pce.shutil, "which", fake_which)
        return tools

    return _install


def _run(tree: dict[str, Path], *, genomes: tuple[str, ...] = ("ecoli_k12",),
         extra: tuple[str, ...] = (), out: Path | None = None) -> int:
    argv = ["--genomes", *genomes,
            "--data-root", str(tree["data"]),
            "--out-root", str(out or tree["out"]),
            *extra]
    return pce.main(argv)


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _header(path: Path) -> list[str]:
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return next(csv.reader(fh, delimiter="\t"))


# ---------------------------------------------------------------------------
# Utilidades y parsers
# ---------------------------------------------------------------------------
def test_parse_version_text_and_clean_cell():
    assert pce.parse_version_text("diamond version 2.1.11") == "2.1.11"
    assert pce.parse_version_text("# HMMER 3.3.2 (Nov 2020)") == "3.3.2"
    assert pce.parse_version_text("P2Rank 2.5.1") == "2.5.1"
    assert pce.parse_version_text("sin versión") == ""
    assert pce._clean_cell("a\tb\nc\rd") == "a b c d"
    assert pce._fmt_evalue(0.0) == "0"
    assert pce._fmt_evalue(1e-5) == "1.00e-05"


def test_parse_domtblout_filters_and_fields():
    hits = pce.parse_domtblout(DOMTBL_ECOLI_PANEL, profile="panel",
                               source="data/panel.hmm")
    # 3 hits: AAA_26 x2 (el dedupe no es de este parser) y P2/MTHFR; P1/MTHFR
    # queda fuera por E-value e i-Evalue > 1e-5.
    assert [(hit.protein_id, hit.domain) for hit in hits] == [
        ("P1", "AAA_26"), ("P1", "AAA_26"), ("P2", "MTHFR")]
    assert all(hit.evalue <= pce.DOMAIN_EVALUE_MAX for hit in hits)
    assert hits[0].profile == "panel"
    assert hits[0].source == "data/panel.hmm"
    assert hits[0].evalue == pytest.approx(1e-30)
    # Un hit entra por i-Evalue aunque su E-value de secuencia sea mayor.
    assert hits[2].evalue == pytest.approx(1e-6)


def test_merge_domain_hits_dedup_y_orden():
    panel = pce.parse_domtblout(DOMTBL_ECOLI_PANEL, profile="panel",
                                source="panel.hmm")
    closure = pce.parse_domtblout(DOMTBL_ECOLI_CLOSURE,
                                  profile="panel_domain_closure",
                                  source="closure.hmm")
    gene_index = pce.GeneIndex({"P1": "G1", "P2": "G2"}, {}, 0, False)
    rows = pce.merge_domain_hits([panel, closure], gene_index)
    assert [(row["protein_id"], row["domain"], row["profile"]) for row in rows] == [
        ("P1", "AAA_26", "panel_domain_closure"),
        ("P2", "MTHFR", "panel"),
    ]
    assert rows[0]["evalue"] == "5.00e-35"
    assert rows[0]["gene_id"] == "G1"
    assert rows[1]["evalue"] == "1.00e-06"
    # Empate exacto: gana el panel anterior en el orden declarado.
    tie_a = [pce.DomainHit("P9", "AAA_26", 1e-9, "primero", "a.hmm")]
    tie_b = [pce.DomainHit("P9", "AAA_26", 1e-9, "segundo", "b.hmm")]
    tied = pce.merge_domain_hits([tie_a, tie_b], gene_index)
    assert tied[0]["profile"] == "primero"


def test_parse_diamond_rows_filtra_y_ordena():
    rows = pce.parse_diamond_rows(DIAMOND_ECOLI)
    assert [row["query"] for row in rows] == ["P1", "P1", "P2"]
    assert rows[0]["evalue"] == "1e-50"
    assert rows[1]["evalue"] == "1e-10"
    assert rows[0]["stitle"].startswith("sp|A1ACC|PROT1")
    assert all(float(row["evalue"]) <= pce.DIAMOND_EVALUE_MAX for row in rows)
    # La fila con E-value 0.5 se descarta aunque venga del binario.
    assert all(row["subject"] != "sp|SLOW|X" for row in rows)


def test_parse_p2rank_predictions_bom_alias_y_top5():
    pockets = pce.parse_p2rank_predictions(P2RANK_CSV)
    assert [pocket.rank for pocket in pockets] == [1, 2, 3, 4, 5, 6]
    assert pockets[0].score == "25.61"
    assert pockets[0].probability == "0.908"
    assert pockets[0].residues == "A_1 A_2 A_3"
    # Cabecera antigua: ``pocket``/``residues`` sin columna rank explícita.
    legacy = pce.parse_p2rank_predictions(P2RANK_LEGACY_CSV)
    assert [pocket.rank for pocket in legacy] == [1, 2]
    assert legacy[0].residues == "A_1"


def test_load_gene_index_y_acc_map(synthetic_tree):
    data = synthetic_tree["data"]
    ecoli = pce.load_gene_index(data / "regulation/ecoli_k12/genes.tsv")
    assert ecoli.by_protein["P1"] == "P1"
    assert ecoli.by_protein["b0002"] == "P2"
    assert ecoli.acc_to_protein == {"A1ACC": "P1", "A2ACC": "P2"}
    assert ecoli.has_acc_column is True
    subtilis = pce.load_gene_index(data / "regulation/subtilis/genes.tsv")
    # La columna acc existe pero está vacía: sin mapa y sin aviso de ambiguas.
    assert subtilis.by_protein["S1"] == "S1"
    assert subtilis.acc_to_protein == {}
    assert subtilis.has_acc_column is True


def test_choose_acc_map_genes_y_fallback_diamond(synthetic_tree):
    data = synthetic_tree["data"]
    ecoli_index = pce.load_gene_index(data / "regulation/ecoli_k12/genes.tsv")
    acc_map, source, warnings = pce.choose_acc_map(
        ecoli_index, pce.parse_diamond_rows(DIAMOND_ECOLI), "ecoli_k12")
    assert source == "genes.tsv:acc"
    assert acc_map == {"A1ACC": "P1", "A2ACC": "P2"}
    assert warnings == []
    subtilis_index = pce.load_gene_index(data / "regulation/subtilis/genes.tsv")
    acc_map, source, warnings = pce.choose_acc_map(
        subtilis_index, pce.parse_diamond_rows(DIAMOND_SUBTILIS), "subtilis")
    assert source == "diamond_swissprot:top_hit"
    assert acc_map == {"SACC1": "S1", "SACC2": "S2"}
    assert any("top-hit DIAMOND" in warning for warning in warnings)
    # Sin genes:acc ni DIAMOND no hay mapa y se declara.
    acc_map, source, warnings = pce.choose_acc_map(
        pce.GeneIndex({}, {}, 0, True), [], "subtilis")
    assert (acc_map, source) == ({}, "none")
    assert any("sin mapa accesión" in warning for warning in warnings)


def test_diamond_acc_map_top_hit_elige_mejor_query():
    rows = [
        {"query": "Q1", "subject": "sp|ACC1|A", "evalue": "1e-10",
         "bitscore": "100", "pident": "90", "length": "50", "mismatch": "0",
         "gapopen": "0", "qstart": "1", "qend": "50", "sstart": "1",
         "send": "50", "stitle": "a"},
        {"query": "Q2", "subject": "sp|ACC1|A", "evalue": "1e-40",
         "bitscore": "300", "pident": "99", "length": "50", "mismatch": "0",
         "gapopen": "0", "qstart": "1", "qend": "50", "sstart": "1",
         "send": "50", "stitle": "b"},
        {"query": "Q2", "subject": "sp|ACC2|B", "evalue": "1e-5",
         "bitscore": "80", "pident": "80", "length": "50", "mismatch": "1",
         "gapopen": "0", "qstart": "1", "qend": "50", "sstart": "1",
         "send": "50", "stitle": "c"},
    ]
    acc_map = pce.diamond_acc_map(rows)
    # Solo el top-hit de cada query cuenta: ACC1 se queda con Q2 (mejor
    # E-value); ACC2 no es top-hit de nadie y no se mapea.
    assert acc_map == {"ACC1": "Q2"}


def test_select_structures_uniforme_y_determinista():
    paths = [Path(f"ACC{index:03d}.pdb") for index in range(154)]
    selected = pce.select_structures(paths, 20)
    assert len(selected) == 20
    assert selected == sorted(selected, key=lambda path: path.stem)
    assert set(selected).issubset(set(paths))
    assert pce.select_structures(paths, 20) == selected
    assert pce.select_structures(paths, None) == paths
    assert pce.select_structures(paths, 500) == paths
    assert pce.select_structures(paths, 1) == [paths[0]]


# ---------------------------------------------------------------------------
# Corrida completa con herramientas simuladas
# ---------------------------------------------------------------------------
def test_ecoli_run_escribe_ficheros_y_columnas(
        synthetic_tree, install_tools, capsys):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    assert sorted(path.name for path in out_genome.iterdir()) == [
        "diamond_swissprot.tsv", "domains.tsv", "metadata.json", "pockets.tsv"]
    assert (synthetic_tree["out"] / "channel_evidence"
            / "expected_domains.tsv").is_file()
    assert _header(out_genome / "domains.tsv") == list(pce.DOMAINS_COLUMNS)
    assert _header(out_genome / "diamond_swissprot.tsv") == list(pce.DIAMOND_COLUMNS)
    assert _header(out_genome / "pockets.tsv") == list(pce.POCKETS_COLUMNS)
    stdout = capsys.readouterr().out
    assert "ecoli_k12" in stdout
    assert "dry-run" not in stdout


def test_ecoli_domains_rows(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    rows = _rows(synthetic_tree["out"] / "channel_evidence/ecoli_k12/domains.tsv")
    assert [(row["protein_id"], row["gene_id"], row["domain"], row["evalue"],
             row["profile"]) for row in rows] == [
        ("P1", "P1", "AAA_26", "5.00e-35", "panel_domain_closure"),
        ("P2", "P2", "MTHFR", "1.00e-06", "panel"),
    ]
    assert Path(rows[0]["source"]).name == "panel_domain_closure.hmm"
    assert Path(rows[1]["source"]).name == "panel.hmm"


def test_ecoli_diamond_rows(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    rows = _rows(synthetic_tree["out"]
                 / "channel_evidence/ecoli_k12/diamond_swissprot.tsv")
    assert len(rows) == 3
    assert [(row["query"], row["evalue"]) for row in rows] == [
        ("P1", "1e-50"), ("P1", "1e-10"), ("P2", "1e-40")]
    assert rows[0]["subject"] == "sp|A1ACC|PROT1"
    assert rows[0]["bitscore"] == "200.0"
    assert len(rows[0]) == len(pce.DIAMOND_COLUMNS)


def test_ecoli_pockets_rows_y_confidence(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence/ecoli_k12"
    rows = _rows(out_genome / "pockets.tsv")
    # 3 estructuras disponibles, 2 mapeadas; top-5 por estructura.
    assert len(rows) == 10
    assert [row["accession"] for row in rows[:5]] == ["A1ACC"] * 5
    assert [row["pocket_rank"] for row in rows[:5]] == ["1", "2", "3", "4", "5"]
    assert [row["protein_id"] for row in rows[:5]] == ["P1"] * 5
    assert [row["confidence"] for row in rows[:5]] == [
        "medium", "low", "medium", "low", "low"]
    first = rows[0]
    assert first["tier"] == "priority"
    assert first["genome"] == "ecoli_k12"
    assert first["ligand"] == "not_available"
    assert first["foldseek_top"] == "not_available"
    assert first["uniprot_feature_types"] == "not_available"
    assert first["status"] == "pocket_only"
    assert first["evidence"] == f"p2rank:{first['source']}"
    assert first["source"].endswith("A1ACC.pdb")
    assert first["residues"] == "A_1 A_2 A_3"
    assert rows[5]["accession"] == "A2ACC"
    assert rows[5]["protein_id"] == "P2"
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["counts"] == {"domains": 2, "diamond": 3, "pockets": 10,
                                  "structures_used": 2,
                                  "expected_domains": 1}
    assert metadata["channels"]["pockets"]["status"] == "partial"
    assert any("sin mapping" in warning for warning in metadata["warnings"])


def test_metadata_json_campos_requeridos(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    path = (synthetic_tree["out"]
            / "channel_evidence/ecoli_k12/metadata.json")
    metadata = pce.json.loads(path.read_text(encoding="utf-8"))
    for key in ("genome", "generated_at", "tools", "inputs", "counts",
                "runtime_seconds", "warnings", "commands", "determinism"):
        assert key in metadata, key
    assert metadata["genome"] == "ecoli_k12"
    assert metadata["tools"]["diamond_swissprot"]["version"] == "2.1.11"
    assert metadata["tools"]["hmmsearch"]["version"] == "3.3.2"
    assert metadata["tools"]["p2rank"]["version"] == "2.5.1"
    assert metadata["inputs"]["proteome"].endswith("proteins.faa")
    assert len(metadata["inputs"]["hmm_panels"]) == 3
    assert metadata["counts"]["expected_domains"] == 1
    assert metadata["channels"]["expected_domains"]["status"] == "ok"
    # 3 paneles hmmsearch (genoma) + 1 diamond + 3 p2rank + 3 hmmsearch
    # (referencias del producto global).
    assert len(metadata["commands"]) == 3 + 1 + 3 + 3
    assert all(isinstance(command, list) for command in metadata["commands"])
    assert isinstance(metadata["determinism"], str)
    assert metadata["determinism"]
    assert metadata["counts"]["domains"] == 2


def test_subtilis_usa_fallback_diamond(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree, genomes=("subtilis",)) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "subtilis"
    domains = _rows(out_genome / "domains.tsv")
    assert [(row["protein_id"], row["domain"], row["evalue"]) for row in domains] == [
        ("S1", "AAA_26", "1.00e-32"), ("S2", "MTHFR", "1.00e-06")]
    pockets = _rows(out_genome / "pockets.tsv")
    assert len(pockets) == 10
    assert [row["protein_id"] for row in pockets[:5]] == ["S1"] * 5
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert any("top-hit DIAMOND" in warning for warning in metadata["warnings"])
    assert metadata["counts"]["structures_used"] == 2


def test_skip_pockets_flag(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree, extra=("--skip-pockets",)) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    assert not (out_genome / "pockets.tsv").exists()
    assert (out_genome / "domains.tsv").is_file()
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["channels"]["pockets"]["status"] == "skipped"
    assert "skip-pockets" in metadata["channels"]["pockets"]["reason"]
    assert metadata["counts"]["pockets"] == 0


def test_max_structures_declara_subconjunto(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree, extra=("--max-structures", "1")) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    rows = _rows(out_genome / "pockets.tsv")
    assert len(rows) == 5
    assert {row["accession"] for row in rows} == {"A1ACC"}
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["counts"]["structures_used"] == 1
    assert metadata["inputs"]["structures_available"] == 3
    assert metadata["inputs"]["structures_selected"] == 1
    assert any("subconjunto declarado 1/3" in warning
               for warning in metadata["warnings"])


def test_p2rank_fallido_deja_canal_partial(synthetic_tree, install_tools):
    install_tools(FakeTools(p2rank_fail={"A1ACC"}))
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    rows = _rows(out_genome / "pockets.tsv")
    assert len(rows) == 5
    assert {row["accession"] for row in rows} == {"A2ACC"}
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["channels"]["pockets"]["status"] == "partial"
    assert any("sin predicción P2Rank" in warning
               for warning in metadata["warnings"])


def test_binario_faltante_salta_solo_su_canal(synthetic_tree, install_tools):
    install_tools(FakeTools(), missing=("p2rank",))
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    assert (out_genome / "domains.tsv").is_file()
    assert (out_genome / "diamond_swissprot.tsv").is_file()
    assert not (out_genome / "pockets.tsv").exists()
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["channels"]["pockets"]["status"] == "skipped"
    assert any("p2rank no disponible" in warning
               for warning in metadata["warnings"])


def test_binario_hmmsearch_faltante_salta_dominios(synthetic_tree, install_tools):
    install_tools(FakeTools(), missing=("hmmsearch",))
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    assert not (out_genome / "domains.tsv").exists()
    assert (out_genome / "diamond_swissprot.tsv").is_file()
    assert (out_genome / "pockets.tsv").is_file()
    assert not (synthetic_tree["out"] / "channel_evidence"
                / "expected_domains.tsv").exists()
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["channels"]["domains"]["status"] == "skipped"
    assert metadata["channels"]["expected_domains"]["status"] == "skipped"
    assert metadata["counts"]["expected_domains"] == 0
    assert any("hmmsearch no está en PATH" in warning
               for warning in metadata["warnings"])


def test_todos_los_binarios_faltan_solo_metadata(synthetic_tree, install_tools):
    install_tools(FakeTools(), missing=("diamond", "hmmsearch", "p2rank"))
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    assert [path.name for path in out_genome.iterdir()] == ["metadata.json"]
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["counts"] == {"domains": 0, "diamond": 0, "pockets": 0,
                                  "structures_used": 0,
                                  "expected_domains": 0}
    assert all(metadata["channels"][name]["status"] == "skipped"
               for name in ("domains", "diamond_swissprot", "pockets",
                            "expected_domains"))
    assert metadata["tools"]["diamond_swissprot"]["version"] == "missing"


def test_dry_run_no_escribe(synthetic_tree, install_tools, capsys):
    install_tools(FakeTools())
    assert _run(synthetic_tree, extra=("--dry-run",)) == 0
    assert not synthetic_tree["out"].exists()
    stdout = capsys.readouterr().out
    assert "dry-run" in stdout
    assert "channel_evidence" in stdout


def test_genoma_invalido_rechazado(synthetic_tree, install_tools, capsys):
    install_tools(FakeTools())
    assert _run(synthetic_tree, genomes=("genoma_fantasma",)) == 2
    assert "Genoma sin datos" in capsys.readouterr().err
    assert _run(synthetic_tree, genomes=("../ecoli_k12",)) == 2
    assert "no válido" in capsys.readouterr().err
    assert not synthetic_tree["out"].exists()


def test_determinismo_mismas_filas(synthetic_tree, install_tools):
    install_tools(FakeTools())
    out_a = synthetic_tree["root"] / "out_a"
    out_b = synthetic_tree["root"] / "out_b"
    assert _run(synthetic_tree, out=out_a) == 0
    assert _run(synthetic_tree, out=out_b) == 0
    base_a = out_a / "channel_evidence" / "ecoli_k12"
    base_b = out_b / "channel_evidence" / "ecoli_k12"
    for name in ("domains.tsv", "diamond_swissprot.tsv", "pockets.tsv"):
        assert (base_a / name).read_bytes() == (base_b / name).read_bytes(), name
    global_a = (out_a / "channel_evidence/expected_domains.tsv")
    global_b = (out_b / "channel_evidence/expected_domains.tsv")
    assert global_a.read_bytes() == global_b.read_bytes()
    metadata_a = pce.json.loads((base_a / "metadata.json").read_text())
    metadata_b = pce.json.loads((base_b / "metadata.json").read_text())
    assert metadata_a["counts"] == metadata_b["counts"]
    assert metadata_a["warnings"] == metadata_b["warnings"]
    assert metadata_a["determinism"] == metadata_b["determinism"]


def test_sin_ficheros_temporales(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    out_genome = synthetic_tree["out"] / "channel_evidence" / "ecoli_k12"
    leftovers = [path.name for path in out_genome.iterdir()
                 if path.name.startswith(".") or path.suffix == ".tmp"]
    assert leftovers == []
    assert not (out_genome / ".tmp_work").exists()
    assert not (synthetic_tree["out"] / "channel_evidence"
                / ".tmp_expected").exists()


# ---------------------------------------------------------------------------
# Producto global: dominios esperados por Rhea
# ---------------------------------------------------------------------------
def test_normalize_rhea_y_orden_numerico():
    assert pce.normalize_rhea("RHEA:00012") == "RHEA:12"
    assert pce.normalize_rhea("12") == "RHEA:12"
    assert pce.normalize_rhea("") == ""
    assert pce.normalize_rhea(None) == ""
    assert pce._rhea_sort_key("RHEA:10000") < pce._rhea_sort_key("RHEA:20000")


def test_aggregate_expected_domains_criterion_and_order():
    panel_sources = {0: "p0.hmm", 1: "p1.hmm"}
    refs = {
        "RHEA:20000": ("Z1", "Z2"),
        "RHEA:10000": ("X1", "X2", "X3", "X4"),
        "RHEA:10001": ("Y1",),
        "RHEA:9999": (),
    }
    acc_domains = {
        "X1": {"DOM1": 0, "DOM2": 1},
        "X2": {"DOM1": 1},
        "X3": {},
        "X4": {"DOM3": 0},
        "Y1": {"DOM1": 0},
        "Z1": {"DOM1": 0},
        "Z2": {"DOM1": 0},
    }
    rows = pce.aggregate_expected_domains(refs.keys(), refs, acc_domains,
                                          panel_sources)
    # DOM1: 2/4 = 0.5 (n_support 2) entra; DOM2/DOM3 (1/4) no; RHEA:10001
    # (1/1) no; RHEA:9999 sin refs no genera filas.
    assert [(row["rhea"], row["domain"]) for row in rows] == [
        ("RHEA:10000", "DOM1"), ("RHEA:20000", "DOM1")]
    first = rows[0]
    assert first["n_refs"] == "4"
    assert first["n_support"] == "2"
    assert first["support"] == "0.5000"
    # El source es el panel donde primero apareció el dominio.
    assert first["source"] == "p0.hmm"
    assert rows[1]["support"] == "1.0000"
    # Umbrales parametrizables para experimentar sin tocar constantes.
    tuned = pce.aggregate_expected_domains(
        refs.keys(), refs, acc_domains, panel_sources,
        min_n_support=1, min_support_fraction=0.25)
    assert {(row["rhea"], row["domain"]) for row in tuned} == {
        ("RHEA:10000", "DOM1"), ("RHEA:10000", "DOM2"),
        ("RHEA:10000", "DOM3"), ("RHEA:10001", "DOM1"),
        ("RHEA:20000", "DOM1")}


def test_load_pathway_rheas_y_refs(synthetic_tree):
    data = synthetic_tree["data"]
    rheas, ok = pce.load_pathway_rheas(data / "kegg/pathway_reactions.tsv")
    assert ok is True
    assert rheas == {"RHEA:10000", "RHEA:10001", "RHEA:10002"}
    refs, ok = pce.load_rhea2uniprot_refs(
        data / "metabolism/tsv/rhea2uniprot_sprot.tsv", rheas)
    assert ok is True
    assert refs == {
        "RHEA:10000": ("REF1", "REF2"),
        "RHEA:10001": ("REF3",),
        "RHEA:10002": ("REF1",),
    }
    # La Rhea fuera de rutas y la accesión no referenciada quedan fuera.
    assert "RHEA:99999" not in refs
    missing, ok = pce.load_pathway_rheas(data / "kegg/inexistente.tsv")
    assert (missing, ok) == (set(), False)


def test_subset_reference_fasta_streaming(tmp_path):
    fasta = tmp_path / "sprot.fasta"
    fasta.write_text(
        ">sp|REF1|A referencia uno\nMAAA\nKBBB\n"
        ">sp|REF2|B referencia dos\nMCCC\n"
        ">sp|NOPE|C no pedida\nMDDD\n", encoding="utf-8")
    out = tmp_path / "sub" / "refs.fasta"
    found, written = pce.subset_reference_fasta(
        fasta, {"REF1", "REF2", "MISSING"}, out)
    assert found == {"REF1", "REF2"}
    assert written == 2
    subset = out.read_text(encoding="utf-8")
    assert subset == ">REF1\nMAAA\nKBBB\n>REF2\nMCCC\n"
    assert pce.fasta_accession("sp|P00561|AK1H_ECOLI algo") == "P00561"
    assert pce.fasta_accession("P00561") == "P00561"


def test_iter_domtblout_file(tmp_path):
    domtbl = tmp_path / "hits.domtblout"
    domtbl.write_text(DOMTBL_ECOLI_PANEL, encoding="utf-8")
    hits = list(pce.iter_domtblout_file(domtbl, profile="panel",
                                        source="panel.hmm"))
    assert [(hit.protein_id, hit.domain) for hit in hits] == [
        ("P1", "AAA_26"), ("P1", "AAA_26"), ("P2", "MTHFR")]
    assert all(hit.evalue <= pce.DOMAIN_EVALUE_MAX for hit in hits)


def test_expected_domains_integration(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    global_path = (synthetic_tree["out"] / "channel_evidence"
                   / "expected_domains.tsv")
    assert global_path.is_file()
    assert _header(global_path) == list(pce.EXPECTED_DOMAINS_COLUMNS)
    rows = _rows(global_path)
    assert len(rows) == 1
    row = rows[0]
    # RHEA:10000 tiene 2 refs con secuencia y ambas soportan AAA_26 (2/2).
    assert (row["rhea"], row["domain"], row["n_refs"], row["n_support"],
            row["support"]) == ("RHEA:10000", "AAA_26", "2", "2", "1.0000")
    assert Path(row["source"]).name == "panel.hmm"
    metadata = pce.json.loads(
        (synthetic_tree["out"]
         / "channel_evidence/ecoli_k12/metadata.json").read_text())
    channels = metadata["channels"]["expected_domains"]
    assert channels["status"] == "ok"
    assert channels["rows"] == 1
    assert channels["criterion"]["min_n_support"] == 2
    assert channels["criterion"]["min_support_fraction"] == 0.5
    assert channels["n_rheas_wanted"] == 3
    assert channels["n_rheas_with_rows"] == 1
    assert channels["n_refs_with_sequence"] == 3
    assert metadata["counts"]["expected_domains"] == 1


def test_expected_domains_falta_fasta_salta(synthetic_tree, install_tools):
    (synthetic_tree["data"] / "db/uniprot_sprot.fasta").unlink()
    install_tools(FakeTools())
    assert _run(synthetic_tree) == 0
    global_path = (synthetic_tree["out"] / "channel_evidence"
                   / "expected_domains.tsv")
    assert not global_path.exists()
    out_genome = synthetic_tree["out"] / "channel_evidence/ecoli_k12"
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["channels"]["expected_domains"]["status"] == "skipped"
    assert "uniprot_sprot.fasta" in metadata["channels"]["expected_domains"]["reason"]
    assert any("expected_domains omitido" in warning
               for warning in metadata["warnings"])
    # El resto de canales no se ve afectado.
    assert metadata["counts"]["domains"] == 2
    assert metadata["counts"]["pockets"] == 10


def test_skip_expected_domains_flag(synthetic_tree, install_tools):
    install_tools(FakeTools())
    assert _run(synthetic_tree, extra=("--skip-expected-domains",)) == 0
    global_path = (synthetic_tree["out"] / "channel_evidence"
                   / "expected_domains.tsv")
    assert not global_path.exists()
    metadata = pce.json.loads(
        (synthetic_tree["out"]
         / "channel_evidence/ecoli_k12/metadata.json").read_text())
    channels = metadata["channels"]["expected_domains"]
    assert channels["status"] == "skipped"
    assert "skip-expected-domains" in channels["reason"]
    assert metadata["counts"]["expected_domains"] == 0


def test_only_expected_domains_actualiza_metadata(
        synthetic_tree, install_tools):
    install_tools(FakeTools())
    # Primera corrida (ambos genomas) sin el producto global.
    assert _run(synthetic_tree, genomes=("ecoli_k12", "subtilis"),
                extra=("--skip-expected-domains",)) == 0
    out = synthetic_tree["out"]
    assert not (out / "channel_evidence/expected_domains.tsv").exists()
    # Recalcular solo el producto global.
    assert pce.main([
        "--genomes", "ecoli_k12", "subtilis",
        "--data-root", str(synthetic_tree["data"]),
        "--out-root", str(out),
        "--only-expected-domains", "--quiet",
    ]) == 0
    assert (out / "channel_evidence/expected_domains.tsv").is_file()
    for genome, expected_pockets in (("ecoli_k12", 10), ("subtilis", 10)):
        metadata = pce.json.loads(
            (out / "channel_evidence" / genome / "metadata.json").read_text())
        assert metadata["counts"]["expected_domains"] == 1
        assert metadata["channels"]["expected_domains"]["status"] == "ok"
        # No se pisan los conteos de los canales ya calculados.
        assert metadata["counts"]["pockets"] == expected_pockets
        assert metadata["counts"]["domains"] == 2
        assert metadata["counts"]["diamond"] == (3 if genome == "ecoli_k12" else 2)


# ---------------------------------------------------------------------------
# Smoke real (opcional; nunca por red)
# ---------------------------------------------------------------------------
_REAL_PREREQS = bool(
    pce.resolve_binary("diamond") and pce.resolve_binary("hmmsearch")
    and pce.resolve_binary("p2rank")
    and (pce.PROJECT_ROOT / "data/db/swissprot.dmnd").is_file()
    and (pce.PROJECT_ROOT / "data/regulation/ecoli_k12/proteins.faa").is_file()
)


@pytest.mark.skipif(
    os.environ.get("DNA_POC_CHANNEL_SMOKE") != "1",
    reason="smoke real desactivado (exporta DNA_POC_CHANNEL_SMOKE=1)")
@pytest.mark.skipif(
    not _REAL_PREREQS, reason="faltan binarios o datos para el smoke real")
def test_smoke_real_hmm_y_diamond(tmp_path):  # pragma: no cover - real
    """Corrida real mínima: dominios + DIAMOND sobre ecoli_k12 (sin P2Rank)."""
    rc = pce.main([
        "--genomes", "ecoli_k12",
        "--data-root", str(pce.PROJECT_ROOT / "data"),
        "--out-root", str(tmp_path / "out"),
        "--skip-pockets", "--skip-expected-domains",
        "--threads", "2", "--quiet",
    ])
    assert rc == 0
    out_genome = tmp_path / "out" / "channel_evidence" / "ecoli_k12"
    domains = _rows(out_genome / "domains.tsv")
    diamond = _rows(out_genome / "diamond_swissprot.tsv")
    assert domains, "hmmsearch real debería encontrar dominios del panel"
    assert diamond, "diamond real debería encontrar homólogos SwissProt"
    assert all(float(row["evalue"]) <= pce.DOMAIN_EVALUE_MAX for row in domains)
    metadata = pce.json.loads((out_genome / "metadata.json").read_text())
    assert metadata["counts"]["domains"] == len(domains)
    assert metadata["counts"]["diamond"] == len(diamond)


_REAL_EXPECTED_PREREQS = bool(
    pce.resolve_binary("hmmsearch")
    and (pce.PROJECT_ROOT / "data/kegg/pathway_reactions.tsv").is_file()
    and (pce.PROJECT_ROOT / "data/metabolism/tsv/"
         "rhea2uniprot_sprot.tsv").is_file()
    and (pce.PROJECT_ROOT / "data/db/uniprot_sprot.fasta").is_file()
)


@pytest.mark.skipif(
    os.environ.get("DNA_POC_CHANNEL_SMOKE") != "1",
    reason="smoke real desactivado (exporta DNA_POC_CHANNEL_SMOKE=1)")
@pytest.mark.skipif(
    not _REAL_EXPECTED_PREREQS,
    reason="faltan hmmsearch o ficheros de referencia para el smoke real")
def test_smoke_real_expected_domains(tmp_path):  # pragma: no cover - real
    """Corrida real mínima del producto global (una vez, sin genomas)."""
    rc = pce.main([
        "--genomes", "ecoli_k12",
        "--data-root", str(pce.PROJECT_ROOT / "data"),
        "--out-root", str(tmp_path / "out"),
        "--only-expected-domains", "--threads", "2", "--quiet",
    ])
    assert rc == 0
    global_path = (tmp_path / "out" / "channel_evidence"
                   / "expected_domains.tsv")
    rows = _rows(global_path)
    assert rows
    assert all(int(row["n_support"]) >= pce.EXPECTED_MIN_N_SUPPORT
               for row in rows)
    assert all(float(row["support"]) >= pce.EXPECTED_MIN_SUPPORT_FRACTION
               for row in rows)
    assert len({row["rhea"] for row in rows}) > 100
