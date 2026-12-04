"""Pruebas del módulo ``metabolic_completeness_audit``.

Todas las pruebas usan datos sintéticos en ``tmp_path`` (sin red, sin DIAMOND
real y sin depender de ``data/`` ni ``out/`` del proyecto). La única excepción es
el *smoke* real, marcado con ``skipif``, que corre K-12 y *B. subtilis* con un
``out_root`` temporal y solo comprueba estructura y coherencia.

Ejes cubiertos:
1. registro, contrato, opciones y autoprueba;
2. columnas exactas y rutas de salida;
3. ruta completa → ``enzyme_present``;
4. enzima ausente sin evidencia → ``missing_enzyme`` (sin forzar ruta completa);
5. EC anotada con Rhea sin mapear → ``missing_annotation``;
6. transporte, suministro por el medio y auxotrofía candidata;
7. candidata multicanal → ``candidate``;
8. un solo canal → ``weak_candidate``;
9. sin canales → ``no_candidate`` (solo con ``include_rejected``);
10. cruce GenomeIR opcional;
11. genoma inválido y entradas obligatorias;
12. determinismo byte a byte;
13. smoke real opcional K-12 / *B. subtilis*.
"""
from __future__ import annotations

import csv
import json
import time
from pathlib import Path

import pytest

from modules import get
from modules.base import RunContext
from modules.metabolic_completeness_audit import module as mca

GENOME = "g1"
PROJECT_ROOT = Path(__file__).resolve().parents[1]
MODULE_ID = "metabolic_completeness_audit"

KEGG_COLUMNS = ("pathway_id", "pathway_name", "rhea")
RHEA2EC_COLUMNS = ("RHEA_ID", "DIRECTION", "MASTER_ID", "ID")
PARTICIPANT_COLUMNS = ("# RHEA_ID", "DIRECTION_TYPE", "ROLE", "CHEBI_ID",
                       "TRANSPORT", "MASTER_ID")
GENES_COLUMNS = ("genome", "contig", "start", "end", "strand", "gene_id",
                 "locus_tag", "gene_name", "product", "ec", "gene_type")
EDGE_COLUMNS = ("genome", "gene", "protein_id", "ec", "rhea_id",
                "metabolite", "role")
TRANSPORT_COLUMNS = ("genome", "gene", "protein_id", "metabolite",
                     "direction", "status", "score")
OPERON_GENE_COLUMNS = ("operon_id", "position", "gene_id", "gene_name",
                       "contig")
OPERON_COLUMNS = ("operon_id", "label")
OPERON_METABOLITE_COLUMNS = ("genome", "operon_id", "operon_label", "gene",
                             "reaction", "metabolite", "role", "source")
DOMAIN_COLUMNS = ("gene_id", "domain", "evalue")
POCKET_COLUMNS = ("accession", "tier", "genome", "protein_id", "pocket_rank",
                  "score", "foldseek_top", "uniprot_feature_types", "ligand")
IR_COLUMNS = ("genome", "edge_id", "source", "target", "edge_type", "sign",
              "source_artifact", "claim_level", "status", "evidence")
RHEA2UNIPROT_COLUMNS = ("RHEA_ID", "DIRECTION", "MASTER_ID", "ID")
TRANSPORT_CURATED_COLUMNS = ("genome", "metabolite", "chebi",
                             "transport_status")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _tsv(columns, rows) -> str:
    lines = ["\t".join(columns)]
    lines.extend("\t".join(str(cell) for cell in row) for row in rows)
    return "\n".join(lines) + "\n"


def _raw_rhea(rhea: str) -> str:
    return str(int(rhea.rsplit(":", 1)[-1]))


def _sequence(length: int, pattern: str = "ACDEFGHIKLMNPQRSTVWY") -> str:
    return (pattern * (length // len(pattern) + 1))[:length]


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _header(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as fh:
        return next(csv.reader(fh, delimiter="\t"))


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


class Bench:
    """Genoma sintético mínimo y sus tablas de entrada/salida."""

    def __init__(self, root: Path):
        self.root = root
        self.data = root / "data"
        self.out = root / "out"
        self.kegg_rows: list[tuple[str, str, str]] = []
        self.rhea2ec_rows: list[tuple[str, str, str, str]] = []
        self.participant_rows: list[tuple[str, str, str, str, str, str]] = []
        self.chebi_rows: list[tuple[str, str]] = []
        self.gene_rows: list[dict[str, object]] = []
        self.edge_rows: list[tuple[str, ...]] = []
        self.transport_rows: list[tuple[str, ...]] = []
        self.boundaries: dict | None = None
        self.transport_curated_rows: list[tuple[str, ...]] | None = None
        self.operon_gene_rows: list[tuple[str, ...]] | None = None
        self.operon_rows: list[tuple[str, ...]] | None = None
        self.operon_metabolite_rows: list[tuple[str, ...]] | None = None
        self.domain_rows: list[tuple[str, ...]] | None = None
        self.pocket_rows: list[tuple[str, ...]] | None = None
        self.diamond_rows: list[tuple[str, ...]] | None = None
        self.rhea2uniprot_rows: list[tuple[str, ...]] | None = None
        self.ir_rows: list[tuple[str, ...]] | None = None
        self.proteins: list[tuple[str, str]] = []
        self.extra_files: list[tuple[str, str]] = []

    # -- datos ---------------------------------------------------------------
    def add_pathway(self, pathway_id: str, name: str, *rheas: str) -> None:
        for rhea in rheas:
            self.kegg_rows.append((pathway_id, name, rhea))

    def add_ec(self, rhea: str, ec: str) -> None:
        self.rhea2ec_rows.append((_raw_rhea(rhea), "UN", _raw_rhea(rhea), ec))

    def add_participant(self, rhea: str, role: str, chebi: str,
                        transport: str = "false") -> None:
        self.participant_rows.append((_raw_rhea(rhea), "UN", role, chebi,
                                      transport, _raw_rhea(rhea)))

    def add_chebi(self, chebi: str, name: str) -> None:
        self.chebi_rows.append((chebi, name))

    def add_gene(self, protein: str, *, name: str = "", locus: str = "",
                 contig: str = "c1", start: int = 1000, end: int | None = None,
                 product: str = "", ec: str = "",
                 gene_type: str = "CDS") -> None:
        self.gene_rows.append({
            "genome": GENOME, "contig": contig, "start": start,
            "end": end if end is not None else start + 299,
            "strand": "+", "gene_id": protein, "locus_tag": locus,
            "gene_name": name, "product": product, "ec": ec,
            "gene_type": gene_type,
        })

    def add_edge(self, rhea: str, gene: str, protein: str,
                 ec: str = "1.1.1.1") -> None:
        self.edge_rows.append((GENOME, gene, protein, ec, rhea,
                               "metabolito", "product"))

    def add_import(self, name: str, direction: str = "import_candidate",
                   status: str = "import_candidate", score: str = "0.650") -> None:
        self.transport_rows.append((GENOME, "", "", name, direction, status,
                                    score))

    def add_transport_curated(self, name: str, chebi: str = "",
                              status: str = "transport_reviewed") -> None:
        if self.transport_curated_rows is None:
            self.transport_curated_rows = []
        self.transport_curated_rows.append((GENOME, name, chebi, status))

    def add_operon(self, operon_id: str, label: str,
                   genes: list[tuple[str, str]]) -> None:
        if self.operon_rows is None:
            self.operon_rows = []
        if self.operon_gene_rows is None:
            self.operon_gene_rows = []
        self.operon_rows.append((operon_id, label))
        for position, (protein, name) in enumerate(genes, start=1):
            self.operon_gene_rows.append((operon_id, str(position), protein,
                                          name, "c1"))

    def add_operon_metabolite(self, operon_id: str, label: str, gene: str,
                              reaction: str, metabolite: str,
                              role: str = "consume") -> None:
        if self.operon_metabolite_rows is None:
            self.operon_metabolite_rows = []
        self.operon_metabolite_rows.append((GENOME, operon_id, label, gene,
                                            reaction, metabolite, role,
                                            "sintético"))

    def add_domain(self, protein: str, domain: str, evalue: str) -> None:
        if self.domain_rows is None:
            self.domain_rows = []
        self.domain_rows.append((protein, domain, evalue))

    def add_pocket(self, protein: str, *, rank: str = "1",
                   score: str = "25.6", foldseek: str = "not_available",
                   features: str = "not_available",
                   ligand: str = "not_available") -> None:
        if self.pocket_rows is None:
            self.pocket_rows = []
        self.pocket_rows.append(("ACC", "priority", GENOME, protein, rank,
                                 score, foldseek, features, ligand))

    def add_diamond(self, query: str, subject: str, *,
                    evalue: str = "1e-30", bitscore: str = "200.0") -> None:
        if self.diamond_rows is None:
            self.diamond_rows = []
        self.diamond_rows.append((query, subject, "100", "300", "0", "0",
                                  "1", "300", "1", "300", evalue, bitscore,
                                  f"{subject} hit sintético"))

    def add_rhea2uniprot(self, rhea: str, acc: str) -> None:
        if self.rhea2uniprot_rows is None:
            self.rhea2uniprot_rows = []
        self.rhea2uniprot_rows.append((_raw_rhea(rhea), "UN",
                                       _raw_rhea(rhea), acc))

    def add_ir(self, pairs: list[tuple[str, str]]) -> None:
        if self.ir_rows is None:
            self.ir_rows = []
        for index, (gene, rhea) in enumerate(pairs):
            self.ir_rows.append((
                GENOME, f"ir:gene:{gene}->reaction:{rhea}:gene_reaction",
                f"gene:{gene}", f"reaction:{rhea}", "gene_reaction", "+",
                "reaction_metabolite.tsv", "curated_reference",
                "curated_reference",
                f"gene={gene};role=consume;rhea={rhea}"))

    def add_protein(self, protein: str, sequence: str) -> None:
        self.proteins.append((protein, sequence))

    def add_file(self, relative: str, text: str) -> None:
        """Fichero extra bajo la raíz del bench (data/... u out/...)."""
        self.extra_files.append((relative, text))

    # -- escritura y ejecución ----------------------------------------------
    def write(self) -> None:
        genome_dir = self.data / "regulation" / GENOME
        _write(self.data / mca.KEGG_REACTIONS,
               _tsv(KEGG_COLUMNS, self.kegg_rows))
        _write(self.data / mca.RHEA2EC, _tsv(RHEA2EC_COLUMNS,
                                             self.rhea2ec_rows))
        _write(self.data / mca.RHEA_PARTICIPANTS,
               _tsv(PARTICIPANT_COLUMNS, self.participant_rows))
        _write(self.data / mca.CHEBI_NAMES,
               "".join(f"{chebi}\t{name}\n" for chebi, name in self.chebi_rows))
        if self.boundaries is not None:
            _write(self.data / mca.BOUNDARIES,
                   json.dumps(self.boundaries, ensure_ascii=False))
        if self.transport_curated_rows is not None:
            _write(self.data / mca.TRANSPORT_CURATED,
                   _tsv(TRANSPORT_CURATED_COLUMNS,
                        self.transport_curated_rows))
        if self.rhea2uniprot_rows is not None:
            _write(self.data / mca.RHEA2UNIPROT,
                   _tsv(RHEA2UNIPROT_COLUMNS, self.rhea2uniprot_rows))
        _write(genome_dir / "genes.tsv",
               _tsv(GENES_COLUMNS, [tuple(row.values())
                                    for row in self.gene_rows]))
        _write(genome_dir / "proteins.faa",
               "".join(f">{protein}\n{sequence}\n"
                       for protein, sequence in self.proteins))
        if self.domain_rows is not None:
            _write(genome_dir / "domains.tsv",
                   _tsv(DOMAIN_COLUMNS, self.domain_rows))
        if self.diamond_rows is not None:
            _write(genome_dir / "diamond_swissprot.tsv",
                   _tsv(("query", "subject", "pident", "length", "mismatch",
                         "gapopen", "qstart", "qend", "sstart", "send",
                         "evalue", "bitscore", "stitle"), self.diamond_rows))
        if self.operon_rows is not None:
            _write(genome_dir / "operons.tsv",
                   _tsv(OPERON_COLUMNS, self.operon_rows))
        if self.operon_gene_rows is not None:
            _write(genome_dir / "operon_genes.tsv",
                   _tsv(OPERON_GENE_COLUMNS, self.operon_gene_rows))
        if self.operon_metabolite_rows is not None:
            _write(self.out / "operon_regulator_candidates" / GENOME
                   / "operon_metabolites.tsv",
                   _tsv(OPERON_METABOLITE_COLUMNS,
                        self.operon_metabolite_rows))
        if self.pocket_rows is not None:
            _write(self.out / "pocket_catalog" / GENOME / "pockets.tsv",
                   _tsv(POCKET_COLUMNS, self.pocket_rows))
        if self.ir_rows is not None:
            _write(self.out / "genome_ir" / GENOME / "ir_edges.tsv",
                   _tsv(IR_COLUMNS, self.ir_rows))
        _write(self.out / "metabolic_edges" / GENOME
               / "reaction_metabolite.tsv",
               _tsv(EDGE_COLUMNS, self.edge_rows))
        _write(self.out / "transport_inference" / GENOME
               / "transport_inference.tsv",
               _tsv(TRANSPORT_COLUMNS, self.transport_rows))
        for relative, text in self.extra_files:
            _write(self.root / relative, text)

    @property
    def outdir(self) -> Path:
        return self.out / MODULE_ID / GENOME

    def run(self, genome: str = GENOME, **overrides):
        module = get(MODULE_ID)
        assert module is not None
        self.write()
        config = module.config(overrides or None)
        ctx = RunContext(data_root=self.data, out_root=self.out,
                         config=config, log=lambda _message: None)
        return module.run(ctx, genome)


# ---------------------------------------------------------------------------
# Fixtures sintéticos reutilizables
# ---------------------------------------------------------------------------
def _bench_complete(tmp_path: Path) -> Bench:
    """Una ruta con un solo paso presente en la red anotada."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapA", "Ruta completa", "RHEA:1")
    bench.add_ec("RHEA:1", "1.1.1.1")
    bench.add_participant("RHEA:1", "products", "CHEBI:1")
    bench.add_chebi("CHEBI:1", "producto A")
    bench.add_edge("RHEA:1", "ancA", "P_ANC", "1.1.1.1")
    bench.add_protein("P_ANC", _sequence(300))
    return bench


def _bench_missing_enzyme(tmp_path: Path) -> Bench:
    """Paso ausente con todos los canales comprobados y sin evidencia."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapA", "Ruta con hueco", "RHEA:1", "RHEA:2")
    bench.add_ec("RHEA:1", "1.1.1.1")
    bench.add_ec("RHEA:2", "2.1.1.1")
    bench.add_participant("RHEA:1", "products", "CHEBI:1")
    bench.add_participant("RHEA:2", "products", "CHEBI:2")
    bench.add_chebi("CHEBI:1", "producto A")
    bench.add_chebi("CHEBI:2", "producto B")
    bench.add_edge("RHEA:1", "ancA", "P_ANC", "1.1.1.1")
    bench.add_gene("P_ANC", name="ancA", product="enzima A", ec="1.1.1.1")
    bench.add_protein("P_ANC", _sequence(300))
    return bench


def _bench_candidate(tmp_path: Path) -> Bench:
    """Candidata con dominios + sintenía (≥2 grupos independientes)."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapP", "Ruta P", "RHEA:40", "RHEA:41")
    bench.add_ec("RHEA:40", "1.1.1.1")
    bench.add_ec("RHEA:41", "2.1.1.1")
    bench.add_participant("RHEA:40", "products", "CHEBI:1")
    bench.add_participant("RHEA:41", "products", "CHEBI:2")
    bench.add_chebi("CHEBI:1", "sustrato A")
    bench.add_chebi("CHEBI:2", "producto B")
    bench.add_edge("RHEA:40", "ancA", "P_ANC", "1.1.1.1")
    bench.add_gene("P_ANC", name="ancA", locus="b0001", contig="c1",
                   start=1000, product="enzima A", ec="1.1.1.1")
    bench.add_gene("P_CAND", name="ycgX", locus="b0002", contig="c1",
                   start=1600, product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_CAND", _sequence(300))
    bench.add_domain("P_CAND", "PF00303", "1e-30")
    bench.add_file(
        "data/metabolism/targets/targets.tsv",
        "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec\n"
        "mapP::x\tmapP\tRuta P\tx\tcore\tP1\tRHEA:41\t2.1.1.1\n")
    bench.add_file(
        "data/metabolism/targets/refs.tsv",
        "target_id\tacc\trhea\tdomains\n"
        "mapP::x\tACC\tRHEA:41\tPF00303\n")
    return bench


def _bench_weak_candidate(tmp_path: Path) -> Bench:
    """Candidata solo con EC parcial: un único grupo de evidencia."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapQ", "Ruta Q", "RHEA:50", "RHEA:51")
    bench.add_ec("RHEA:50", "1.1.1.1")
    bench.add_ec("RHEA:51", "2.1.1.1")
    bench.add_participant("RHEA:50", "products", "CHEBI:1")
    bench.add_participant("RHEA:51", "products", "CHEBI:2")
    bench.add_chebi("CHEBI:1", "sustrato A")
    bench.add_chebi("CHEBI:2", "producto B")
    bench.add_edge("RHEA:50", "ancA", "P_ANC", "1.1.1.1")
    bench.add_gene("P_ANC", name="ancA", contig="c1", start=1000,
                   product="enzima A", ec="1.1.1.1")
    bench.add_gene("P_PART", name="ypeX", contig="c2", start=5000,
                   product="hypothetical protein", ec="2.1.1.9")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_PART", "A" * 20)
    return bench


def _bench_no_candidate(tmp_path: Path) -> Bench:
    """Candidata sembrada por un operón con reacción ligada, sin canal que dispare."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapR", "Ruta R", "RHEA:60", "RHEA:61")
    bench.add_ec("RHEA:60", "1.1.1.1")
    bench.add_ec("RHEA:61", "2.1.1.1")
    bench.add_participant("RHEA:60", "products", "CHEBI:1")
    bench.add_participant("RHEA:61", "products", "CHEBI:2")
    bench.add_chebi("CHEBI:1", "sustrato A")
    bench.add_chebi("CHEBI:2", "producto B")
    bench.add_edge("RHEA:60", "ancA", "P_ANC", "1.1.1.1")
    bench.add_gene("P_ANC", name="ancA", contig="c1", start=1000,
                   product="enzima A", ec="1.1.1.1")
    bench.add_gene("P_CAND2", name="ynoX", contig="c2", start=5000,
                   product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_CAND2", "A" * 20)
    bench.add_operon("OPERON_X", "ynoX", [("P_CAND2", "ynoX")])
    bench.add_operon_metabolite("OPERON_X", "ynoX", "ynoX", "RHEA:61",
                                "metabolito no relacionado")
    return bench


def _bench_environment(tmp_path: Path) -> Bench:
    """Tres rutas: suministro por el medio, transporte ausente y auxotrofía."""
    bench = Bench(tmp_path)
    # mapA: paso presente + paso ausente cuyo producto está en boundaries.
    bench.add_pathway("mapA", "Ruta A", "RHEA:10", "RHEA:11")
    bench.add_ec("RHEA:10", "1.1.1.1")
    bench.add_ec("RHEA:11", "2.2.2.2")
    bench.add_participant("RHEA:10", "products", "CHEBI:10")
    bench.add_participant("RHEA:11", "products", "CHEBI:11")
    bench.add_chebi("CHEBI:10", "sustrato A")
    bench.add_chebi("CHEBI:11", "L-arginina")
    bench.add_edge("RHEA:10", "ancA", "P_ANC", "1.1.1.1")
    # mapB: paso presente + reacción de transporte ausente (EC 7.*).
    bench.add_pathway("mapB", "Ruta B", "RHEA:20", "RHEA:21")
    bench.add_ec("RHEA:20", "1.1.1.1")
    bench.add_ec("RHEA:21", "7.1.2.3")
    bench.add_participant("RHEA:20", "products", "CHEBI:20")
    bench.add_participant("RHEA:21", "products", "CHEBI:21")
    bench.add_chebi("CHEBI:20", "sustrato B")
    bench.add_chebi("CHEBI:21", "metabolito interno")
    bench.add_edge("RHEA:20", "ancB", "P_ANC", "1.1.1.1")
    # mapC: ruta 0-presente con producto final suministrable → auxotrofía.
    bench.add_pathway("mapC", "Ruta C", "RHEA:30")
    bench.add_ec("RHEA:30", "3.3.3.3")
    bench.add_participant("RHEA:30", "products", "CHEBI:30")
    bench.add_chebi("CHEBI:30", "L-arginina")
    bench.boundaries = {"sources": ["L-arginina"], "targets": {}}
    return bench


# ---------------------------------------------------------------------------
# 1) Registro, contrato y autoprueba
# ---------------------------------------------------------------------------
def test_module_registered_and_contract():
    module = get(MODULE_ID)
    assert module is not None
    assert module.id == MODULE_ID
    assert module.order == 93
    assert module.category == "metabolismo"
    assert module.scope == "species"
    assert module.modes == ("species",)
    assert module.version == "0.1.0"
    assert module.experimental is True
    assert module.input_kind == "genome"
    assert module.deliverable == "pathway_completeness"
    assert module.docs == f"modules/{MODULE_ID}/README.md"
    assert (PROJECT_ROOT / module.docs).is_file()
    assert module.consumes == (
        "metabolic_edges", "transport_inference", "genes", "operons",
        "operon_genes", "rhea_panel", "pocket_catalog",
        "holo_ligand_evidence")
    assert module.produces == ("pathway_completeness",
                               "missing_enzyme_candidates")
    assert module.run_fn is not None
    assert module.status_fn is not None
    assert module.selftest_fn is not None
    assert module.estimate_fn is not None

    options = {option.key: option for option in module.options}
    assert set(options) == {
        "max_missing_steps", "max_candidates_per_step", "include_candidates",
        "include_rejected", "neighbor_genes", "use_homology_table",
        "claim_rule"}
    assert options["claim_rule"].kind == "select"
    assert options["claim_rule"].default == "strict"
    assert set(options["claim_rule"].choices) == {"strict", "two_groups"}
    assert options["max_missing_steps"].kind == "int"
    assert options["max_missing_steps"].default == 300
    assert (options["max_missing_steps"].min,
            options["max_missing_steps"].max) == (0, 100000)
    assert options["max_candidates_per_step"].default == 10
    assert (options["max_candidates_per_step"].min,
            options["max_candidates_per_step"].max) == (1, 100)
    assert options["include_candidates"].default is True
    assert options["include_rejected"].default is False
    assert options["neighbor_genes"].default == 5
    assert options["neighbor_genes"].advanced is True
    assert options["use_homology_table"].default is True
    assert options["use_homology_table"].advanced is True
    assert module.config({})["max_missing_steps"] == 300
    assert "~" in module.estimate({})


def test_selftest_is_fast_and_offline():
    module = get(MODULE_ID)
    started = time.time()
    message = module.selftest()
    elapsed = time.time() - started
    assert isinstance(message, str) and message
    assert elapsed < 5.0, f"selftest demasiado lento: {elapsed:.2f}s"
    assert "OK" in message or "válid" in message


def test_status_available_with_project_data():
    module = get(MODULE_ID)
    status = module.status(PROJECT_ROOT / "data")
    assert status.available is True


# ---------------------------------------------------------------------------
# 2) Columnas exactas y rutas de salida
# ---------------------------------------------------------------------------
def test_exact_columns_and_output_paths(tmp_path: Path):
    bench = _bench_candidate(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    expected_dir = bench.out / MODULE_ID / GENOME
    assert bench.outdir == expected_dir
    pathway = expected_dir / "pathway_completeness.tsv"
    candidates = expected_dir / "missing_enzyme_candidates.tsv"
    review = expected_dir / "review_priority.tsv"
    summary = expected_dir / "summary.json"
    assert pathway.is_file() and candidates.is_file() and review.is_file()
    assert summary.is_file()
    assert result.outputs["pathway_completeness"] == pathway
    assert result.outputs["missing_enzyme_candidates"] == candidates
    assert result.outputs["review_priority"] == review
    assert result.outputs["summary"] == summary
    assert _header(review) == list(mca.REVIEW_COLUMNS)
    assert _header(pathway) == list(mca.PATHWAY_COLUMNS)
    assert _header(candidates) == list(mca.CANDIDATE_COLUMNS)
    assert mca.PATHWAY_COLUMNS == (
        "genome", "pathway_id", "pathway_name", "step", "reaction_id", "ec",
        "gene", "protein_id", "status", "gap_type", "missing", "evidence")
    assert mca.CANDIDATE_COLUMNS == (
        "genome", "pathway_id", "step", "ec", "candidate_gene",
        "candidate_protein", "candidate_family", "sequence_length",
        "composition", "domains", "synteny", "operon_context", "pocket",
        "ligand", "structural_match", "evidence_channels", "score",
        "claim_level", "status", "missing")
    payload = json.loads(summary.read_text(encoding="utf-8"))
    assert payload["module"] == MODULE_ID
    assert payload["genome"] == GENOME
    assert payload["outputs"] == ["pathway_completeness.tsv",
                                  "missing_enzyme_candidates.tsv",
                                  "review_priority.tsv",
                                  "summary.json"]
    assert "limits" in payload and payload["limits"]


# ---------------------------------------------------------------------------
# 3) Ruta completa → enzyme_present / present
# ---------------------------------------------------------------------------
def test_complete_pathway_is_present(tmp_path: Path):
    bench = _bench_complete(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "pathway_completeness.tsv")
    assert len(rows) == 1
    row = rows[0]
    assert row["reaction_id"] == "RHEA:1"
    assert row["gap_type"] == "enzyme_present"
    assert row["status"] == "present"
    assert row["missing"] == ""
    assert row["gene"] == "ancA"
    assert row["protein_id"] == "P_ANC"
    assert "reaction=RHEA:1" in row["evidence"]
    assert result.metrics["n_steps"] == 1
    assert result.metrics["n_present"] == 1
    assert result.metrics["n_missing"] == 0
    # Sin pasos ausentes no hay candidatas: solo cabecera.
    assert _header(bench.outdir / "missing_enzyme_candidates.tsv") == \
        list(mca.CANDIDATE_COLUMNS)
    assert result.metrics["n_candidates"] == 0


# ---------------------------------------------------------------------------
# 4) Enzima ausente sin evidencia → missing_enzyme
# ---------------------------------------------------------------------------
def test_missing_enzyme_without_evidence(tmp_path: Path):
    bench = _bench_missing_enzyme(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "pathway_completeness.tsv")
    by_rhea = {row["reaction_id"]: row for row in rows}
    absent = by_rhea["RHEA:2"]
    assert absent["gap_type"] == "missing_enzyme"
    assert absent["status"] == "incomplete"
    assert absent["missing"]
    assert "no_ec_annotation" in absent["missing"]
    assert absent["gene"] == "" and absent["protein_id"] == ""
    # La ruta NO se declara completa: la métrica global lo refleja.
    assert by_rhea["RHEA:1"]["gap_type"] == "enzyme_present"
    assert result.metrics["n_steps"] == 2
    assert result.metrics["n_present"] == 1
    assert result.metrics["n_missing"] == 1
    assert result.metrics["by_gap_type"]["missing_enzyme"] == 1


# ---------------------------------------------------------------------------
# 5) EC anotada pero Rhea sin mapear → missing_annotation
# ---------------------------------------------------------------------------
def test_missing_annotation_is_not_missing_enzyme(tmp_path: Path):
    bench = Bench(tmp_path)
    bench.add_pathway("mapE", "Ruta E", "RHEA:5")
    bench.add_ec("RHEA:5", "5.1.3.3")
    bench.add_participant("RHEA:5", "products", "CHEBI:5")
    bench.add_chebi("CHEBI:5", "producto E")
    bench.add_gene("P_ANN", name="galM", product="aldosa 1-epimerasa",
                   ec="5.1.3.3")
    result = bench.run()
    assert result.ok, result.error
    row = _rows(bench.outdir / "pathway_completeness.tsv")[0]
    assert row["gap_type"] == "missing_annotation"
    assert row["status"] == "incomplete"
    assert "reaction_mapping_missing" in row["missing"]
    assert "ec_annotated_en_genoma" in row["missing"]
    assert "galM" in row["evidence"]


# ---------------------------------------------------------------------------
# 6) Transporte, medio y auxotrofía candidata
# ---------------------------------------------------------------------------
def test_supply_and_transport_gap_types(tmp_path: Path):
    bench = _bench_environment(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "pathway_completeness.tsv")
    by_rhea = {row["reaction_id"]: row for row in rows}
    assert by_rhea["RHEA:10"]["gap_type"] == "enzyme_present"

    environment = by_rhea["RHEA:11"]
    assert environment["gap_type"] == "environment_supplied"
    assert environment["status"] == "supplied"
    assert environment["missing"] == ""
    assert "environment=boundary_source" in environment["evidence"]

    transport = by_rhea["RHEA:21"]
    assert transport["gap_type"] == "missing_transport"
    assert transport["status"] == "supplied"
    assert "EC:7.1.2.3" in transport["evidence"]

    auxotrophy = by_rhea["RHEA:30"]
    assert auxotrophy["gap_type"] == "auxotrophy_candidate"
    assert auxotrophy["status"] == "supplied"
    assert "route_present=0" in auxotrophy["evidence"]
    assert "L-arginina" in auxotrophy["evidence"]
    assert result.metrics["by_gap_type"]["auxotrophy_candidate"] == 1


def test_transport_evidence_in_participants(tmp_path: Path):
    """Participante con evidencia de transporte en transport_inference."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapT", "Ruta T", "RHEA:70", "RHEA:71")
    bench.add_ec("RHEA:70", "1.1.1.1")
    bench.add_ec("RHEA:71", "2.3.1.1")
    bench.add_participant("RHEA:70", "products", "CHEBI:70")
    bench.add_participant("RHEA:71", "substrates", "CHEBI:71")
    bench.add_participant("RHEA:71", "products", "CHEBI:72")
    bench.add_chebi("CHEBI:70", "sustrato T")
    bench.add_chebi("CHEBI:71", "metabolito transportado")
    bench.add_chebi("CHEBI:72", "metabolito interno T")
    bench.add_edge("RHEA:70", "ancT", "P_ANC", "1.1.1.1")
    bench.add_import("metabolito transportado", direction="import_candidate")
    result = bench.run()
    assert result.ok, result.error
    by_rhea = {row["reaction_id"]: row
               for row in _rows(bench.outdir / "pathway_completeness.tsv")}
    assert by_rhea["RHEA:71"]["gap_type"] == "missing_transport"
    assert "transport=metabolito transportado" in by_rhea["RHEA:71"]["evidence"]


# ---------------------------------------------------------------------------
# 7) Candidata multicanal → candidate (≥2 grupos independientes)
# ---------------------------------------------------------------------------
def test_multichannel_candidate(tmp_path: Path):
    bench = _bench_candidate(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    assert rows, "se esperaba al menos una candidata"
    row = next(row for row in rows if row["candidate_protein"] == "P_CAND")
    assert row["candidate_gene"] == "ycgX"
    assert row["claim_level"] == "candidate"
    assert row["status"] == "candidate"
    assert row["score"] == "3.00"
    channels = row["evidence_channels"]
    assert "domains=" in channels and "PF00303" in channels
    assert "synteny=" in channels or "operon_context=" in channels
    groups = {mca.CHANNEL_GROUPS[channel]
              for channel in mca.CHANNEL_ORDER
              if f"{channel}=" in channels}
    assert len(groups) >= 2
    assert "funcion_no_demostrada" in row["missing"]
    assert "sin_validacion_experimental" in row["missing"]
    text = (bench.outdir / "missing_enzyme_candidates.tsv").read_text(
        encoding="utf-8").lower()
    assert "confirmed" not in text
    assert "demostrada" not in text.replace("funcion_no_demostrada", "")
    # La primera pasada no cambia de veredicto por tener candidatas.
    pathway = _rows(bench.outdir / "pathway_completeness.tsv")
    assert {row["gap_type"] for row in pathway} == {
        "enzyme_present", "missing_enzyme"}


def test_candidate_with_operon_context(tmp_path: Path):
    """Dominios + operón compartido con un ancla → candidate."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapO", "Ruta O", "RHEA:80", "RHEA:81")
    bench.add_ec("RHEA:80", "1.1.1.1")
    bench.add_ec("RHEA:81", "2.1.1.1")
    bench.add_participant("RHEA:80", "products", "CHEBI:80")
    bench.add_participant("RHEA:81", "products", "CHEBI:81")
    bench.add_chebi("CHEBI:80", "sustrato O")
    bench.add_chebi("CHEBI:81", "producto O")
    bench.add_edge("RHEA:80", "ancO", "P_ANC")
    bench.add_gene("P_ANC", name="ancO", contig="c1", start=1000,
                   product="enzima O", ec="1.1.1.1")
    bench.add_gene("P_OPER", name="yopX", contig="c9", start=9000,
                   product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_OPER", _sequence(300))
    bench.add_domain("P_OPER", "PF00001", "1e-20")
    bench.add_operon("OP_O", "ancO-yopX", [("P_ANC", "ancO"),
                                           ("P_OPER", "yopX")])
    bench.add_file(
        "data/metabolism/targets/targets.tsv",
        "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec\n"
        "mapO::x\tmapO\tRuta O\tx\tcore\tP1\tRHEA:81\t2.1.1.1\n")
    bench.add_file(
        "data/metabolism/targets/refs.tsv",
        "target_id\tacc\trhea\tdomains\n"
        "mapO::x\tACC\tRHEA:81\tPF00001\n")
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    row = next(row for row in rows if row["candidate_protein"] == "P_OPER")
    assert row["claim_level"] == "candidate"
    assert "operon_context=" in row["evidence_channels"]
    assert "domains=" in row["evidence_channels"]
    assert row["operon_context"]


# ---------------------------------------------------------------------------
# 8) Un solo canal → weak_candidate
# ---------------------------------------------------------------------------
def test_single_channel_is_weak_candidate(tmp_path: Path):
    bench = _bench_weak_candidate(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    assert len(rows) == 1
    row = rows[0]
    assert row["candidate_protein"] == "P_PART"
    assert row["claim_level"] == "weak_candidate"
    assert row["status"] == "weak_candidate"
    assert row["evidence_channels"].startswith("partial_ec=2.1.1.9")
    # La semilla y el pool se declaran como metadatos, no como canales extra.
    assert "seed=ec_parcial" in row["evidence_channels"]
    assert ("pool=parcialmente_descrita(EC=anotada)"
            in row["evidence_channels"])
    assert row["score"] == "2.00"
    groups = {mca.CHANNEL_GROUPS[channel]
              for channel in mca.CHANNEL_ORDER
              if f"{channel}=" in row["evidence_channels"]}
    assert len(groups) == 1


# ---------------------------------------------------------------------------
# 9) Sin canales → no_candidate solo con include_rejected
# ---------------------------------------------------------------------------
def test_no_candidate_only_with_include_rejected(tmp_path: Path):
    bench = _bench_no_candidate(tmp_path)
    rejected_run = bench.run(include_rejected=False)
    assert rejected_run.ok, rejected_run.error
    assert rejected_run.metrics["n_candidates_evaluated"] >= 1
    assert rejected_run.metrics["n_candidates"] == 0
    readable = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    assert readable == []

    accepted_run = bench.run(include_rejected=True)
    assert accepted_run.ok, accepted_run.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    assert rows, "include_rejected=True debe escribir la fila descartada"
    row = rows[0]
    assert row["candidate_protein"] == "P_CAND2"
    assert row["claim_level"] == "no_candidate"
    assert row["status"] == "no_candidate"
    assert "funcion_no_demostrada" in row["missing"]


# ---------------------------------------------------------------------------
# 9b) claim_rule strict vs two_groups y review_priority.tsv
# ---------------------------------------------------------------------------
def _bench_seed_only_candidate(tmp_path: Path) -> Bench:
    """Semilla EC parcial + secuencia: 2 grupos, pero ningún canal fuerte ajeno
    a la semilla; la semilla no debe contar como confirmación."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapS", "Ruta S", "RHEA:60", "RHEA:61")
    bench.add_ec("RHEA:60", "1.1.1.1")
    bench.add_ec("RHEA:61", "2.1.1.1")
    bench.add_participant("RHEA:60", "products", "CHEBI:60")
    bench.add_participant("RHEA:61", "products", "CHEBI:61")
    bench.add_chebi("CHEBI:60", "producto S1")
    bench.add_chebi("CHEBI:61", "producto S2")
    bench.add_edge("RHEA:60", "ancS", "P_ANC")
    bench.add_gene("P_ANC", name="ancS", contig="c1", start=1000,
                   product="enzima S", ec="1.1.1.1")
    # EC de la misma clase (2.1) pero de otra subclase (2.1.2.x): nivel clase2.
    bench.add_gene("P_SEED", name="yseX", contig="c8", start=8000,
                   product="hypothetical protein", ec="2.1.2.9")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_SEED", _sequence(300))
    return bench


def test_strict_claim_rule_does_not_confirm_with_seed_only(tmp_path: Path):
    bench = _bench_seed_only_candidate(tmp_path)
    strict = bench.run()
    assert strict.ok, strict.error
    row = next(row for row in _rows(
        bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_SEED")
    assert row["claim_level"] == "weak_candidate"
    assert "seed=ec_parcial" in row["evidence_channels"]
    assert "nivel=clase2" in row["evidence_channels"]
    groups = {mca.CHANNEL_GROUPS[channel]
              for channel in mca.CHANNEL_ORDER
              if f"{channel}=" in row["evidence_channels"]}
    # Hay dos grupos (reaction + sequence), pero solo la semilla es fuerte.
    assert len(groups) >= 2
    assert row["claim_level"] != "candidate"

    legacy = bench.run(claim_rule="two_groups")
    assert legacy.ok, legacy.error
    row_legacy = next(row for row in _rows(
        bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_SEED")
    assert row_legacy["claim_level"] == "candidate"


def test_partial_ec_reaction_level_is_strong_channel(tmp_path: Path):
    bench = Bench(tmp_path)
    bench.add_pathway("mapR", "Ruta R", "RHEA:61")
    bench.add_ec("RHEA:61", "2.1.1.1")
    bench.add_participant("RHEA:61", "products", "CHEBI:61")
    bench.add_chebi("CHEBI:61", "producto R")
    bench.add_gene("P_HOM", name="yhoX", contig="c2", start=3000,
                   product="hypothetical protein", ec="2.1.1.9")
    bench.add_protein("P_HOM", _sequence(300))
    # La EC del candidato mapea a una Rhea con el MISMO producto: nivel reacción.
    bench.add_ec("RHEA:70", "2.1.1.9")
    bench.add_participant("RHEA:70", "products", "CHEBI:61")
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    row = next(row for row in rows if row["candidate_protein"] == "P_HOM")
    assert "nivel=reaccion" in row["evidence_channels"]
    assert "comparte=producto" in row["evidence_channels"]
    review = next(row for row in _rows(bench.outdir / "review_priority.tsv")
                  if row["candidate_protein"] == "P_HOM")
    assert "partial_ec" in review["strong_channels"]


def test_review_priority_columns_kinds_and_metrics(tmp_path: Path):
    bench = _bench_candidate(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    review_rows = _rows(bench.outdir / "review_priority.tsv")
    assert review_rows
    assert _header(bench.outdir / "review_priority.tsv") == \
        list(mca.REVIEW_COLUMNS)
    row = next(row for row in review_rows
               if row["candidate_protein"] == "P_CAND")
    assert row["candidate_kind"] == "no_descrita"
    assert row["claim_level"] == "candidate"
    assert "domains" in row["strong_channels"]
    assert float(row["priority"]) > 0
    assert row["recommendation"]
    assert row["seed"]

    partial_bench = _bench_seed_only_candidate(tmp_path / "partial")
    partial_result = partial_bench.run()
    assert partial_result.ok, partial_result.error
    partial_review = _rows(partial_bench.outdir / "review_priority.tsv")
    partial_row = next(row for row in partial_review
                       if row["candidate_protein"] == "P_SEED")
    assert partial_row["candidate_kind"] == "parcialmente_descrita"
    assert partial_result.metrics["by_candidate_kind"][
        "parcialmente_descrita"] >= 1
    assert partial_result.metrics["n_review_rows"] == \
        partial_result.metrics["n_candidates"]
    assert sum(partial_result.metrics["by_candidate_kind"].values()) == \
        partial_result.metrics["n_candidates"]


def test_invalid_claim_rule_is_rejected():
    module = get(MODULE_ID)
    with pytest.raises(ValueError):
        module.config({"claim_rule": "loose"})


# ---------------------------------------------------------------------------
# 9c) Canales de prioridad 2: dominios esperados, homología graduada y bolsillo
# ---------------------------------------------------------------------------
def _bench_domains_expected(tmp_path: Path) -> Bench:
    bench = Bench(tmp_path)
    bench.add_pathway("mapD", "Ruta D", "RHEA:90", "RHEA:91")
    bench.add_ec("RHEA:90", "1.1.1.1")
    bench.add_ec("RHEA:91", "2.1.1.1")
    bench.add_participant("RHEA:90", "products", "CHEBI:90")
    bench.add_participant("RHEA:91", "products", "CHEBI:91")
    bench.add_chebi("CHEBI:90", "producto D1")
    bench.add_chebi("CHEBI:91", "producto D2")
    bench.add_edge("RHEA:90", "ancD", "P_ANC")
    bench.add_gene("P_ANC", name="ancD", contig="c1", start=1000,
                   product="enzima D", ec="1.1.1.1")
    bench.add_gene("P_EXP", name="yexX", contig="c1", start=1600,
                   product="hypothetical protein")
    bench.add_gene("P_NO", name="ynoX", contig="c1", start=2200,
                   product="hypothetical protein")
    for protein in ("P_ANC", "P_EXP", "P_NO"):
        bench.add_protein(protein, _sequence(300))
    # La evidencia de dominios vive SOLO en out/channel_evidence (prioridad 2).
    bench.add_file(
        "out/channel_evidence/g1/domains.tsv",
        "protein_id\tgene_id\tdomain\tevalue\tprofile\tsource\n"
        "P_EXP\tP_EXP\tDFP\t1e-30\tpanel\ttargets/panel.hmm\n"
        "P_NO\tP_NO\tZZZ\t1e-5\tpanel\ttargets/panel.hmm\n")
    # Dominio esperado del paso ausente: DFP.
    bench.add_file(
        "data/metabolism/targets/targets.tsv",
        "target_id\tmap_id\tpathway\ttarget\ttier\tpriority\trhea\tec\n"
        "mapD::x\tmapD\tRuta D\tx\tcore\tP1\tRHEA:91\t2.1.1.1\n")
    bench.add_file(
        "data/metabolism/targets/refs.tsv",
        "target_id\tacc\trhea\tdomains\n"
        "mapD::x\tACC\tRHEA:91\tDFP\n")
    return bench


def test_expected_domain_channel_from_channel_evidence(tmp_path: Path):
    bench = _bench_domains_expected(tmp_path)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    exp = next(row for row in rows if row["candidate_protein"] == "P_EXP")
    assert "domains=" in exp["evidence_channels"]
    assert "esperado=DFP" in exp["evidence_channels"]
    assert "comparte=DFP" in exp["evidence_channels"]
    assert exp["claim_level"] == "candidate"
    no = next(row for row in rows if row["candidate_protein"] == "P_NO")
    assert "domains=" not in no["evidence_channels"]
    assert no["claim_level"] == "weak_candidate"
    review = {row["candidate_protein"]: row
              for row in _rows(bench.outdir / "review_priority.tsv")}
    assert "domains" in review["P_EXP"]["strong_channels"]
    assert "domains" not in review["P_NO"]["strong_channels"]


def test_expected_domain_global_productor_file(tmp_path: Path):
    """El mapa global del productor (expected_domains.tsv) también da match."""
    bench = _bench_domains_expected(tmp_path)
    # Quitar el mapa curado y dejar solo el global del productor.
    bench.extra_files = [item for item in bench.extra_files
                         if "targets/" not in item[0]]
    bench.add_file(
        "out/channel_evidence/expected_domains.tsv",
        "rhea\tdomain\tn_refs\tn_support\tsupport\tsource\n"
        "RHEA:91\tDFP\t10\t8\t0.80\tswissprot_refs\n")
    result = bench.run()
    assert result.ok, result.error
    row = next(row for row in _rows(
        bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_EXP")
    assert "domains=esperado=DFP" in row["evidence_channels"]
    assert row["claim_level"] == "candidate"


def _bench_homology(tmp_path: Path, *, pident: str = "80",
                    qcov_end: str = "300") -> Bench:
    bench = Bench(tmp_path)
    bench.add_pathway("mapH", "Ruta H", "RHEA:94", "RHEA:95")
    bench.add_ec("RHEA:94", "1.1.1.1")
    bench.add_ec("RHEA:95", "2.1.1.1")
    bench.add_participant("RHEA:94", "products", "CHEBI:94")
    bench.add_participant("RHEA:95", "products", "CHEBI:95")
    bench.add_chebi("CHEBI:94", "producto H1")
    bench.add_chebi("CHEBI:95", "producto H2")
    bench.add_edge("RHEA:94", "ancH", "P_ANC")
    bench.add_gene("P_ANC", name="ancH", contig="c1", start=1000,
                   product="enzima H", ec="1.1.1.1")
    bench.add_gene("P_HOM", name="yhoX", contig="c1", start=1600,
                   product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_HOM", _sequence(300))
    bench.add_rhea2uniprot("RHEA:95", "ACC1")
    bench.add_file(
        "out/channel_evidence/g1/diamond_swissprot.tsv",
        "query\tsubject\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\t"
        "sstart\tsend\tevalue\tbitscore\tstitle\n"
        f"P_HOM\tsp|ACC1|ENZ\t{pident}\t300\t0\t0\t1\t{qcov_end}\t1\t300"
        "\t1e-80\t500\thomólogo sintético\n")
    return bench


def test_homology_reaction_level_strong_and_thresholds(tmp_path: Path):
    strong_bench = _bench_homology(tmp_path / "fuerte")
    strong_result = strong_bench.run()
    assert strong_result.ok, strong_result.error
    row = next(row for row in _rows(
        strong_bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_HOM")
    assert "homology=" in row["evidence_channels"]
    assert "nivel=reaccion" in row["evidence_channels"]
    assert "pident=80.0" in row["evidence_channels"]
    assert "qcov=1.00" in row["evidence_channels"]
    assert row["claim_level"] == "candidate"
    review = next(row for row in _rows(
        strong_bench.outdir / "review_priority.tsv")
        if row["candidate_protein"] == "P_HOM")
    assert "homology" in review["strong_channels"]

    weak_bench = _bench_homology(tmp_path / "debil", pident="20",
                                 qcov_end="60")
    weak_result = weak_bench.run()
    assert weak_result.ok, weak_result.error
    row_weak = next(row for row in _rows(
        weak_bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_HOM")
    assert "homology=" in row_weak["evidence_channels"]
    assert "nivel=reaccion" in row_weak["evidence_channels"]
    assert row_weak["claim_level"] == "weak_candidate"
    review_weak = next(row for row in _rows(
        weak_bench.outdir / "review_priority.tsv")
        if row["candidate_protein"] == "P_HOM")
    assert "homology" not in review_weak["strong_channels"]


def test_pocket_channel_is_not_strong_alone(tmp_path: Path):
    bench = Bench(tmp_path)
    bench.add_pathway("mapP2", "Ruta P2", "RHEA:96", "RHEA:97")
    bench.add_ec("RHEA:96", "1.1.1.1")
    bench.add_ec("RHEA:97", "2.1.1.1")
    bench.add_participant("RHEA:96", "products", "CHEBI:96")
    bench.add_participant("RHEA:97", "products", "CHEBI:97")
    bench.add_chebi("CHEBI:96", "producto P1")
    bench.add_chebi("CHEBI:97", "producto P2")
    bench.add_edge("RHEA:96", "ancP2", "P_ANC")
    bench.add_gene("P_ANC", name="ancP2", contig="c1", start=1000,
                   product="enzima P2", ec="1.1.1.1")
    bench.add_gene("P_POC", name="ypoX", contig="c1", start=1600,
                   product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_POC", _sequence(300))
    bench.add_file(
        "out/channel_evidence/g1/pockets.tsv",
        "accession\ttier\tgenome\tprotein_id\tpocket_rank\tscore\t"
        "probability\tresidues\tligand\tfoldseek_top\t"
        "uniprot_feature_types\tevidence\tconfidence\tstatus\n"
        "ACC\tpriority\tg1\tP_POC\t1\t25.6\t0.91\tA_1\t"
        "not_available\tnot_available\tnot_available\tp2rank\tlow\t"
        "pocket_only\n")
    result = bench.run()
    assert result.ok, result.error
    row = next(row for row in _rows(
        bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_POC")
    assert "pocket=" in row["evidence_channels"]
    assert row["claim_level"] == "weak_candidate"
    review = next(row for row in _rows(bench.outdir / "review_priority.tsv")
                  if row["candidate_protein"] == "P_POC")
    assert "pocket" not in review["strong_channels"]


def test_generic_domain_fallback_is_weak(tmp_path: Path):
    """Sin targets/refs, un dominio genérico no basta para `candidate` (strict)."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapG", "Ruta G", "RHEA:98", "RHEA:99")
    bench.add_ec("RHEA:98", "1.1.1.1")
    bench.add_ec("RHEA:99", "2.1.1.1")
    bench.add_participant("RHEA:98", "products", "CHEBI:98")
    bench.add_participant("RHEA:99", "products", "CHEBI:99")
    bench.add_chebi("CHEBI:98", "producto G1")
    bench.add_chebi("CHEBI:99", "producto G2")
    bench.add_edge("RHEA:98", "ancG", "P_ANC")
    bench.add_gene("P_ANC", name="ancG", contig="c1", start=1000,
                   product="enzima G", ec="1.1.1.1")
    bench.add_gene("P_GEN", name="ygeX", contig="c1", start=1600,
                   product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_GEN", _sequence(300))
    bench.add_domain("P_GEN", "PF99999", "1e-10")
    result = bench.run()
    assert result.ok, result.error
    row = next(row for row in _rows(
        bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_GEN")
    assert "domains=" in row["evidence_channels"]
    assert "sin_esperado=" in row["evidence_channels"]
    assert row["claim_level"] == "weak_candidate"
    review = next(row for row in _rows(bench.outdir / "review_priority.tsv")
                  if row["candidate_protein"] == "P_GEN")
    assert "domains" not in review["strong_channels"]


# ---------------------------------------------------------------------------
# 9d) Pool con evidencia GO en genomas sin product (tipo B. subtilis)
# ---------------------------------------------------------------------------
def _bench_pool_go(tmp_path: Path, *, with_go: bool = True) -> Bench:
    bench = Bench(tmp_path)
    bench.add_pathway("mapGO", "Ruta GO", "RHEA:110", "RHEA:111")
    bench.add_ec("RHEA:110", "1.1.1.1")
    bench.add_ec("RHEA:111", "2.1.1.1")
    bench.add_participant("RHEA:110", "products", "CHEBI:110")
    bench.add_participant("RHEA:111", "products", "CHEBI:111")
    bench.add_chebi("CHEBI:110", "producto GO1")
    bench.add_chebi("CHEBI:111", "producto GO2")
    bench.add_edge("RHEA:110", "ancGO", "P_ANC", "1.1.1.1")
    # Todos los CDS sin product (como B. subtilis).
    bench.add_gene("P_ANC", name="ancGO", contig="c1", start=1000)
    bench.add_gene("P_KNOWN", name="gyrB", contig="c1", start=1600)
    bench.add_gene("P_UNK", name="abcZ", contig="c1", start=2200)
    for protein in ("P_ANC", "P_KNOWN", "P_UNK"):
        bench.add_protein(protein, _sequence(300))
    if with_go:
        bench.add_file(
            "data/labels/gene_evidence/g1.tsv",
            "genome\tgene_id\tprotein_id\tsource\tevidence\taspect\t"
            "term_id\tterm_name\tconfidence\n"
            "g1\tP_KNOWN\tP_KNOWN\tGOA\tIEA\tF\tGO:0003918\t"
            "DNA topoisomerase type II activity\thigh\n")
    return bench


def test_pool_go_incluye_no_descritas_sin_nombre_y(tmp_path: Path):
    bench = _bench_pool_go(tmp_path, with_go=True)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    proteins = {row["candidate_protein"] for row in rows}
    assert "P_UNK" in proteins, "gen sin GO debe entrar al pool aunque no sea y-ORF"
    assert "P_KNOWN" not in proteins, "gen con GO funcional está descrito"
    review = {row["candidate_protein"]: row
              for row in _rows(bench.outdir / "review_priority.tsv")}
    assert review["P_UNK"]["candidate_kind"] == "no_descrita"


def test_pool_sin_go_conserva_regla_y_orf(tmp_path: Path):
    bench = _bench_pool_go(tmp_path, with_go=False)
    result = bench.run()
    assert result.ok, result.error
    rows = _rows(bench.outdir / "missing_enzyme_candidates.tsv")
    assert "P_UNK" not in {row["candidate_protein"] for row in rows}
    assert any("gene_evidence" in warning for warning in result.warnings)


def test_config_unknown_and_bad_bool_are_rejected(tmp_path: Path):
    bench = _bench_complete(tmp_path)
    bench.write()
    module = get(MODULE_ID)
    unknown = module.run(
        RunContext(bench.data, bench.out,
                   {**module.config({}), "no_existe": 1},
                   log=lambda _message: None), GENOME)
    assert unknown.ok is False
    assert "opciones desconocidas" in (unknown.error or "")
    bad_bool = module.run(
        RunContext(bench.data, bench.out,
                   {**module.config({}), "include_candidates": "quizá"},
                   log=lambda _message: None), GENOME)
    assert bad_bool.ok is False
    assert "booleano" in (bad_bool.error or "")


def test_sequence_channels_do_not_make_a_candidate(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch):
    """longitud + composición son el mismo grupo: un solo grupo -> weak."""
    bench = Bench(tmp_path)
    bench.add_pathway("mapSeq", "Ruta Seq", "RHEA:120", "RHEA:121")
    bench.add_ec("RHEA:120", "1.1.1.1")
    bench.add_ec("RHEA:121", "2.1.1.1")
    bench.add_participant("RHEA:120", "products", "CHEBI:120")
    bench.add_participant("RHEA:121", "products", "CHEBI:121")
    bench.add_chebi("CHEBI:120", "producto S1")
    bench.add_chebi("CHEBI:121", "producto S2")
    bench.add_edge("RHEA:120", "ancSeq", "P_ANC")
    bench.add_gene("P_ANC", name="ancSeq", contig="c1", start=1000,
                   product="enzima Seq", ec="1.1.1.1")
    # Candidata vecina (se siembra) pero sin canal de sintenía evaluable:
    # forzamos que _best_synteny no devuelva nada para aislar el grupo
    # sequence (longitud + composición cuentan una sola vez).
    bench.add_gene("P_SEQ", name="yseqX", contig="c1", start=1600,
                   product="hypothetical protein")
    bench.add_protein("P_ANC", _sequence(300))
    bench.add_protein("P_SEQ", _sequence(300))
    monkeypatch.setattr(mca, "_best_synteny", lambda *args, **kwargs: None)
    result = bench.run()
    assert result.ok, result.error
    row = next(row for row in _rows(
        bench.outdir / "missing_enzyme_candidates.tsv")
        if row["candidate_protein"] == "P_SEQ")
    groups = {mca.CHANNEL_GROUPS[channel]
              for channel in mca.CHANNEL_ORDER
              if f"{channel}=" in row["evidence_channels"]}
    assert groups == {"sequence"}
    assert row["claim_level"] == "weak_candidate"


# ---------------------------------------------------------------------------
# 10) Cruce GenomeIR opcional
# ---------------------------------------------------------------------------
def test_genome_ir_adds_evidence_and_is_optional(tmp_path: Path):
    bench = _bench_complete(tmp_path)
    bench.add_ir([("ancA", "RHEA:1")])
    result = bench.run()
    assert result.ok, result.error
    row = _rows(bench.outdir / "pathway_completeness.tsv")[0]
    assert "ir=gene_reaction" in row["evidence"]

    clean = Bench(tmp_path / "sin_ir")
    clean.add_pathway("mapA", "Ruta completa", "RHEA:1")
    clean.add_ec("RHEA:1", "1.1.1.1")
    clean.add_participant("RHEA:1", "products", "CHEBI:1")
    clean.add_chebi("CHEBI:1", "producto A")
    clean.add_edge("RHEA:1", "ancA", "P_ANC", "1.1.1.1")
    clean.add_protein("P_ANC", _sequence(300))
    clean_result = clean.run()
    assert clean_result.ok, clean_result.error
    clean_row = _rows(clean.outdir / "pathway_completeness.tsv")[0]
    assert "ir=" not in clean_row["evidence"]
    assert any("genome_ir" in warning or "GenomeIR" in warning
               for warning in clean_result.warnings)


# ---------------------------------------------------------------------------
# 11) Genoma inválido y entradas obligatorias
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("genome", ["../fuera", "a/b", "", "   ",
                                    "a" * 129, "/etc/passwd"])
def test_invalid_genome_is_rejected(tmp_path: Path, genome: str):
    bench = _bench_complete(tmp_path)
    bench.write()
    module = get(MODULE_ID)
    ctx = RunContext(bench.data, bench.out, module.config({}),
                     log=lambda _message: None)
    result = module.run(ctx, genome)
    assert result.ok is False
    assert result.error
    assert "válido" in result.error or "inválido" in result.error


def test_missing_required_inputs(tmp_path: Path):
    bench = _bench_complete(tmp_path)
    bench.write()
    module = get(MODULE_ID)
    kegg = bench.data / mca.KEGG_REACTIONS
    kegg.unlink()
    first = module.run(RunContext(bench.data, bench.out, module.config({}),
                                  log=lambda _message: None), GENOME)
    assert first.ok is False
    assert "pathway_reactions" in (first.error or "")
    bench.write()
    edges = (bench.out / "metabolic_edges" / GENOME
             / "reaction_metabolite.tsv")
    edges.unlink()
    second = module.run(RunContext(bench.data, bench.out, module.config({}),
                                   log=lambda _message: None), GENOME)
    assert second.ok is False
    assert "reaction_metabolite" in (second.error or "")


# ---------------------------------------------------------------------------
# 12) Determinismo y opciones de la 2ª pasada
# ---------------------------------------------------------------------------
def test_deterministic_outputs(tmp_path: Path):
    bench = _bench_candidate(tmp_path)
    first = bench.run()
    assert first.ok, first.error
    before = {key: path.read_bytes() for key, path in first.outputs.items()}
    second = bench.run()
    assert second.ok, second.error
    after = {key: path.read_bytes() for key, path in second.outputs.items()}
    assert before == after
    assert before["pathway_completeness"]
    assert before["missing_enzyme_candidates"]


def test_include_candidates_false_writes_only_header(tmp_path: Path):
    bench = _bench_candidate(tmp_path)
    result = bench.run(include_candidates=False)
    assert result.ok, result.error
    assert result.metrics["n_candidates"] == 0
    assert _rows(bench.outdir / "missing_enzyme_candidates.tsv") == []
    assert _header(bench.outdir / "missing_enzyme_candidates.tsv") == \
        list(mca.CANDIDATE_COLUMNS)
    assert any("include_candidates=False" in warning
               for warning in result.warnings)
    # La primera pasada no cambia.
    assert result.metrics["n_steps"] == 2


def test_max_missing_steps_truncation_warning(tmp_path: Path):
    bench = Bench(tmp_path)
    for index, pathway_id in enumerate(("mapA", "mapB"), start=1):
        base = index * 10
        bench.add_pathway(pathway_id, f"Ruta {pathway_id}",
                          f"RHEA:{base}", f"RHEA:{base + 1}")
        bench.add_ec(f"RHEA:{base}", "1.1.1.1")
        bench.add_ec(f"RHEA:{base + 1}", "2.1.1.1")
        bench.add_participant(f"RHEA:{base}", "products", f"CHEBI:{base}")
        bench.add_participant(f"RHEA:{base + 1}", "products",
                              f"CHEBI:{base + 1}")
        bench.add_chebi(f"CHEBI:{base}", f"sustrato {index}")
        bench.add_chebi(f"CHEBI:{base + 1}", f"producto {index}")
        bench.add_edge(f"RHEA:{base}", f"anc{index}", f"P_ANC{index}")
        bench.add_gene(f"P_ANC{index}", name=f"anc{index}",
                       product=f"enzima {index}", ec="1.1.1.1")
        bench.add_protein(f"P_ANC{index}", _sequence(300))
    result = bench.run(max_missing_steps=1)
    assert result.ok, result.error
    assert result.metrics["n_missing_enzyme_steps"] == 2
    assert result.metrics["n_selected_steps"] == 1
    assert result.metrics["n_skipped_steps"] == 1
    assert result.metrics["truncated"] is True
    assert any("truncada" in warning for warning in result.warnings)


# ---------------------------------------------------------------------------
# 13) Smoke real opcional (K-12 y B. subtilis) con out_root temporal
# ---------------------------------------------------------------------------
REAL_GENOMES = ("ecoli_k12", "subtilis")


def _real_inputs_available() -> bool:
    if not (PROJECT_ROOT / "data" / "kegg" / "pathway_reactions.tsv").is_file():
        return False
    for genome in REAL_GENOMES:
        if not (PROJECT_ROOT / "data" / "regulation" / genome
                / "genes.tsv").is_file():
            return False
        if not (PROJECT_ROOT / "out" / "metabolic_edges" / genome
                / "reaction_metabolite.tsv").is_file():
            return False
    return True


@pytest.mark.skipif(not _real_inputs_available(),
                    reason="faltan datos reales (kegg/regulation/out)")
@pytest.mark.parametrize("genome", REAL_GENOMES)
def test_smoke_real_genome(genome: str, tmp_path: Path):
    module = get(MODULE_ID)
    ctx = RunContext(data_root=PROJECT_ROOT / "data", out_root=tmp_path,
                     config=module.config({}), log=lambda _message: None)
    result = module.run(ctx, genome)
    assert result.ok, result.error
    outdir = tmp_path / MODULE_ID / genome
    pathway = outdir / "pathway_completeness.tsv"
    candidates = outdir / "missing_enzyme_candidates.tsv"
    summary = outdir / "summary.json"
    for path in (pathway, candidates, summary):
        assert path.is_file()
        assert path.resolve().is_relative_to(tmp_path.resolve())
    assert _header(pathway) == list(mca.PATHWAY_COLUMNS)
    assert _header(candidates) == list(mca.CANDIDATE_COLUMNS)
    rows = _rows(pathway)
    assert rows
    assert {row["gap_type"] for row in rows} <= set(mca.GAP_TYPES)
    assert {row["status"] for row in rows} <= set(mca.STATUSES)
    assert any(row["gap_type"] == "missing_enzyme" for row in rows)
    metrics = result.metrics
    assert metrics["n_steps"] == len(rows)
    assert metrics["n_present"] == sum(1 for row in rows
                                       if row["gap_type"] == "enzyme_present")
    assert metrics["n_missing"] == metrics["n_steps"] - metrics["n_present"]
    assert sum(metrics["by_gap_type"].values()) == metrics["n_steps"]
    payload = json.loads(summary.read_text(encoding="utf-8"))
    assert payload["module"] == MODULE_ID
    assert payload["genome"] == genome
    assert payload["n_steps"] == metrics["n_steps"]
    assert payload["limits"]
