"""Pruebas del benchmark leave-one-out de candidatas metabólicas.

Cubren la herramienta ``tools/metabolism/benchmark_candidate_recovery.py``, no el
módulo auditado. Todo se construye con datos sintéticos en ``tmp_path`` (sin
red, sin datos reales): un genoma ``g1`` con una ruta de 3 pasos, dos enzimas
anotadas (E1, E2) y un gen sin anotar (H) que el benchmark enmascara para el
paso central.

Ejes:
1. el CLI corre, escribe TSV/JSON, columnas exactas y no toca data/out de
   entrada (solo lectura);
2. el holdout queda ``evaluable``, ``missing_enzyme``, la candidata correcta
   aparece y el rank/recall es coherente (sin asumir un ``claim_level``
   concreto, que puede cambiar por configuración del módulo);
3. el enmascarado solo vacía ``ec``/``product``/``fam`` de la fila del gen y
   solo quita las filas de la Rhea enmascarada;
4. determinismo (misma entrada y semilla => mismo TSV; JSON igual salvo
   ``generated_at`` y ``elapsed_seconds``) y ``--max-holdouts``;
5. genoma inválido / traversal rechazado sin escribir nada;
6. smoke real opcional (``skipif`` si faltan ``data/`` u ``out/`` del proyecto).
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path

import pytest

from tools.metabolism import benchmark_candidate_recovery as benchmark

GENOME = "g1"
PROJECT_ROOT = Path(__file__).resolve().parents[1]

KEGG_COLUMNS = ("pathway_id", "pathway_name", "rhea")
RHEA2EC_COLUMNS = ("RHEA_ID", "DIRECTION", "MASTER_ID", "ID")
PARTICIPANT_COLUMNS = ("# RHEA_ID", "DIRECTION_TYPE", "ROLE", "CHEBI_ID",
                       "TRANSPORT", "MASTER_ID")
CHEBI_COLUMNS = ("CHEBI_ID", "NAME")
GENES_COLUMNS = ("genome", "contig", "start", "end", "strand", "gene_id",
                 "locus_tag", "gene_name", "product", "ec", "gene_type")
EDGE_COLUMNS = ("genome", "gene", "protein_id", "ec", "rhea_id",
                "metabolite", "role")
TRANSPORT_COLUMNS = ("genome", "gene", "protein_id", "metabolite",
                     "direction")
OPERON_GENE_COLUMNS = ("operon_id", "position", "gene_id", "gene_name",
                       "contig")
OPERON_COLUMNS = ("operon_id", "label")
RHEA2UNIPROT_COLUMNS = ("RHEA_ID", "DIRECTION", "MASTER_ID", "ID")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _tsv(columns, rows) -> str:
    lines = ["\t".join(columns)]
    lines.extend("\t".join(str(cell) for cell in row) for row in rows)
    return "\n".join(lines) + "\n"


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def _sequences(length: int = 300) -> dict[str, str]:
    """Secuencias distintas entre sí (misma longitud) para P1/P2/P3."""
    patterns = {
        "P1": "ACDEFGHIKLMNPQRSTVWY",
        "P2": "MNPQRSTVWYACDEFGHIKL",
        "P3": "GHIKLMNPQRSTVWYACDEF",
    }
    return {protein: (pattern * (length // len(pattern) + 1))[:length]
            for protein, pattern in patterns.items()}


def _fa(sequences: dict[str, str]) -> str:
    return "".join(f">{protein}\n{sequence}\n"
                   for protein, sequence in sequences.items())


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _header(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as fh:
        return next(csv.reader(fh, delimiter="\t"))


def _snapshot(root: Path) -> list[tuple[str, int, int]]:
    """Huella de solo lectura de un árbol: ruta relativa, tamaño y mtime_ns."""
    return sorted(
        (str(path.relative_to(root)), path.stat().st_size,
         path.stat().st_mtime_ns)
        for path in root.rglob("*") if path.is_file())


def _strip_volatile(payload):
    """Quita fechas/tiempos de un JSON para comparar determinismo."""
    if isinstance(payload, dict):
        return {key: _strip_volatile(value) for key, value in payload.items()
                if key not in {"generated_at", "elapsed_seconds"}}
    if isinstance(payload, list):
        return [_strip_volatile(value) for value in payload]
    return payload


# ---------------------------------------------------------------------------
# Fixture sintético mínimo
# ---------------------------------------------------------------------------
class SyntheticBench:
    """Genoma sintético g1: ruta de 3 pasos con E1, H (enmascarable) y E2."""

    def __init__(self, root: Path):
        self.root = root
        self.data = root / "data"
        self.out = root / "out"

    def write(self) -> "SyntheticBench":
        # --- data/kegg y data/metabolism -----------------------------------
        _write(self.data / "kegg" / "pathway_reactions.tsv", _tsv(
            KEGG_COLUMNS,
            [("mapX", "Ruta X", "RHEA:1"),
             ("mapX", "Ruta X", "RHEA:2"),
             ("mapX", "Ruta X", "RHEA:3")]))
        _write(self.data / "metabolism" / "tsv" / "rhea2ec.tsv", _tsv(
            RHEA2EC_COLUMNS,
            [("1", "UN", "1", "1.1.1.1"),
             ("2", "UN", "2", "2.2.2.2"),
             ("3", "UN", "3", "3.3.3.3")]))
        participant_rows = []
        chebi_rows = []
        for number in (1, 2, 3):
            participant_rows.append(
                (str(number), "UN", "substrates", f"CHEBI:{number}sub",
                 "false", str(number)))
            participant_rows.append(
                (str(number), "UN", "products", f"CHEBI:{number}prod",
                 "false", str(number)))
            chebi_rows.append((f"CHEBI:{number}sub", f"metabolito sustrato {number}"))
            chebi_rows.append((f"CHEBI:{number}prod", f"metabolito producto {number}"))
        _write(self.data / "metabolism" / "tsv" / "rhea_participants.tsv",
               _tsv(PARTICIPANT_COLUMNS, participant_rows))
        _write(self.data / "metabolism" / "tsv" / "chebiId_name.tsv",
               _tsv(CHEBI_COLUMNS, chebi_rows))
        _write(self.data / "metabolism" / "tsv" / "rhea2uniprot_sprot.tsv",
               _tsv(RHEA2UNIPROT_COLUMNS, []))

        # --- genoma: E1 (paso 1), H (paso 2, se enmascara), E2 (paso 3) -----
        _write(self.data / "regulation" / GENOME / "genes.tsv", _tsv(
            GENES_COLUMNS,
            [("g1", "c1", "100", "400", "+", "P1", "b0001", "e1",
              "enzima uno", "1.1.1.1", "CDS"),
             ("g1", "c1", "500", "800", "+", "P2", "b0002", "h",
              "enzima dos", "2.2.2.2", "CDS"),
             ("g1", "c1", "900", "1200", "+", "P3", "b0003", "e2",
              "enzima tres", "3.3.3.3", "CDS")]))
        _write(self.data / "regulation" / GENOME / "proteins.faa",
               _fa(_sequences()))
        _write(self.data / "regulation" / GENOME / "operon_genes.tsv", _tsv(
            OPERON_GENE_COLUMNS,
            [("op1", "1", "P1", "e1", "c1"),
             ("op1", "2", "P2", "h", "c1"),
             ("op1", "3", "P3", "e2", "c1")]))
        _write(self.data / "regulation" / GENOME / "operons.tsv", _tsv(
            OPERON_COLUMNS, [("op1", "operón de prueba")]))

        # --- out: red con los 3 pasos presentes, transporte vacío -----------
        _write(self.out / "metabolic_edges" / GENOME
               / "reaction_metabolite.tsv", _tsv(
                   EDGE_COLUMNS,
                   [("g1", "e1", "P1", "1.1.1.1", "RHEA:1",
                     "metabolito sustrato 1", "substrates"),
                    ("g1", "h", "P2", "2.2.2.2", "RHEA:2",
                     "metabolito sustrato 2", "substrates"),
                    ("g1", "e2", "P3", "3.3.3.3", "RHEA:3",
                     "metabolito sustrato 3", "substrates")]))
        _write(self.out / "transport_inference" / GENOME
               / "transport_inference.tsv", _tsv(TRANSPORT_COLUMNS, []))
        return self


@pytest.fixture()
def synthetic_bench(tmp_path: Path) -> SyntheticBench:
    return SyntheticBench(tmp_path / "fixture").write()


def _run_cli(synthetic_bench: SyntheticBench, out_dir: Path, *extra: str) -> int:
    argv = ["--genomes", GENOME, "--out", str(out_dir),
            "--data-root", str(synthetic_bench.data),
            "--out-root", str(synthetic_bench.out), "--quiet", *extra]
    return _bench_main(argv)


def _bench_main(argv) -> int:
    """Alias de ``benchmark.main`` para que las pruebas sean legibles."""
    return benchmark.main(list(argv))


# ---------------------------------------------------------------------------
# 1. CLI end-to-end: TSV/JSON, columnas exactas, no escribe en data/out
# ---------------------------------------------------------------------------
def test_cli_escribe_tsv_y_json_sin_tocar_entradas(synthetic_bench: SyntheticBench,
                                                   tmp_path: Path) -> None:
    before_data = _snapshot(synthetic_bench.data)
    before_out = _snapshot(synthetic_bench.out)
    out_dir = tmp_path / "resultados"

    rc = _run_cli(synthetic_bench, out_dir, "--max-holdouts", "5", "--seed", "0")

    assert rc == 0
    tsv_path = out_dir / "benchmark_leave_one_out.tsv"
    json_path = out_dir / "benchmark_summary.json"
    assert tsv_path.is_file() and json_path.is_file()
    assert tuple(_header(tsv_path)) == benchmark.TSV_COLUMNS

    # El benchmark no debe escribir en las entradas (solo lectura).
    assert _snapshot(synthetic_bench.data) == before_data
    assert _snapshot(synthetic_bench.out) == before_out

    rows = _rows(tsv_path)
    assert len(rows) == 3  # 3 pasos presentes con un único gen recuperable
    assert {row["genome"] for row in rows} == {GENOME}
    assert {row["pathway_id"] for row in rows} == {"mapX"}

    masked = [row for row in rows if row["held_out_protein"] == "P2"]
    assert len(masked) == 1
    holdout = masked[0]
    assert holdout["step"] == "2"
    assert holdout["rhea"] == "RHEA:2"
    assert holdout["held_out_gene"] in {"h", "b0002", "P2"}
    assert holdout["evaluable"] == "true"
    assert holdout["gap_type"] == "missing_enzyme"
    assert holdout["hit"] == "true"
    assert holdout["n_candidates_step"].isdigit()
    assert 1 <= int(holdout["rank"]) <= 10
    assert int(holdout["rank"]) <= int(holdout["n_candidates_step"])
    for k in benchmark.RECALL_KS:
        assert float(holdout[f"recall_at_{k}"]) == (
            1.0 if int(holdout["rank"]) <= k else 0.0)

    # Los otros dos genes enmascarados también deben ser recuperables.
    assert all(row["evaluable"] == "true" for row in rows)
    assert all(row["hit"] == "true" for row in rows)

    summary = json.loads(json_path.read_text(encoding="utf-8"))
    assert summary["module"]["id"] == benchmark.MODULE_ID
    assert summary["module"]["version"]
    assert summary["params"]["genomes"] == [GENOME]
    assert summary["params"]["max_holdouts"] == 5
    assert summary["params"]["seed"] == 0
    assert isinstance(summary["generated_at"], str)
    assert summary["limits"] and isinstance(summary["limits"], list)
    assert set(summary["genomes"]) == {GENOME}
    aggregate = summary["genomes"][GENOME]["aggregate"]
    for key in ("n_holdouts", "n_evaluable", "evaluable_rate", "n_hits",
                "hit_rate", "recall_at_1", "recall_at_5", "recall_at_10",
                "recall_at_25", "recall_at_50", "rank_mean", "rank_median",
                "elapsed_seconds"):
        assert key in aggregate, key
    assert aggregate["n_holdouts"] == 3
    assert aggregate["n_evaluable"] == 3
    assert aggregate["hit_rate"] == 1.0
    assert aggregate["recall_at_10"] == 1.0
    global_aggregate = summary["global"]
    assert global_aggregate["n_holdouts"] == 3
    assert global_aggregate["n_genomes"] == 1


def test_cli_max_holdouts_limita_filas(synthetic_bench: SyntheticBench,
                                       tmp_path: Path) -> None:
    out_dir = tmp_path / "resultados_1"
    rc = _run_cli(synthetic_bench, out_dir, "--max-holdouts", "1")
    assert rc == 0
    rows = _rows(out_dir / "benchmark_leave_one_out.tsv")
    assert len(rows) == 1
    summary = json.loads((out_dir / "benchmark_summary.json").read_text(
        encoding="utf-8"))
    assert summary["global"]["n_holdouts"] == 1
    assert summary["genomes"][GENOME]["selection"]["n_selected"] == 1
    assert summary["genomes"][GENOME]["selection"]["n_pool_candidates"] == 3


# ---------------------------------------------------------------------------
# 2. Enmascarado quirúrgico
# ---------------------------------------------------------------------------
def test_enmascarado_solo_cambia_la_fila_del_gen(synthetic_bench: SyntheticBench,
                                                 tmp_path: Path) -> None:
    holdouts = benchmark.select_holdouts(synthetic_bench.data, synthetic_bench.out, GENOME,
                                     max_holdouts=5, seed=0)
    masked = [holdout for holdout in holdouts
              if holdout.protein == "P2"][0]
    tree = tmp_path / "arbol"
    data_root, out_root, _notes = benchmark._build_masked_tree(
        synthetic_bench.data, synthetic_bench.out, GENOME, masked, tree)

    genes = {row["gene_id"]: row for row in
             benchmark._read_tsv(data_root / "regulation" / GENOME / "genes.tsv")}
    assert genes["P2"]["ec"] == ""
    assert genes["P2"]["product"] == ""
    assert genes["P2"]["gene_type"] == "CDS"
    assert genes["P2"]["start"] == "500"
    assert genes["P2"]["end"] == "800"
    assert genes["P2"]["locus_tag"] == "b0002"
    # Las otras filas conservan su anotación.
    assert genes["P1"]["ec"] == "1.1.1.1"
    assert genes["P1"]["product"] == "enzima uno"
    assert genes["P3"]["ec"] == "3.3.3.3"

    edges = benchmark._read_tsv(
        out_root / "metabolic_edges" / GENOME / "reaction_metabolite.tsv")
    assert len(edges) == 2
    assert {benchmark._norm_rhea(row["rhea_id"]) for row in edges} == {
        "RHEA:1", "RHEA:3"}
    # El fichero del genoma enlazado (proteins.faa) es de solo lectura.
    faa = (data_root / "regulation" / GENOME / "proteins.faa")
    assert ">P2" in faa.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# 3. Determinismo y semilla
# ---------------------------------------------------------------------------
def test_determinismo_misma_entrada_misma_salida(synthetic_bench: SyntheticBench,
                                                 tmp_path: Path) -> None:
    out_a = tmp_path / "a"
    out_b = tmp_path / "b"
    assert _run_cli(synthetic_bench, out_a, "--max-holdouts", "5", "--seed", "0") == 0
    assert _run_cli(synthetic_bench, out_b, "--max-holdouts", "5", "--seed", "0") == 0
    assert (out_a / "benchmark_leave_one_out.tsv").read_bytes() == \
        (out_b / "benchmark_leave_one_out.tsv").read_bytes()
    summary_a = json.loads((out_a / "benchmark_summary.json").read_text(
        encoding="utf-8"))
    summary_b = json.loads((out_b / "benchmark_summary.json").read_text(
        encoding="utf-8"))
    assert _strip_volatile(summary_a) == _strip_volatile(summary_b)


def test_seed_desplaza_el_muestreo_sin_romper_el_resultado(
        synthetic_bench: SyntheticBench, tmp_path: Path) -> None:
    out_a = tmp_path / "seed0"
    out_b = tmp_path / "seed1"
    assert _run_cli(synthetic_bench, out_a, "--max-holdouts", "1", "--seed", "0") == 0
    assert _run_cli(synthetic_bench, out_b, "--max-holdouts", "1", "--seed", "1") == 0
    rows_a = _rows(out_a / "benchmark_leave_one_out.tsv")
    rows_b = _rows(out_b / "benchmark_leave_one_out.tsv")
    assert len(rows_a) == len(rows_b) == 1
    # Con 3 candidatos y seed 0/1 el gen elegido puede cambiar, pero el
    # resultado sigue siendo estructuralmente válido.
    for row in rows_a + rows_b:
        assert row["evaluable"] == "true"
        assert row["hit"] == "true"


# ---------------------------------------------------------------------------
# 4. Genoma inválido / traversal
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("genome", ["../fuera", "a/b", "a\\b", "",
                                    "genoma con espacio"])
def test_genoma_invalido_rechazado(genome: str, synthetic_bench: SyntheticBench,
                                   tmp_path: Path) -> None:
    with pytest.raises(ValueError):
        benchmark.leave_one_out(synthetic_bench.data, synthetic_bench.out, genome, max_holdouts=1)
    out_dir = tmp_path / "nada"
    rc = benchmark.main(["--genomes", genome, "--out", str(out_dir),
                     "--data-root", str(synthetic_bench.data),
                     "--out-root", str(synthetic_bench.out)])
    assert rc == 2
    assert not out_dir.exists()


def test_max_holdouts_invalido_rechazado(synthetic_bench: SyntheticBench,
                                         tmp_path: Path) -> None:
    rc = benchmark.main(["--genomes", GENOME, "--max-holdouts", "0",
                     "--out", str(tmp_path / "nada"),
                     "--data-root", str(synthetic_bench.data),
                     "--out-root", str(synthetic_bench.out)])
    assert rc == 2
    assert not (tmp_path / "nada").exists()


# ---------------------------------------------------------------------------
# 4b. --mask-environment: el entorno no explica la ausencia
# ---------------------------------------------------------------------------
def _add_environment_evidence(bench: SyntheticBench) -> None:
    """Producto del paso 2 importable + fuente de medio: sin enmascarar sería
    environment_supplied; con --mask-environment debe quedar missing_enzyme."""
    _write(bench.out / "transport_inference" / GENOME
           / "transport_inference.tsv",
           _tsv(TRANSPORT_COLUMNS,
                [("g1", "", "", "metabolito producto 2", "import_candidate")]))
    _write(bench.data / "metabolism" / "boundaries.json",
           json.dumps({"sources": ["metabolito producto 2"], "targets": {}}))


def _holdout_step_two(bench: SyntheticBench) -> benchmark.Holdout:
    holdouts = benchmark.select_holdouts(
        bench.data, bench.out, GENOME, max_holdouts=10, seed=0)
    return next(h for h in holdouts if h.step == 2)


def test_mask_environment_vacia_tablas_de_entorno(
        synthetic_bench: SyntheticBench, tmp_path: Path):
    _add_environment_evidence(synthetic_bench)
    holdout = _holdout_step_two(synthetic_bench)
    root = tmp_path / "arbol"
    root.mkdir()
    data_root, out_root, notes = benchmark._build_masked_tree(
        synthetic_bench.data, synthetic_bench.out, GENOME, holdout, root,
        mask_environment=True)
    curated = data_root / "metabolism" / "transport_curated.tsv"
    assert curated.is_file()
    assert len(curated.read_text(encoding="utf-8").splitlines()) == 1
    boundaries = json.loads(
        (data_root / "metabolism" / "boundaries.json").read_text(
            encoding="utf-8"))
    assert boundaries["sources"] == []
    inference = out_root / "transport_inference" / GENOME \
        / "transport_inference.tsv"
    assert inference.is_file()
    assert len(inference.read_text(encoding="utf-8").splitlines()) == 1
    assert any("entorno_enmascarado" in note for note in notes)


def test_mask_environment_hace_evaluable_el_holdout(
        synthetic_bench: SyntheticBench, tmp_path: Path):
    _add_environment_evidence(synthetic_bench)
    normal = benchmark.leave_one_out(
        synthetic_bench.data, synthetic_bench.out, GENOME,
        max_holdouts=3, seed=0, mask_environment=False)
    normal_row = next(row for row in normal["holdouts"]
                      if row["step"] == 2)
    assert normal_row["evaluable"] is False
    assert normal_row["gap_type"] == "environment_supplied"

    masked = benchmark.leave_one_out(
        synthetic_bench.data, synthetic_bench.out, GENOME,
        max_holdouts=3, seed=0, mask_environment=True)
    masked_row = next(row for row in masked["holdouts"]
                      if row["step"] == 2)
    assert masked_row["evaluable"] is True
    assert masked_row["gap_type"] == "missing_enzyme"
    assert masked_row["hit"] is True
    assert masked_row["rank"] >= 1
    assert masked["aggregate"]["n_evaluable"] >= 1
    assert masked["selection"].get("mask_environment") in (None, True)


def test_cli_mask_environment_flag(synthetic_bench: SyntheticBench,
                                   tmp_path: Path):
    _add_environment_evidence(synthetic_bench)
    out_dir = tmp_path / "bench_mask"
    rc = _run_cli(synthetic_bench, out_dir, "--mask-environment")
    assert rc == 0
    payload = json.loads((out_dir / "benchmark_summary.json").read_text(
        encoding="utf-8"))
    assert payload["params"]["mask_environment"] is True
    assert payload["environment_masked"] is True


def test_mask_gene_evidence_filtra_el_gen_enmascarado(
        synthetic_bench: SyntheticBench, tmp_path: Path):
    """El benchmark oculta también las filas GO del gen enmascarado."""
    evidence = ("genome\tgene_id\tprotein_id\tsource\tevidence\taspect\t"
                "term_id\tterm_name\tconfidence\n"
                "g1\tP1\tP1\tGOA\tIEA\tF\tGO:0000001\tfunción uno\thigh\n"
                "g1\tP2\tP2\tGOA\tIEA\tF\tGO:0000002\tfunción dos\thigh\n"
                "g1\tP3\tP3\tGOA\tIEA\tP\tGO:0000003\tproceso tres\tmedium\n")
    _write(synthetic_bench.data / "labels" / "gene_evidence" / "g1.tsv",
           evidence)
    holdout = _holdout_step_two(synthetic_bench)
    root = tmp_path / "arbol_go"
    root.mkdir()
    data_root, _out_root, notes = benchmark._build_masked_tree(
        synthetic_bench.data, synthetic_bench.out, GENOME, holdout, root)
    masked = data_root / "labels" / "gene_evidence" / "g1.tsv"
    assert masked.is_file()
    text = masked.read_text(encoding="utf-8")
    assert "P1" in text and "P3" in text
    assert "\tP2\t" not in text
    assert any("gene_evidence" in note for note in notes)


# ---------------------------------------------------------------------------
# 5. Smoke real opcional (no falla por números concretos)
# ---------------------------------------------------------------------------
def _real_data_available() -> bool:
    if os.environ.get("DNA_POC_BENCH_SMOKE") != "1":
        return False
    kegg = PROJECT_ROOT / "data" / "kegg" / "pathway_reactions.tsv"
    if not kegg.is_file():
        return False
    return all((PROJECT_ROOT / "out" / "metabolic_edges" / genome
                / "reaction_metabolite.tsv").is_file()
               for genome in benchmark.GENOMES_DEFAULT)


@pytest.mark.skipif(
    not _real_data_available(),
    reason=("smoke real desactivado (exporta DNA_POC_BENCH_SMOKE=1) "
            "o faltan data/ u out/ reales del proyecto"))
def test_smoke_real_k12_subtilis(tmp_path: Path) -> None:
    """Corrida real acotada: solo estructura y coherencia, sin números fijos."""
    out_dir = tmp_path / "bench_real"
    rc = benchmark.main(["--genomes", "ecoli_k12", "subtilis",
                     "--max-holdouts", "3", "--out", str(out_dir),
                     "--quiet"])
    assert rc == 0
    tsv_path = out_dir / "benchmark_leave_one_out.tsv"
    json_path = out_dir / "benchmark_summary.json"
    assert tsv_path.is_file() and json_path.is_file()
    assert tuple(_header(tsv_path)) == benchmark.TSV_COLUMNS
    rows = _rows(tsv_path)
    assert 1 <= len(rows) <= 6
    assert {row["genome"] for row in rows} <= {"ecoli_k12", "subtilis"}
    for row in rows:
        assert row["evaluable"] in {"true", "false"}
        if row["evaluable"] == "true":
            assert row["gap_type"] == "missing_enzyme"
            if row["hit"] == "true":
                assert int(row["rank"]) >= 1
                assert float(row["recall_at_1"]) in {0.0, 1.0}
        else:
            assert row["note"].startswith("no_evaluable")
    summary = json.loads(json_path.read_text(encoding="utf-8"))
    assert summary["module"]["id"] == benchmark.MODULE_ID
    assert summary["global"]["n_holdouts"] == len(rows)
    for genome in summary["genomes"]:
        aggregate = summary["genomes"][genome]["aggregate"]
        assert "evaluable_rate" in aggregate
        assert "recall_at_10" in aggregate
    # El benchmark escribe solo en --out; el árbol enmascarado y las corridas
    # del módulo viven en tempfile.TemporaryDirectory().
    assert (out_dir / "benchmark_leave_one_out.tsv").is_file()
