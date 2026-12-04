"""Pruebas sintéticas de ``motif_tf_assignment``.

No usan ``data/`` ni ``results/`` reales: crean un genoma mínimo con una PWM
plantada en una clase y otra clase sin señal. El objetivo es fijar el contrato:
una PWM que predice sitios asigna un candidato suave; sin evidencia se emite
``not_checked``; ``regulon.json`` documentado no se lee.
"""
from __future__ import annotations

import csv
import json
import random
from pathlib import Path

from modules.base import RunContext
from modules.motif_tf_assignment import (
    ASSIGNED,
    CLAIM_LEVEL,
    COLUMNS,
    MODULE,
    MODULE_ID,
    NOT_CHECKED,
    build,
    run_fn,
    selftest_fn,
    status_fn,
)
from modules.motif_tf_assignment.module import (
    ASSIGNED_FAMILY,
    FAMILY_MAX_SCORE,
)

MOTIF = "ACGTACGTAC"
FAMILY_MOTIF = "TTGACATATA"


def _write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields: list[str] = []
    for row in rows:
        for key in row:
            if key not in fields:
                fields.append(key)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _pwm(consensus: str) -> list[list[float]]:
    bases = "ACGT"
    matrix: list[list[float]] = []
    for base in consensus:
        row = [-0.5, -0.5, -0.5, -0.5]
        row[bases.index(base)] = 2.0
        matrix.append(row)
    return matrix


def _fixture(root: Path, *, with_pwm: bool = True,
             with_inventory: bool = True, with_sequences: bool = True,
             ambiguous: bool = False, family_transfer: bool = False,
             family_ambiguous: bool = False,
             family_without_donor: bool = False) -> tuple[Path, Path]:
    data = root / "data"
    out = root / "out"
    rng = random.Random(23)
    bases = "ACGT"

    def random_sequence() -> str:
        return "".join(rng.choice(bases) for _ in range(100))

    def planted_sequence(seed_motif: str = MOTIF) -> str:
        sequence = list(random_sequence())
        sequence[20:20 + len(seed_motif)] = seed_motif
        return "".join(sequence)

    promoter_rows: list[dict[str, str]] = []
    de_novo_rows: list[dict[str, str]] = []

    def add_promoter(operon: str, motif_class: str,
                     sequence: str) -> None:
        row = {
            "genome": "g", "operon_id": operon, "contig": "c",
            "strand": "1", "tss": operon.rsplit(":", 2)[-2],
            "window_start": "1", "window_end": "100",
            "treemm_motif": motif_class,
        }
        if with_sequences:
            row["window_seq"] = sequence
        promoter_rows.append(row)
        if motif_class:
            de_novo_rows.append({
                "genome": "g", "operon_id": operon,
                "motif_class": motif_class,
            })

    for index in range(10):
        add_promoter(f"g:c:{index + 1}:+", "treemm:0", planted_sequence())
    for index in range(10):
        add_promoter(f"g:c:{index + 101}:+", "treemm:1", random_sequence())
    if family_transfer or family_without_donor:
        for index in range(10):
            add_promoter(f"g:c:{index + 2001}:+", "treemm:2",
                         planted_sequence(FAMILY_MOTIF))
    for index in range(20):
        add_promoter(f"g:c:{index + 1001}:+", "", random_sequence())

    _write_tsv(out / "sigma_general" / "g" / "promoter_candidates.tsv",
               promoter_rows)
    _write_tsv(out / "de_novo_tfbs" / "g" / "de_novo_tfbs.tsv",
               de_novo_rows)

    if with_inventory:
        inventory = [{
            "genome": "g", "protein_id": "P1", "gene": "TFX",
            "tf_candidate": "yes", "status": "candidate",
            "hmm_dbd": "HTH_1", "tf_family": "lysr",
            "architecture": "tf_like", "diamond_tf": "yes",
            "context_operon": "g:c:1:+",
        }, {
            "genome": "g", "protein_id": "P2", "gene": "TFY",
            "tf_candidate": "yes", "status": "candidate",
            "hmm_dbd": "HTH_3", "tf_family": "other",
            "architecture": "tf_like", "diamond_tf": "yes",
            "context_operon": "g:c:101:+",
        }]
        if ambiguous:
            inventory.append({
                "genome": "g", "protein_id": "P3", "gene": "TFZ",
                "tf_candidate": "yes", "status": "candidate",
                "hmm_dbd": "HTH_1", "tf_family": "lysr",
                "architecture": "tf_like", "diamond_tf": "yes",
                "context_operon": "g:c:2:+",
            })
        if family_transfer or family_ambiguous or family_without_donor:
            inventory.append({
                "genome": "g", "protein_id": "P4", "gene": "TFA",
                "tf_candidate": "yes", "status": "candidate",
                "hmm_dbd": ("TetR_N" if family_without_donor
                            else "LysR_substrate"),
                "tf_family": "other", "architecture": "tf_like",
                "diamond_tf": "yes", "context_operon": "g:c:2001:+",
            })
        if family_ambiguous:
            inventory.append({
                "genome": "g", "protein_id": "P5", "gene": "TFB",
                "tf_candidate": "yes", "status": "candidate",
                "hmm_dbd": "LysR_substrate", "tf_family": "other",
                "architecture": "tf_like", "diamond_tf": "yes",
                "context_operon": "g:c:2002:+",
            })
        _write_tsv(data / "tf_candidates" / "g" / "tf_candidates.tsv",
                   inventory)

    if family_transfer or family_ambiguous:
        # Inventario de referencia: etiqueta la familia del donante DONOR.
        _write_tsv(data / "tf_candidates" / "ecoli_k12" /
                   "tf_candidates.tsv", [{
                       "genome": "ecoli_k12", "protein_id": "R1",
                       "gene": "DONOR", "tf_candidate": "yes",
                       "status": "candidate", "hmm_dbd": "LysR_substrate",
                       "tf_family": "other", "architecture": "tf_like",
                       "diamond_tf": "yes", "context_operon": "",
                   }])

    if with_pwm:
        rows = [{
            "tf": "TFX", "n_sites": "10", "width": str(len(MOTIF)),
            "consensus": MOTIF, "info_bits": "20.0",
            "pwm": json.dumps(_pwm(MOTIF)),
        }]
        if ambiguous:
            rows.append({
                "tf": "TFZ", "n_sites": "10", "width": str(len(MOTIF)),
                "consensus": MOTIF, "info_bits": "20.0",
                "pwm": json.dumps(_pwm(MOTIF)),
            })
        if family_transfer or family_ambiguous:
            rows.append({
                "tf": "DONOR", "n_sites": "10",
                "width": str(len(FAMILY_MOTIF)),
                "consensus": FAMILY_MOTIF, "info_bits": "20.0",
                "pwm": json.dumps(_pwm(FAMILY_MOTIF)),
            })
        _write_tsv(data / "regulondb" / "gt" / "tf_pwms.tsv", rows)

    # Entrada documentada que el módulo NO debe leer.
    (data / "regulation" / "g").mkdir(parents=True, exist_ok=True)
    (data / "regulation" / "g" / "regulon.json").write_text(
        json.dumps({"WRONGTF": {"operons": ["g:c:1:+"],
                                "source": "documented"}}),
        encoding="utf-8")
    return data, out


def test_assigns_planted_pwm_and_leaves_negative_not_checked(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    assert result["n_assigned"] == 1
    assert result["n_not_checked"] == 1
    by_class = {row["motif_class"]: row for row in result["rows"]}
    assert by_class["treemm:0"]["tf"] == "TFX"
    assert by_class["treemm:0"]["status"] == ASSIGNED
    assert by_class["treemm:0"]["claim_level"] == CLAIM_LEVEL
    assert float(by_class["treemm:0"]["score"]) >= 0.30
    assert by_class["treemm:1"]["status"] == NOT_CHECKED
    assert by_class["treemm:1"]["tf"] == ""
    assert all("documented" not in row["evidence"]
               for row in result["rows"])


def test_output_contract_and_run_fn(tmp_path: Path):
    data, out = _fixture(tmp_path)
    ctx = RunContext(data_root=data, out_root=out, config={})
    result = run_fn(ctx, "g")
    assert result.ok, result.error
    table = out / MODULE_ID / "g" / "motif_tf_assignment.tsv"
    summary_path = out / MODULE_ID / "g" / "summary.json"
    assert table.exists() and summary_path.exists()
    with table.open(encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = list(reader)
    assert tuple(header) == COLUMNS
    assert rows and {row[6] for row in rows} <= {
        ASSIGNED, ASSIGNED_FAMILY, NOT_CHECKED}
    assert {row[5] for row in rows} == {CLAIM_LEVEL}
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["module"] == MODULE_ID
    assert summary["benchmark"]["status"] == "partial"
    assert summary["benchmark"]["gold"] == "no_gold"
    assert summary["n_assigned"] == 1
    assert result.metrics["n_assigned"] == 1


def test_without_pwm_everything_is_not_checked(tmp_path: Path):
    data, out = _fixture(tmp_path, with_pwm=False)
    result = build(data, out, "g")
    assert result["n_assigned"] == 0
    assert all(row["status"] == NOT_CHECKED for row in result["rows"])
    assert any("tf_pwms" in warning or "PWM" in warning
               for warning in result["warnings"])


def test_without_inventory_uses_pwm_names_only(tmp_path: Path):
    data, out = _fixture(tmp_path, with_inventory=False)
    result = build(data, out, "g")
    assert result["n_assigned"] == 1
    assigned = [row for row in result["rows"] if row["status"] == ASSIGNED]
    assert assigned[0]["tf"] == "TFX"
    assert any("tf_candidates.tsv" in warning
               for warning in result["warnings"])


def test_without_sequences_is_not_checked(tmp_path: Path):
    data, out = _fixture(tmp_path, with_sequences=False)
    result = build(data, out, "g")
    assert result["n_assigned"] == 0
    assert result["summary"]["n_promoters_with_sequence"] == 0
    assert all(row["status"] == NOT_CHECKED for row in result["rows"])
    assert all("sin secuencia" in row["evidence"]
               for row in result["rows"])


def test_ambiguous_pwms_are_not_forced(tmp_path: Path):
    data, out = _fixture(tmp_path, ambiguous=True)
    result = build(data, out, "g")
    assert result["n_assigned"] == 0
    positive = [row for row in result["rows"]
                if row["motif_class"] == "treemm:0"][0]
    assert positive["status"] == NOT_CHECKED
    assert "empatadas" in positive["evidence"]


def test_family_pwm_assigns_weak_candidate(tmp_path: Path):
    data, out = _fixture(tmp_path, family_transfer=True)
    result = build(data, out, "g")
    by_class = {row["motif_class"]: row for row in result["rows"]}
    # La PWM exacta de TFX sigue ganando su clase; no se degrada a familia.
    assert by_class["treemm:0"]["tf"] == "TFX"
    assert by_class["treemm:0"]["status"] == ASSIGNED
    assert "pwm_transfer" not in by_class["treemm:0"]["evidence"]
    # TFA no tiene PWM propia; su familia LysR sí. Se asigna como prior débil.
    family = by_class["treemm:2"]
    assert family["tf"] == "TFA"
    assert family["status"] == ASSIGNED_FAMILY
    assert family["claim_level"] == CLAIM_LEVEL
    assert "pwm_transfer=family:LysR" in family["evidence"]
    assert "donante DONOR" in family["evidence"]
    assert 0.0 < float(family["score"]) <= FAMILY_MAX_SCORE
    assert result["n_assigned"] == 1
    assert result["n_assigned_family"] == 1
    assert result["n_assigned_total"] == 2
    summary = result["summary"]
    assert summary["n_assigned_family"] == 1
    assert summary["n_assigned_total"] == 2
    assert summary["n_tf_with_family_pwm"] >= 1
    assert summary["sources"]["reference_tf_candidates"].endswith(
        "tf_candidates.tsv")
    by_class = {item["motif_class"]: item for item in summary["classes"]}
    assert by_class["treemm:2"]["branch"] == "family"
    assert by_class["treemm:2"]["pwm_transfer"] == "family:LysR"


def test_family_pwm_can_be_disabled(tmp_path: Path):
    data, out = _fixture(tmp_path, family_transfer=True)
    result = build(data, out, "g", use_family_pwm=False)
    assert result["n_assigned"] == 1
    assert result["n_assigned_family"] == 0
    by_class = {row["motif_class"]: row for row in result["rows"]}
    assert by_class["treemm:2"]["status"] == NOT_CHECKED
    assert by_class["treemm:2"]["tf"] == ""
    assert "pwm_transfer" not in by_class["treemm:2"]["evidence"]


def test_family_ambiguity_is_not_forced(tmp_path: Path):
    data, out = _fixture(tmp_path, family_transfer=True,
                         family_ambiguous=True)
    result = build(data, out, "g")
    # TFA y TFB comparten la PWM familiar y ambos tienen contexto de operón:
    # la familia no permite elegir un TF.
    assert result["n_assigned_family"] == 0
    row = [row for row in result["rows"]
           if row["motif_class"] == "treemm:2"][0]
    assert row["status"] == NOT_CHECKED
    assert "familia LysR ambigua" in row["evidence"]
    assert "pwm_transfer" not in row["evidence"]
    summary = result["summary"]
    by_class = {item["motif_class"]: item for item in summary["classes"]}
    assert by_class["treemm:2"]["branch"] == "family_attempt"


def test_tf_without_family_or_donor_stays_not_checked(tmp_path: Path):
    data, out = _fixture(tmp_path, family_without_donor=True)
    result = build(data, out, "g")
    row = [row for row in result["rows"]
           if row["motif_class"] == "treemm:2"][0]
    assert row["status"] == NOT_CHECKED
    assert row["tf"] == ""
    assert "pwm_transfer" not in row["evidence"]
    # Sin familia/PWM familiar se mantiene el comportamiento previo.
    assert result["n_assigned_family"] == 0


def test_family_assignment_through_run_fn(tmp_path: Path):
    data, out = _fixture(tmp_path, family_transfer=True)
    ctx = RunContext(data_root=data, out_root=out, config={})
    result = run_fn(ctx, "g")
    assert result.ok, result.error
    assert result.metrics["n_assigned"] == 1
    assert result.metrics["n_assigned_family"] == 1
    table = out / MODULE_ID / "g" / "motif_tf_assignment.tsv"
    with table.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    family = [row for row in rows if row["status"] == ASSIGNED_FAMILY]
    assert len(family) == 1
    assert family[0]["tf"] == "TFA"
    assert "pwm_transfer=family:LysR" in family[0]["evidence"]


def test_documented_regulon_is_not_an_input(tmp_path: Path):
    data, out = _fixture(tmp_path)
    result = build(data, out, "g")
    assert all(row["tf"] != "WRONGTF" for row in result["rows"])
    assert result["summary"]["sources"]["tf_candidates"].endswith(
        "tf_candidates.tsv")


def test_too_few_promoters_per_class(tmp_path: Path):
    data, out = _fixture(tmp_path)
    de_novo = out / "de_novo_tfbs" / "g" / "de_novo_tfbs.tsv"
    with de_novo.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [row for row in rows if row["motif_class"] != "treemm:1"]
    rows = rows[:3]
    _write_tsv(de_novo, rows)
    result = build(data, out, "g", min_class_size=5)
    assert any("min_class_size" in note
               for note in result["warnings"])
    assert all(row["status"] == NOT_CHECKED for row in result["rows"])


def test_status_and_selftest(tmp_path: Path):
    data, _ = _fixture(tmp_path)
    status = status_fn(data)
    assert status.available
    assert status.detail["tf_candidates"] is True
    message = selftest_fn()
    assert "OK" in message and "not_checked" in message


def test_module_contract():
    assert MODULE.id == MODULE_ID
    assert MODULE.consumes == ("de_novo_tfbs", "promoter_candidates",
                              "tf_candidates")
    assert MODULE.produces == ("motif_tf_assignment",)
    assert COLUMNS == ("genome", "motif_class", "tf", "score", "evidence",
                       "claim_level", "status")
    options = {option.key: option for option in MODULE.options}
    assert options["use_family_pwm"].default is True
    assert options["family_penalty"].default > 0.0
    assert options["family_penalty"].depends_on == "use_family_pwm"
    assert "familia" in MODULE.summary.casefold()
