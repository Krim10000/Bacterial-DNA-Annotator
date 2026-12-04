"""Pruebas del productor base de bolsillos (``pocket_pipeline``).

No ejecutan la cadena real: solo comprueban contrato, secuencia declarada,
preflight y que un fallo no se silencie. La corrida completa queda para la GUI
o para una sesión con datos y herramientas instaladas.
"""
from __future__ import annotations

from pathlib import Path

from modules.base import ModuleStatus, RunContext
from modules.pocket_pipeline import module as pp

ROOT = Path(__file__).resolve().parents[1]

EXPECTED_SCRIPTS = [
    "102_p2rank_batch.py",
    "105_build_pocket_dictionary.py",
    "108_local_plddt.py",
    "109_join_local_plddt.py",
    "117_pocket_catalytic_cross.py",
    "118_pocket_allosteric_passer.py",
    "119_pocket_allosteric_allopred.py",
    "120_allosteric_consensus.py",
    "125_structure_identity.py",
    "126_pocket_multievidence.py",
    "134_pocket_metal_v3.py",
]


def _cfg(**overrides):
    cfg = pp.MODULE.defaults()
    cfg.update(overrides)
    return cfg


def test_module_contract():
    mod = pp.MODULE
    assert mod.id == "pocket_pipeline"
    assert mod.consumes == ("structures", "pdb_panel")
    # Ids canónicos del registro: `pocket_catalysis` y `allostery_prior` son los
    # `ArtifactSpec` que consumen `pocket_evidence` y `substrate_scan`; los
    # alias antiguos (`pocket_catalytic_cross`, ...) se retiraron del contrato.
    assert mod.produces == (
        "pockets",
        "pocket_catalysis",
        "allostery_prior",
        "pocket_allosteric_allopred",
        "allosteric_consensus",
        "pocket_multievidence",
        "pocket_metal_v3",
    )
    assert mod.run_fn is not None and mod.status_fn is not None
    assert mod.selftest_fn is not None and mod.estimate_fn is not None
    assert mod.docs == "modules/pocket_pipeline/README.md"


def test_declared_sequence_uses_the_real_scripts():
    names = [step.script.name for step in pp.PIPELINE_STEPS]
    assert names == EXPECTED_SCRIPTS
    assert len(names) == len(set(names)) == 11
    for step in pp.PIPELINE_STEPS:
        assert (ROOT / step.script).exists(), step.script


def test_every_step_is_project_scoped_and_has_outputs():
    for step in pp.PIPELINE_STEPS:
        assert step.scope == "project"
        assert step.outputs, f"{step.key} no declara salidas"
        assert step.key and step.timeout_key


def test_declared_commands_keep_confirmed_args():
    commands = pp.build_commands(ROOT / "data", ROOT / ".scratch",
                                 _cfg())
    assert [step.script.name for step, _cmd in commands] == EXPECTED_SCRIPTS
    by_name = {step.script.name: cmd for step, cmd in commands}

    p2rank = by_name["102_p2rank_batch.py"]
    assert p2rank[1].endswith("102_p2rank_batch.py")
    assert p2rank[p2rank.index("--tier") + 1] == "A"
    assert p2rank[p2rank.index("--jobs") + 1] == "4"

    consolidated = "data/sigma/structures/p2rank_tier_all/pockets.tsv"
    for name in ("105_build_pocket_dictionary.py", "108_local_plddt.py"):
        cmd = by_name[name]
        assert cmd[cmd.index("--pockets") + 1] == consolidated

    metal_v3 = by_name["134_pocket_metal_v3.py"]
    assert "--docs" in metal_v3
    assert "pocket_pipeline" in metal_v3[metal_v3.index("--docs") + 1]


def test_run_p2rank_false_skips_only_the_first_step():
    commands = pp.build_commands(ROOT / "data", ROOT / ".scratch",
                                 _cfg(run_p2rank=False))
    names = [step.script.name for step, _cmd in commands]
    assert len(names) == 10
    assert "102_p2rank_batch.py" not in names
    assert names[0] == "105_build_pocket_dictionary.py"


def test_status_without_data_does_not_crash_and_explains():
    status = pp.MODULE.status(Path("/nonexistent/pocket-data"))
    assert isinstance(status, ModuleStatus)
    assert not status.available
    text = " ".join(status.reasons)
    assert "Faltan" in text
    assert "tablas base" in text
    assert status.detail["scope"] == "project"
    assert status.detail["n_steps"] == 11
    assert status.detail["missing"]["tables"]


def test_preflight_lists_missing_scripts_and_tables(tmp_path: Path):
    reasons, detail = pp._check_ready(tmp_path, _cfg())
    assert reasons
    missing = detail["missing"]
    assert missing["tables"]
    assert any("p2rank_tier_all" in item for item in missing["tables"])
    assert any("pocket_enzymm" in item for item in missing["tables"])
    assert any("metal_curated" in item for item in missing["tables"])


def test_selftest_is_fast_and_never_shells_out(monkeypatch):
    def boom(*_args, **_kwargs):
        raise AssertionError("selftest no debe ejecutar subprocess")

    monkeypatch.setattr(pp.subprocess, "run", boom)
    message = pp.MODULE.selftest()
    assert "11 scripts" in message


def test_run_without_data_fails_before_subprocess(tmp_path: Path,
                                                  monkeypatch):
    def boom(*_args, **_kwargs):
        raise AssertionError("no debe ejecutarse ningún paso sin preflight")

    monkeypatch.setattr(pp.subprocess, "run", boom)
    ctx = RunContext(data_root=tmp_path, out_root=tmp_path / "out",
                     config=_cfg())
    result = pp.MODULE.run(ctx, "demo")
    assert not result.ok
    assert result.error and "No se puede ejecutar" in result.error
    assert result.metrics["preflight"]["missing"]["tables"]


def test_universes_are_separated_and_tf_is_out_of_chain():
    assert pp.UNIVERSES["base"]["structures"] == 2187
    assert pp.UNIVERSES["base"]["pockets"] == 12371
    assert pp.UNIVERSES["metal_biometall"] == {
        "accessions": 72, "pockets": 423, "in_chain": True}
    assert pp.UNIVERSES["allostery"] == {
        "structures": 275, "pockets": 1767, "in_chain": True}
    assert pp.UNIVERSES["tf_555"]["structures"] == 555
    assert pp.UNIVERSES["tf_555"]["pockets"] == 999
    assert pp.UNIVERSES["tf_555"]["in_chain"] is False


def test_empty_or_missing_output_is_not_silently_accepted(tmp_path: Path):
    step = pp.Step("fake", Path("scripts/sigma/126_pocket_multievidence.py"),
                   outputs=("pocket_multievidence.tsv",))
    empty = tmp_path / "sigma" / "structures" / "pocket_multievidence.tsv"
    empty.parent.mkdir(parents=True)
    empty.write_text("accession\tpocket_rank\n", encoding="utf-8")
    fmt = {"tier": "A", "jobs": "4", "data": str(tmp_path),
           "project": str(pp.PROJECT_ROOT), "out_root": str(tmp_path / "out")}
    problems = pp._verify_outputs(step, fmt, tmp_path)
    assert problems and "sin filas" in problems[0]

    empty.unlink()
    problems = pp._verify_outputs(step, fmt, tmp_path)
    assert problems and "no existe" in problems[0]


def test_estimate_and_options_declare_timeouts():
    keys = {option.key for option in pp.MODULE.options}
    assert {"run_p2rank", "tier", "jobs", "timeout",
            "p2rank_timeout"} <= keys
    assert "P2Rank" in pp.MODULE.estimate(_cfg())


def _single_step_run(tmp_path: Path, monkeypatch, proc):
    step = pp.Step(
        "fake",
        Path("scripts/sigma/126_pocket_multievidence.py"),
        outputs=("pocket_pipeline_fake_output.tsv",),
    )
    monkeypatch.setattr(pp, "_check_ready", lambda _root, _cfg: ([], {}))
    monkeypatch.setattr(pp, "build_commands",
                        lambda _root, _out, _cfg: [(step, ["python", "-c", "x"])])
    monkeypatch.setattr(pp.subprocess, "run", lambda *_a, **_k: proc)
    ctx = RunContext(data_root=pp.PROJECT_ROOT / "data",
                     out_root=tmp_path / "out", config=_cfg())
    return pp.MODULE.run(ctx, "demo")


def test_nonzero_step_is_reported_with_stderr(tmp_path: Path, monkeypatch):
    class Proc:
        returncode = 2
        stdout = ""
        stderr = "boom real"

    result = _single_step_run(tmp_path, monkeypatch, Proc())
    assert not result.ok
    assert "fake" in result.error
    assert "returncode=2" in result.error
    assert "boom real" in result.error


def test_timeout_is_reported_with_step(tmp_path: Path, monkeypatch):
    def timeout(*_args, **_kwargs):
        raise pp.subprocess.TimeoutExpired(cmd="x", timeout=7,
                                           stderr="demasiado lento")

    step = pp.Step(
        "fake",
        Path("scripts/sigma/126_pocket_multievidence.py"),
        outputs=("pocket_pipeline_fake_output.tsv",),
    )
    monkeypatch.setattr(pp, "_check_ready", lambda _root, _cfg: ([], {}))
    monkeypatch.setattr(pp, "build_commands",
                        lambda _root, _out, _cfg: [(step, ["python", "-c", "x"])])
    monkeypatch.setattr(pp.subprocess, "run", timeout)
    ctx = RunContext(data_root=pp.PROJECT_ROOT / "data",
                     out_root=tmp_path / "out", config=_cfg())
    result = pp.MODULE.run(ctx, "demo")
    assert not result.ok
    assert "excedió" in result.error
    assert "demasiado lento" in result.error


def test_success_without_output_is_not_accepted(tmp_path: Path, monkeypatch):
    class Proc:
        returncode = 0
        stdout = "ok"
        stderr = ""

    result = _single_step_run(tmp_path, monkeypatch, Proc())
    assert not result.ok
    assert "no produjo sus salidas" in result.error
    assert "pocket_pipeline_fake_output.tsv" in result.error
