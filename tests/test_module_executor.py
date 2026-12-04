"""Pruebas del ejecutor del DAG (``modules.executor``).

No dependen de ``data/`` ni de binarios externos: usan un registro sintético y
módulos falsos. La única prueba contra el DAG real comprueba que ``annotation``
no se ejecuta sin FASTA y que no se toca el disco.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

import modules.executor as executor
from modules.artifacts import ArtifactRegistry, ArtifactSpec
from modules.base import Module, ModuleResult
from modules.dag import DAG, UnknownModuleError, build_dag


# ---------------------------------------------------------------------------
# Utilidades de prueba
# ---------------------------------------------------------------------------
def _dag(modules, specs) -> DAG:
    return DAG(modules, registry=ArtifactRegistry(specs))


def _artifact(artifact_id: str, template: str, producer: str | None = None,
              *, kind: str = "derived", required: bool = True) -> ArtifactSpec:
    return ArtifactSpec(artifact_id, template, producer, required,
                        kind=kind)


def _producer(module_id: str, *, order: int = 1, payload: str = "x",
              produces: tuple[str, ...] | None = None) -> tuple[Module, list]:
    calls: list[str] = []
    artifact = produces or (f"{module_id}_out",)

    def run(ctx, genome):
        calls.append(module_id)
        path = ctx.out_root / module_id / f"{genome}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(payload, encoding="utf-8")
        return ModuleResult(module_id, True,
                            outputs={artifact[0]: path},
                            metrics={"wrote": payload})

    return Module(id=module_id, name=module_id, summary="falso", order=order,
                  produces=artifact, input_kind="genome", run_fn=run), calls


@pytest.fixture(scope="module")
def real_dag() -> DAG:
    return build_dag()


# ---------------------------------------------------------------------------
# dry_run: planifica y nunca ejecuta ni escribe
# ---------------------------------------------------------------------------
def test_dry_run_no_ejecuta_ni_escribe(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    (data / "marcador.txt").write_text("no tocar", encoding="utf-8")
    out = tmp_path / "out"
    module, calls = _producer("a")
    dag = _dag([module], [_artifact("a_out", "a/{genome}.tsv", "a")])

    before = sorted(str(p.relative_to(data)) for p in data.rglob("*"))
    report = executor.execute("g1", data, out, dag=dag, dry_run=True)
    after = sorted(str(p.relative_to(data)) for p in data.rglob("*"))

    assert calls == []
    assert before == after
    assert not out.exists()
    assert report.status == executor.PLANNED
    assert report.dry_run is True
    assert report.modules[0].status == executor.PLANNED
    assert report.modules[0].dag_status == "ready"
    # El informe es serializable y trae las claves pedidas.
    payload = report.as_dict()
    for key in ("status", "elapsed", "outputs", "skip_reason", "benchmark"):
        assert key in payload
    json.dumps(payload)


def test_dry_run_planifica_pero_no_ejecuta_modulos_reales(
        tmp_path: Path, real_dag: DAG) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    report = executor.execute("nuevo_genoma", data, out, dag=real_dag,
                              dry_run=True)
    assert report.status == executor.PLANNED
    assert not out.exists()
    assert all(m.status in {executor.PLANNED, executor.SKIPPED,
                            executor.BLOCKED} for m in report.modules)
    # annotation está listo en el plan, pero no corrió.
    annotation = next(m for m in report.modules if m.module == "annotation")
    assert annotation.status == executor.PLANNED


# ---------------------------------------------------------------------------
# Ejecución con registro sintético
# ---------------------------------------------------------------------------
def test_modulo_falso_se_ejecuta_y_publica(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    calls: list[str] = []

    def run_a(ctx, genome):
        calls.append("a")
        path = ctx.out_root / "a" / f"{genome}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("A\n", encoding="utf-8")
        return ModuleResult("a", True, outputs={"a_out": path})

    def run_b(ctx, genome):
        calls.append("b")
        source = ctx.data_root / "a" / f"{genome}.tsv"
        assert source.exists(), source
        path = ctx.out_root / "b" / f"{genome}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(source.read_text(encoding="utf-8") + "B\n",
                        encoding="utf-8")
        return ModuleResult("b", True, outputs={"b_out": path})

    modules = [
        Module("a", "A", "", order=1, produces=("a_out",),
               input_kind="genome", run_fn=run_a),
        Module("b", "B", "", order=2, consumes=("a_out",),
               produces=("b_out",), input_kind="genome", run_fn=run_b),
    ]
    dag = _dag(modules, (
        _artifact("a_out", "a/{genome}.tsv", "a"),
        _artifact("b_out", "b/{genome}.tsv", "b"),
    ))
    report = executor.execute("g1", data, out, dag=dag)

    assert calls == ["a", "b"]
    assert report.status == "ok"
    assert report.counts[executor.DONE] == 2
    assert (data / "a" / "g1.tsv").read_text(encoding="utf-8") == "A\n"
    assert (data / "b" / "g1.tsv").read_text(encoding="utf-8") == "A\nB\n"
    assert report.outputs["a"]["a_out"].endswith("a/g1.tsv")
    assert report.benchmark["executed"] == 2
    assert report.elapsed >= 0
    json.dumps(report.as_dict())


def test_staging_no_sobrescribe_tabla_existente(tmp_path: Path) -> None:
    data = tmp_path / "data"
    existing = data / "a" / "g1.tsv"
    existing.parent.mkdir(parents=True)
    existing.write_text("ORIGINAL\n", encoding="utf-8")
    out = tmp_path / "out"
    module, calls = _producer("a", payload="NUEVO\n")
    dag = _dag([module], [_artifact("a_out", "a/{genome}.tsv", "a")])

    report = executor.execute("g1", data, out, dag=dag)

    assert calls == ["a"]
    assert existing.read_text(encoding="utf-8") == "ORIGINAL\n"
    assert report.modules[0].status == executor.DONE
    assert report.modules[0].staged["a_out"]["status"] == "kept_existing"


def test_max_modules_limita_la_ejecucion(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    modules = []
    specs = []
    calls: list[str] = []
    for index, module_id in enumerate("abc", 1):
        def run(ctx, genome, _id=module_id):
            calls.append(_id)
            path = ctx.out_root / _id / f"{genome}.tsv"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(_id, encoding="utf-8")
            return ModuleResult(_id, True, outputs={f"{_id}_out": path})
        modules.append(Module(module_id, module_id, "", order=index,
                              produces=(f"{module_id}_out",),
                              input_kind="genome", run_fn=run))
        specs.append(_artifact(f"{module_id}_out",
                               f"{module_id}/{{genome}}.tsv", module_id))
    dag = _dag(modules, specs)

    report = executor.execute("g", data, out, dag=dag, max_modules=1)

    assert calls == ["a"]
    statuses = {m.module: m.status for m in report.modules}
    assert statuses["a"] == executor.DONE
    assert statuses["b"] == executor.SKIPPED
    assert "max_modules" in report.modules[1].skip_reason


# ---------------------------------------------------------------------------
# Omisiones con motivo
# ---------------------------------------------------------------------------
def test_skip_externo_se_reporta_sin_ejecutar(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    calls: list[str] = []

    def run(ctx, genome):  # pragma: no cover - no debe llamarse
        calls.append("ext")
        return ModuleResult("ext", True)

    module = Module("ext", "Ext", "", consumes=("ext_in",),
                    input_kind="genome", run_fn=run)
    dag = _dag([module], (
        _artifact("ext_in", "ext/{genome}.tsv", kind="external"),))
    report = executor.execute("g", data, out, dag=dag)

    assert calls == []
    assert report.modules[0].status == executor.SKIPPED
    assert "externo" in (report.modules[0].skip_reason or "").lower()
    assert report.modules[0].dag_status == "skipped_external"
    assert "ext" in report.skip_reason
    assert not out.exists()


def test_skip_gold_se_reporta_sin_ejecutar(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"

    def run(ctx, genome):  # pragma: no cover - no debe llamarse
        raise AssertionError("no debe ejecutarse")

    module = Module("val", "Val", "", consumes=("gt",),
                    input_kind="genome", run_fn=run)
    dag = _dag([module], (
        _artifact("gt", "gold/{genome}.tsv", kind="gold"),))
    report = executor.execute("g", data, out, dag=dag)

    assert report.modules[0].status == executor.SKIPPED
    assert "gold" in (report.modules[0].skip_reason or "").lower()
    assert report.modules[0].dag_status == "skipped_gold"


def test_productor_fallido_bloquea_dependientes(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    calls: list[str] = []

    def fail(ctx, genome):
        calls.append("fail")
        return ModuleResult("fail", False, error="boom")

    def dependent(ctx, genome):  # pragma: no cover - no debe llamarse
        calls.append("dep")
        return ModuleResult("dep", True)

    modules = [
        Module("fail", "Fail", "", order=1, produces=("fail_out",),
               input_kind="genome", run_fn=fail),
        Module("dep", "Dep", "", order=2, consumes=("fail_out",),
               produces=("dep_out",), input_kind="genome", run_fn=dependent),
    ]
    dag = _dag(modules, (
        _artifact("fail_out", "f/{genome}.tsv", "fail"),
        _artifact("dep_out", "d/{genome}.tsv", "dep"),
    ))
    report = executor.execute("g", data, out, dag=dag)

    assert calls == ["fail"]
    assert report.modules[0].status == executor.ERROR
    assert report.modules[1].status == executor.BLOCKED
    assert "fail" in (report.modules[1].skip_reason or "")


def test_no_ejecuta_annotation_sin_fasta(tmp_path: Path, real_dag: DAG) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    before = sorted(str(p.relative_to(data)) for p in data.rglob("*"))

    report = executor.execute("nuevo_genoma", data, out,
                              module_ids=["annotation"], dag=real_dag)

    assert report.modules[0].module == "annotation"
    assert report.modules[0].status == executor.SKIPPED
    assert "fasta" in (report.modules[0].skip_reason or "").lower()
    assert report.outputs == {}
    assert not out.exists()
    assert sorted(str(p.relative_to(data)) for p in data.rglob("*")) == before


def test_find_fasta_encuentra_raw_comprimido(tmp_path: Path) -> None:
    data = tmp_path / "data"
    raw = data / "raw"
    raw.mkdir(parents=True)
    fasta = raw / "g1_genomic.fna.gz"
    fasta.write_bytes(gzip.compress(b">c1\nATGAAATAA\n"))

    found = executor.find_fasta("g1", data)
    assert found == fasta

    module = Module("reader", "Reader", "", input_kind="fasta",
                    run_fn=lambda ctx, inputs: ModuleResult("reader", True))
    inputs, reason, detail = executor.resolve_inputs(
        module, "g1", data, tmp_path / "out")
    assert reason is None
    assert inputs and inputs[0][0] == "g1.fna"
    assert inputs[0][1] == b">c1\nATGAAATAA\n"
    assert detail["path"] == str(fasta)


# ---------------------------------------------------------------------------
# Entradas por tipo
# ---------------------------------------------------------------------------
def test_entrada_proteins_se_lee_del_artefacto(tmp_path: Path) -> None:
    data = tmp_path / "data"
    faa = data / "annotations_ab_initio" / "g1" / "proteins.faa"
    faa.parent.mkdir(parents=True)
    faa.write_text(">p1 proteína\nMKV\n>p2\nAAA\n", encoding="utf-8")
    out = tmp_path / "out"
    seen: list = []

    def run(ctx, inputs):
        seen.append(inputs)
        return ModuleResult("prot", True)

    module = Module("prot", "Prot", "", input_kind="proteins", run_fn=run)
    dag = _dag([module], [])
    report = executor.execute("g1", data, out, dag=dag)

    assert report.modules[0].status == executor.DONE
    assert seen == [[{"id": "p1", "aa": "MKV"}, {"id": "p2", "aa": "AAA"}]]


def test_modulo_structure_no_corre_sin_estructura(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    calls: list[int] = []

    def run(ctx, inputs):
        calls.append(len(inputs))
        path = ctx.out_root / "s" / "pockets.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("pocket\n", encoding="utf-8")
        return ModuleResult("s", True, outputs={"s_out": path})

    module = Module("s", "S", "", produces=("s_out",),
                    input_kind="structure", run_fn=run)
    dag = _dag([module], [_artifact("s_out", "s/{genome}.tsv", "s")])

    missing = executor.execute("g", data, out, dag=dag)
    assert calls == []
    assert missing.modules[0].status == executor.SKIPPED
    assert "estructura" in (missing.modules[0].skip_reason or "").lower()
    assert not out.exists()

    structures = data / "metabolism" / "targets" / "structures"
    structures.mkdir(parents=True)
    (structures / "p1.pdb").write_text("ATOM\n", encoding="utf-8")
    present = executor.execute("g", data, out, dag=dag)
    assert present.modules[0].status == executor.DONE
    assert calls == [1]


# ---------------------------------------------------------------------------
# Selección de módulos y serialización
# ---------------------------------------------------------------------------
def test_module_ids_no_bloquea_si_el_artefacto_ya_existe(tmp_path: Path) -> None:
    data = tmp_path / "data"
    upstream = data / "a" / "g.tsv"
    upstream.parent.mkdir(parents=True)
    upstream.write_text("A\n", encoding="utf-8")
    out = tmp_path / "out"
    calls: list[str] = []

    def run_b(ctx, genome):
        calls.append("b")
        path = ctx.out_root / "b" / f"{genome}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("B\n", encoding="utf-8")
        return ModuleResult("b", True, outputs={"b_out": path})

    modules = [
        Module("a", "A", "", order=1, produces=("a_out",),
               input_kind="genome", run_fn=lambda ctx, g: ModuleResult("a", True)),
        Module("b", "B", "", order=2, consumes=("a_out",),
               produces=("b_out",), input_kind="genome", run_fn=run_b),
    ]
    dag = _dag(modules, (
        _artifact("a_out", "a/{genome}.tsv", "a"),
        _artifact("b_out", "b/{genome}.tsv", "b"),
    ))
    report = executor.execute("g", data, out, module_ids=["b"], dag=dag)

    assert calls == ["b"]
    assert report.status == "ok"
    assert [m.module for m in report.modules] == ["b"]


def test_module_ids_faltante_bloquea_sin_ejecutar_productor(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    calls: list[str] = []

    def run_a(ctx, genome):  # pragma: no cover - no debe llamarse
        calls.append("a")
        return ModuleResult("a", True)

    modules = [
        Module("a", "A", "", order=1, produces=("a_out",),
               input_kind="genome", run_fn=run_a),
        Module("b", "B", "", order=2, consumes=("a_out",),
               input_kind="genome",
               run_fn=lambda ctx, g: ModuleResult("b", True)),
    ]
    dag = _dag(modules, (
        _artifact("a_out", "a/{genome}.tsv", "a"),))
    report = executor.execute("g", data, out, module_ids=["b"], dag=dag)

    assert calls == []
    assert report.modules[0].module == "b"
    assert report.modules[0].status == executor.BLOCKED
    assert "a" in (report.modules[0].skip_reason or "")


def test_module_desconocido(tmp_path: Path, real_dag: DAG) -> None:
    data = tmp_path / "data"
    data.mkdir()
    with pytest.raises(UnknownModuleError):
        executor.execute("g", data, tmp_path / "out", module_ids=["no_existe"],
                         dag=real_dag, dry_run=True)


def test_informe_serializa_metricas_raras(tmp_path: Path) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"

    def run(ctx, genome):
        path = ctx.out_root / "x" / f"{genome}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("x", encoding="utf-8")
        return ModuleResult("x", True, outputs={"x_out": path},
                            metrics={"path": path, "nan": float("nan"),
                                     "conjunto": {"a", "b"}})

    module = Module("x", "X", "", produces=("x_out",),
                    input_kind="genome", run_fn=run)
    dag = _dag([module], [_artifact("x_out", "x/{genome}.tsv", "x")])
    report = executor.execute("g", data, out, dag=dag)

    payload = json.loads(json.dumps(report.as_dict()))
    metrics = payload["modules"][0]["metrics"]
    assert metrics["path"].endswith("x/g.tsv")
    assert metrics["nan"] is None
    assert sorted(metrics["conjunto"]) == ["a", "b"]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def test_cli_dry_run_escribe_json_y_no_toca_out(
        tmp_path: Path, monkeypatch, capsys) -> None:
    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    module, _calls = _producer("a")
    dag = _dag([module], [_artifact("a_out", "a/{genome}.tsv", "a")])
    monkeypatch.setattr(executor, "build_dag", lambda: dag)

    code = executor.main([
        "--genome", "g1", "--data-root", str(data), "--out", str(out),
        "--dry-run", "--quiet",
    ])

    captured = capsys.readouterr()
    payload = json.loads(captured.out)
    assert code == 0
    assert payload["status"] == executor.PLANNED
    assert payload["dry_run"] is True
    assert not out.exists()


def test_find_fasta_encuentra_genoma_de_referencia(tmp_path: Path) -> None:
    data = tmp_path / "data"
    ref = data / "reference_genomes" / "ctrachomatis"
    ref.mkdir(parents=True)
    fasta = ref / "ctrachomatis_genomic.fna.gz"
    fasta.write_bytes(gzip.compress(b">c1\nATGAAATAA\n"))

    assert executor.find_fasta("ctrachomatis", data) == fasta
    inputs, reason, detail = executor.resolve_inputs(
        Module("reader", "Reader", "", input_kind="fasta",
               run_fn=lambda ctx, inputs: ModuleResult("reader", True)),
        "ctrachomatis", data, tmp_path / "out")
    assert reason is None
    assert inputs and inputs[0][0] == "ctrachomatis.fna"
    assert detail["path"] == str(fasta)


def test_modulo_con_genome_status_falso_se_omite_no_falla(tmp_path: Path) -> None:
    from modules.base import ModuleStatus

    data = tmp_path / "data"
    data.mkdir()
    out = tmp_path / "out"
    calls: list[str] = []

    def run(ctx, genome):  # pragma: no cover - no debe ejecutarse
        calls.append(genome)
        return ModuleResult("tabla", True)

    module = Module("tabla", "Tabla", "", order=1,
                    produces=("tabla_out",), input_kind="genome",
                    run_fn=run,
                    genome_status_fn=lambda root, genome: ModuleStatus(
                        False, (f"Sin tabla para {genome}.",)))
    dag = _dag([module], (_artifact("tabla_out", "tabla/{genome}.tsv",
                                    "tabla"),))
    report = executor.execute("ctrachomatis", data, out, dag=dag)

    assert calls == []
    assert report.modules[0].status == executor.SKIPPED
    assert "Sin tabla para ctrachomatis" in (report.modules[0].skip_reason or "")
