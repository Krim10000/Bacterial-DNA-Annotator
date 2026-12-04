"""Pruebas offline de `webapp/doctor.py` (diagnóstico de instalación).

No usan red, no ejecutan el pipeline y no importan dependencias de la app: el
doctor debe funcionar con el intérprete del sistema y responder «qué falta y
cómo se arregla» sin lanzar excepciones.
"""
from __future__ import annotations

import dataclasses
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from webapp import doctor  # noqa: E402

# Archivos de datos mínimos que el doctor considera «instalados».
DATA_FILES = (
    "db/swissprot.dmnd",
    "metabolism/rhea2uniprot_sprot.tsv",
    "reactions/tsv/rhea2ec.tsv",
    "models/ORCA_RFC_model_1_4_0.pkl.gz",
    "labels/external/go/go.obo",
    "regulondb/gt/promoter_pwms.tsv",
    "complexes/model_k12.json",
    "kegg/pathway_reactions.tsv",
    "db/pfam/Pfam-A.hmm",
    "annotations_ab_initio/batch_summary.json",
)

PROJECT_MARKERS = (
    "install.sh",
    "requirements-annotator.txt",
    "pyproject.toml",
    "webapp/app.py",
)

LAYER_SCRIPTS = (
    "scripts/membrane/03_annotate_membrane.py",
    "scripts/complexes/build_candidates.py",
    "scripts/regulation/13_build_regulon.py",
)


# --------------------------------------------------------------------------
# Utilidades de las pruebas
# --------------------------------------------------------------------------
def _write(path: Path, content: bytes = b"x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(content)
    return path


def _fake_manifest(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict:
    """Manifiesto hermético: un panel HMMER (con press) y uno Infernal (sin press)."""
    manifest = {
        "schema": 1,
        "panels": [
            {
                "id": "panel_fake",
                "source": "panel_fake.hmm.gz",
                "target": "db/pfam/panel_fake.hmm",
                "format": "hmmer3",
                "press": True,
                "models": 3,
                "sha256": "0" * 64,
                "bytes": 10,
            },
            {
                "id": "rfam_fake",
                "source": "rfam_fake.cm.gz",
                "target": "rfam_models/rfam_fake.cm",
                "format": "infernal_cm",
                "press": False,
                "sha256": "1" * 64,
                "bytes": 10,
            },
        ],
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(manifest), encoding="utf-8")
    monkeypatch.setattr(doctor, "PANELS_MANIFEST", path)
    return manifest


def _hermetic_project(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> tuple[Path, Path, Path]:
    """Proyecto falso cuya raíz se puede comprobar sin tocar el repositorio real."""
    project = tmp_path / "proyecto"
    for rel in PROJECT_MARKERS + LAYER_SCRIPTS:
        _write(project / rel)
    (project / "logs").mkdir(parents=True, exist_ok=True)
    data = project / "data"
    out = project / "out"
    data.mkdir(exist_ok=True)
    out.mkdir(exist_ok=True)
    monkeypatch.setattr(doctor, "PROJECT_ROOT", project)
    monkeypatch.setattr(doctor, "DEFAULT_DATA_ROOT", data)
    monkeypatch.setattr(doctor, "DEFAULT_OUT_ROOT", out)
    return project, data, out


def _fill_data(data: Path, manifest: dict) -> None:
    """Crea los datos mínimos (archivos, conteos y paneles) en una raíz vacía."""
    for rel in DATA_FILES:
        _write(data / rel)
    taxonomy = data / "taxonomy" / "full"
    taxonomy.mkdir(parents=True, exist_ok=True)
    for index in range(3):
        _write(taxonomy / f"genoma_{index}.json", b"{}")
    regulation = data / "regulation"
    regulation.mkdir(parents=True, exist_ok=True)
    for index in range(2):
        (regulation / f"genoma_{index}").mkdir()
    raw = data / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    _write(raw / "GCF_test_genomic.fna.gz")
    afdb = data / "metabolism" / "targets" / "afdb25k"
    afdb.mkdir(parents=True, exist_ok=True)
    for index in range(2):
        _write(afdb / f"ACC{index}.pdb")
    for panel in manifest["panels"]:
        target = _write(data / panel["target"], b"HMM")
        if panel.get("press"):
            for suffix in (".h3f", ".h3i", ".h3m", ".h3p"):
                _write(target.with_name(target.name + suffix), b"idx")


def _all_modules_present(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(doctor.importlib.util, "find_spec", lambda name, package=None: object())


def _which_all_present(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(doctor.shutil, "which", lambda name: f"/usr/bin/{name}")


def _which_none(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(doctor.shutil, "which", lambda name: None)


def _by_id(checks: list[doctor.Check]) -> dict[str, doctor.Check]:
    return {check.id: check for check in checks}


# --------------------------------------------------------------------------
# API y modelo de datos
# --------------------------------------------------------------------------
def test_check_es_dataclass_inmutable():
    check = doctor.Check("x", "Entorno", "etiqueta", "ok", True)
    with pytest.raises(dataclasses.FrozenInstanceError):
        check.status = "missing"  # type: ignore[misc]
    assert set(check.__dataclass_fields__) == {
        "id",
        "category",
        "label",
        "status",
        "required",
        "detail",
        "fix",
    }


def test_summary_cuenta_estados():
    checks = [
        doctor.Check("a", "Entorno", "a", "ok", True),
        doctor.Check("b", "Datos", "b", "missing", True),
        doctor.Check("c", "Datos", "c", "missing", False),
        doctor.Check("d", "Datos", "d", "optional", False),
        doctor.Check("e", "Datos", "e", "warn", False),
    ]
    assert doctor.summary(checks) == {
        "ok": 1,
        "missing": 2,
        "optional": 1,
        "warn": 1,
        "error": 0,
        "total": 5,
        "required_missing": 1,
    }
    assert doctor.summary([])["total"] == 0


def test_run_checks_con_data_root_inexistente_no_lanza(tmp_path):
    checks = doctor.run_checks(
        data_root=tmp_path / "no" / "existe",
        out_root=tmp_path / "tampoco",
    )
    assert checks
    assert doctor.summary(checks)["total"] == len(checks)
    assert all(check.status in doctor.STATUSES for check in checks)


# --------------------------------------------------------------------------
# Datos y paneles
# --------------------------------------------------------------------------
def test_data_root_vacio_reporta_faltantes_con_arreglo(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)

    checks = doctor.run_checks(data_root=data, out_root=out)
    data_checks = [check for check in checks if check.category == "Datos"]
    assert data_checks, "el doctor debe comprobar los datos del proyecto"
    for check in data_checks:
        assert check.status == "missing", check.id
        assert check.fix, f"{check.id} sin comando de arreglo"
        assert check.required is False

    panel_checks = [check for check in checks if check.id.startswith("panel.")]
    assert len(panel_checks) == 2
    for check in panel_checks:
        assert check.status == "missing"
        assert "webapp.setup_data" in check.fix and "--panels" in check.fix


def test_datos_fake_completos_quedan_ok(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    manifest = _fake_manifest(tmp_path, monkeypatch)
    _fill_data(data, manifest)

    checks = _by_id(doctor.run_checks(data_root=data, out_root=out))
    for check_id in (
        "data.swissprot",
        "data.rhea",
        "data.orca_model",
        "data.go",
        "data.promoter_pwms",
        "data.complexes_model",
        "data.taxonomy",
        "data.regulation",
        "data.afdb25k",
    ):
        assert checks[check_id].status == "ok", checks[check_id]
    assert checks["data.taxonomy"].detail == "3 genomas"
    assert checks["data.regulation"].detail == "2 genomas"
    assert checks["data.afdb25k"].detail == "2 estructuras PDB"
    assert checks["panel.panel_fake"].status == "ok"
    assert checks["panel.rfam_fake"].status == "ok"


def test_panel_sin_presionar_avisa_con_hmmpress(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    manifest = _fake_manifest(tmp_path, monkeypatch)
    target = _write(data / manifest["panels"][0]["target"], b"HMM")
    _write(target.with_name(target.name + ".h3f"), b"idx")  # falta .h3m

    checks = _by_id(doctor.run_checks(data_root=data, out_root=out))
    check = checks["panel.panel_fake"]
    assert check.status == "warn"
    assert check.required is False
    assert "sin presionar" in check.detail
    assert "hmmpress -f" in check.fix


def test_manifiesto_roto_no_lanza(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    bad = tmp_path / "manifest_roto.json"
    bad.write_text("{ esto no es json", encoding="utf-8")
    monkeypatch.setattr(doctor, "PANELS_MANIFEST", bad)

    checks = doctor.run_checks(data_root=data, out_root=out)
    manifest_checks = [check for check in checks if check.id.startswith("panels.")]
    assert manifest_checks
    assert all(check.status in ("warn", "error") for check in manifest_checks)
    assert all(check.fix for check in manifest_checks)


# --------------------------------------------------------------------------
# Binarios y paquetes (sin tocar el sistema: se parchean los detectores)
# --------------------------------------------------------------------------
def test_binarios_ausentes_se_reportan_sin_fallar(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)
    _which_none(monkeypatch)

    checks = doctor.run_checks(data_root=data, out_root=out)
    tool_checks = [c for c in checks if c.category in ("Anotación", "Estructura", "Benchmark")]
    assert len(tool_checks) == 12
    for check in tool_checks:
        assert check.status == "missing", check.id
        assert check.required is False
        assert check.fix, f"{check.id} sin comando de arreglo"


def test_binarios_parciales_which(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)

    def fake_which(name: str) -> str | None:
        return "/usr/bin/hmmer" if name in ("hmmscan", "hmmsearch", "hmmpress") else None

    monkeypatch.setattr(doctor.shutil, "which", fake_which)
    checks = _by_id(doctor.run_checks(data_root=data, out_root=out))
    assert checks["tool.hmmscan"].status == "ok"
    assert checks["tool.hmmpress"].detail == "/usr/bin/hmmer"
    assert checks["tool.diamond"].status == "missing"
    assert checks["tool.fastani"].status == "missing"


def test_paquete_obligatorio_ausente_es_missing_required(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)
    monkeypatch.setattr(
        doctor.importlib.util,
        "find_spec",
        lambda name, package=None: None if name == "streamlit" else object(),
    )
    checks = _by_id(doctor.run_checks(data_root=data, out_root=out))
    streamlit = checks["pkg.streamlit"]
    assert streamlit.status == "missing"
    assert streamlit.required is True
    assert streamlit.fix == "bash install.sh"
    assert doctor.summary(list(checks.values()))["required_missing"] == 1


def test_paquetes_opcionales_ausentes_son_optional(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)
    opcionales = {"torch", "esm", "RNA", "enzymm", "pyjess"}
    monkeypatch.setattr(
        doctor.importlib.util,
        "find_spec",
        lambda name, package=None: None if name in opcionales else object(),
    )
    checks = _by_id(doctor.run_checks(data_root=data, out_root=out))
    for check_id in ("pkg.esm2", "pkg.viennarna", "pkg.enzymm", "pkg.pyjess"):
        assert checks[check_id].status == "optional", check_id
        assert checks[check_id].required is False
        assert checks[check_id].fix
    assert doctor.summary(list(checks.values()))["required_missing"] == 0


# --------------------------------------------------------------------------
# Entorno completo (proyecto, paquetes, binarios y datos falsos)
# --------------------------------------------------------------------------
def _full_environment(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    manifest = _fake_manifest(tmp_path, monkeypatch)
    _fill_data(data, manifest)
    _all_modules_present(monkeypatch)
    _which_all_present(monkeypatch)
    return data, out


def test_entorno_completo_sin_faltantes(tmp_path, monkeypatch):
    data, out = _full_environment(tmp_path, monkeypatch)
    checks = doctor.run_checks(data_root=data, out_root=out)
    result = doctor.summary(checks)
    assert result["missing"] == 0
    assert result["required_missing"] == 0
    assert result["error"] == 0
    # Solo quedan avisos no bloqueantes (intérprete/venv y cwd de la prueba).
    assert all(check.status in ("ok", "warn") for check in checks)
    for check in checks:
        if check.status != "ok":
            assert check.fix, f"{check.id} sin arreglo"


# --------------------------------------------------------------------------
# Auditorías (evidencia precalculada y salidas)
# --------------------------------------------------------------------------
def test_auditorias_sin_evidencia_avisan_sin_bloquear(tmp_path, monkeypatch):
    data, out = _full_environment(tmp_path, monkeypatch)
    checks = doctor.run_checks(data_root=data, out_root=out)
    audits = [check for check in checks if check.category == "Auditorías"]
    assert audits
    ids = {check.id for check in audits}
    assert {"audit.channel_evidence", "audit.channel_genomes",
            "audit.metabolic_outputs", "audit.autopoiesis_outputs"} <= ids
    assert all(check.status == "warn" for check in audits)
    assert all(check.fix for check in audits)
    result = doctor.summary(checks)
    assert result["required_missing"] == 0
    assert result["missing"] == 0


def test_auditorias_con_evidencia_ok(tmp_path, monkeypatch):
    data, out = _full_environment(tmp_path, monkeypatch)
    channel = out / "channel_evidence"
    (channel / "ecoli_k12").mkdir(parents=True)
    (channel / "ecoli_k12" / "domains.tsv").write_text(
        "protein_id\tgene_id\tdomain\tevalue\tprofile\tsource\n",
        encoding="utf-8")
    (channel / "expected_domains.tsv").write_text(
        "rhea\tdomain\tn_refs\tn_support\tsupport\tsource\n"
        "RHEA:1\tDFP\t2\t2\t1.0\tpanel\n", encoding="utf-8")
    (out / "metabolic_completeness_audit" / "ecoli_k12").mkdir(parents=True)
    (out / "metabolic_completeness_audit" / "ecoli_k12" / "x.tsv").write_text(
        "x\n", encoding="utf-8")
    (out / "autopoiesis_audit" / "ecoli_k12").mkdir(parents=True)
    (out / "autopoiesis_audit" / "ecoli_k12" / "y.tsv").write_text(
        "y\n", encoding="utf-8")
    checks = _by_id(doctor.run_checks(data_root=data, out_root=out))
    for check_id in ("audit.channel_evidence", "audit.channel_genomes",
                     "audit.metabolic_outputs", "audit.autopoiesis_outputs"):
        assert checks[check_id].status == "ok", check_id


# --------------------------------------------------------------------------
# CLI
# --------------------------------------------------------------------------
def test_json_serializable(tmp_path):
    """Los diccionarios que publica el CLI se pueden serializar y releer."""
    checks = doctor.run_checks(data_root=tmp_path / "data", out_root=tmp_path / "out")
    payload = {
        "environment": doctor._environment(tmp_path / "data", tmp_path / "out"),
        "summary": doctor.summary(checks),
        "checks": [dataclasses.asdict(check) for check in checks],
    }
    text = json.dumps(payload, ensure_ascii=False)
    decoded = json.loads(text)
    assert decoded["summary"]["total"] == len(decoded["checks"]) == len(checks)
    assert "python_version" in decoded["environment"]
    for item in decoded["checks"]:
        assert set(item) == {"id", "category", "label", "status", "required", "detail", "fix"}
        assert item["status"] in doctor.STATUSES


def test_json_cli_parseable(tmp_path, capsys):
    rc = doctor.main(
        [
            "--json",
            "--data-root",
            str(tmp_path / "data"),
            "--out-root",
            str(tmp_path / "out"),
        ]
    )
    stdout = capsys.readouterr().out
    assert rc == 0
    payload = json.loads(stdout)
    assert payload["checks"]
    assert payload["summary"]["total"] == len(payload["checks"])
    assert payload["environment"]["python_version"]
    assert "summary" in payload and "checks" in payload
    assert "environment" in payload


def test_quiet_no_imprime_nada(tmp_path, capsys):
    rc = doctor.main(
        [
            "--json",
            "--quiet",
            "--data-root",
            str(tmp_path / "data"),
            "--out-root",
            str(tmp_path / "out"),
        ]
    )
    captured = capsys.readouterr()
    assert rc == 0
    assert captured.out == ""
    assert captured.err == ""


def test_strict_codigos_de_salida(tmp_path, monkeypatch):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)
    _all_modules_present(monkeypatch)
    _which_all_present(monkeypatch)

    # Sin datos del catálogo no hay requisitos obligatorios ausentes (la app
    # degrada); las carpetas nuevas cuentan como creables.
    missing_data = tmp_path / "sin_datos"
    missing_out = tmp_path / "sin_out"
    assert doctor.main(["--quiet", "--data-root", str(missing_data), "--out-root", str(missing_out)]) == 0
    # Un requisito obligatorio ausente (p. ej. scripts de una instalación
    # incompleta) sí hace fallar --strict.
    monkeypatch.setattr(
        doctor, "_check_scripts",
        lambda: [doctor.Check("scripts.fake", "Scripts", "script obligatorio",
                              "missing", True, "falta", "git clone")])
    assert doctor.main(
        ["--strict", "--quiet", "--data-root", str(missing_data), "--out-root", str(missing_out)]
    ) == 1


def test_strict_ok_con_entorno_completo(tmp_path, monkeypatch):
    data, out = _full_environment(tmp_path, monkeypatch)
    assert doctor.main(["--strict", "--quiet", "--data-root", str(data), "--out-root", str(out)]) == 0


def test_error_interno_da_codigo_1(tmp_path, monkeypatch):
    def boom():
        raise RuntimeError("fallo simulado")

    monkeypatch.setattr(doctor, "_check_environment", boom)
    checks = doctor.run_checks(data_root=tmp_path / "d", out_root=tmp_path / "o")
    internal = [check for check in checks if check.status == "error"]
    assert internal and internal[0].id == "internal.entorno"
    assert internal[0].fix
    rc = doctor.main(
        ["--quiet", "--data-root", str(tmp_path / "d"), "--out-root", str(tmp_path / "o")]
    )
    assert rc == 1


def test_brief_no_lista_filas_ok(tmp_path, monkeypatch, capsys):
    _project, data, out = _hermetic_project(tmp_path, monkeypatch)
    _fake_manifest(tmp_path, monkeypatch)
    full_checks = doctor.run_checks(data_root=data, out_root=out)
    ok_labels = [check.label for check in full_checks if check.status == "ok"]
    assert ok_labels

    full = doctor.render_report(full_checks)
    assert any(line.startswith("  ✅") for line in full.splitlines())

    rc = doctor.main(["--brief", "--data-root", str(data), "--out-root", str(out)])
    brief = capsys.readouterr().out
    assert rc == 0
    # Ninguna fila ✅ en modo breve; los problemas (❌) sí siguen apareciendo.
    assert not any(line.startswith("  ✅") for line in brief.splitlines())
    assert any(line.startswith("  ❌") for line in brief.splitlines())
    assert "Datos" in brief


def test_informe_completo_muestra_iconos_y_arreglos():
    checks = [
        doctor.Check("x.ok", "Entorno", "algo bien", "ok", True),
        doctor.Check(
            "x.missing",
            "Datos",
            "algo falta",
            "missing",
            False,
            "falta x",
            "bash install.sh --full",
        ),
        doctor.Check("x.warn", "Datos", "algo a medias", "warn", False, "sin presionar", "hmmpress -f x.hmm"),
        doctor.Check("x.optional", "Entorno", "opcional", "optional", False),
    ]
    report = doctor.render_report(checks, brief=False)
    assert "✅" in report and "❌" in report and "⚠️" in report
    assert "bash install.sh --full" in report
    assert "hmmpress -f x.hmm" in report
    assert "Resumen:" in report
    brief = doctor.render_report(checks, brief=True)
    assert "algo bien" not in brief
    assert "bash install.sh --full" in brief


# --------------------------------------------------------------------------
# Intérprete limpio: `python -m webapp.doctor` no debe necesitar la app
# --------------------------------------------------------------------------
def test_modulo_corre_en_subproceso(tmp_path):
    proc = subprocess.run(
        [
            sys.executable,
            "-m",
            "webapp.doctor",
            "--json",
            "--data-root",
            str(tmp_path / "data"),
            "--out-root",
            str(tmp_path / "out"),
        ],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        timeout=180,
    )
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(proc.stdout)
    assert payload["checks"]
    assert payload["summary"]["total"] == len(payload["checks"])


def test_no_importa_dependencias_pesadas(tmp_path):
    code = (
        "import sys\n"
        f"sys.path.insert(0, {str(ROOT)!r})\n"
        "antes = set(sys.modules)\n"
        "import webapp.doctor as doctor\n"
        f"doctor.run_checks(data_root={str(tmp_path / 'data')!r},"
        f" out_root={str(tmp_path / 'out')!r})\n"
        "pesados = ('streamlit', 'pandas', 'numpy', 'scipy', 'sklearn', 'torch',"
        " 'yaml', 'Bio', 'pyrodigal')\n"
        "nuevos = [name for name in pesados if name in sys.modules and name not in antes]\n"
        "print(','.join(nuevos))\n"
    )
    proc = subprocess.run(
        [sys.executable, "-c", code],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        timeout=180,
    )
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "", f"el doctor importó dependencias pesadas: {proc.stdout}"


def test_lmetalsite_model_check_reports_download_link(monkeypatch, tmp_path):
    monkeypatch.setattr(doctor, "LMETALSITE_VENDOR", tmp_path / "vendor")
    monkeypatch.setattr(doctor, "LMETALSITE_WEIGHTS", tmp_path / "weights")
    monkeypatch.setattr(doctor, "LMETALSITE_VENV", tmp_path / "venv" / "python")
    missing = doctor._lmetalsite_check()
    assert missing.status == "optional" and missing.required is False
    assert "huggingface.co/Rostlab/prot_t5_xl_uniref50" in missing.fix
    assert "docs/LMETALSITE.md" in missing.fix
    (tmp_path / "vendor").mkdir()
    (tmp_path / "weights").mkdir()
    (tmp_path / "weights" / "config.json").write_text("{}", encoding="utf-8")
    (tmp_path / "venv").mkdir()
    (tmp_path / "venv" / "python").write_text("", encoding="utf-8")
    ok = doctor._lmetalsite_check()
    assert ok.status == "ok"


def test_folding_everywhere_es_opcional(tmp_path, monkeypatch):
    monkeypatch.setattr(doctor, "FOLDING_EVERYWHERE_DIR", tmp_path)
    monkeypatch.setattr(doctor, "FOLDING_EVERYWHERE_BIN", tmp_path / "fold")
    monkeypatch.setattr(doctor, "FOLDING_EVERYWHERE_WEIGHTS",
                        tmp_path / "weights" / "pytorch_model.bin")
    monkeypatch.setattr(doctor, "FOLDING_EVERYWHERE_SIZE", 100)
    check = doctor._folding_everywhere_check()
    assert check.status == "optional" and check.required is False
    assert "install_folding_everywhere" in check.fix
    (tmp_path / "weights").mkdir()
    (tmp_path / "fold").write_bytes(b"bin")
    (tmp_path / "weights" / "pytorch_model.bin").write_bytes(b"x" * 100)
    check = doctor._folding_everywhere_check()
    assert check.status == "ok"
