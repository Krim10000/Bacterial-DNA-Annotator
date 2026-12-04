"""Pruebas offline de ``webapp.setup_data``.

No hay red ni sudo: las descargas se monkeypatchean y los paneles reales del
repositorio se instalan en directorios temporales. ``shutil.which`` se
monkeypatchea para que los resultados no dependan de las herramientas
instaladas en la máquina (hmmpress/hmmer/diamond).
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import subprocess
import urllib.error
from pathlib import Path

import pytest

from webapp import setup_data

ROOT = Path(__file__).resolve().parents[1]
PANELS_DIR = ROOT / "webapp" / "panels"


# --------------------------------------------------------------------------- #
# Utilidades de prueba
# --------------------------------------------------------------------------- #
def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_path(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gz_bytes(payload: bytes) -> bytes:
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode="wb") as fh:
        fh.write(payload)
    return buffer.getvalue()


def make_panel_pack(base: Path, *, corrupt: str | None = None,
                    evil_target: bool = False) -> Path:
    """Crea un paquete de paneles mínimo y válido (manifest + .gz)."""
    base.mkdir(parents=True, exist_ok=True)
    specs = [
        ("hmmer_demo", "hmmer_demo.hmm.gz", "db/pfam/hmmer_demo.hmm",
         "hmmer3", True, b"HMMER3/f\nNAME  demo\n//\n"),
        ("cm_demo", "cm_demo.cm.gz", "rfam_models/cm_demo.cm",
         "infernal_cm", False, b"INFERNAL1/a\nNAME demo\n//\n"),
    ]
    panels = []
    for panel_id, source, target, fmt, press, payload in specs:
        data = gz_bytes(payload)
        manifest_sha = sha256_bytes(data)
        if corrupt == panel_id:  # el archivo queda distinto al sha del manifiesto
            data = gz_bytes(payload + b"corrupto")
        (base / source).write_bytes(data)
        if evil_target and panel_id == "hmmer_demo":
            target = "../escape.hmm"
        panels.append({
            "id": panel_id,
            "source": source,
            "target": target,
            "format": fmt,
            "press": press,
            "sha256": manifest_sha,
            "bytes": len(data),
        })
    manifest = {"schema": 1, "panels": panels}
    (base / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return base


def no_hmmpress(monkeypatch) -> None:
    monkeypatch.setattr(setup_data.shutil, "which", lambda name: None)


class FakeHmmpress:
    """Simula un ``hmmpress`` disponible sin depender del sistema."""

    def __init__(self, create_indexes: bool = True) -> None:
        self.calls: list[list[str]] = []
        self.create_indexes = create_indexes

    def which(self, name: str) -> str | None:
        return "/usr/bin/hmmpress" if name == "hmmpress" else None

    def run(self, cmd, check: bool = False, **kwargs):  # noqa: ANN001, ANN003
        self.calls.append(list(cmd))
        target = Path(cmd[-1])
        if self.create_indexes and target.exists():
            for suffix in setup_data.HMMER_INDEX_SUFFIXES:
                (target.parent / (target.name + suffix)).write_bytes(b"indice")
        return subprocess.CompletedProcess(cmd, 0)


def forbid_network(monkeypatch) -> None:
    def fail(*args, **kwargs):  # noqa: ANN002, ANN003
        raise AssertionError("los paneles son offline: no debe llamarse a download()")

    monkeypatch.setattr(setup_data, "download", fail)


# --------------------------------------------------------------------------- #
# Paneles reales del repositorio
# --------------------------------------------------------------------------- #
def test_panels_real_install_offline(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    forbid_network(monkeypatch)
    data_root = tmp_path / "data"

    rc = setup_data.main(["--data-root", str(data_root), "--panels"])
    out = capsys.readouterr().out

    assert rc == 0, out
    targets = {
        "panel_focus": "db/pfam/panel_focus.hmm",
        "membrane_panel": "membrane/pfam_panel/membrane_panel.hmm",
        "rfam_ncrna": "rfam_models/bac_ncRNA.cm",
        "rfam_rrna": "rfam_models/bac_rRNA.cm",
    }
    for target in targets.values():
        path = data_root / target
        assert path.is_file(), f"falta {path}"
        assert path.stat().st_size > 0

    manifest_path = data_root / "panels_manifest.json"
    assert manifest_path.is_file()
    installed = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert installed["schema"] == 1
    assert {entry["id"] for entry in installed["panels"]} == set(targets)

    source_manifest = json.loads(
        (PANELS_DIR / "manifest.json").read_text(encoding="utf-8"))
    expected = {entry["id"]: entry for entry in source_manifest["panels"]}
    for entry in installed["panels"]:
        original = expected[entry["id"]]
        assert entry["target"] == original["target"]
        assert entry["source"] == original["source"]
        assert entry["sha256"] == original["sha256"]
        assert entry["sha256"] == sha256_path(PANELS_DIR / original["source"])
        assert entry["sha256_installed"] == sha256_path(data_root / entry["target"])
        assert entry["pressed"] is False  # sin hmmpress
        assert entry["installed_at"]
        assert "hmmscan necesita hmmer" in out

    # Los dos paneles HMMER no se presionaron; los .cm no requieren índices.
    assert not list(data_root.rglob("*.h3f"))


def test_panels_idempotent_second_run_skips(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    forbid_network(monkeypatch)
    data_root = tmp_path / "data"
    assert setup_data.main(["--data-root", str(data_root), "--panels"]) == 0
    capsys.readouterr()

    first = json.loads((data_root / "panels_manifest.json").read_text(encoding="utf-8"))
    installed_at = {entry["id"]: entry["installed_at"] for entry in first["panels"]}
    mtimes = {p: p.stat().st_mtime_ns for p in data_root.rglob("*")
              if p.is_file() and p.name != setup_data.PANELS_INSTALLED_NAME}

    def explode(*args, **kwargs):  # noqa: ANN002, ANN003
        raise AssertionError("un panel ya instalado no debe descomprimirse otra vez")

    monkeypatch.setattr(setup_data, "extract_gz", explode)
    rc = setup_data.main(["--data-root", str(data_root), "--panels"])
    out = capsys.readouterr().out

    assert rc == 0, out
    assert "ya instalado" in out
    for path, mtime in mtimes.items():
        assert path.stat().st_mtime_ns == mtime, f"se reescribió {path}"
    second = json.loads((data_root / "panels_manifest.json").read_text(encoding="utf-8"))
    assert {entry["id"]: entry["installed_at"] for entry in second["panels"]} == installed_at


def test_panels_dry_run_writes_nothing(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    forbid_network(monkeypatch)
    data_root = tmp_path / "data"
    assert not data_root.exists()

    rc = setup_data.main(["--data-root", str(data_root), "--panels", "--dry-run"])
    out = capsys.readouterr().out

    assert rc == 0, out
    assert "[dry-run]" in out
    assert "panel_focus.hmm.gz" in out
    assert not data_root.exists(), "el dry-run no debe crear data_root"
    assert not (tmp_path / "db").exists()
    assert not (tmp_path / "rfam_models").exists()


def test_panels_dry_run_detects_corrupt_package(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    forbid_network(monkeypatch)
    pack = make_panel_pack(tmp_path / "panels", corrupt="hmmer_demo")
    monkeypatch.setattr(setup_data, "PANELS_DIR", pack)

    rc = setup_data.main(["--data-root", str(tmp_path / "data"), "--panels", "--dry-run"])

    assert rc == 1
    assert "sha256 no coincide" in capsys.readouterr().out


def test_panels_only_via_only_flag(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    forbid_network(monkeypatch)
    pack = make_panel_pack(tmp_path / "panels")
    monkeypatch.setattr(setup_data, "PANELS_DIR", pack)

    rc = setup_data.main(["--data-root", str(tmp_path / "data"), "--only", "panels"])

    assert rc == 0, capsys.readouterr().out
    assert (tmp_path / "data" / "db" / "pfam" / "hmmer_demo.hmm").is_file()
    assert (tmp_path / "data" / "rfam_models" / "cm_demo.cm").is_file()


def test_panels_hmmpress_runs_for_hmmer_only(tmp_path, monkeypatch):
    fake = FakeHmmpress()
    monkeypatch.setattr(setup_data.shutil, "which", fake.which)
    monkeypatch.setattr(setup_data.subprocess, "run", fake.run)
    pack = make_panel_pack(tmp_path / "panels")
    data_root = tmp_path / "data"

    results = setup_data.install_panels(data_root, panels_dir=pack)

    assert [result.ok for result in results] == [True, True]
    assert len(fake.calls) == 1, fake.calls
    assert fake.calls[0][:2] == ["/usr/bin/hmmpress", "-f"]
    assert fake.calls[0][2].endswith("hmmer_demo.hmm")
    installed = json.loads((data_root / "panels_manifest.json").read_text(encoding="utf-8"))
    pressed = {entry["id"]: entry["pressed"] for entry in installed["panels"]}
    assert pressed == {"hmmer_demo": True, "cm_demo": False}
    assert (data_root / "db" / "pfam" / "hmmer_demo.hmm.h3f").is_file()
    assert not (data_root / "rfam_models" / "cm_demo.cm.h3f").exists()


def test_panels_continue_when_one_package_is_corrupt(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    pack = make_panel_pack(tmp_path / "panels", corrupt="hmmer_demo")
    monkeypatch.setattr(setup_data, "PANELS_DIR", pack)
    data_root = tmp_path / "data"

    rc = setup_data.main(["--data-root", str(data_root), "--panels"])
    out = capsys.readouterr().out

    assert rc == 1, out
    assert "hmmer_demo" in out and "sha256 no coincide" in out
    # El panel sano se instaló igualmente.
    assert (data_root / "rfam_models" / "cm_demo.cm").is_file()
    assert not (data_root / "db" / "pfam" / "hmmer_demo.hmm").exists()


def test_panels_reject_target_outside_data_root(tmp_path, monkeypatch, capsys):
    no_hmmpress(monkeypatch)
    pack = make_panel_pack(tmp_path / "panels", evil_target=True)
    monkeypatch.setattr(setup_data, "PANELS_DIR", pack)
    data_root = tmp_path / "data"

    rc = setup_data.main(["--data-root", str(data_root), "--panels"])

    assert rc == 1
    assert "no permitida" in capsys.readouterr().out
    assert not (tmp_path / "escape.hmm").exists()
    assert not (tmp_path / "panels" / "escape.hmm").exists()


def test_panels_force_reextracts(tmp_path, monkeypatch):
    no_hmmpress(monkeypatch)
    pack = make_panel_pack(tmp_path / "panels")
    data_root = tmp_path / "data"
    assert setup_data.install_panels(data_root, panels_dir=pack)

    calls: list[Path] = []
    real_extract = setup_data.extract_gz

    def counting(src, dest):  # noqa: ANN001
        calls.append(dest)
        return real_extract(src, dest)

    monkeypatch.setattr(setup_data, "extract_gz", counting)
    results = setup_data.install_panels(data_root, panels_dir=pack, force=True)

    assert all(result.ok for result in results)
    assert len(calls) == 2


# --------------------------------------------------------------------------- #
# Resiliencia de los recursos de red (sin red real)
# --------------------------------------------------------------------------- #
def test_swissprot_missing_diamond_continues_with_rhea_and_orca(
        tmp_path, monkeypatch, capsys):
    """Un fallo de un recurso no debe impedir los demás ni usar sys.exit."""
    data_root = tmp_path / "data"

    # 'diamond' presente pero su descarga falla (red simulada).
    def fake_which(name: str) -> str | None:
        return "/usr/bin/diamond" if name == "diamond" else None

    def fake_download(url: str, dest: Path, force: bool = False,
                      dry_run: bool = False, retries: int = 2) -> bool:
        dest = Path(dest)
        if "uniprot_sprot.fasta" in url:
            raise setup_data.SetupError("error de red simulado")
        dest.parent.mkdir(parents=True, exist_ok=True)
        if "ORCA_RFC" in url:
            with open(dest, "wb") as fh:  # archivo disperso >= mínimo
                fh.seek(setup_data.ORCA_MIN_BYTES + 1)
                fh.write(b"\0")
        else:
            dest.write_bytes(b"datos simulados")
        return True

    monkeypatch.setattr(setup_data.shutil, "which", fake_which)
    monkeypatch.setattr(setup_data, "download", fake_download)
    monkeypatch.setattr(setup_data.subprocess, "run",
                        lambda *a, **k: subprocess.CompletedProcess(a, 0))

    rc = setup_data.main(["--data-root", str(data_root), "--only", "all"])
    out = capsys.readouterr().out

    assert rc == 1, out
    # Rhea y ORCA siguen adelante pese al fallo de Swiss-Prot.
    assert (data_root / "reactions" / "tsv" / "rhea2ec.tsv").is_file()
    assert (data_root / "metabolism" / "rhea2uniprot_sprot.tsv").is_file()
    assert (data_root / "models" / "ORCA_RFC_model_1_4_0.pkl.gz").is_file()
    assert "FALLO Swiss-Prot + DIAMOND" in out
    assert "OK    Rhea" in out
    assert "OK    Modelo ORCA" in out


def test_rhea_partial_failure_reports_but_keeps_going(tmp_path, monkeypatch, capsys):
    data_root = tmp_path / "data"

    def fake_download(url: str, dest: Path, force: bool = False,
                      dry_run: bool = False, retries: int = 2) -> bool:
        dest = Path(dest)
        if "rhea2ec" in url:
            raise setup_data.SetupError("fallo simulado de rhea2ec")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"x")
        return True

    monkeypatch.setattr(setup_data.shutil, "which",
                        lambda name: "/usr/bin/diamond" if name == "diamond" else None)
    monkeypatch.setattr(setup_data, "download", fake_download)
    monkeypatch.setattr(setup_data.subprocess, "run",
                        lambda *a, **k: subprocess.CompletedProcess(a, 0))

    rc = setup_data.main(["--data-root", str(data_root), "--only", "rhea"])
    out = capsys.readouterr().out

    assert rc == 1, out
    assert (data_root / "metabolism" / "rhea2uniprot_sprot.tsv").is_file()
    assert "FALLO Rhea" in out
    assert "rhea2ec" in out


def test_download_retries_and_succeeds(tmp_path, monkeypatch):
    dest = tmp_path / "sub" / "archivo.bin"
    attempts: list[int] = []

    def flaky_urlretrieve(url: str, filename, reporthook=None):  # noqa: ANN001
        attempts.append(1)
        if len(attempts) < 3:
            raise urllib.error.URLError("red caída")
        Path(filename).write_bytes(b"contenido")

    monkeypatch.setattr(setup_data.urllib.request, "urlretrieve", flaky_urlretrieve)
    monkeypatch.setattr(setup_data.time, "sleep", lambda seconds: None)

    assert setup_data.download("https://example.invalid/x", dest, retries=2) is True
    assert len(attempts) == 3
    assert dest.read_bytes() == b"contenido"
    assert not (tmp_path / "sub" / "archivo.bin.part").exists()


def test_download_raises_setuperror_after_retries(tmp_path, monkeypatch):
    def always_fail(url: str, filename, reporthook=None):  # noqa: ANN001
        raise urllib.error.URLError("sin red")

    monkeypatch.setattr(setup_data.urllib.request, "urlretrieve", always_fail)
    monkeypatch.setattr(setup_data.time, "sleep", lambda seconds: None)

    with pytest.raises(setup_data.SetupError):
        setup_data.download("https://example.invalid/x", tmp_path / "x.bin", retries=2)


def test_dry_run_network_makes_no_requests(tmp_path, monkeypatch, capsys):
    def explode(*args, **kwargs):  # noqa: ANN002, ANN003
        raise AssertionError("dry-run no debe descargar")

    # download() sí se llama, pero en dry-run retorna antes de tocar la red.
    monkeypatch.setattr(setup_data.urllib.request, "urlretrieve", explode)
    data_root = tmp_path / "data"

    rc = setup_data.main(["--data-root", str(data_root), "--only", "all", "--dry-run"])
    out = capsys.readouterr().out

    assert rc == 0, out
    assert "[dry-run]" in out
    assert not data_root.exists()
    assert "Swiss-Prot" in out and "Rhea" in out and "ORCA" in out


# --------------------------------------------------------------------------- #
# Pfam opcional (ruta correcta bajo data_root)
# --------------------------------------------------------------------------- #
def test_pfam_installs_under_data_root(tmp_path, monkeypatch, capsys):
    fake = FakeHmmpress()
    monkeypatch.setattr(setup_data.shutil, "which", fake.which)
    monkeypatch.setattr(setup_data.subprocess, "run", fake.run)
    monkeypatch.chdir(tmp_path)  # detecta el bug de escribir ./db/pfam
    data_root = tmp_path / "data"
    pfam_dir = data_root / "db" / "pfam"
    pfam_dir.mkdir(parents=True)
    hmm_payload = b"HMMER3/f\nNAME  prueba\n//\n"
    (pfam_dir / "Pfam-A.hmm.gz").write_bytes(gz_bytes(hmm_payload))

    detail = setup_data.ensure_pfam(pfam_dir)

    assert (pfam_dir / "Pfam-A.hmm").read_bytes() == hmm_payload
    assert not (tmp_path / "db").exists(), "no debe escribir ./db/pfam en el cwd"
    assert fake.calls and fake.calls[0][:2] == ["/usr/bin/hmmpress", "-f"]
    assert "Pfam listo" in detail
    assert "Pfam-A.hmm" in capsys.readouterr().out


def test_pfam_large_path_documented_in_help(capsys):
    with pytest.raises(SystemExit) as excinfo:
        setup_data.main(["--help"])
    assert excinfo.value.code == 0
    out = capsys.readouterr().out
    assert "--pfam" in out
    assert "--panels" in out
    assert "--only" in out
    assert "db/pfam" in out


def test_only_invalid_choice_exits_2(capsys):
    with pytest.raises(SystemExit) as excinfo:
        setup_data.main(["--data-root", "x", "--only", "inventado"])
    assert excinfo.value.code == 2


# --------------------------------------------------------------------------- #
# CLI real (offline) con subprocess
# --------------------------------------------------------------------------- #
def test_module_cli_installs_panels_without_hmmer(tmp_path):
    data_root = tmp_path / "data"
    env = {
        "PATH": "",
        "HOME": str(tmp_path / "home"),
        "LANG": "C",
        "PYTHONPATH": str(ROOT),
    }
    result = subprocess.run(
        [str(Path(setup_data.sys.executable)), "-m", "webapp.setup_data",
         "--data-root", str(data_root), "--panels"],
        capture_output=True, text=True, cwd=ROOT, env=env, timeout=180,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (data_root / "db" / "pfam" / "panel_focus.hmm").is_file()
    assert (data_root / "panels_manifest.json").is_file()
    assert "hmmscan necesita hmmer" in result.stdout


def test_panels_flag_never_invokes_network_resources(tmp_path, monkeypatch, capsys):
    """Regresión: ``--panels`` sin ``--only`` debe ser SOLO paneles y offline."""
    no_hmmpress(monkeypatch)

    def explode(*args, **kwargs):  # noqa: ANN002, ANN003
        raise AssertionError("--panels no debe tocar los recursos de red")

    monkeypatch.setattr(setup_data, "ensure_swissprot", explode)
    monkeypatch.setattr(setup_data, "ensure_rhea", explode)
    monkeypatch.setattr(setup_data, "ensure_orca", explode)
    monkeypatch.setattr(setup_data, "download", explode)
    monkeypatch.setattr(setup_data.urllib.request, "urlretrieve", explode)
    data_root = tmp_path / "data"

    rc = setup_data.main(["--data-root", str(data_root), "--panels"])
    out = capsys.readouterr().out

    assert rc == 0, out
    assert "[1/1] Paneles incluidos (offline)" in out
    assert "[2/" not in out
    assert "Swiss-Prot + DIAMOND" not in out
    assert "Rhea" not in out
    assert "Modelo ORCA" not in out
    assert (data_root / "db" / "pfam" / "panel_focus.hmm").is_file()
