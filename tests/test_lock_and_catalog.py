"""Lock de dependencias y botón/descarga del catálogo (terceros)."""
from __future__ import annotations

import importlib.util
import re
import subprocess
from pathlib import Path

from webapp import doctor, repair, status_view

ROOT = Path(__file__).resolve().parents[1]


def _normalise(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def test_requirements_lock_is_pinned_and_covers_direct_dependencies():
    lock = (ROOT / "requirements-lock.txt").read_text(encoding="utf-8")
    rows = {}
    for line in lock.splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        assert "==" in line, f"sin versión exacta: {line}"
        name, version = line.split("==", 1)
        assert version and not any(c in version for c in "<>~")
        rows[_normalise(name)] = version
    assert len(rows) == len({name for name in rows})
    direct = []
    for line in (ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or line.startswith("-"):
            continue
        direct.append(_normalise(re.match(r"[A-Za-z0-9_.-]+", line).group(0)))
    missing = [name for name in direct if name not in rows]
    assert not missing, f"faltan en el lock: {missing}"
    assert len(rows) > 40


def test_lock_generator_check():
    spec = importlib.util.spec_from_file_location(
        "lock_requirements", ROOT / "tools" / "lock_requirements.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    generated = module.build(ROOT / "requirements.txt")
    assert "requirements-lock.txt" in generated
    assert sum(1 for line in generated.splitlines()
               if "==" in line and not line.startswith("#")) > 40


def test_catalog_script_exists_and_is_linux_only():
    script = ROOT / "scripts" / "download_catalog.sh"
    text = script.read_text(encoding="utf-8")
    assert "--yes" in text and "--dry-run" in text
    assert "uname -s" in text and "Linux" in text
    assert "orchestrator.py" in text
    assert "20 GB" in text or ">20 GB" in text
    result = subprocess.run(["bash", "-n", str(script)], capture_output=True,
                            text=True)
    assert result.returncode == 0, result.stderr


def test_config_is_portable(tmp_path):
    from scripts.lib import io

    cfg = tmp_path / "config.yaml"
    cfg.write_text("project_root: /ruta/que/no/existe\n", encoding="utf-8")
    loaded = io.read_config(str(cfg))
    assert Path(loaded["project_root"]).resolve() == ROOT.resolve()


def test_doctor_and_repair_expose_catalog(tmp_path):
    checks = doctor.run_checks(tmp_path / "data", tmp_path / "out")
    catalog = next(check for check in checks if check.id == "data.catalog")
    assert catalog.status == "missing"
    assert "download_catalog.sh" in catalog.fix
    action = repair.action_for_check(catalog)
    assert action is not None and action.kind == "terminal"
    assert action.command[-1].endswith("download_catalog.sh")

    annotations = next(check for check in checks
                       if check.id == "data.annotations")
    action = repair.action_for_check(annotations)
    assert action is not None and action.kind == "terminal"
    assert any("01_annotate_batch.py" in part for part in action.command)


def test_catalog_button_command_and_warning():
    command = status_view._catalog_command()
    assert command[0] == "bash"
    assert Path(command[1]).name == "download_catalog.sh"
    assert "Linux" in status_view.CATALOG_NOTE
    assert "20 GB" in status_view.CATALOG_LABEL or "20 GB" in status_view.CATALOG_NOTE
    assert "redistribuye" in status_view.CONFIRM_CATALOG_LABEL


def test_installer_supports_locked_flag():
    text = (ROOT / "install.sh").read_text(encoding="utf-8")
    assert "--locked" in text
    assert "requirements-lock.txt" in text
