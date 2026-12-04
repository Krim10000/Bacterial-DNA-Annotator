"""Lanzador .desktop de doble clic."""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DESKTOP = ROOT / "Anotador ADN.desktop"
INSTALLER = ROOT / "scripts" / "install_desktop_launcher.sh"


def _field(text: str, key: str) -> str:
    prefix = f"{key}="
    return next(line[len(prefix):] for line in text.splitlines()
                if line.startswith(prefix))


def test_desktop_existe_y_es_valido():
    assert DESKTOP.is_file()
    assert DESKTOP.stat().st_mode & 0o111
    text = DESKTOP.read_text(encoding="utf-8")
    assert _field(text, "Type") == "Application"
    assert _field(text, "Terminal") == "true"
    assert _field(text, "Exec").endswith("/lanzar.sh")
    icon = Path(_field(text, "Icon"))
    assert icon.is_file() and icon.suffix == ".png"
    validate = shutil.which("desktop-file-validate")
    if validate:
        proc = subprocess.run([validate, str(DESKTOP)], capture_output=True,
                              text=True, timeout=30)
        assert proc.returncode == 0, proc.stderr


def test_installer_imprime_entrada_valida(tmp_path):
    proc = subprocess.run(["bash", str(INSTALLER), "--print"],
                          capture_output=True, text=True, timeout=30)
    assert proc.returncode == 0
    assert "[Desktop Entry]" in proc.stdout
    assert _field(proc.stdout, "Exec").startswith("/bin/bash")
    assert _field(proc.stdout, "Path") == str(ROOT)
    icon = Path(_field(proc.stdout, "Icon"))
    assert icon.is_file()
    validate = shutil.which("desktop-file-validate")
    if validate:
        candidate = tmp_path / "anotador.desktop"
        candidate.write_text(proc.stdout, encoding="utf-8")
        result = subprocess.run([validate, str(candidate)], capture_output=True,
                                text=True, timeout=30)
        assert result.returncode == 0, result.stderr
