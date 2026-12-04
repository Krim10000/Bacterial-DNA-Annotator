"""Pruebas del instalador de shell (``install.sh`` y ``lanzar.sh``).

Todo se ejecuta en modo ``--dry-run`` o en copias mínimas dentro de ``tmp_path``
con un ``HOME`` falso: no se ejecuta apt, no se instala nada y no se toca el
repositorio real.
"""
from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INSTALL = ROOT / "install.sh"
LAUNCH = ROOT / "lanzar.sh"


def run_bash(script: Path, args: list[str], *, cwd: Path | None = None,
             env: dict[str, str] | None = None, stdin=None) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["bash", str(script), *args],
        cwd=str(cwd or script.parent),
        capture_output=True, text=True, timeout=120,
        env=env, stdin=stdin,
    )


def clean_env(tmp_path: Path, *, lang: str = "C") -> dict[str, str]:
    """Entorno con HOME/XDG aislados y PATH normal (para python3)."""
    home = tmp_path / "home"
    home.mkdir(exist_ok=True)
    env = {k: v for k, v in os.environ.items() if not k.startswith("XDG_")}
    env["HOME"] = str(home)
    env["LANG"] = lang
    return env


def make_mini_repo(tmp_path: Path) -> Path:
    """Copia mínima del proyecto: solo los scripts que se prueban."""
    repo = tmp_path / "repo"
    repo.mkdir()
    shutil.copy2(INSTALL, repo / "install.sh")
    shutil.copy2(LAUNCH, repo / "lanzar.sh")
    return repo


def snapshot(directory: Path) -> set[str]:
    return {str(path.relative_to(directory)) for path in directory.rglob("*")}


# --------------------------------------------------------------------------- #
# Sintaxis y ayuda
# --------------------------------------------------------------------------- #
def test_shell_syntax():
    for script in (INSTALL, LAUNCH):
        result = subprocess.run(["bash", "-n", str(script)],
                                capture_output=True, text=True)
        assert result.returncode == 0, f"{script}: {result.stderr}"


def test_help_lists_all_flags():
    result = run_bash(INSTALL, ["--help"])
    assert result.returncode == 0, result.stderr
    out = result.stdout
    for flag in ("--full", "--with-tools", "--with-data", "--with-panels",
                 "--check", "--dry-run", "--uninstall", "--no-desktop",
                 "-h, --help"):
        assert flag in out, f"falta {flag} en --help"
    assert "Uso / Usage" in out
    assert "python3-venv" not in out  # esa ayuda aparece solo si el venv falla


def test_unknown_flag_exits_2():
    result = run_bash(INSTALL, ["--inventado"])
    assert result.returncode == 2
    assert "--inventado" in (result.stdout + result.stderr)


# --------------------------------------------------------------------------- #
# --dry-run: orden, comandos y cero efectos secundarios
# --------------------------------------------------------------------------- #
def test_dry_run_full_order_and_no_side_effects(tmp_path):
    repo = make_mini_repo(tmp_path)
    env = clean_env(tmp_path)
    before = snapshot(repo)

    result = run_bash(repo / "install.sh", ["--dry-run", "--full", "--no-desktop"],
                      cwd=repo, env=env)
    out = result.stdout
    assert result.returncode == 0, out + result.stderr
    assert "DRY RUN" in out
    assert "[dry-run]" in out

    # Orden obligatorio: venv -> pip -> herramientas -> datos -> paneles.
    index_venv = out.index("python3 -m venv")
    index_pip = out.index("pip install")
    index_tools = out.index("apt-get update")
    index_data = out.index("webapp.setup_data --data-root")
    index_panels = out.index("--only panels")
    assert index_venv < index_pip < index_tools < index_data < index_panels

    # Fases con --only explícito (aunque cambie el default de setup_data).
    data_line = next(line for line in out.splitlines()
                     if "webapp.setup_data --data-root" in line)
    assert "--only all" in data_line
    panels_line = next(line for line in out.splitlines() if "--only panels" in line)
    assert "webapp.setup_data" in panels_line

    # Los paquetes del sistema se listan, pero solo como dry-run.
    for package in ("trnascan-se", "infernal", "hmmer", "diamond-aligner",
                    "barrnap", "ncbi-blast+"):
        assert package in out
    for line in out.splitlines():
        if "apt-get install" in line:
            assert line.strip().startswith("[dry-run]"), line

    # Nada se ha creado ni modificado en el repo de prueba.
    assert snapshot(repo) == before
    for directory in (".venv", "data", "logs", "out"):
        assert not (repo / directory).exists(), f"el dry-run creó {directory}"
    assert not (Path(env["HOME"]) / ".local" / "share" / "applications").exists()


def test_dry_run_with_panels_is_offline_only(tmp_path):
    repo = make_mini_repo(tmp_path)
    env = clean_env(tmp_path)

    result = run_bash(repo / "install.sh",
                      ["--dry-run", "--with-panels", "--no-desktop"],
                      cwd=repo, env=env)
    out = result.stdout
    assert result.returncode == 0, out + result.stderr
    assert out.count("webapp.setup_data") == 1, out
    assert "--only panels" in out
    assert "--only all" not in out
    assert "apt-get" not in out
    assert "Downloading data" not in out  # no intenta Swiss-Prot/Rhea/ORCA


def test_dry_run_never_executes_sudo(tmp_path):
    """Un ``sudo`` falso en PATH no debe ejecutarse en modo prueba."""
    repo = make_mini_repo(tmp_path)
    fake_bin = tmp_path / "fakebin"
    fake_bin.mkdir()
    marker = tmp_path / "sudo-ejecutado"
    fake_sudo = fake_bin / "sudo"
    fake_sudo.write_text(f"#!/bin/sh\ntouch '{marker}'\nexit 1\n", encoding="utf-8")
    fake_sudo.chmod(0o755)
    env = clean_env(tmp_path)
    env["PATH"] = f"{fake_bin}:{os.environ.get('PATH', '')}"

    result = run_bash(repo / "install.sh", ["--dry-run", "--full", "--no-desktop"],
                      cwd=repo, env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    assert not marker.exists(), "el dry-run ejecutó sudo"


# --------------------------------------------------------------------------- #
# --check (diagnóstico, sin instalar)
# --------------------------------------------------------------------------- #
def test_check_without_doctor_has_clear_message(tmp_path):
    repo = make_mini_repo(tmp_path)
    env = clean_env(tmp_path)
    result = run_bash(repo / "install.sh", ["--check"], cwd=repo, env=env)
    assert result.returncode == 2
    assert "doctor" in (result.stdout + result.stderr)
    assert not (repo / ".venv").exists()


def test_check_runs_doctor_when_present():
    text = INSTALL.read_text(encoding="utf-8")
    assert "webapp/doctor.py" in text
    assert "-m webapp.doctor --data-root" in text
    assert "--out-root" in text
    # Propaga el código de salida del diagnóstico y no envuelve en || true.
    assert "|| exit $?" in text


def test_check_dry_run_matches_repo_state(tmp_path):
    env = clean_env(tmp_path)
    result = run_bash(INSTALL, ["--check", "--dry-run"], env=env)
    if (ROOT / "webapp" / "doctor.py").exists():
        assert result.returncode == 0, result.stdout + result.stderr
        assert "webapp.doctor --data-root" in result.stdout
    else:
        assert result.returncode == 2
        assert "doctor" in (result.stdout + result.stderr)


# --------------------------------------------------------------------------- #
# --uninstall (con HOME falso)
# --------------------------------------------------------------------------- #
def test_uninstall_removes_desktop_launcher(tmp_path):
    repo = make_mini_repo(tmp_path)
    env = clean_env(tmp_path)
    home = Path(env["HOME"])
    apps = home / ".local" / "share" / "applications"
    apps.mkdir(parents=True)
    desktop = apps / "anotador-adn.desktop"
    desktop.write_text("[Desktop Entry]\nType=Application\n", encoding="utf-8")
    bin_dir = home / ".local" / "bin"
    bin_dir.mkdir(parents=True)
    (bin_dir / "dna-annotator").write_text("", encoding="utf-8")

    result = run_bash(repo / "install.sh", ["--uninstall"], cwd=repo, env=env)

    assert result.returncode == 0, result.stdout + result.stderr
    assert not desktop.exists()
    assert not (bin_dir / "dna-annotator").exists()


# --------------------------------------------------------------------------- #
# lanzar.sh
# --------------------------------------------------------------------------- #
def test_launcher_without_venv_guides_install(tmp_path):
    repo = make_mini_repo(tmp_path)
    env = clean_env(tmp_path, lang="es_CL.UTF-8")

    result = run_bash(repo / "lanzar.sh", ["--ayuda-ignorada"],
                      cwd=repo, env=env, stdin=subprocess.DEVNULL)

    assert result.returncode == 1
    out = result.stdout + result.stderr
    assert "install.sh" in out
    assert ".venv" in out
    assert not (repo / ".venv").exists(), "lanzar.sh no debe crear el entorno"


def test_launcher_syntax():
    result = subprocess.run(["bash", "-n", str(LAUNCH)],
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


# --------------------------------------------------------------------------- #
# Fases reales (sin dry-run) con un Python de mentira: solo se comprueban los
# argumentos que install.sh pasaría a setup_data. Nada sale del tmp_path.
# --------------------------------------------------------------------------- #
def install_fake_python(repo: Path, call_log: Path) -> Path:
    fake_py = repo / ".venv" / "bin" / "python"
    fake_py.parent.mkdir(parents=True)
    fake_py.write_text(
        "#!/bin/sh\n"
        f'printf "%s\\n" "$*" >> "{call_log}"\n'
        "exit 0\n",
        encoding="utf-8",
    )
    fake_py.chmod(0o755)
    return fake_py


def test_with_panels_runs_offline_setup_command(tmp_path):
    repo = make_mini_repo(tmp_path)
    call_log = tmp_path / "calls.log"
    install_fake_python(repo, call_log)
    env = clean_env(tmp_path)

    result = run_bash(repo / "install.sh", ["--with-panels", "--no-desktop"],
                      cwd=repo, env=env)
    out = result.stdout
    calls = call_log.read_text(encoding="utf-8").splitlines()

    assert result.returncode == 0, out + result.stderr
    assert any("-m pip install" in call for call in calls)
    setup_calls = [call for call in calls if "webapp.setup_data" in call]
    assert len(setup_calls) == 1, calls
    assert "--only panels" in setup_calls[0]
    assert "--only all" not in setup_calls[0]
    assert "apt-get" not in out
    assert not (repo / "data").exists()


def test_with_data_runs_setup_data_all(tmp_path):
    repo = make_mini_repo(tmp_path)
    call_log = tmp_path / "calls.log"
    install_fake_python(repo, call_log)
    env = clean_env(tmp_path)

    result = run_bash(repo / "install.sh", ["--with-data", "--no-desktop"],
                      cwd=repo, env=env)
    calls = call_log.read_text(encoding="utf-8").splitlines()
    setup_calls = [call for call in calls if "webapp.setup_data" in call]

    assert result.returncode == 0, result.stdout + result.stderr
    assert len(setup_calls) == 1, calls
    assert "--only all" in setup_calls[0]
    assert "--panels" not in setup_calls[0]
    assert "apt-get" not in result.stdout
    assert not (repo / "data").exists()
