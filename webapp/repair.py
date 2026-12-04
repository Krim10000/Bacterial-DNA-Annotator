"""Reparación automática de la instalación: paquetes Python y paneles.

La página **Sistema → Estado** detecta con ``webapp.doctor`` qué falta; este
módulo convierte ese diagnóstico en acciones *seguras y sin sudo*:

- **pip**: instala en el intérprete actual (el ``.venv`` de la app) los
  paquetes Python que falten. No usa ``sudo`` ni descarga datos del catálogo.
- **paneles**: instala los paneles Pfam/Rfam incluidos en el paquete, sin red.
- Los **binarios del sistema** (BLAST+, HMMER, fastANI…) se intentan con
  ``sudo -n`` **solo** si ya hay permiso sin contraseña; si no, quedan como
  comandos manuales. Nunca se pide una contraseña por la interfaz.

Uso CLI::

    python -m webapp.repair --dry-run            # muestra el plan
    python -m webapp.repair --yes                # ejecuta pip + paneles
    python -m webapp.repair --yes --json         # resultado machine-readable
    python -m webapp.repair --yes --include-optional   # + paquetes opcionales

No importa Streamlit ni pandas al cargar. Los comandos se ejecutan como lista
(sin ``shell=True``), con timeout y salida acotada.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_ROOT = PROJECT_ROOT / "data"

#: Paquetes que no se instalan sin pedirlo explícitamente (pesan GB).
HEAVY_PACKAGES = frozenset({"torch", "esm"})

#: Paquetes opcionales conocidos (si están missing no se tocan por defecto).
DEFAULT_OPTIONAL = True

_LABEL_DIST = re.compile(r"\(([^()]+)\)\s*$")
_DETAIL_PIP = re.compile(r"pip:\s*([a-zA-Z0-9_.\-]+)")


@dataclass(frozen=True)
class RepairAction:
    """Una acción atómica del plan de reparación."""

    id: str
    kind: str  # "pip" | "panels" | "manual"
    label: str
    command: tuple[str, ...] = ()
    reason: str = ""
    url: str = ""

    def as_dict(self) -> dict[str, Any]:
        return {
            "id": self.id, "kind": self.kind, "label": self.label,
            "command": list(self.command), "reason": self.reason,
            "url": self.url,
        }


def _text(value: Any) -> str:
    return str(value if value is not None else "").strip()


def _field(check: Any, name: str, default: Any = "") -> Any:
    value = getattr(check, name, None)
    if value is None and isinstance(check, dict):
        value = check.get(name)
    return default if value is None else value


def _pip_distribution(check: Any) -> str:
    """Nombre de distribución pip de una comprobación de paquete."""
    label = _text(_field(check, "label"))
    match = _LABEL_DIST.search(label)
    if match:
        candidate = match.group(1).strip()
        if candidate and " " not in candidate:
            return candidate
    detail = _text(_field(check, "detail"))
    match = _DETAIL_PIP.search(detail)
    if match:
        return match.group(1)
    fix = _text(_field(check, "fix"))
    if "pip install" in fix:
        parts = fix.split("pip install", 1)[1].split()
        if parts:
            return parts[0]
    check_id = _text(_field(check, "id"))
    return check_id.split(".", 1)[-1] if "." in check_id else ""


def _pip_command(distribution: str) -> tuple[str, ...]:
    return (sys.executable, "-m", "pip", "install", distribution)


def _panel_command(data_root: Path) -> tuple[str, ...]:
    return (sys.executable, "-m", "webapp.setup_data",
            "--data-root", str(data_root), "--only", "panels", "--panels")


def _pip_distributions(check: Any) -> list[str]:
    """Distribuciones pip que instala una comprobación (ESM-2 son dos)."""
    check_id = _text(_field(check, "id"))
    label = _text(_field(check, "label"))
    if check_id == "pkg.esm2" or "ESM-2" in label:
        return ["torch", "esm"]
    distribution = _pip_distribution(check)
    return [distribution] if distribution else []


def pip_actions(checks: Iterable[Any], *,
                include_optional: bool = False,
                include_heavy: bool = False) -> list[RepairAction]:
    """Acciones pip para paquetes ``missing`` (y opcionales si se piden)."""
    actions: list[RepairAction] = []
    seen: set[str] = set()
    for check in checks:
        status = _text(_field(check, "status"))
        category = _text(_field(check, "category"))
        required = bool(_field(check, "required", False))
        if category != "Paquetes Python" or status not in (
                "missing", "error", "optional"):
            continue
        if not required and not include_optional:
            continue
        distributions = _pip_distributions(check)
        for distribution in distributions:
            if not distribution or distribution in seen:
                continue
            if distribution in HEAVY_PACKAGES and not include_heavy:
                continue
            seen.add(distribution)
            actions.append(RepairAction(
                id=f"pip.{distribution}", kind="pip",
                label=f"pip install {distribution}",
                command=_pip_command(distribution),
                reason=_text(_field(check, "label"))))
    return actions


def panels_missing(checks: Iterable[Any]) -> bool:
    """¿El doctor reporta paneles incluidos sin instalar?"""
    for check in checks:
        check_id = _text(_field(check, "id"))
        category = _text(_field(check, "category")).lower()
        status = _text(_field(check, "status"))
        if status in ("missing", "optional") and (
                check_id.startswith("panel") or "panel" in category):
            return True
    return False


def plan(checks: Iterable[Any], data_root: str | Path | None = None, *,
         include_panels: bool = True, include_optional: bool = False,
         include_heavy: bool = False) -> list[RepairAction]:
    """Plan de reparación sin sudo: pip + paneles (y manuales aparte)."""
    checks = list(checks)
    actions = pip_actions(checks, include_optional=include_optional,
                          include_heavy=include_heavy)
    if include_panels and panels_missing(checks):
        root = Path(data_root or DEFAULT_DATA_ROOT)
        actions.append(RepairAction(
            id="panels", kind="panels",
            label="Instalar paneles incluidos (sin red)",
            command=_panel_command(root),
            reason="Pfam/Rfam incluidos en webapp/panels"))
    return actions


#: Herramientas sin paquete apt: enlace de descarga oficial.
TOOL_DOWNLOAD_LINKS: dict[str, str] = {
    "tool.foldseek": "https://github.com/steineggerlab/foldseek",
    "tool.p2rank": "https://github.com/rdk/p2rank",
}


def _apt_packages(fix: str) -> list[str]:
    if "install" not in fix:
        return []
    return [part for part in fix.split("install", 1)[1].split()
            if not part.startswith("-") and "/" not in part]


def _apt_action(check: Any, packages: list[str]) -> RepairAction:
    check_id = _text(_field(check, "id")) or "apt"
    return RepairAction(
        id=f"apt.{check_id.split('.')[-1]}", kind="sys",
        label="sudo apt install " + " ".join(packages),
        command=("sudo", "-n", "apt-get", "install", "-y", *packages),
        reason=_text(_field(check, "label")))


def action_for_check(check: Any, data_root: str | Path | None = None,
                     *, include_heavy: bool = False) -> RepairAction | None:
    """Acción de reparación para **una** comprobación concreta.

    Devuelve ``None`` si la comprobación está bien o si su arreglo no es
    automatizable con seguridad (datos grandes, ESM-2/torch). El tipo puede ser
    ``pip``, ``panels``, ``sys`` (sudo -n), ``link`` (descarga manual) o
    ``manual``.
    """
    if _text(_field(check, "status")) in ("ok", ""):
        return None
    category = _text(_field(check, "category"))
    fix = _text(_field(check, "fix"))
    label = _text(_field(check, "label"))
    check_id = _text(_field(check, "id"))

    if category == "Paquetes Python":
        distributions = _pip_distributions(check)
        if not distributions:
            return None
        if any(dist in HEAVY_PACKAGES for dist in distributions) \
                and not include_heavy:
            return None
        dist = distributions[0]
        return RepairAction(id=f"pip.{dist}", kind="pip",
                            label=f"pip install {dist}",
                            command=_pip_command(dist), reason=label)

    if fix.startswith("sudo apt install "):
        packages = _apt_packages(fix)
        return _apt_action(check, packages) if packages else None

    if fix.startswith("Descarga manual:"):
        url = fix.split("Descarga manual:", 1)[1].strip()
        tool_id = check_id if check_id in TOOL_DOWNLOAD_LINKS else ""
        url = TOOL_DOWNLOAD_LINKS.get(tool_id, url)
        if not url:
            return None
        return RepairAction(id=f"link.{check_id}", kind="link",
                            label="Abrir página de descarga", url=url,
                            reason=label)

    if "fetch_kegg" in fix:
        root = Path(data_root or DEFAULT_DATA_ROOT)
        return RepairAction(
            id="data.kegg", kind="download",
            label="Descargar catálogo KEGG (~194 rutas)",
            command=(sys.executable, "-m", "webapp.fetch_kegg",
                     "--data-root", str(root)),
            reason=label)

    if "curl " in fix:
        destination = ""
        url = ""
        tokens = shlex.split(fix)
        for index, token in enumerate(tokens):
            if token == "-o" and index + 1 < len(tokens):
                destination = tokens[index + 1]
            elif token.startswith("http://") or token.startswith("https://"):
                url = token
        root = Path(data_root or DEFAULT_DATA_ROOT)
        dest = Path(destination)
        if not dest.is_absolute():
            dest = root.parent / dest
        if url and destination:
            script = (
                "import pathlib, urllib.request; "
                f"dest=pathlib.Path({str(dest)!r}); "
                "dest.parent.mkdir(parents=True, exist_ok=True); "
                f"urllib.request.urlretrieve({url!r}, dest)")
            return RepairAction(
                id=f"download.{check_id}", kind="download",
                label=f"Descargar {dest.name}", url=url,
                command=(sys.executable, "-c", script), reason=label)

    if "setup_data" in fix:
        root = Path(data_root or DEFAULT_DATA_ROOT)
        if "--panels" in fix and "--pfam" not in fix:
            return RepairAction(id="panels", kind="panels",
                                label="Instalar paneles incluidos (sin red)",
                                command=_panel_command(root), reason=label)
        only = ""
        tokens = shlex.split(fix)
        if "--only" in tokens:
            index = tokens.index("--only")
            if index + 1 < len(tokens):
                only = tokens[index + 1]
        if "--pfam" in fix:
            return RepairAction(
                id="data.pfam", kind="terminal",
                label="Descargar Pfam-A completo (~600 MB)",
                command=(sys.executable, "-m", "webapp.setup_data",
                         "--data-root", str(root), "--only", "panels",
                         "--pfam"), reason=label)
        if only in ("swissprot", "rhea", "orca"):
            return RepairAction(
                id=f"data.{only}", kind="terminal",
                label=f"Descargar recurso {only}",
                command=(sys.executable, "-m", "webapp.setup_data",
                         "--data-root", str(root), "--only", only),
                reason=label)
        return None

    if fix.startswith("bash ") or fix.startswith("python scripts/"):
        tokens = shlex.split(fix)
        if tokens and tokens[0] in ("python", "python3"):
            tokens[0] = sys.executable
        return RepairAction(
            id=f"script.{check_id}", kind="terminal",
            label="Ejecutar el script en una terminal",
            command=tuple(tokens), reason=label)

    return None


def system_actions(checks: Iterable[Any], *,
                   enabled: bool = False) -> list[RepairAction]:
    """Binarios del sistema apt (solo si se piden; se intentan con sudo -n)."""
    if not enabled:
        return []
    actions: list[RepairAction] = []
    seen: set[str] = set()
    for check in checks:
        if _text(_field(check, "category")) == "Paquetes Python":
            continue
        fix = _text(_field(check, "fix"))
        if not fix.startswith("sudo apt install "):
            continue
        packages = [part for part in fix.split("install", 1)[1].split()
                    if not part.startswith("-")]
        key = " ".join(packages)
        if not key or key in seen:
            continue
        seen.add(key)
        actions.append(RepairAction(
            id=f"apt.{packages[0]}", kind="sys",
            label="sudo apt install " + key,
            command=("sudo", "-n", "apt-get", "install", "-y", *packages),
            reason=_text(_field(check, "label"))))
    return actions


#: Emuladores de terminal probados, en orden de preferencia.
TERMINAL_CANDIDATES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("x-terminal-emulator", ("-e", "bash", "-lc")),
    ("gnome-terminal", ("--", "bash", "-lc")),
    ("konsole", ("-e", "bash", "-lc")),
    ("xfce4-terminal", ("-e", "bash -lc")),
    ("mate-terminal", ("--", "bash", "-lc")),
    ("lxterminal", ("-e", "bash -lc")),
    ("kitty", ("bash", "-lc")),
    ("alacritty", ("-e", "bash", "-lc")),
    ("xterm", ("-e", "bash", "-lc")),
)


def find_terminal() -> tuple[str, tuple[str, ...]] | None:
    """Primer emulador de terminal disponible, con sus argumentos base."""
    if not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
        # Sin sesión gráfica no hay terminal que abrir; se informa al usuario.
        return None
    for name, args in TERMINAL_CANDIDATES:
        if shutil.which(name):
            return name, args
    return None


def terminal_script(action: RepairAction, project_root: Path | None = None) -> str:
    """Comando bash que se ejecuta dentro de la terminal y se queda abierta."""
    root = Path(project_root or PROJECT_ROOT)
    # En la terminal sí debe pedir contraseña: se quita ``-n`` de sudo para
    # que el usuario la escriba allí (la app nunca la pide).
    parts = list(action.command)
    if len(parts) >= 2 and parts[0] == "sudo" and parts[1] == "-n":
        parts = ["sudo", *parts[2:]]
    command = " ".join(shlex.quote(part) for part in parts)
    return (
        f"cd {shlex.quote(str(root))} && "
        f"echo {shlex.quote('Reparando: ' + action.label)} && "
        f"{command}; status=$?; echo; "
        "if [ $status -eq 0 ]; then "
        "echo '✅ Terminado. Vuelve a la app y pulsa «Volver a comprobar».'; "
        "else echo '❌ Falló. Revisa el mensaje anterior.'; fi; "
        "read -rp 'Pulsa Enter para cerrar esta terminal... ' _"
    )


def terminal_command(action: RepairAction, *,
                    project_root: Path | None = None
                    ) -> tuple[str, ...] | None:
    """Comando completo para abrir la terminal con ``action``; ``None`` si no hay."""
    terminal = find_terminal()
    if terminal is None:
        return None
    name, args = terminal
    script = terminal_script(action, project_root)
    if name == "xfce4-terminal" or name == "lxterminal":
        return (name, "-e", f"bash -lc {shlex.quote(script)}")
    return (name, *args, script)


def open_in_terminal(action: RepairAction, *,
                     project_root: Path | None = None) -> dict[str, Any]:
    """Abre una terminal con el arreglo (para que sudo pida la contraseña)."""
    command = terminal_command(action, project_root=project_root)
    if command is None:
        return {
            "ok": False, "launched": False, "terminal": None,
            "command": [], "output": (
                "No hay un emulador de terminal disponible (o la app corre sin "
                "escritorio). Ejecuta en una terminal: "
                + " ".join(shlex.quote(part) for part in action.command)),
        }
    try:
        subprocess.Popen(  # noqa: S603 - comando construido con lista fija
            list(command), cwd=str(project_root or PROJECT_ROOT),
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            start_new_session=True)
    except (OSError, subprocess.SubprocessError) as exc:
        return {
            "ok": False, "launched": False, "terminal": command[0],
            "command": list(command),
            "output": f"No se pudo abrir la terminal: {type(exc).__name__}: {exc}",
        }
    return {
        "ok": True, "launched": True, "terminal": command[0],
        "command": list(command),
        "output": (
            "Se abrió una terminal: introduce tu contraseña de sudo allí. "
            "Al terminar, vuelve a la app y pulsa «Volver a comprobar»."),
    }


def sudo_available() -> bool:
    """¿Se puede usar sudo sin contraseña? (no bloquea ni pide nada)."""
    if os.name != "posix":
        return False
    try:
        result = subprocess.run(("sudo", "-n", "true"),
                                capture_output=True, timeout=5)
    except (OSError, subprocess.SubprocessError):
        return False
    return result.returncode == 0


def run_actions(actions: Sequence[RepairAction], *,
                timeout: int = 900) -> dict[str, Any]:
    """Ejecuta acciones pip/paneles (nunca acciones manuales con sudo)."""
    results: list[dict[str, Any]] = []
    for action in actions:
        if action.kind == "link":
            results.append({
                "id": action.id, "kind": action.kind, "ok": True,
                "code": 0, "command": [],
                "output": f"Abre la página de descarga: {action.url}",
            })
            continue
        if action.kind == "manual":
            results.append({
                "id": action.id, "kind": action.kind, "ok": False,
                "code": None, "command": list(action.command),
                "output": "Requiere sudo/terminal; no se ejecuta desde la app.",
            })
            continue
        if action.kind == "terminal":
            launched = open_in_terminal(action)
            results.append({
                "id": action.id, "kind": action.kind,
                "ok": bool(launched["ok"]),
                "launched": bool(launched.get("launched")),
                "code": None,
                "command": launched.get("command") or list(action.command),
                "output": launched["output"],
            })
            continue
        if action.kind == "sys" and not sudo_available():
            launched = open_in_terminal(action)
            results.append({
                "id": action.id, "kind": action.kind,
                "ok": bool(launched["ok"]),
                "launched": bool(launched.get("launched")),
                "code": None,
                "command": launched.get("command") or list(action.command),
                "output": launched["output"],
            })
            continue
        try:
            completed = subprocess.run(
                list(action.command), cwd=str(PROJECT_ROOT),
                capture_output=True, text=True, timeout=timeout,
                env={**os.environ,
                     "PYTHONPATH": str(PROJECT_ROOT)
                     + os.pathsep + os.environ.get("PYTHONPATH", "")})
            output = (completed.stdout or "") + (completed.stderr or "")
            results.append({
                "id": action.id, "kind": action.kind,
                "ok": completed.returncode == 0,
                "code": completed.returncode,
                "command": list(action.command),
                "output": output[-4000:],
            })
        except (OSError, subprocess.SubprocessError) as exc:
            results.append({
                "id": action.id, "kind": action.kind, "ok": False,
                "code": None, "command": list(action.command),
                "output": f"{type(exc).__name__}: {exc}",
            })
    launched_any = any(item.get("launched") for item in results)
    return {
        "ok": all(item["ok"] for item in results),
        "launched": launched_any,
        "code": 0 if all(item["ok"] for item in results) else 1,
        "actions": results,
        "n_ok": sum(1 for item in results if item["ok"]),
        "n_fail": sum(1 for item in results if not item["ok"]),
        "output": "\n".join(
            f"[{item['id']}] {'OK' if item['ok'] else 'FALLO'}\n"
            + str(item.get("output") or "")[-1500:]
            for item in results),
    }


def _load_checks(data_root: Path) -> list[Any]:
    try:
        from webapp import doctor
    except ImportError:  # ejecución con webapp/ en sys.path
        import doctor  # type: ignore
    return doctor.run_checks(data_root, PROJECT_ROOT / "out_fl")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, default=DEFAULT_DATA_ROOT)
    ap.add_argument("--dry-run", action="store_true",
                    help="solo muestra el plan (por defecto si no hay --yes)")
    ap.add_argument("--yes", action="store_true",
                    help="ejecuta las acciones del plan")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--include-optional", action="store_true",
                    help="incluye paquetes opcionales (no ESM-2/torch)")
    ap.add_argument("--include-heavy", action="store_true",
                    help="incluye ESM-2/torch (descarga grande)")
    ap.add_argument("--tools", action="store_true",
                    help="intenta apt con sudo -n si hay permiso sin contraseña")
    args = ap.parse_args(argv)

    checks = _load_checks(args.data_root)
    actions = plan(checks, args.data_root,
                   include_optional=args.include_optional,
                   include_heavy=args.include_heavy)
    if args.tools:
        actions.extend(system_actions(checks, enabled=True))
    payload: dict[str, Any] = {
        "plan": [action.as_dict() for action in actions],
        "dry_run": not args.yes,
        "n_actions": len(actions),
    }
    if not args.yes:
        if args.json:
            print(json.dumps(payload, ensure_ascii=False, indent=2))
        else:
            if not actions:
                print("Nada que reparar: paquetes y paneles están al día.")
            for action in actions:
                print(f"- {action.label}  ({' '.join(action.command)})")
            tail = ("Usa --yes para ejecutar las acciones pip/paneles (sin "
                    "sudo); las de sudo solo se intentan con sudo -n.")
            print(tail)
        return 0

    result = run_actions(actions)
    payload.update(result)
    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        for item in result["actions"]:
            print(f"[{'OK' if item['ok'] else 'FALLO'}] {item['command']}")
        print(result["output"])
        print(f"Resumen: {result['n_ok']} OK · {result['n_fail']} fallos")
    return 0 if result["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
