"""Reparador de instalación (webapp/repair.py) y su botón en Estado."""
from __future__ import annotations

import subprocess
from pathlib import Path
from types import SimpleNamespace

from webapp import doctor, repair, status_view


def _check(check_id: str, category: str, label: str, status: str,
           required: bool = False, detail: str = "", fix: str = ""):
    return doctor.Check(id=check_id, category=category, label=label,
                        status=status, required=required, detail=detail,
                        fix=fix)


def _pip_missing():
    return _check("pkg.orcapy", "Paquetes Python", "orcapy (orcapy)",
                  "missing", required=True, detail="no importable orcapy")


def _panels_missing():
    return _check("panels.manifest", "Paneles", "Manifiesto de paneles",
                  "missing", required=False, fix="python -m webapp.setup_data "
                                                   "--data-root data --panels")


def _apt_missing():
    return _check("tool.blastp", "Anotación", "blastp (BLAST+ (blastp))",
                  "missing", required=False,
                  fix="sudo apt install ncbi-blast+")


def test_plan_includes_pip_and_panels(tmp_path):
    actions = repair.plan([_pip_missing(), _panels_missing()], tmp_path)
    kinds = {action.kind for action in actions}
    assert kinds == {"pip", "panels"}
    pip = next(action for action in actions if action.kind == "pip")
    assert pip.command[:3] == (pip.command[0], "-m", "pip")
    assert pip.command[-1] == "orcapy"
    panel = next(action for action in actions if action.kind == "panels")
    assert "--panels" in panel.command
    assert str(tmp_path) in panel.command


def test_optional_and_heavy_packages_need_explicit_flags():
    optional = _check("pkg.esm2", "Paquetes Python", "ESM-2 (torch + esm)",
                      "optional", required=False,
                      detail="no instalado (opcional: plegado ESMFold/ESM-2)")
    assert repair.pip_actions([optional]) == []
    assert repair.pip_actions([optional], include_optional=True) == []
    heavy = repair.pip_actions([optional], include_optional=True,
                               include_heavy=True)
    assert {action.command[-1] for action in heavy} == {"torch", "esm"}


def test_plan_does_nothing_when_everything_is_ok(tmp_path):
    ok = _check("pkg.orcapy", "Paquetes Python", "orcapy (orcapy)", "ok",
                required=True)
    assert repair.plan([ok], tmp_path) == []


def test_system_actions_parse_apt_only_when_enabled():
    checks = [_apt_missing(), _check("tool.diamond", "Anotación",
                                     "diamond", "ok")]
    assert repair.system_actions(checks) == []
    actions = repair.system_actions(checks, enabled=True)
    assert len(actions) == 1
    assert actions[0].kind == "sys"
    assert actions[0].command[:5] == ("sudo", "-n", "apt-get", "install", "-y")
    assert "ncbi-blast+" in actions[0].command


def test_run_actions_executes_without_shell_and_captures_output(monkeypatch):
    recorded = {}

    def fake_run(command, **kwargs):
        recorded["command"] = command
        recorded["kwargs"] = kwargs
        return SimpleNamespace(returncode=0, stdout="instalado\n", stderr="")

    monkeypatch.setattr(repair.subprocess, "run", fake_run)
    actions = [repair.RepairAction(
        id="pip.orcapy", kind="pip", label="pip install orcapy",
        command=("python", "-m", "pip", "install", "orcapy"))]
    result = repair.run_actions(actions)
    assert result["ok"] and result["code"] == 0
    assert recorded["command"] == list(actions[0].command)
    assert recorded["kwargs"].get("shell") in (None, False)
    assert "instalado" in result["output"]


def test_run_actions_never_executes_manual_sudo(monkeypatch):
    calls: list[object] = []
    monkeypatch.setattr(repair.subprocess, "run",
                        lambda *a, **k: calls.append((a, k)))
    result = repair.run_actions([repair.RepairAction(
        id="apt.blastp", kind="manual", label="apt", command=("sudo", "apt"))])
    assert calls == []
    assert result["ok"] is False
    assert "sudo" in result["actions"][0]["output"].lower()


def test_cli_dry_run_and_yes(monkeypatch, capsys):
    monkeypatch.setattr(repair, "_load_checks", lambda root: [_pip_missing()])
    assert repair.main(["--dry-run", "--json"]) == 0
    assert "pip install" in capsys.readouterr().out
    monkeypatch.setattr(repair, "run_actions", lambda actions: {
        "ok": True, "code": 0, "n_ok": len(actions), "n_fail": 0,
        "actions": [], "output": "ok"})
    assert repair.main(["--yes"]) == 0
    assert "Resumen: 1 OK" in capsys.readouterr().out


def test_status_view_builds_repair_command():
    command = status_view._repair_command("/tmp/data", include_tools=True)
    assert command[1:4] == ["-m", "webapp.repair", "--yes"]
    assert "--json" in command and "--data-root" in command
    assert command[-1] == "--tools"
    assert status_view.REPAIR_LABEL


def test_status_page_has_repair_button():
    import sys

    pytest = __import__("pytest")
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "status"
    at.run()
    assert not list(at.exception)
    keys = {getattr(button, "key", "") for button in at.button}
    assert "status_repair" in keys


def test_action_for_check_builds_row_button_action():
    from webapp import doctor

    fastani = doctor.Check(
        id="tool.fastani", category="Benchmark", label="fastANI (ANI)",
        status="missing", required=False, fix="sudo apt install fastani")
    action = repair.action_for_check(fastani)
    assert action is not None and action.kind == "sys"
    assert action.command[-1] == "fastani"

    foldseek = doctor.Check(
        id="tool.foldseek", category="Estructura", label="foldseek",
        status="missing", required=False,
        fix="Descarga manual: https://github.com/steineggerlab/foldseek")
    link = repair.action_for_check(foldseek)
    assert link is not None and link.kind == "link"
    assert link.url.endswith("foldseek")

    pip = doctor.Check(
        id="pkg.orcapy", category="Paquetes Python", label="orcapy (orcapy)",
        status="missing", required=True, detail="no importable")
    pip_action = repair.action_for_check(pip)
    assert pip_action is not None and pip_action.command[-1] == "orcapy"

    data = doctor.Check(
        id="data.swissprot", category="Datos", label="Swiss-Prot",
        status="missing", required=False,
        fix="python -m webapp.setup_data --data-root data --only swissprot")
    data_action = repair.action_for_check(data)
    assert data_action is not None and data_action.kind == "terminal"
    assert "--only" in data_action.command


def test_link_actions_are_not_executed(monkeypatch):
    calls = []
    monkeypatch.setattr(repair.subprocess, "run",
                        lambda *a, **k: calls.append(1))
    result = repair.run_actions([repair.RepairAction(
        id="link.foldseek", kind="link", label="descarga",
        url="https://example.org/foldseek")])
    assert calls == []
    assert result["ok"] is True
    assert "https://example.org/foldseek" in result["output"]


def test_status_page_has_per_row_repair_button_when_a_tool_is_missing():
    import sys

    import pytest

    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "status"
    at.run()
    assert not list(at.exception)
    keys = {getattr(button, "key", "") for button in at.button}
    if "status_fix_apt.fastani" not in keys:
        pytest.skip("fastANI ya instalado: no hay fila que reparar")
    assert "status_fix_apt.fastani" in keys
    headers = list(at.dataframe[0].value.columns) if at.dataframe else []
    assert "Arreglo" not in headers  # ya no se muestra el comando: botón


def test_terminal_command_keeps_sudo_prompt(monkeypatch):
    action = repair.RepairAction(
        id="apt.fastani", kind="sys", label="fastani",
        command=("sudo", "-n", "apt-get", "install", "-y", "fastani"))
    monkeypatch.setattr(repair, "find_terminal",
                        lambda: ("xterm", ("-e", "bash", "-lc")))
    command = repair.terminal_command(action)
    assert command is not None and command[0] == "xterm"
    script = command[-1]
    assert "sudo" in script and "apt-get" in script
    assert "sudo -n" not in script  # la terminal pide la contraseña
    assert "read -rp" in script  # la terminal espera antes de cerrarse
    assert "Volver a comprobar" in script


def test_open_in_terminal_launches_without_waiting(monkeypatch):
    action = repair.RepairAction(
        id="apt.fastani", kind="sys", label="fastani",
        command=("sudo", "-n", "apt-get", "install", "-y", "fastani"))
    monkeypatch.setattr(repair, "find_terminal",
                        lambda: ("gnome-terminal", ("--", "bash", "-lc")))
    calls = {}

    def fake_popen(command, **kwargs):
        calls["command"] = command
        calls["kwargs"] = kwargs
        return object()

    monkeypatch.setattr(repair.subprocess, "Popen", fake_popen)
    result = repair.open_in_terminal(action)
    assert result["ok"] and result["launched"]
    assert calls["command"][0] == "gnome-terminal"
    assert calls["kwargs"]["start_new_session"] is True
    assert "contraseña" in result["output"]


def test_run_actions_sys_opens_terminal_when_sudo_needs_password(monkeypatch):
    action = repair.RepairAction(
        id="apt.fastani", kind="sys", label="fastani",
        command=("sudo", "-n", "apt-get", "install", "-y", "fastani"))
    monkeypatch.setattr(repair, "sudo_available", lambda: False)
    monkeypatch.setattr(repair, "open_in_terminal", lambda action: {
        "ok": True, "launched": True, "terminal": "xterm",
        "command": ["xterm"], "output": "terminal abierta"})
    result = repair.run_actions([action])
    assert result["ok"] is True and result["launched"] is True
    assert "terminal abierta" in result["output"]


def test_open_in_terminal_without_desktop_explains(monkeypatch):
    action = repair.RepairAction(
        id="apt.fastani", kind="sys", label="fastani",
        command=("sudo", "-n", "apt-get", "install", "-y", "fastani"))
    monkeypatch.setattr(repair, "find_terminal", lambda: None)
    result = repair.open_in_terminal(action)
    assert result["ok"] is False and result["launched"] is False
    assert "sudo" in result["output"] and "apt-get" in result["output"]


def test_kegg_button_command_and_doctor_check(tmp_path):
    command = status_view._kegg_command(tmp_path)
    assert command[1:3] == ["-m", "webapp.fetch_kegg"]
    assert str(tmp_path) in command
    assert "KEGG" in status_view.KEGG_LABEL

    from webapp import doctor

    checks = doctor.run_checks(tmp_path / "data", tmp_path / "out")
    kegg = next(check for check in checks if check.id == "data.kegg")
    assert kegg.status == "missing"
    assert "webapp.fetch_kegg" in kegg.fix
    action = repair.action_for_check(kegg, tmp_path / "data")
    assert action is not None and action.kind == "download"
    assert action.command[1:4] == ("-m", "webapp.fetch_kegg", "--data-root")


def test_status_page_has_kegg_download_button():
    import sys

    import pytest

    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    root = Path(__file__).resolve().parents[1]
    webapp = root / "webapp"
    if str(webapp) not in sys.path:
        sys.path.insert(0, str(webapp))
    at = AppTest.from_file(str(webapp / "app.py"), default_timeout=180)
    at.session_state["perfil"] = "investigacion"
    at.session_state["mode_key"] = "status"
    at.run()
    assert not list(at.exception)
    keys = {getattr(button, "key", "") for button in at.button}
    assert "status_kegg" in keys


def test_action_for_check_covers_downloadable_data_and_scripts(tmp_path):
    from webapp import doctor

    go = doctor.Check(
        id="data.go", category="Datos", label="GO", status="missing",
        required=False,
        fix="mkdir -p data/labels/external/go && curl -L "
            "https://purl.obolibrary.org/obo/go.obo "
            "-o data/labels/external/go/go.obo")
    go_action = repair.action_for_check(go, tmp_path / "data")
    assert go_action is not None and go_action.kind == "download"
    assert "urllib.request.urlretrieve" in go_action.command[-1]
    assert "https://purl.obolibrary.org/obo/go.obo" in go_action.command[-1]

    pfam = doctor.Check(
        id="data.pfam", category="Datos", label="Pfam", status="missing",
        required=False,
        fix="python -m webapp.setup_data --data-root data --only panels --pfam")
    pfam_action = repair.action_for_check(pfam, tmp_path / "data")
    assert pfam_action is not None and pfam_action.kind == "terminal"
    assert "--pfam" in pfam_action.command

    taxonomy = doctor.Check(
        id="data.taxonomy", category="Datos", label="Taxonomía",
        status="missing", required=False, fix="bash scripts/taxonomy/run_full.sh")
    tax_action = repair.action_for_check(taxonomy)
    assert tax_action is not None and tax_action.kind == "terminal"
    assert tax_action.command[:2] == ("bash", "scripts/taxonomy/run_full.sh")

    afdb = doctor.Check(
        id="data.afdb25k", category="Datos", label="AFDB", status="missing",
        required=False, fix="python scripts/structure/fetch_afdb_cache.py")
    afdb_action = repair.action_for_check(afdb)
    assert afdb_action is not None and afdb_action.kind == "terminal"
    assert afdb_action.command[0].endswith("python")
    assert afdb_action.command[1] == "scripts/structure/fetch_afdb_cache.py"


def test_run_actions_terminal_opens_terminal(monkeypatch):
    action = repair.RepairAction(
        id="data.taxonomy", kind="terminal", label="taxonomía",
        command=("bash", "scripts/taxonomy/run_full.sh"))
    called = {}

    def fake_open(action, project_root=None):
        called["action"] = action
        return {"ok": True, "launched": True, "terminal": "xterm",
                "command": ["xterm"], "output": "terminal abierta"}

    monkeypatch.setattr(repair, "open_in_terminal", fake_open)
    result = repair.run_actions([action])
    assert result["ok"] is True and result["launched"] is True
    assert called["action"] is action


def test_licensed_resource_links_are_buttons():
    names = {name for name, _url in status_view.LICENSED_RESOURCES}
    urls = [url for _name, url in status_view.LICENSED_RESOURCES]
    assert {"RegulonDB", "DBTBS", "BSGatlas", "STRING", "DoriC",
            "PRODORIC", "RegPrecise", "KEGG"} <= names
    assert all(url.startswith(("http://", "https://")) for url in urls)
