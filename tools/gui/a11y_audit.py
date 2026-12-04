#!/usr/bin/env python3
"""Auditoría estática de accesibilidad de la GUI Streamlit.

Comprueba patrones objetivos (no sustituye una auditoría manual):

- ``st.image(...)`` sin texto alternativo (``caption=`` o ``alt=``).
- SVG generados por la app cuyo elemento raíz no declara ``role="img"``,
  ``aria-label`` y un ``<title>`` (los lectores de pantalla necesitan nombre).
- Botones/expanders con etiqueta solo de emoji (sin texto comprensible).
- Estadísticas informativas: ``label_visibility="collapsed"`` (correcto si el
  widget conserva un ``label``), tablas y número de captions.

Uso::

    python3 tools/gui/a11y_audit.py            # informe legible
    python3 tools/gui/a11y_audit.py --check    # exit 1 si hay violaciones
    python3 tools/gui/a11y_audit.py --json
"""
from __future__ import annotations

import argparse
import ast
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WEBAPP = ROOT / "webapp"

#: Métodos de Streamlit cuyo primer argumento es la etiqueta visible.
BUTTON_METHODS = {"button", "download_button", "link_button", "expander",
                  "form_submit_button", "popover"}
EMOJI_RE = re.compile(
    "[\U0001F000-\U0001FAFF\u2600-\u27BF\u2B00-\u2BFF\uFE0F\u200D]+")


def _literal_label(node: ast.Call) -> str | None:
    if not node.args:
        return None
    first = node.args[0]
    if isinstance(first, ast.Constant) and isinstance(first.value, str):
        return first.value
    return None


def _call_name(node: ast.Call) -> str | None:
    func = node.func
    if isinstance(func, ast.Attribute):
        return func.attr
    if isinstance(func, ast.Name):
        return func.id
    return None


def _kwarg(call: ast.Call, name: str) -> ast.keyword | None:
    return next((kw for kw in call.keywords if kw.arg == name), None)


def _label_has_text(label: str) -> bool:
    return bool(EMOJI_RE.sub("", label).strip(" ·:—-—()[]{}"))


def audit_file(path: Path) -> dict[str, list[str]]:
    """Violaciones e información de un fichero Python de la GUI."""
    violations: list[str] = []
    info: list[str] = []
    try:
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source)
    except (OSError, SyntaxError) as exc:
        return {"violations": [f"{path.name}: no se pudo leer: {exc}"],
                "info": []}

    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = _call_name(node)
        if name == "image":
            if _kwarg(node, "caption") is None and _kwarg(node, "alt") is None:
                violations.append(
                    f"{path.name}:{node.lineno}: st.image sin caption/alt")
        if name in BUTTON_METHODS:
            label = _literal_label(node)
            if label is not None and not _label_has_text(label):
                violations.append(
                    f"{path.name}:{node.lineno}: {name} con etiqueta sin texto "
                    f"({label!r})")
        if name in {"dataframe", "table"}:
            info.append(f"{path.name}:{node.lineno}: {name} (¿caption cerca?)")
        for kw in node.keywords:
            if kw.arg == "label_visibility" and isinstance(
                    kw.value, ast.Constant) and kw.value.value == "collapsed":
                info.append(
                    f"{path.name}:{node.lineno}: label_visibility=collapsed "
                    "(válido si queda un label comprensible)")

    # SVG raíz: cada apertura debe llevar role="img", aria-label y <title>.
    for match in re.finditer(r"<svg\s+xmlns", source):
        block = source[match.start():match.start() + 700]
        line = source.count("\n", 0, match.start()) + 1
        if 'role="img"' not in block:
            violations.append(f"{path.name}:{line}: <svg> sin role=\"img\"")
        if "aria-label=" not in block and "aria-labelledby=" not in block:
            violations.append(
                f"{path.name}:{line}: <svg> sin aria-label/labelledby")
        if "<title" not in block:
            violations.append(f"{path.name}:{line}: <svg> sin <title>")
    return {"violations": violations, "info": info}


def audit(webapp: Path | None = None) -> dict:
    """Audita todos los ``*.py`` de la carpeta de la GUI."""
    target = Path(webapp or WEBAPP)
    files = sorted(target.glob("*.py"))
    violations: list[str] = []
    info: list[str] = []
    for path in files:
        result = audit_file(path)
        violations.extend(result["violations"])
        info.extend(result["info"])
    return {
        "files": len(files),
        "violations": violations,
        "info": info,
        "counts": {
            "violations": len(violations),
            "collapsed_labels": sum("collapsed" in item for item in info),
            "tables": sum("dataframe" in item or "table" in item
                          for item in info),
        },
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--webapp", type=Path, default=WEBAPP)
    ap.add_argument("--check", action="store_true",
                    help="exit 1 si hay violaciones")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    report = audit(args.webapp)
    if args.json:
        print(json.dumps(report, ensure_ascii=False, indent=2))
    else:
        print(f"Accesibilidad estática: {report['files']} ficheros")
        print(f"  violaciones: {report['counts']['violations']}")
        print(f"  tablas: {report['counts']['tables']} · "
              f"labels colapsados: {report['counts']['collapsed_labels']}")
        for violation in report["violations"][:20]:
            print("  ❌", violation)
        if len(report["violations"]) > 20:
            print(f"  … {len(report['violations']) - 20} más")
    if args.check and report["violations"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
