#!/usr/bin/env python3
"""Sella la fecha de última modificación en los documentos Markdown.

Regla
-----
- Si el documento ya declara una fecha (`Última modificación`, `Última
  revisión` o `Última actualización`), no se toca.
- Si no la declara, se añade un pie estándar:

      ---

      _Última modificación: AAAA-MM-DD._

- La fecha sale de `git log -1 --format=%cs` si el archivo está versionado y
  tiene commits; si no, de la fecha de modificación del sistema.

Uso
---
    python tools/docs/stamp_docs.py --check
    python tools/docs/stamp_docs.py --write
    python tools/docs/stamp_docs.py --write --force
"""
from __future__ import annotations

import argparse
import datetime as dt
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGETS = [
    ROOT / "README.md",
    ROOT / "README.es.md",
    ROOT / "CREDITOS.md",
    ROOT / "AUTHORS.md",
    ROOT / "THIRD_PARTY_LICENSES.md",
    ROOT / "DATA_NOTICE.md",
    ROOT / "docs",
    ROOT / "modules",
    ROOT / "literatura",
    ROOT / "provenance",
    ROOT / "tools",
]
DATE_RE = re.compile(r"Última\s+(modificación|revisión|actualización)", re.I)
FOOTER_RE = re.compile(r"\n---\n\n_Última modificación: (\d{4}-\d{2}-\d{2})\._\s*$")
FOOTER = "\n---\n\n_Última modificación: {date}._\n"


def docs() -> list[Path]:
    out: list[Path] = []
    for t in TARGETS:
        if t.is_file() and t.suffix == ".md":
            out.append(t)
        elif t.is_dir():
            out.extend(sorted(t.rglob("*.md")))
    return sorted(set(out))


def git_date(path: Path) -> str | None:
    try:
        rel = path.relative_to(ROOT)
        res = subprocess.run(
            ["git", "log", "-1", "--format=%cs", "--", str(rel)],
            cwd=ROOT, capture_output=True, text=True, timeout=5,
        )
        if res.returncode == 0 and res.stdout.strip():
            return res.stdout.strip()
    except Exception:
        pass
    return None


def mtime_date(path: Path) -> str:
    return dt.date.fromtimestamp(path.stat().st_mtime).isoformat()


def target_date(path: Path) -> str:
    return git_date(path) or mtime_date(path)


def has_date(text: str) -> bool:
    head = "\n".join(text.splitlines()[:60])
    return bool(DATE_RE.search(head) or FOOTER_RE.search(text))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="escribe los pies")
    ap.add_argument("--force", action="store_true",
                    help="reescribe el pie aunque ya exista")
    ap.add_argument("--check", action="store_true",
                    help="solo informa (código 1 si falta alguna fecha)")
    args = ap.parse_args()

    missing, changed = [], []
    for path in docs():
        text = path.read_text(encoding="utf-8", errors="replace")
        if has_date(text) and not (args.force and args.write):
            continue
        date = target_date(path)
        if has_date(text):
            if args.force and args.write:
                new = FOOTER.format(date=date)
                if FOOTER_RE.search(text):
                    text = FOOTER_RE.sub(new.rstrip("\n"), text)
                else:
                    text = text.rstrip("\n") + "\n" + new
                path.write_text(text, encoding="utf-8")
                changed.append(path)
            continue
        missing.append((path, date))
        if args.write:
            text = text.rstrip("\n") + "\n" + FOOTER.format(date=date)
            path.write_text(text, encoding="utf-8")
            changed.append(path)

    if args.check and missing:
        for path, date in missing:
            print(f"FALTA {path.relative_to(ROOT)} ({date})")
        print(f"\n{len(missing)} documentos sin fecha de {len(docs())}.")
        return 1
    print(f"Documentos: {len(docs())}; con fecha: {len(docs()) - len(missing)}; "
          f"sin fecha: {len(missing)}; escritos: {len(changed)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
