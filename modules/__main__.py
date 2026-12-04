"""CLI de los módulos.

    python -m modules --list
    python -m modules --describe annotation
    python -m modules --selftest annotation
    python -m modules --selftest all
    python -m modules --plan-fasta
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from .base import mode_label, scope_label
from .registry import discover, get

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--describe", metavar="ID")
    ap.add_argument("--selftest", metavar="ID|all")
    ap.add_argument("--plan-fasta", action="store_true",
                    help="orden y política de los módulos para un FASTA nuevo")
    ap.add_argument("--plan-genome", metavar="GENOMA",
                    help="plan DAG por artefactos para un genoma")
    ap.add_argument("--resolve", nargs=2, metavar=("MODULO", "GENOMA"),
                    help="resolver dependencias de un módulo")
    ap.add_argument("--data-root", type=Path, default=ROOT / "data")
    args = ap.parse_args()

    if args.plan_genome:
        from .dag import plan
        p = plan(args.plan_genome, args.data_root)
        print(f"genoma: {p.genome} · ejecutables: {len(p.ready)} · "
              f"esperando: {len(p.waiting)} · omitidos: {len(p.skipped)}")
        for r in p.modules:
            print(f"{r.status:24s} {r.module_id:18s} "
                  f"{r.skip_reason or ' '.join(r.required_missing)[:80]}")
        return 0
    if args.resolve:
        from .dag import resolve
        r = resolve(args.resolve[0], args.resolve[1], args.data_root)
        print(json.dumps(r.as_dict(), ensure_ascii=False, indent=2))
        return 0
    if args.plan_fasta:
        from .graph import plan
        for row in plan():
            icon = {"core": "✅", "derived": "⏸️", "structure": "🧬",
                    "project": "🗂️"}.get(row["mode"], "•")
            after = ",".join(row.get("after") or []) or "—"
            print(f"{icon} {row['order']:3d} {row['id']:15s} "
                  f"{row['mode']:10s} después de: {after:24s} {row['reason']}")
        return 0

    mods = discover()
    if args.list or not any((args.describe, args.selftest)):
        for m in mods:
            st = m.status(args.data_root)
            modes = "+".join(m.modes)
            print(f"{st.badge()} {m.id:15s} {m.scope:18s} {modes:14s} "
                  f"{m.name:34s} opciones={len(m.options):2d}  "
                  f"{'GPU' if m.gpu else 'CPU'}")
        return 0

    if args.describe:
        m = get(args.describe)
        if not m:
            print("No existe:", args.describe)
            return 2
        print(json.dumps({
            "id": m.id, "name": m.name, "summary": m.summary,
            "category": m.category, "scope": m.scope,
            "scope_label": scope_label(m.scope),
            "modes": list(m.modes),
            "mode_labels": [mode_label(x) for x in m.modes],
            "needs_active_species": m.needs_active_species,
            "needs_catalog": m.needs_catalog,
            "needs_reference": m.needs_reference,
            "version": m.version, "gpu": m.gpu, "experimental": m.experimental,
            "requires": list(m.requires), "docs": m.docs,
            "options": [o.__dict__ for o in m.options],
            "status": m.status(args.data_root).__dict__,
            "mode_status": {mode: m.status(args.data_root, mode).__dict__
                            for mode in m.modes},
            "estimate": m.estimate(m.defaults()),
        }, ensure_ascii=False, indent=2))
        return 0

    targets = mods if args.selftest == "all" else [get(args.selftest)]
    if any(t is None for t in targets):
        print("No existe:", args.selftest)
        return 2
    failed = 0
    for m in targets:
        try:
            msg = m.selftest()
            print(f"✅ {m.id}: {msg}")
        except Exception as exc:  # noqa: BLE001
            failed += 1
            print(f"❌ {m.id}: {exc}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
