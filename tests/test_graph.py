"""Plan de módulos para un FASTA nuevo."""
from __future__ import annotations

from modules import discover
from modules.graph import FASTA_POLICY, plan


def test_plan_covers_every_module_once():
    rows = plan()
    ids = [r["id"] for r in rows]
    assert len(ids) == len(set(ids))
    assert set(ids) == {m.id for m in discover()}
    assert len(plan()) == len(discover())


def test_plan_dependencies_come_before():
    rows = plan()
    pos = {r["id"]: i for i, r in enumerate(rows)}
    for row in rows:
        for dep in row.get("after") or []:
            assert pos[dep] < pos[row["id"]], (dep, row["id"])


def test_modes_are_known():
    for row in plan():
        assert row["mode"] in {"core", "derived", "structure", "project"}
        assert row["id"] in FASTA_POLICY
