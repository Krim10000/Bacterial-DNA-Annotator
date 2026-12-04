from pathlib import Path
from modules.planner import build_artifact_plan, plan_for_module
from modules.registry import discover


def test_planner_derives_dependencies():
    plan = plan_for_module("regulatory_cycles", "ecoli_k12")
    ids = plan.module_ids
    assert "regulatory_network" in ids
    assert "metabolic_edges" in ids
    assert plan.unknown == []


def test_planner_accepts_artifact_target():
    plan = build_artifact_plan(["regulatory_network"], "ecoli_k12")
    assert "regulatory_network" in plan.module_ids


def test_planner_unknown():
    plan = build_artifact_plan(["no_existe"], "ecoli_k12")
    assert plan.unknown == ["no_existe"]


def test_graph_derives_policy_without_manual_entry():
    from modules.graph import plan
    policies = {p["id"]: p for p in plan()}
    for module in discover():
        assert module.id in policies
