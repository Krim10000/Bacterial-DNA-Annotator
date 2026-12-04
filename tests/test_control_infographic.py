"""Comprobaciones del componente de infografía de control (sin Streamlit)."""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

from webapp import control_infographic as ci

DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture(scope="module")
def k12():
    df, res = ci._load_data(DATA, "ecoli_k12")
    refs, total = ci._make_refs(DATA, "ecoli_k12", df, res)
    return df, res, refs, total


def test_lac_subject_is_strong_and_exportable(k12):
    df, res, refs, _ = k12
    ref = next(r for r in refs if r.loop_id == "lac")
    subject = ci.build_subject(DATA, "ecoli_k12", ref, df, res)
    assert subject.state == "strong"
    assert {r.tf for r in subject.regulators} >= {"LacI", "CRP"}
    assert any(g.name == "lacZ" for g in subject.enzymes)
    assert any(e.label == "allolactose" for e in subject.effectors)
    assert "lactosa" in subject.condition
    svg = ci._render_svg(subject, mode="investigar")
    ET.fromstring(svg)
    assert "lacZ" in svg and "LacI" in svg
    assert "http://" not in svg.replace("http://www.w3.org/2000/svg", "")
    frame = ci._subject_frame(subject)
    assert {"section", "source", "target", "status"} <= set(frame.columns)
    tsv = ci._tsv_bytes(frame)
    assert b"LacI" in tsv and b"operon_id" in tsv


def test_search_by_gene_tf_and_pathway(k12):
    df, res, _, _ = k12
    for query in ("lacI", "lacZ", "lactosa"):
        refs, _ = ci._make_refs(DATA, "ecoli_k12", df, res, query=query)
        assert refs, query
        assert any(r.loop_id == "lac" for r in refs), query


def test_species_ids_do_not_mix(k12):
    df1, res1, refs1, _ = k12
    df2, res2 = ci._load_data(DATA, "paeruginosa")
    refs2, _ = ci._make_refs(DATA, "paeruginosa", df2, res2)
    ref1 = next(r for r in refs1 if r.kind == "operon")
    ref2 = next(r for r in refs2 if r.kind == "operon")
    assert ref1.key != ref2.key
    assert "ecoli_k12" in ref1.key
    assert "paeruginosa" in ref2.key
    subj2 = ci.build_subject(DATA, "paeruginosa", ref2, df2, res2)
    assert subj2.operon_id == ref2.operon_id
    assert subj2.operon_id in ref2.key


def test_genome_without_loops_shows_operon_evidence():
    df, res = ci._load_data(DATA, "paeruginosa")
    assert not res.get("loops")
    refs, _ = ci._make_refs(DATA, "paeruginosa", df, res)
    assert refs
    subject = ci.build_subject(DATA, "paeruginosa", refs[0], df, res)
    assert subject.kind == "operon"
    assert subject.state in {"weak", "incomplete"}
    assert subject.missing
    svg = ci._render_svg(subject, mode="aprender")
    ET.fromstring(svg)
    assert "sin lazo curado" in svg.lower() or "sin lazo" in svg.lower()


def test_regulon_fur_is_incomplete_but_drawable(k12):
    df, res, refs, _ = k12
    ref = next((r for r in refs if r.kind == "regulon"), None)
    assert ref is not None
    subject = ci.build_subject(DATA, "ecoli_k12", ref, df, res)
    assert subject.state == "incomplete"
    assert subject.regulon_targets
    svg = ci._render_svg(subject, mode="investigar")
    ET.fromstring(svg)
    assert "Fur" in svg


def test_structure_lookup_never_invents():
    found = ci._structure_candidates(DATA, "ecoli_k12", ["P00579"])
    assert found and found[0].is_file()
    assert not ci._structure_candidates(DATA, "ecoli_k12", ["NO_EXISTE_123"])


def test_selftest_message():
    assert ci._selftest().startswith("OK:")
