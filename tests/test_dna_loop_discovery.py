"""Descubrimiento de loops: el PWM encuentra O1/O2/O3 sin offsets del loop."""
from __future__ import annotations

from pathlib import Path

from modules.dna_loop_discovery.discover import discover
from modules.dna_loop_discovery.motif import (
    pwm_from_sequences,
    read_fasta,
    read_prodoric_sites,
    scan,
)

ROOT = Path(__file__).resolve().parents[1]
GENOME = ROOT / "data" / "allostery" / "work" / "ecoli_k12.fna"
OPERONS = ROOT / "data" / "regulation" / "ecoli_k12" / "operons.tsv"
PRODORIC = (ROOT / "data" / "regulatory" / "external" / "prodoric"
            / "prodoric_binding_sites.tsv")
KNOWN = {
    (365922, 365942, "+"),  # O2
    (366323, 366343, "-"),  # O1
    (366415, 366435, "-"),  # O3
}


def _pwm():
    sites = read_prodoric_sites(PRODORIC, "LacI")
    assert len(sites) == 2
    return pwm_from_sequences(sites, "LacI_PRODORIC")


def test_scan_recovers_known_operators_without_loop_offsets():
    contig, seq = read_fasta(GENOME)
    hits = scan(_pwm(), seq, contig, start=365700, end=366800,
                min_score=10.0)
    loci = {(hit.start, hit.end, hit.strand) for hit in hits}
    assert KNOWN <= loci
    assert len(hits) <= 5  # tres operadores + un hit extra como máximo


def test_discovery_ranks_o1_o3_and_o1_o2_as_candidates():
    hits, pairs, meta = discover(
        genome_path=GENOME, operons_path=OPERONS,
        prodoric_path=PRODORIC, tf="LacI", operon_label="lacZYA",
        min_score=10.0, window=2000, max_distance_bp=1000,
    )
    assert len(hits) >= 3
    top = pairs[:3]
    by_ends = {
        (row["start_a"], row["start_b"]): row
        for row in top
    }
    assert (366323, 366415) in by_ends  # O1–O3
    assert (365922, 366323) in by_ends  # O1–O2
    assert by_ends[(366323, 366415)]["distance_bp"] == 92
    assert by_ends[(365922, 366323)]["distance_bp"] == 401
    for row in top:
        assert row["status"] == "candidate"
        assert row["claim_level"] == "motif_pair_hypothesis"
        assert row["loop_demonstrated"] == "no"
        assert 0.0 < row["phase_score"] <= 1.0
        assert 0.0 < row["phase_score_ensemble"] <= 1.0
        assert row["phase_best_period"] in (10.3, 10.4, 10.5, 10.6, 11.1)
        assert row["phase_classes"]
    # La fase intermedia no se usa como filtro: O1–O3 y O1–O2 siguen arriba.
    assert by_ends[(366323, 366415)]["phase_class"] == "intermediate"
    assert by_ends[(365922, 366323)]["phase_class"] == "intermediate"
    assert meta["n_motif_sites"] == 2
    assert meta["loop_demonstrated"] == "no"


def test_discovery_code_does_not_hardcode_loop_coordinates():
    text = (ROOT / "modules" / "dna_loop_discovery" / "discover.py").read_text(
        encoding="utf-8")
    for coord in ("366323", "365922", "366415"):
        assert coord not in text
