"""``dna_architectural``: NAPs y arquitectura local, sin confundir presencia
con unión.

Componente 2 de los cinco. Lee:

- ``tf_candidates.tsv`` (presencia candidata de H-NS/Fis/IHF/HU/StpA);
- ``regulation/<genoma>/nap_occupancy.tsv`` (opcional; ocupación medida);
- regiones y secuencia para features de arquitectura local.

No modela H-NS/Fis/IHF/HU/StpA como operadores discretos, no infiere unión a
partir de la presencia y no emite probabilidades. Sin tabla de ocupación,
``binding_status`` es ``not_checked``.
"""
from __future__ import annotations

import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.dna_topology.contracts import component
from modules.dna_topology.module import (
    extract_regions,
    load_genome_sequence,
    sequence_features,
)
from modules.dna_topology.shape import extended_features
from modules.dna_topology.tableio import read_tsv, write_tsv

from . import benchmark
from .nap import (
    NAP_FACTORS,
    NAP_MODES,
    classify_occupancy,
    detect_nap_presence,
    presence_status,
)

MODULE_ID = "dna_architectural"
VERSION = "0.1.0"
#: Contrato declarativo del componente ``architectural_proteins``.
CONTRACT = component("architectural_proteins")

STATUS_CANDIDATE = "candidate"
STATUS_NO_EVIDENCE = "no_evidence"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_CANDIDATE, STATUS_NO_EVIDENCE, STATUS_NOT_CHECKED)

NAP_OCCUPANCY_PATH = "regulation/{genome}/nap_occupancy.tsv"
MIN_WINDOW_BP = 20

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")

_OPTIONS = (
    Option(
        "window", "Ventana regulatoria (pb)", "int", 200,
        help="Tamaño de la ventana aguas arriba; se trunca en bordes.",
        min=20, max=2000,
    ),
    Option(
        "max_regions", "Máximo de regiones", "int", 200,
        help="Límite de regiones procesadas; no prioriza por score.",
        min=1, max=5000,
    ),
)

PRESENCE_FIELDS = (
    "genome", "factor", "protein_id", "gene", "presence_status",
    "operator_model", "mode", "source", "evidence",
)

CONTEXT_FIELDS = (
    "genome", "region_id", "contig", "start", "end", "strand",
    "window_bp", "window_len", "valid_bp", "status",
    "nap_factors_present", "presence_status", "occupancy_status",
    "binding_status", "at_frac", "a_tract_max", "curvature_proxy",
    "bendability_proxy", "gc_skew", "g4_motif_count", "g4_proxy_per_kb",
    "inverted_repeat_pairs", "repeat_density_proxy", "evidence", "limits",
)

CANDIDATE_FIELDS = (
    "genome", "region_id", "factor", "mechanism", "status", "metric_value",
    "metric_kind", "operator_model", "mode", "evidence", "limits", "source",
)


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    return {option.key: option.clean(raw.get(option.key, option.default))
            for option in _OPTIONS}


def _revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1].upper()


def _window(region: dict[str, Any], seqs: dict[str, str],
            window: int) -> tuple[str, int | None, int | None, str]:
    """Ventana aguas arriba en orientación de transcripción."""
    if not seqs:
        return "", None, None, "sin_secuencia"
    seq = seqs.get(region["contig"])
    if not seq:
        return "", None, None, "contig_ausente"
    strand = region["strand"]
    if strand == "+":
        anchor = region["start"] - 1
        start0 = max(0, anchor - window)
        return seq[start0:anchor], start0, anchor, ""
    if strand == "-":
        start0 = region["end"]
        end0 = min(len(seq), start0 + window)
        return _revcomp(seq[start0:end0]), start0, end0, ""
    return "", None, None, "hebra_desconocida"


def _tf_table(ctx: RunContext, genome: str) -> tuple[list[dict[str, str]],
                                                     bool, str]:
    for path in (
        ctx.out_root / "tf_candidates" / genome / "tf_candidates.tsv",
        ctx.data_root / "tf_candidates" / genome / "tf_candidates.tsv",
    ):
        if path.exists():
            return read_tsv(path), True, str(path)
    return [], False, ""


def _occupancy_table(data_root: Path, genome: str) -> tuple[
        list[dict[str, str]], bool, str]:
    path = data_root / NAP_OCCUPANCY_PATH.format(genome=genome)
    return read_tsv(path), path.exists(), str(path)


def _context_row(genome: str, region: dict[str, Any], params: dict[str, Any],
                 window_len: int, values: dict[str, Any] | None,
                 factors_present: list[str], presence: str,
                 occupancy: str, binding: str, why: str = "") -> dict[str, Any]:
    row = {
        "genome": genome,
        "region_id": region["region_id"],
        "contig": region["contig"],
        "start": region["start"],
        "end": region["end"],
        "strand": region["strand"],
        "window_bp": params["window"],
        "window_len": window_len,
        "valid_bp": (values or {}).get("valid_bp", 0),
        "status": binding,
        "nap_factors_present": ",".join(factors_present),
        "presence_status": presence,
        "occupancy_status": occupancy,
        "binding_status": binding,
        "at_frac": (values or {}).get("at_frac"),
        "a_tract_max": (values or {}).get("a_tract_max"),
        "curvature_proxy": (values or {}).get("curvature_proxy"),
        "bendability_proxy": (values or {}).get("bendability_proxy"),
        "gc_skew": (values or {}).get("gc_skew"),
        "g4_motif_count": (values or {}).get("g4_motif_count"),
        "g4_proxy_per_kb": (values or {}).get("g4_proxy_per_kb"),
        "inverted_repeat_pairs": (values or {}).get(
            "inverted_repeat_pairs"),
        "repeat_density_proxy": (values or {}).get("repeat_density_proxy"),
        "evidence": (
            f"Presencia={presence}; ocupación={occupancy}; unión={binding}"
            + (f"; {why}" if why else "")
        ),
        "limits": ("Presencia de proteína ≠ unión. H-NS/Fis/IHF/HU/StpA no "
                   "son operadores discretos. Sin ocupación medida, unión "
                   "queda not_checked."),
    }
    return row


def _candidate_rows(genome: str, region_id: str,
                    factors_present: set[str], tf_present: bool,
                    occupancy_rows: list[dict[str, str]],
                    occupancy_present: bool, source: str) -> list[dict[str, Any]]:
    """Tres mecanismos por factor: presencia, ocupación y unión."""
    rows: list[dict[str, Any]] = []
    for factor in NAP_FACTORS:
        present = factor in factors_present
        if not tf_present:
            presence = STATUS_NOT_CHECKED
        else:
            presence = STATUS_CANDIDATE if present else STATUS_NO_EVIDENCE
        classified = classify_occupancy(
            occupancy_rows, table_present=occupancy_present,
            region_id=region_id, factor=factor,
        )
        rows.append({
            "genome": genome, "region_id": region_id, "factor": factor,
            "mechanism": "nap_presence", "status": presence,
            "metric_value": 1 if present else 0, "metric_kind": "count",
            "operator_model": "not_discrete",
            "mode": NAP_MODES.get(factor, "unknown"),
            "evidence": ("Presencia candidata en tf_candidates.tsv."
                         if present else
                         "Sin presencia candidata en tf_candidates.tsv."
                         if tf_present else
                         "Sin tabla tf_candidates.tsv."),
            "limits": "Presencia ≠ unión; no es un operador discreto.",
            "source": source,
        })
        rows.append({
            "genome": genome, "region_id": region_id, "factor": factor,
            "mechanism": "nap_occupancy",
            "status": classified["occupancy_status"],
            "metric_value": classified["n_rows"], "metric_kind": "count",
            "operator_model": "not_discrete",
            "mode": NAP_MODES.get(factor, "unknown"),
            "evidence": classified["evidence"],
            "limits": "ChIP es ocupación poblacional; no demuestra unión "
                      "sitio-específica ni función.",
            "source": "nap_occupancy.tsv",
        })
        rows.append({
            "genome": genome, "region_id": region_id, "factor": factor,
            "mechanism": "nap_binding", "status": classified["binding_status"],
            "metric_value": classified["n_rows"], "metric_kind": "count",
            "operator_model": "not_discrete",
            "mode": NAP_MODES.get(factor, "unknown"),
            "evidence": classified["evidence"],
            "limits": "Footprint/EMSA/ChIP-exo se acercan a unión, pero no "
                      "demuestran función ni ocupación in vivo.",
            "source": "nap_occupancy.tsv",
        })
    return rows


def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = str(genome or "").strip()
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    if (not _GENOME_RE.match(genome) or genome in {".", ".."}
            or ".." in genome):
        return ModuleResult(MODULE_ID, False,
                            error=f"Nombre de genoma inválido: {genome!r}.")

    params = _params(ctx.config)
    regions = extract_regions(ctx.data_root, genome, params["max_regions"])
    if not regions:
        return ModuleResult(
            MODULE_ID, False,
            error=f"Sin regiones para {genome}: faltan "
                  f"regulation/{genome}/operons.tsv o genes.tsv.",
        )

    seqs, provenance = load_genome_sequence(ctx.data_root, genome)
    tf_rows, tf_present, tf_source = _tf_table(ctx, genome)
    occupancy_rows, occ_present, occ_source = _occupancy_table(
        ctx.data_root, genome)
    nap_rows = detect_nap_presence(tf_rows)
    factors_present = [row["factor"] for row in nap_rows]
    presence = presence_status(tf_present, factors_present)
    present_set = set(factors_present)

    context: list[dict[str, Any]] = []
    candidates: list[dict[str, Any]] = []
    for region in regions:
        chunk, _start0, _end0, why = _window(
            region, seqs, params["window"])
        values: dict[str, Any] | None = None
        if not why and len(chunk) < MIN_WINDOW_BP:
            why = f"ventana_corta (<{MIN_WINDOW_BP} pb)"
        if not why:
            values = sequence_features(chunk)
            values.update(extended_features(chunk))
            if values["valid_bp"] == 0:
                why = "sin_bases_validas"
                values = None
        if why:
            values = None

        region_factor_rows = []
        for factor in NAP_FACTORS:
            region_factor_rows.append(classify_occupancy(
                occupancy_rows, table_present=occ_present,
                region_id=region["region_id"], factor=factor,
            ))
        occ_statuses = [item["occupancy_status"]
                        for item in region_factor_rows]
        bind_statuses = [item["binding_status"]
                         for item in region_factor_rows]
        occupancy = (STATUS_CANDIDATE if STATUS_CANDIDATE in occ_statuses
                     else STATUS_NO_EVIDENCE if occ_present
                     else STATUS_NOT_CHECKED)
        binding = (STATUS_CANDIDATE if STATUS_CANDIDATE in bind_statuses
                   else STATUS_NO_EVIDENCE if occ_present
                   else STATUS_NOT_CHECKED)
        if not tf_present and not occ_present and values is None:
            binding = STATUS_NOT_CHECKED

        context.append(_context_row(
            genome, region, params, len(chunk), values, factors_present,
            presence, occupancy, binding, why,
        ))
        candidates.extend(_candidate_rows(
            genome, region["region_id"], present_set, tf_present,
            occupancy_rows, occ_present, tf_source or occ_source,
        ))

    outdir = ctx.out_root / MODULE_ID / genome
    presence_path = outdir / "nap_presence.tsv"
    context_path = outdir / "nap_context.tsv"
    candidate_path = outdir / "nap_candidates.tsv"
    benchmark_path = outdir / "benchmark.json"
    contract_path = outdir / "component_contract.json"
    write_tsv(presence_path, nap_rows, PRESENCE_FIELDS)
    write_tsv(context_path, context, CONTEXT_FIELDS)
    write_tsv(candidate_path, candidates, CANDIDATE_FIELDS)
    outdir.mkdir(parents=True, exist_ok=True)
    benchmark_path.write_text(
        json.dumps(benchmark.describe(), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    contract_path.write_text(
        json.dumps(CONTRACT.as_dict(), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    ctx.results[MODULE_ID] = [outdir]

    context_status = Counter(row["status"] for row in context)
    candidate_status = Counter(row["status"] for row in candidates)
    warnings = [
        "La presencia de H-NS/Fis/IHF/HU/StpA no es unión; binding queda "
        "not_checked sin ocupación medida.",
        "H-NS/Fis/IHF/HU/StpA no se modelan como operadores discretos.",
        "El benchmark es no_gold: no se calcula F1 ni accuracy.",
        "Las features de secuencia (AT, curvatura, G4, repeticiones) son "
        "proxies, no mediciones de unión.",
    ]
    if not tf_present:
        warnings.append(
            "Sin tf_candidates.tsv: la presencia de NAPs queda not_checked.")
    if not occ_present:
        warnings.append(
            "Sin nap_occupancy.tsv: ocupación y unión quedan not_checked.")
    if not seqs:
        warnings.append(
            "Sin secuencia: las features de arquitectura quedan vacías.")

    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "presence": presence_path,
            "context": context_path,
            "candidates": candidate_path,
            "benchmark": benchmark_path,
            "contract": contract_path,
        },
        metrics={
            "regions": len(regions),
            "nap_factors_present": len(nap_rows),
            "presence_candidate": sum(
                1 for row in nap_rows
                if row["presence_status"] == STATUS_CANDIDATE),
            "context_candidate": context_status.get(STATUS_CANDIDATE, 0),
            "context_no_evidence": context_status.get(
                STATUS_NO_EVIDENCE, 0),
            "context_not_checked": context_status.get(
                STATUS_NOT_CHECKED, 0),
            "candidate": candidate_status.get(STATUS_CANDIDATE, 0),
            "no_evidence": candidate_status.get(STATUS_NO_EVIDENCE, 0),
            "not_checked": candidate_status.get(STATUS_NOT_CHECKED, 0),
            "tf_table_present": tf_present,
            "occupancy_table_present": occ_present,
            "sequence_available": bool(seqs),
            "sequence_source": provenance.get("path", ""),
            "benchmark_status": benchmark.BENCHMARK_STATUS,
        },
        warnings=warnings,
    )


def status_fn(data_root: Path) -> ModuleStatus:
    regulation = data_root / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    with_regions = [
        directory.name for directory in sorted(regulation.iterdir())
        if directory.is_dir()
        and ((directory / "operons.tsv").exists()
             or (directory / "genes.tsv").exists())
    ]
    if not with_regions:
        return ModuleStatus(
            False, ("Sin operons.tsv ni genes.tsv en regulation/<genoma>/.",))
    tf = [name for name in with_regions
          if (data_root / "tf_candidates" / name
              / "tf_candidates.tsv").exists()]
    occ = [name for name in with_regions
           if (data_root / "regulation" / name
               / "nap_occupancy.tsv").exists()]
    return ModuleStatus(True, detail={
        "hint": "presencia, ocupación y unión son estados separados",
        "genomes_with_regions": len(with_regions),
        "genomes_with_tf_candidates": len(tf),
        "genomes_with_nap_occupancy": len(occ),
        "examples": with_regions[:5],
    })


def selftest_fn() -> str:
    """Autoprueba sintética; sin red, sin datos reales."""
    rows = [
        {"tf_candidate": "yes", "gene": "hns", "protein_id": "p1",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "fis", "protein_id": "p2",
         "component": "architectural"},
        {"tf_candidate": "yes", "gene": "lexA", "protein_id": "p3",
         "component": "enzyme"},
    ]
    found = detect_nap_presence(rows)
    factors = [row["factor"] for row in found]
    assert "H-NS" in factors and "Fis" in factors
    assert "LexA" not in factors
    assert all(row["operator_model"] == "not_discrete" for row in found)

    absent = classify_occupancy([], table_present=False,
                                region_id="r1", factor="H-NS")
    assert absent["binding_status"] == STATUS_NOT_CHECKED

    chip = [{"region_id": "r1", "factor": "hns", "factor_class": "nucleoid",
             "evidence_kind": "chip", "value": "1", "method": "chip"}]
    chip_state = classify_occupancy(chip, table_present=True,
                                    region_id="r1", factor="H-NS")
    assert chip_state["occupancy_status"] == STATUS_CANDIDATE
    assert chip_state["binding_status"] == STATUS_NO_EVIDENCE

    footprint = [{"region_id": "r1", "factor": "hns",
                  "factor_class": "nucleoid", "evidence_kind": "footprint",
                  "value": "1", "method": "footprint"}]
    fp_state = classify_occupancy(footprint, table_present=True,
                                  region_id="r1", factor="H-NS")
    assert fp_state["binding_status"] == STATUS_CANDIDATE
    return ("NAPs sintéticas OK: presencia, ocupación y unión separadas; "
            "operator_model=not_discrete")


MODULE = Module(
    id=MODULE_ID,
    name="Proteínas arquitectónicas (NAPs)",
    summary="Presencia, ocupación y unión de H-NS/Fis/IHF/HU/StpA en estados "
            "separados; no son operadores discretos.",
    order=52,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("operons", "genes", "tf_candidates"),
    options=_OPTIONS,
    docs="modules/dna_architectural/README.md",
    input_kind="genome",
    run_label="Anotar contexto de NAPs",
    produces=("nap_presence", "nap_context", "dna_architectural_candidates"),
    deliverable="nap_presence",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por 200 regiones (sin red)",
)
