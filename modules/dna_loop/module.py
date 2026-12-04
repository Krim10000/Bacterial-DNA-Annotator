"""``dna_loop``: geometría de loops físicos de ADN, nunca un loop demostrado.

Entradas:

- ``regulation/<genoma>/dna_sites.tsv`` con sitios por coordenadas,
  orientación, motivo y evidencia;
- ``regulation/<genoma>/dna_pwms.json`` con PWMs para generar sitios
  candidatos (no unión);
- regiones y secuencia para agrupar pares y escanear PWMs.

Salidas: ``loop_sites.tsv``, ``loop_geometry.tsv`` y ``loop_evidence.tsv``.
``candidate`` significa "geometría compatible"; ``claim_level`` siempre es
``geometry_only`` y ``loop_demonstrated`` siempre es ``no``. LacI O1/O2/O3 es
un caso de estudio, no entrenamiento.
"""
from __future__ import annotations

import json
import re
from collections import Counter
from dataclasses import replace
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.dna_topology.contracts import component
from modules.dna_topology.module import extract_regions, load_genome_sequence
from modules.dna_topology.tableio import write_tsv

from . import benchmark
from .case import CASE_PATH, load_case
from .geometry import (
    EVIDENCE_FIELDS,
    GEOMETRY_FIELDS,
    MAX_LOOP_DISTANCE_BP,
    MIN_LOOP_DISTANCE_BP,
    PHASE_PERIOD_BP,
    PHASE_TOLERANCE_BP,
    SITE_FIELDS,
    Site,
    loop_pairs,
    pwm_sites_from_regions,
    read_pwms,
    read_sites,
    region_evidence,
    site_row,
)

MODULE_ID = "dna_loop"
VERSION = "0.1.0"
#: Contrato declarativo del componente ``dna_loops``.
CONTRACT = component("dna_loops")

STATUS_CANDIDATE = "candidate"
STATUS_NO_EVIDENCE = "no_evidence"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_CANDIDATE, STATUS_NO_EVIDENCE, STATUS_NOT_CHECKED)

SITES_PATH = "regulation/{genome}/dna_sites.tsv"
PWMS_PATH = "regulation/{genome}/dna_pwms.json"

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")

_OPTIONS = (
    Option(
        "max_distance", "Distancia máxima (pb)", "int",
        MAX_LOOP_DISTANCE_BP,
        help="Distancia máxima entre centros de sitios; fuera de rango es "
             "no_evidence.",
        min=1, max=100000,
    ),
    Option(
        "min_distance", "Distancia mínima (pb)", "int",
        MIN_LOOP_DISTANCE_BP,
        help="Distancia mínima entre centros; evita sitios solapados.",
        min=1, max=10000,
    ),
    Option(
        "period", "Período helicoidal (pb)", "float", PHASE_PERIOD_BP,
        help="Período usado para la fase; no se ajusta con datos LacI.",
        min=9.0, max=12.0,
    ),
    Option(
        "phase_tolerance", "Tolerancia de fase (pb)", "float",
        PHASE_TOLERANCE_BP,
        help="Desviación máxima a un giro entero o medio para compatibilidad.",
        min=0.0, max=6.0,
    ),
    Option(
        "required_orientation", "Orientación requerida", "select", "any",
        help="Filtro declarado de orientación relativa.",
        choices=("any", "same", "inverted"),
    ),
    Option(
        "max_pairs", "Máximo de pares", "int", 500,
        help="Límite de pares por ejecución; el exceso se reporta.",
        min=1, max=20000,
    ),
    Option(
        "pwm_min_score", "Score mínimo PWM (bits)", "float", 6.0,
        help="Umbral de log-odds para sitios PWM; no es una probabilidad de "
             "unión.",
        min=0.0, max=30.0,
    ),
    Option(
        "window", "Ventana regulatoria (pb)", "int", 200,
        help="Ventana aguas arriba para escanear PWMs.",
        min=20, max=2000,
    ),
    Option(
        "max_regions", "Máximo de regiones", "int", 200,
        help="Límite de regiones procesadas.",
        min=1, max=5000,
    ),
)


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    out = {option.key: option.clean(raw.get(option.key, option.default))
           for option in _OPTIONS}
    if out["min_distance"] > out["max_distance"]:
        raise ValueError("min_distance no puede superar max_distance")
    return out


def _dedupe_sites(sites: list[Site]) -> list[Site]:
    """Prefiere coordenadas curadas sobre hits PWM en el mismo intervalo."""
    chosen: dict[tuple[str, int, int, str], Site] = {}
    for site in sites:
        key = (site.contig, site.start, site.end, site.strand)
        previous = chosen.get(key)
        if previous is None or (previous.source == "pwm"
                                and site.source != "pwm"):
            chosen[key] = site
    return sorted(chosen.values(),
                  key=lambda site: (site.region_id, site.contig,
                                    site.start, site.end, site.strand))


def _synthetic_regions(sites: list[Site]) -> list[dict[str, Any]]:
    """Regiones mínimas a partir de sitios si no hay operones/genes."""
    groups: dict[str, list[Site]] = {}
    for site in sites:
        key = site.region_id or site.contig
        groups.setdefault(key, []).append(site)
    regions: list[dict[str, Any]] = []
    for key, group in groups.items():
        contig = group[0].contig
        regions.append({
            "region_id": key,
            "region_kind": "site_group",
            "region_label": key,
            "source": "dna_sites.tsv",
            "contig": contig,
            "start": min(site.start for site in group),
            "end": max(site.end for site in group),
            "strand": "+",
        })
    return regions


def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = str(genome or "").strip()
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    if (not _GENOME_RE.match(genome) or genome in {".", ".."}
            or ".." in genome):
        return ModuleResult(MODULE_ID, False,
                            error=f"Nombre de genoma inválido: {genome!r}.")

    params = _params(ctx.config)
    sites_path = ctx.data_root / SITES_PATH.format(genome=genome)
    pwms_path = ctx.data_root / PWMS_PATH.format(genome=genome)
    coordinate_sites = read_sites(sites_path)
    pwms = read_pwms(pwms_path)
    regions = extract_regions(ctx.data_root, genome, params["max_regions"])
    if not regions and coordinate_sites:
        coordinate_sites = [
            replace(site, region_id=site.region_id or site.contig)
            for site in coordinate_sites
        ]
        regions = _synthetic_regions(coordinate_sites)
    if not regions:
        return ModuleResult(
            MODULE_ID, False,
            error=(f"Sin regiones para {genome}: faltan "
                   f"regulation/{genome}/operons.tsv, genes.tsv o "
                   "dna_sites.tsv. Los PWMs necesitan regiones para definir "
                   "la ventana de escaneo."),
        )

    seqs, provenance = load_genome_sequence(ctx.data_root, genome)
    pwm_sites: list[Site] = []
    if pwms:
        if seqs:
            pwm_sites = pwm_sites_from_regions(
                pwms, regions, seqs, window=params["window"],
                min_score=params["pwm_min_score"],
            )
        else:
            pwm_sites = []
    sites = _dedupe_sites(coordinate_sites + pwm_sites)

    pairs, truncated = loop_pairs(
        sites, period=params["period"],
        tolerance_bp=params["phase_tolerance"],
        min_distance_bp=params["min_distance"],
        max_distance_bp=params["max_distance"],
        required_orientation=params["required_orientation"],
        max_pairs=params["max_pairs"],
    )
    for row in pairs:
        row["genome"] = genome
    evidence_rows = region_evidence(genome, regions, sites, pairs)
    site_rows = [site_row(genome, site) for site in sites]

    distances = [row["distance_bp"] for row in pairs
                 if row.get("distance_bp")]
    bench = benchmark.describe()
    bench["geometry"] = benchmark.geometry_summary(pairs)
    bench["phase_null"] = benchmark.phase_uniform_null(
        distances, seed=0, n_null=500,
        period=params["period"],
        tolerance_bp=params["phase_tolerance"],
    )
    bench["laci_case"] = {
        "path": str(CASE_PATH.name),
        "role": "case_study_not_training",
        "used_for_training": False,
    }

    outdir = ctx.out_root / MODULE_ID / genome
    sites_out = outdir / "loop_sites.tsv"
    geometry_out = outdir / "loop_geometry.tsv"
    evidence_out = outdir / "loop_evidence.tsv"
    benchmark_out = outdir / "benchmark.json"
    contract_out = outdir / "component_contract.json"
    write_tsv(sites_out, site_rows, SITE_FIELDS)
    write_tsv(geometry_out, pairs, GEOMETRY_FIELDS)
    write_tsv(evidence_out, evidence_rows, EVIDENCE_FIELDS)
    outdir.mkdir(parents=True, exist_ok=True)
    benchmark_out.write_text(
        json.dumps(bench, ensure_ascii=False, indent=2), encoding="utf-8")
    contract_out.write_text(
        json.dumps(CONTRACT.as_dict(), ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    ctx.results[MODULE_ID] = [outdir]

    pair_status = Counter(row["status"] for row in pairs)
    evidence_status = Counter(row["status"] for row in evidence_rows)
    warnings = [
        "Un par compatible es un loop candidato (claim_level=geometry_only), "
        "no un loop demostrado.",
        "Los sitios PWM son candidatos; no son sitios unidos.",
        "El benchmark es no_gold: no se calcula F1 ni accuracy.",
        "LacI O1/O2/O3 es caso de estudio, no entrenamiento.",
        "Sin ensayo de looping (p. ej. 3C) no se afirma un loop físico.",
    ]
    if not coordinate_sites:
        warnings.append(
            "Sin dna_sites.tsv: los únicos sitios posibles son PWM o no hay "
            "sitios.")
    if not pwms:
        warnings.append(
            "Sin dna_pwms.json: no se generan sitios PWM.")
    if truncated:
        warnings.append(
            f"{truncated} par(es) no evaluados por max_pairs={params['max_pairs']}.")
    if not seqs and pwms:
        warnings.append(
            "Sin secuencia: los PWMs no se pudieron escanear.")

    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "sites": sites_out,
            "geometry": geometry_out,
            "evidence": evidence_out,
            "benchmark": benchmark_out,
            "contract": contract_out,
        },
        metrics={
            "regions": len(regions),
            "sites": len(sites),
            "coordinate_sites": len(coordinate_sites),
            "pwm_sites": len(pwm_sites),
            "pairs": len(pairs),
            "candidate": pair_status.get(STATUS_CANDIDATE, 0),
            "no_evidence": pair_status.get(STATUS_NO_EVIDENCE, 0),
            "not_checked": pair_status.get(STATUS_NOT_CHECKED, 0),
            "region_candidate": evidence_status.get(STATUS_CANDIDATE, 0),
            "region_no_evidence": evidence_status.get(STATUS_NO_EVIDENCE, 0),
            "region_not_checked": evidence_status.get(STATUS_NOT_CHECKED, 0),
            "pairs_truncated": truncated,
            "benchmark_status": benchmark.BENCHMARK_STATUS,
            "sequence_available": bool(seqs),
            "sequence_source": provenance.get("path", ""),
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
    with_sites = [
        directory.name for directory in sorted(regulation.iterdir())
        if directory.is_dir()
        and ((directory / "dna_sites.tsv").exists()
             or (directory / "dna_pwms.json").exists())
    ]
    if not with_regions and not with_sites:
        return ModuleStatus(
            False, ("Sin regiones ni dna_sites.tsv/dna_pwms.json.",))
    return ModuleStatus(True, detail={
        "hint": "geometría de pares; un loop candidato no es un loop demostrado",
        "genomes_with_regions": len(with_regions),
        "genomes_with_sites_or_pwms": len(with_sites),
        "examples": sorted(set(with_regions + with_sites))[:5],
        "sites_optional": True,
    })


def selftest_fn() -> str:
    """Autoprueba sintética; sin red y sin datos reales."""
    from .geometry import Site, pair_geometry

    a = Site("s1", "r1", "ctg", 100, 120, "+")
    b = Site("s2", "r1", "ctg", 121, 141, "-")
    geoms = pair_geometry(a, b, period=10.5, tolerance_bp=1.5,
                          min_distance_bp=1, max_distance_bp=1000)
    assert geoms["status"] == STATUS_CANDIDATE
    assert geoms["claim_level"] == "geometry_only"
    assert geoms["loop_demonstrated"] == "no"
    assert geoms["turns"] == 2.0
    assert geoms["same_face"] is True

    far = Site("s3", "r1", "ctg", 5000, 5020, "+")
    out = pair_geometry(a, far, min_distance_bp=1, max_distance_bp=1000)
    assert out["status"] == STATUS_NO_EVIDENCE

    other = Site("s4", "r2", "ctg2", 100, 120, "+")
    missing = pair_geometry(a, other)
    assert missing["status"] == STATUS_NOT_CHECKED

    case = load_case()
    assert case["role"] == "case_study_not_training"
    assert case["training"] is False
    return ("geometría sintética OK: fase, orientación y estados; "
            "LacI marcado como caso de estudio")


MODULE = Module(
    id=MODULE_ID,
    name="Loops físicos de ADN (geometría)",
    summary="Distancia, orientación y fase helicoidal de pares de sitios; "
            "un loop candidato no es un loop demostrado.",
    order=53,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("operons", "dna_sites"),
    options=_OPTIONS,
    docs="modules/dna_loop/README.md",
    input_kind="genome",
    run_label="Calcular geometría de loops",
    produces=("dna_loop_sites", "dna_loop_geometry", "dna_loop_evidence"),
    deliverable="dna_loop_sites",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por 200 regiones y 500 pares",
)
