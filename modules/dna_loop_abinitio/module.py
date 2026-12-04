"""Candidatos de loops de ADN mediados por proteínas, por especie.

No descarga datos ni usa operadores/PWMs curadas. La ruta primaria es TREEMM;
k-mer es complemento y half-site una capa de nicho. Un par candidato no es un
loop demostrado.
"""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext

from .halfsites import halfsite_pairs
from .io import load_genome_data
from .pipeline import (
    AbInitioParams,
    _phase_ensemble,
    _promoter,
    run_species,
    write_outputs,
)
from .treemm import run_treemm
from modules.credits import credit

MODULE_ID = "dna_loop_abinitio"
VERSION = "0.2.0"
TREEMM_BINARY = Path(__file__).resolve().parents[2] / "tools" / "bin" / "treemm"

_OPTIONS = (
    Option(
        "route", "Ruta de motivos", "select", "treemm",
        choices=("treemm", "kmer", "halfsite", "ensemble"),
        help="TREEMM es la ruta primaria; k-mer es complemento; half-site es "
             "una capa de nicho; ensemble ingenuo no se recomienda.",
    ),
    Option(
        "max_operons", "Máximo de operones", "int", 0,
        help="0 = todos; un número limita el escaneo para pruebas.",
        min=0, max=10000,
    ),
    Option(
        "top_motifs", "Máximo de motivos", "int", 6,
        help="Motivos por ruta; no es un número de loops.",
        min=1, max=20,
    ),
    Option(
        "min_pwm_score", "Score mínimo PWM (bits)", "float", 6.0,
        help="Umbral de escaneo; no es probabilidad de unión.",
        min=0.0, max=30.0,
    ),
    Option(
        "scan_radius", "Radio de escaneo (pb)", "int", 1000,
        help="Ventana alrededor del TSS aproximado.",
        min=100, max=5000,
    ),
    Option(
        "min_loop_distance", "Distancia mínima (pb)", "int", 40,
        help="Evita pares solapados o en tándem.",
        min=1, max=1000,
    ),
    Option(
        "max_loop_distance", "Distancia máxima (pb)", "int", 1000,
        help="Ventana primaria de puente proteico.",
        min=40, max=10000,
    ),
    Option(
        "phase_weight", "Peso de fase", "float", 0.6,
        help="Capa blanda; no filtra `intermediate`.",
        min=0.0, max=2.0,
    ),
    Option(
        "max_pairs_per_operon", "Máximo de pares por operón", "int", 3,
        help="Candidatos conservados por operón.",
        min=1, max=20,
    ),
    Option(
        "max_total_pairs", "Máximo de pares", "int", 500,
        help="Tope de filas de candidatos.",
        min=1, max=5000,
    ),
    Option(
        "operon_filter", "Filtro de operón", "text", "",
        help="Opcional: procesar solo un label/ID de operón.",
    ),
)


def _params(config: dict[str, Any]) -> AbInitioParams:
    label = str(config.get("operon_filter") or "").strip()
    return AbInitioParams(
        max_operons=int(config["max_operons"]),
        top_motifs=int(config["top_motifs"]),
        min_pwm_score=float(config["min_pwm_score"]),
        scan_radius=int(config["scan_radius"]),
        min_loop_distance=int(config["min_loop_distance"]),
        max_loop_distance=int(config["max_loop_distance"]),
        phase_weight=float(config["phase_weight"]),
        max_pairs_per_operon=int(config["max_pairs_per_operon"]),
        max_total_pairs=int(config["max_total_pairs"]),
        operon_labels=(label,) if label else (),
    )


def _halfsite_result(data, params: AbInitioParams) -> dict[str, Any]:
    pairs = halfsite_pairs(data, params, max_total=params.max_total_pairs)
    seen: set[str] = set()
    operon_top = []
    for row in pairs:
        if row["operon_id"] in seen:
            continue
        seen.add(row["operon_id"])
        operon_top.append(row)
    for rank, row in enumerate(operon_top, 1):
        row["rank_operon"] = rank
    return {
        "motifs": [], "sites": [], "pairs": pairs, "operon_top": operon_top,
        "summary": {
            "genome": getattr(data, "genome", ""),
            "route": "halfsite",
            "n_operons_scanned": min(
                len(data.operons),
                params.max_operons if params.max_operons > 0 else len(data.operons)),
            "n_motifs": 0, "n_sites": 0, "n_pairs": len(pairs),
            "n_operon_top": len(operon_top),
            "status": "candidate",
            "claim_level": "halfsite_pair_hypothesis",
            "loop_demonstrated": "no",
            "warnings": ["half-site: k-mers parecidos; no unión demostrada"],
        },
    }


@credit("SRC:treemm", role="motivos de promotor")
def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = str(genome or "").strip()
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona una especie activa.")
    try:
        config = MODULE.config(ctx.config)
        params = _params(config)
        route = str(config["route"])
        outdir = Path(ctx.out_root) / MODULE_ID / genome
        data = load_genome_data(Path(ctx.data_root), genome)
        if route in {"treemm", "ensemble"}:
            max_ops = (len(data.operons) if params.max_operons <= 0
                       else params.max_operons)
            proms = [p for p in (_promoter(op, data.seqs)[0]
                                 for op in data.operons[:max_ops]) if p]
            with tempfile.TemporaryDirectory(prefix="treemm_") as tmp:
                motifs = run_treemm(proms, Path(tmp), nmotifs=params.top_motifs)
            if route == "ensemble":
                result = run_species(ctx.data_root, genome, params,
                                     motifs_extra=motifs)
            else:
                result = run_species(ctx.data_root, genome, params,
                                     motifs_override=motifs)
        elif route == "halfsite":
            result = _halfsite_result(data, params)
        else:
            result = run_species(ctx.data_root, genome, params)
        paths = write_outputs(outdir, result)
        metrics = dict(result["summary"])
        metrics.update({
            "route": route,
            "tier_a_tf_context": sum(
                1 for row in result.get("pairs", [])
                if row.get("tier") == "A_tf_context"),
            "tier_b_motif_pair": sum(
                1 for row in result.get("pairs", [])
                if row.get("tier") == "B_motif_pair"),
        })
        warnings = list(result["summary"].get("warnings", []))
        warnings.append("Un par candidato no es un loop demostrado.")
        warnings.append("El TF contextual es un prior, no especificidad de unión.")
        ctx.results[MODULE_ID] = [outdir]
        return ModuleResult(
            MODULE_ID, True, outputs=paths, metrics=metrics,
            warnings=warnings,
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult(MODULE_ID, False,
                            error=f"{type(exc).__name__}: {exc}")


def status_fn(data_root: Path) -> ModuleStatus:
    regulation = Path(data_root) / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    genomes = [
        directory.name for directory in sorted(regulation.iterdir())
        if directory.is_dir() and (directory / "operons.tsv").exists()
    ]
    if not genomes:
        return ModuleStatus(False, ("Sin operons.tsv en data/regulation/.",))
    return ModuleStatus(True, detail={
        "genomes_with_operons": len(genomes),
        "examples": genomes[:5],
        "treemm": TREEMM_BINARY.is_file(),
        "route_default": "treemm" if TREEMM_BINARY.is_file() else "kmer",
        "hint": "candidatos de loops; un candidato no es un loop demostrado",
    })


def selftest_fn() -> str:
    phase = _phase_ensemble(113.0)
    assert phase["phase_score_ensemble"] > 0
    assert "intermediate" in phase["phase_classes"] or "same_face" in phase["phase_classes"]
    assert TREEMM_BINARY.exists()
    return ("candidatos de loops: fase ensemble y TREEMM local OK; "
            "un candidato no es un loop demostrado")


MODULE = Module(
    id=MODULE_ID,
    name="Candidatos de loops de ADN",
    summary="Pares de sitios candidatos a loops mediados por proteínas, con "
            "TREEMM/k-mer, fase blanda y TF contextual. No son loops demostrados.",
    order=54,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("operons", "tf_candidates"),
    produces=("dna_loop_candidates",),
    options=_OPTIONS,
    docs="modules/dna_loop_abinitio/README.md",
    input_kind="genome",
    run_label="Generar candidatos de loops",
    deliverable="dna_loop_candidates",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1–3 min por genoma; TREEMM domina el costo",
)
