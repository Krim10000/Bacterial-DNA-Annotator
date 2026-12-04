"""Membrana: hélices transmembrana, señal péptido, lipoproteínas y transporte."""
from __future__ import annotations

from pathlib import Path

from modules._summary import counts, read_tsv, write_summary
from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit


def _membrane_path(data_root: Path, genome: str) -> Path | None:
    """Tabla de membrana del genoma: piloto o lote completo del catálogo."""
    for candidate in (data_root / "membrane" / f"{genome}.tsv",
                      data_root / "membrane" / "full" / f"{genome}.tsv"):
        if candidate.is_file() and candidate.stat().st_size > 0:
            return candidate
    return None


def _status(data_root: Path):
    if (data_root / "membrane").exists():
        return ModuleStatus(True)
    return ModuleStatus(False, ("Faltan datos de membrana.",
                                "Genera con `python scripts/membrane/06_run_full.py`."))


def _genome_status(data_root: Path, genome: str) -> ModuleStatus:
    if _membrane_path(data_root, genome) is not None:
        return ModuleStatus(True)
    return ModuleStatus(False, (
        f"Sin datos de membrana para {genome}.",
        "Es una tabla precalculada por genoma: genera la capa con "
        "`python scripts/membrane/06_run_full.py` (o el lote que corresponda)."))


@credit("SRC:hmmer", "SRC:pfam", role="dominios")
@credit("SRC:uniprot", role="anotación")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    path = _membrane_path(ctx.data_root, genome)
    if path is None:
        return ModuleResult("membrane", False,
                            error=f"Sin datos de membrana para {genome}.")
    rows = read_tsv(path)
    data = {
        "genome": genome,
        "source": str(path.relative_to(ctx.data_root)),
        "rows": len(rows),
        "by_type": counts(rows, "type"),
        "by_confidence": counts(rows, "confidence"),
    }
    out, res = write_summary(ctx, "membrane", genome, data)
    res.outputs["source"] = path
    return res


MODULE = Module(
    id="membrane",
    name="Membrana y transporte",
    summary="Clasifica proteínas de membrana, señal péptido, lipoproteínas y "
            "transportadores.",
    order=80,
    category="genómica",
    scope="reference_species",
    modes=('species',),
    options=(
        Option("tm", "Hélices transmembrana", "bool", True,
               help="Hidrofobicidad tipo Kyte-Doolittle; heurística, no TMHMM."),
        Option("signal", "Señal péptido", "bool", True,
               help="Predicción heurística; no sustituye SignalP."),
        Option("lipoprotein", "Lipoproteínas", "bool", True,
               help="Motivo lipobox y procesamiento."),
        Option("transporters", "Transportadores y sustrato", "bool", True,
               help="Solo asigna sustrato cuando es explícito."),
    ),
    genome_status_fn=_genome_status,
    docs="modules/membrane/README.md",
    input_kind="genome",
    run_label="Resumir membrana",
    consumes=("genome",),
    produces=("membrane",),
    deliverable="membrane",
    run_fn=_run,
    status_fn=_status,
    estimate_fn=lambda cfg: "~5 min por genoma",
)
