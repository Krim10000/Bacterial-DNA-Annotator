"""Plantillas para crear las tablas de interfaz de topología/torsión.

No inventa mediciones: escribe cabeceras TSV vacías (o un JSON de PWMs vacío)
en las rutas que los módulos ya leen. El usuario o un pipeline posterior debe
rellenarlas con datos medidos y su procedencia.

Uso CLI::

    python -m modules.dna_topology.templates <destino> <genoma>

Por defecto no sobrescribe archivos existentes.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from .tableio import write_tsv

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")

TORSION_MEASUREMENTS_HEADER = (
    "region_id", "measure", "value", "unit", "bp", "method", "source",
    "citation",
)
TOPOISOMERASES_HEADER = (
    "region_id", "gene", "family", "evidence_kind", "value", "method",
    "source", "citation",
)
OCCUPANCY_HEADER = (
    "region_id", "factor", "factor_class", "evidence_kind", "value",
    "method", "source", "citation",
)
NAP_OCCUPANCY_HEADER = OCCUPANCY_HEADER
SITES_HEADER = (
    "site_id", "region_id", "contig", "start", "end", "strand", "motif",
    "family", "source", "evidence",
)

#: Ruta relativa a ``data_root`` -> cabecera TSV.
TSV_TEMPLATES = {
    "regulation/{genome}/torsion_measurements.tsv":
        TORSION_MEASUREMENTS_HEADER,
    "regulation/{genome}/topoisomerases.tsv": TOPOISOMERASES_HEADER,
    "regulation/{genome}/occupancy.tsv": OCCUPANCY_HEADER,
    "regulation/{genome}/nap_occupancy.tsv": NAP_OCCUPANCY_HEADER,
    "regulation/{genome}/dna_sites.tsv": SITES_HEADER,
}

#: JSON de PWMs vacío; ``read_pwms`` lo acepta sin generar sitios.
PWM_TEMPLATE = {
    "pwms": [],
    "note": ("Rellenar con PWMs reales; los hits son candidatos, no sitios "
             "unidos."),
}


def write_templates(dest: Path, genome: str, *,
                    overwrite: bool = False) -> list[dict[str, object]]:
    """Crea plantillas bajo ``dest/regulation/<genome>/``.

    Devuelve una lista de ``{"path", "created", "kind"}``. No escribe fuera de
    ``dest`` y no genera valores.
    """
    genome = str(genome or "").strip()
    if (not genome or not _GENOME_RE.match(genome)
            or genome in {".", ".."} or ".." in genome):
        raise ValueError(f"genoma inválido: {genome!r}")
    dest = Path(dest)
    out: list[dict[str, object]] = []
    for template, header in TSV_TEMPLATES.items():
        path = dest / template.format(genome=genome)
        if path.exists() and not overwrite:
            out.append({"path": path, "created": False, "kind": "tsv"})
            continue
        write_tsv(path, [], header)
        out.append({"path": path, "created": True, "kind": "tsv"})

    pwm_path = dest / "regulation" / genome / "dna_pwms.json"
    if pwm_path.exists() and not overwrite:
        out.append({"path": pwm_path, "created": False, "kind": "json"})
    else:
        pwm_path.parent.mkdir(parents=True, exist_ok=True)
        pwm_path.write_text(
            json.dumps(PWM_TEMPLATE, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )
        out.append({"path": pwm_path, "created": True, "kind": "json"})
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Crea plantillas TSV/JSON vacías para las interfaces de "
                    "torsión, ocupación, NAPs y loops.")
    parser.add_argument("dest", type=Path,
                        help="data_root de destino (p. ej. data/)")
    parser.add_argument("genome", help="id del genoma")
    parser.add_argument("--overwrite", action="store_true",
                        help="sobrescribe plantillas existentes")
    args = parser.parse_args(argv)
    rows = write_templates(args.dest, args.genome,
                           overwrite=args.overwrite)
    for row in rows:
        state = "creado" if row["created"] else "existente"
        print(f"{state}: {row['path']}")
    print("Rellena las tablas con datos medidos y su fuente; el módulo no "
          "inventa valores.")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
