#!/usr/bin/env python3
"""Diagnostico de los falsos negativos de F2/EnzyMM frente a M-CSA.

El benchmark 30+30 esta retractado y no se usa para calibrar nada. Se usa
unicamente como caso de diagnostico: F2 (EnzyMM) solo reporta 5 de 30
positivos. Este script separa las causas de los 25 positivos sin hit:

  template_absent              la EC no tiene ninguna plantilla M-CSA
  template_exists_geometry_fail la EC tiene plantilla pero no hubo match
  construct_mismatch           el PDB no contiene el dominio catalitico
  not_enzyme                   la etiqueta positiva no es una enzima
  unknown                      no se pudo atribuir

Metodo (solo lectura sobre el repo):

1. Lee `labels30.tsv` para fijar los 30 positivos y `labels_audited.tsv`
   para la EC/estado auditado.
2. Lee los hits de F2 de `run30/enzymm/enzymm.tsv`.
3. Lee `MCSA_EC_mapping.json` (1003 entradas M-CSA -> EC) y el catalogo de
   plantillas de EnzyMM 0.5.0. El catalogo se reconstruye parseando las
   cabeceras REMARK y los ATOM de las 7.605 plantillas `.pdb` (sin cargar
   pyjess, para que sea rapido). La EC de cada plantilla se calcula como en
   `enzymm.template.Template.ec`: REMARK EC + mapping M-CSA + EC de SIFTS.
4. Clasifica los 25 positivos sin hit.
5. Opcionalmente (`--probes`) corre EnzyMM sobre el subconjunto de plantillas
   de la EC del positivo, con `--unfiltered`, `--match-small-templates` y
   parametros mas permisivos, para distinguir "no hay match geometrico" de
   "el match existe pero lo descarta el filtro". Los subconjuntos y salidas
   van a /tmp; nunca se escribe en el benchmark.

No modifica `webapp/`, tests, `filters30.tsv` ni el benchmark. La unica
salida es el TSV indicado con `--out` (por defecto
`data/benchmark/structural_filters/mcsa_gap_analysis.tsv`).

Uso:
    .venv/bin/python scripts/structure/analyze_mcsa_gaps.py
    .venv/bin/python scripts/structure/analyze_mcsa_gaps.py --probes
    .venv/bin/python scripts/structure/analyze_mcsa_gaps.py --probes --out /tmp/gaps.tsv

Nota: con `--probes` se ejecuta EnzyMM; usar `nice -n 19` y `-j 1` (ya es el
default del script) para no competir con otros procesos.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BENCH = ROOT / "data" / "benchmark" / "structural_filters"
DEFAULT_ENZYMM_PKG = ROOT / ".venv" / "lib" / "python3.10" / "site-packages" / "enzymm"
DEFAULT_OUT = DEFAULT_BENCH / "mcsa_gap_analysis.tsv"

TAXONOMY = (
    "template_absent",
    "template_exists_geometry_fail",
    "construct_mismatch",
    "not_enzyme",
    "unknown",
)

# EC extraidas de labels_audited.tsv (texto libre). El regex exige "EC <token>";
# no captura "EC de subclase 1.11.1/1.7" de las mioglobinas.
EC_RE = re.compile(r"\bEC\s+([0-9][0-9A-Za-z.\-]*)")
UNIPROT_RE = re.compile(r"UniProt\s+([A-Z0-9]{6,10})")


@dataclass
class TemplateInfo:
    path: Path
    mcsa_id: Optional[int]
    pdb_id: Optional[str]
    header_ecs: set[str]
    chains: set[str]
    effective_size: int
    n_residues: int
    # EC M-CSA "primaria": REMARK EC + mapping M-CSA -> EC.
    primary_ecs: set[str] = field(default_factory=set)
    # EC que EnzyMM asocia a la plantilla: primaria + SIFTS (Template.ec).
    template_ecs: set[str] = field(default_factory=set)


@dataclass
class ProbeHit:
    template_pdb_id: str
    template_mcsa_id: str
    template_ec: str
    template_effective_size: str
    rmsd: str
    log_evalue: str
    predicted_correct: str
    matched_residues: str


@dataclass
class ProbeRun:
    label: str
    returncode: int
    n_hits: int
    hits: list[ProbeHit]
    error: str = ""


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_labels(bench: Path) -> tuple[list[dict[str, str]], dict[str, dict[str, str]]]:
    labels30 = read_tsv(bench / "labels30.tsv")
    audited = {r["pdb"]: r for r in read_tsv(bench / "labels_audited.tsv")}
    return labels30, audited


def load_mapping(enzymm_pkg: Path) -> dict[str, str]:
    with (enzymm_pkg / "data" / "MCSA_EC_mapping.json").open() as fh:
        return json.load(fh)


def load_sifts(enzymm_pkg: Path) -> dict[str, dict]:
    path = enzymm_pkg / "data" / "pdb_sifts.json"
    if not path.exists():
        return {}
    with path.open() as fh:
        return json.load(fh)


def parse_template(path: Path) -> TemplateInfo:
    """Parsea una plantilla sin pyjess.

    El formato de atomo es:
        ATOM  <match_mode> <atom_name> <residue_field> <chain> <resnum> ...
    `residue_field` lleva prefijo Z cuando pyjess debe separar el tipo de
    residuo (p. ej. `ZHIS` -> HIS, `ZANY` -> ANY). Cada 3 lineas ATOM forman
    una Residue; `effective_size` cuenta las residues `specific` (todos los
    match_mode < 100) y no backbone (ANY/XXX).
    """
    mcsa_id: Optional[int] = None
    pdb_id: Optional[str] = None
    header_ecs: list[str] = []
    chains: set[str] = set()
    effective = 0
    n_res = 0
    triplet: list[tuple[int, str]] = []

    with path.open(errors="replace") as fh:
        for line in fh:
            if line.startswith("REMARK"):
                tok = line.split()
                if len(tok) < 3:
                    continue
                key = tok[1]
                if key == "MCSA_ID" and mcsa_id is None:
                    try:
                        mcsa_id = int(tok[2])
                    except ValueError:
                        pass
                elif key == "EC":
                    header_ecs.append(tok[2])
                elif key == "PDB_ID" and pdb_id is None:
                    pdb_id = tok[2].lower()
            elif line.startswith("ATOM"):
                # Formato de columnas fijas (¡no split()!): con nombres de
                # atomo de 4 caracteres el atomo y el residuo van pegados,
                # p. ej. "ATOM      3  OD1ZASP A  25 ...".
                #   match_mode: 4-11 | atomo: 12-16 | residuo: 16-20
                #   cadena: 21     | resnum: 22-26
                try:
                    match_mode = int(line[4:11])
                except ValueError:
                    continue
                residue_field = line[16:20].strip()
                if not residue_field:
                    continue
                resname = residue_field[1:] if residue_field.startswith("Z") else residue_field
                chain = line[21].strip()
                if chain:
                    chains.add(chain)
                triplet.append((match_mode, resname))
                if len(triplet) == 3:
                    if all(mm < 100 for mm, _ in triplet) and triplet[0][1] not in {
                        "ANY",
                        "XXX",
                    }:
                        effective += 1
                    n_res += 1
                    triplet = []

    return TemplateInfo(
        path=path,
        mcsa_id=mcsa_id,
        pdb_id=pdb_id,
        header_ecs=set(header_ecs),
        chains=chains,
        effective_size=effective,
        n_residues=n_res,
    )


def build_catalog(
    template_dir: Path,
    mapping: dict[str, str],
    sifts: dict[str, dict],
) -> list[TemplateInfo]:
    catalog: list[TemplateInfo] = []
    for path in sorted(template_dir.rglob("*.pdb")):
        info = parse_template(path)
        primary = set(info.header_ecs)
        if info.mcsa_id is not None:
            mapped = mapping.get(str(info.mcsa_id))
            if mapped:
                primary.add(mapped)
        ecs = set(primary)
        if info.pdb_id:
            for chain in info.chains:
                sub = sifts.get(info.pdb_id + chain, {})
                for ec in sub.get("ec", []):
                    if ec and ec != "?":
                        ecs.add(ec)
        info.primary_ecs = primary
        info.template_ecs = ecs
        catalog.append(info)
    return catalog


def invert_mapping(mapping: dict[str, str]) -> dict[str, list[int]]:
    inv: dict[str, list[int]] = defaultdict(list)
    for mcsa_id, ec in mapping.items():
        inv[ec].append(int(mcsa_id))
    for ids in inv.values():
        ids.sort()
    return dict(inv)


def ec_stats(ec: str, catalog: list[TemplateInfo]) -> dict[str, object]:
    """Estadisticas de cobertura M-CSA para una EC.

    `total`/`eff_ge3`/`eff_lt3`/`max_eff` cuentan solo plantillas con la EC
    primaria (REMARK EC o mapping M-CSA). `cross_*` cuenta las que solo
    llevan la EC por SIFTS (p. ej. 1u8u para 3.4.21.-), que EnzyMM tambien
    considera al buscar pero no son cobertura M-CSA de esa EC.
    """
    primary = [t for t in catalog if ec in t.primary_ecs]
    cross = [t for t in catalog if ec in t.template_ecs and ec not in t.primary_ecs]
    return {
        "total": len(primary),
        "eff_ge3": sum(1 for t in primary if t.effective_size >= 3),
        "eff_lt3": sum(1 for t in primary if t.effective_size < 3),
        "mcsa_ids": sorted({t.mcsa_id for t in primary if t.mcsa_id is not None}),
        "max_eff": max((t.effective_size for t in primary), default=0),
        "cross_total": len(cross),
        "cross_eff_ge3": sum(1 for t in cross if t.effective_size >= 3),
    }


def f2_hits(bench: Path) -> dict[str, list[dict[str, str]]]:
    path = bench / "run30" / "enzymm" / "enzymm.tsv"
    rows: list[dict[str, str]] = []
    with path.open() as fh:
        reader = csv.DictReader(
            (line for line in fh if not line.startswith("#")), delimiter="\t"
        )
        for row in reader:
            rows.append(row)
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        grouped[row["query_id"]].append(row)
    return dict(grouped)


def build_subset(
    ec: str,
    catalog: list[TemplateInfo],
    dest: Path,
    template_root: Path,
) -> int:
    """Copia a /tmp las plantillas de una EC preservando rutas relativas.

    Importante: el mismo nombre de fichero aparece en varios buckets
    (`3_residues`, `4_residues`, ...); hay que conservar la ruta completa
    respecto de `template_root` o se pisan y se pierden las variantes
    pequenas (justo las que interesan en la prueba).
    """
    if dest.exists():
        shutil.rmtree(dest)
    n = 0
    for tpl in catalog:
        if ec not in tpl.template_ecs:
            continue
        rel = tpl.path.relative_to(template_root)
        out = dest / rel
        out.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(tpl.path, out)
        n += 1
    return n


def parse_enzymm_output(path: Path) -> list[ProbeHit]:
    if not path.exists():
        return []
    with path.open() as fh:
        reader = csv.DictReader(
            (line for line in fh if not line.startswith("#")), delimiter="\t"
        )
        hits: list[ProbeHit] = []
        for row in reader:
            hits.append(
                ProbeHit(
                    template_pdb_id=row.get("template_pdb_id", ""),
                    template_mcsa_id=row.get("template_mcsa_id", ""),
                    template_ec=row.get("template_ec", ""),
                    template_effective_size=row.get("template_effective_size", ""),
                    rmsd=row.get("rmsd", ""),
                    log_evalue=row.get("log_evalue", ""),
                    predicted_correct=row.get("predicted_correct", ""),
                    matched_residues=row.get("matched_residues", ""),
                )
            )
        return hits


def run_enzymm(
    enzymm: Path,
    pdb: Path,
    template_dir: Path,
    out: Path,
    flags: list[str],
    timeout: int = 900,
) -> ProbeRun:
    cmd = [
        str(enzymm),
        "-i",
        str(pdb),
        "-t",
        str(template_dir),
        "-o",
        str(out),
        "-j",
        "1",
        *flags,
    ]
    try:
        proc = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            cwd=str(ROOT),
        )
    except subprocess.TimeoutExpired:
        return ProbeRun(label=" ".join(flags) or "default", returncode=124, n_hits=0, hits=[], error="timeout")
    hits = parse_enzymm_output(out)
    err = ""
    if proc.returncode != 0:
        # Las plantillas de una EC pueden ser todas <3 residues: el matcher se
        # queda sin plantillas y EnzyMM termina con error. Es evidencia, no un
        # fallo del experimento.
        err = (proc.stderr or proc.stdout or "").strip().splitlines()[-1][:300]
    return ProbeRun(
        label=" ".join(flags) or "default",
        returncode=proc.returncode,
        n_hits=len(hits),
        hits=hits,
        error=err,
    )


# Configuraciones de la prueba de sensibilidad. No se corre todo para todos:
# `small_unfiltered` ya incluye el efecto de `unfiltered`; `relax30` anade
# parametros mas permisivos. Para 102L y 10EO no hace falta `unfiltered` solo.
PROBE_PLANS: dict[str, list[tuple[str, list[str]]]] = {
    "102L.pdb": [
        ("default", []),
        ("small_unfiltered", ["--unfiltered", "--match-small-templates"]),
        ("relax30", ["--unfiltered", "--match-small-templates", "-p", "3.0", "2.0", "2.0"]),
    ],
    "10AF.pdb": [
        ("default", []),
        ("unfiltered", ["--unfiltered"]),
        ("small_unfiltered", ["--unfiltered", "--match-small-templates"]),
    ],
    "10EO.pdb": [
        ("small_unfiltered", ["--unfiltered", "--match-small-templates"]),
        ("relax30", ["--unfiltered", "--match-small-templates", "-p", "3.0", "2.0", "2.0"]),
    ],
}

# EC y PDBs de la prueba controlada.
PROBE_PDBS = {"102L.pdb": "3.2.1.17", "10AF.pdb": "5.2.1.8", "10EO.pdb": "3.4.21.-"}


def probe_all(
    enzymm: Path,
    bench: Path,
    catalog: list[TemplateInfo],
    workdir: Path,
    template_root: Path,
) -> dict[str, dict[str, ProbeRun]]:
    results: dict[str, dict[str, ProbeRun]] = {}
    for pdb_name, ec in PROBE_PDBS.items():
        pdb = bench / "pdb30" / "pos" / pdb_name
        subset = workdir / "templates" / pdb_name.replace(".pdb", "")
        n = build_subset(ec, catalog, subset, template_root)
        print(
            f"[probe] {pdb_name}: EC {ec}, {n} plantillas en {subset}",
            file=sys.stderr,
        )
        runs: dict[str, ProbeRun] = {}
        for label, flags in PROBE_PLANS[pdb_name]:
            out = workdir / f"{pdb_name.replace('.pdb', '')}_{label}.tsv"
            print(f"[probe]   {label}: {' '.join(flags) or 'default'}", file=sys.stderr)
            runs[label] = run_enzymm(enzymm, pdb, subset, out, flags)
            run = runs[label]
            if run.error:
                print(f"[probe]     rc={run.returncode} error={run.error}", file=sys.stderr)
            else:
                print(f"[probe]     hits={run.n_hits}", file=sys.stderr)
        results[pdb_name] = runs
    return results


def summarize_probe(runs: dict[str, ProbeRun], primary_ids: set[int]) -> str:
    if not runs:
        return "not_run"
    parts = []
    for label, run in runs.items():
        if run.error and run.n_hits == 0:
            parts.append(f"{label}=error({run.error})")
        elif run.n_hits == 0:
            parts.append(f"{label}=0")
        else:
            hits = "; ".join(
                f"{h.template_pdb_id}/MCSA{h.template_mcsa_id}/EC{h.template_ec}"
                f"/eff={h.template_effective_size}/rmsd={h.rmsd}"
                f"/pc={h.predicted_correct or '?'}"
                f"/{'primary' if int(h.template_mcsa_id) in primary_ids else 'cross'}"
                for h in run.hits[:4]
            )
            parts.append(f"{label}={run.n_hits}[{hits}]")
    return " | ".join(parts)


def audit_ec(audit: Optional[dict[str, str]]) -> tuple[str, str]:
    if not audit:
        return "", ""
    reason = audit.get("reason", "")
    ecs = EC_RE.findall(reason)
    ec = ecs[0] if ecs else ""
    uniprot = UNIPROT_RE.findall(reason)
    return ec, uniprot[0] if uniprot else ""


def classify(
    pdb: str,
    audit: Optional[dict[str, str]],
    ec: str,
    stats: dict[str, object],
    mapping_ids: list[int],
    primary_ids: set[int],
    runs: dict[str, ProbeRun],
    probe_summary: str,
) -> tuple[str, str, str]:
    reason = (audit or {}).get("reason", "")
    status = (audit or {}).get("label_status", "")
    recommended = (audit or {}).get("recommended_label", "")

    primary_hits = [
        h
        for run in runs.values()
        for h in run.hits
        if h.template_mcsa_id and int(h.template_mcsa_id) in primary_ids
    ]
    small_primary_hits = [
        h
        for h in primary_hits
        if h.template_effective_size and int(h.template_effective_size) < 3
    ]
    cross_hits = [
        h
        for run in runs.values()
        for h in run.hits
        if not (h.template_mcsa_id and int(h.template_mcsa_id) in primary_ids)
    ]
    cross_note = (
        f" {len(cross_hits)} hit(s) solo cross-EC (SIFTS) no cuentan como cobertura."
        if cross_hits
        else ""
    )

    # 1) Constructo sin dominio catalitico: la auditoria lo confirma.
    if status == "construct_mismatch" or "constructo" in reason and "ausente" in reason:
        return (
            "construct_mismatch",
            "construct_lacks_catalytic_domain",
            "Auditoria: el constructo no contiene el dominio catalitico. "
            "Ninguna plantilla puede rescatar el dominio ausente.",
        )

    # 2) Etiqueta positiva no enzimatica (globinas/heme).
    if not ec and recommended == "-1" and (
        "globina" in reason.lower()
        or "no es enzima" in reason.lower()
        or "oxygen transport" in reason.lower()
    ):
        return (
            "not_enzyme",
            "positive_not_enzyme_globin",
            "Auditoria: globina de transporte de O2, UniProt sin EC curado; "
            "la etiqueta positiva no se sostiene (ambiguous, recommended_label=-1).",
        )

    # 3) EC sin ninguna plantilla M-CSA primaria.
    if stats["total"] == 0:
        if not ec:
            return (
                "unknown",
                "no_ec_and_no_template",
                "Sin EC extraida de la auditoria; no se puede atribuir.",
            )
        detail = (
            f"EC {ec}: 0 plantillas M-CSA primarias (mapping="
            f"{'si' if mapping_ids else 'no'}, 0 en cabeceras REMARK EC). "
            f"SIFTS anade {stats.get('cross_total', 0)} plantilla(s) con esa EC "
            f"que no son cobertura M-CSA de la EC."
        )
        return ("template_absent", "no_mcsa_template_for_ec", detail)

    # 4) EC con plantilla(s) pero sin hit reportado por F2.
    if stats["eff_ge3"] == 0:
        subcause = "only_small_templates_no_match"
        detail = (
            f"EC {ec}: {stats['total']} plantilla(s) primarias, todas con "
            f"effective_size<3 (max={stats['max_eff']}); el default las descarta. "
            f"SIFTS anade {stats.get('cross_total', 0)} plantilla(s) "
            f"({stats.get('cross_eff_ge3', 0)} con eff>=3).{cross_note} "
            f"Prueba: {probe_summary}."
        )
        if primary_hits:
            subcause = "match_discarded_by_effective_size_filter"
            detail = (
                f"EC {ec}: {stats['total']} plantilla(s), {stats['eff_lt3']} con "
                f"effective_size<3; el default las descarta pero el match existe. "
                f"Prueba: {probe_summary}."
            )
        return ("template_exists_geometry_fail", subcause, detail)

    # Plantillas primarias >=3: si la prueba recupera un hit de la EC, lo
    # descarto el filtro; si solo hay hits cross-EC, no es recall de la EC.
    if primary_hits:
        # Distinguir si el match recuperado usa plantillas pequenas (<3).
        subcause = (
            "match_discarded_by_effective_size_filter"
            if small_primary_hits and len(small_primary_hits) == len(primary_hits)
            else "match_discarded_by_filter"
        )
        return (
            "template_exists_geometry_fail",
            subcause,
            f"EC {ec}: {stats['total']} plantilla(s) ({stats['eff_ge3']} con "
            f"effective_size>=3); la prueba recupera match(s) de la EC. "
            f"Prueba: {probe_summary}.",
        )

    return (
        "template_exists_geometry_fail",
        "template_family_mismatch",
        f"EC {ec}: {stats['total']} plantilla(s) primarias "
        f"({stats['eff_ge3']} con effective_size>=3, max={stats['max_eff']}); "
        f"no hay match de la EC ni con flags permisivos.{cross_note} "
        f"Prueba: {probe_summary}.",
    )


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bench", type=Path, default=DEFAULT_BENCH)
    parser.add_argument("--enzymm-pkg", type=Path, default=DEFAULT_ENZYMM_PKG)
    parser.add_argument("--enzymm", type=Path, default=None, help="Binario EnzyMM")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument(
        "--probes",
        action="store_true",
        help="Corre la prueba de sensibilidad con EnzyMM sobre subconjuntos de plantillas (escribe en /tmp)",
    )
    parser.add_argument(
        "--workdir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mcsa_gap_probe",
        help="Directorio de trabajo para subconjuntos y salidas de las pruebas",
    )
    parser.add_argument("--no-catalog-cache", action="store_true", help="No usar cache del catalogo")
    args = parser.parse_args(argv)

    mapping = load_mapping(args.enzymm_pkg)
    inv = invert_mapping(mapping)
    sifts = load_sifts(args.enzymm_pkg)
    template_dir = args.enzymm_pkg / "jess_templates_20230210"

    cache = args.workdir / "catalog.json"
    cache_ok = cache.exists() and not args.no_catalog_cache
    raw = None
    if cache_ok:
        print(f"[catalog] leyendo cache {cache}", file=sys.stderr)
        with cache.open() as fh:
            raw = json.load(fh)
        if not raw or "primary_ecs" not in raw[0]:
            print(
                "[catalog] cache antigua sin primary_ecs; se reconstruye",
                file=sys.stderr,
            )
            cache_ok = False
            raw = None
    if cache_ok and raw is not None:
        catalog = [
            TemplateInfo(
                path=Path(r["path"]),
                mcsa_id=r["mcsa_id"],
                pdb_id=r["pdb_id"],
                header_ecs=set(r["header_ecs"]),
                chains=set(r["chains"]),
                effective_size=r["effective_size"],
                n_residues=r["n_residues"],
                primary_ecs=set(r.get("primary_ecs", r["template_ecs"])),
                template_ecs=set(r["template_ecs"]),
            )
            for r in raw
        ]
    else:
        print(f"[catalog] parseando {template_dir}", file=sys.stderr)
        catalog = build_catalog(template_dir, mapping, sifts)
        args.workdir.mkdir(parents=True, exist_ok=True)
        with cache.open("w") as fh:
            json.dump(
                [
                    {
                        "path": str(t.path),
                        "mcsa_id": t.mcsa_id,
                        "pdb_id": t.pdb_id,
                        "header_ecs": sorted(t.header_ecs),
                        "chains": sorted(t.chains),
                        "effective_size": t.effective_size,
                        "n_residues": t.n_residues,
                        "primary_ecs": sorted(t.primary_ecs),
                        "template_ecs": sorted(t.template_ecs),
                    }
                    for t in catalog
                ],
                fh,
            )

    labels30, audited = load_labels(args.bench)
    hits = f2_hits(args.bench)
    positives = [r for r in labels30 if r["label"] == "1"]
    no_hit = [r for r in positives if r["pdb"].replace(".pdb", "") not in hits]

    probes: dict[str, dict[str, ProbeRun]] = {}
    if args.probes:
        enzymm = args.enzymm or (
            ROOT / ".venv" / "bin" / "enzymm" if (ROOT / ".venv" / "bin" / "enzymm").exists() else Path("enzymm")
        )
        probes = probe_all(enzymm, args.bench, catalog, args.workdir, template_dir)

    rows: list[dict[str, str]] = []
    for row in no_hit:
        pdb = row["pdb"]
        audit = audited.get(pdb)
        ec, uniprot = audit_ec(audit)
        mapping_ids = inv.get(ec, []) if ec else []
        stats = (
            ec_stats(ec, catalog)
            if ec
            else {
                "total": 0,
                "eff_ge3": 0,
                "eff_lt3": 0,
                "mcsa_ids": [],
                "max_eff": 0,
                "cross_total": 0,
                "cross_eff_ge3": 0,
            }
        )
        primary_ids = set(stats["mcsa_ids"])
        mapping_without_template = [i for i in mapping_ids if i not in primary_ids]

        pdb_probe = probes.get(pdb, {})
        probe_summary = summarize_probe(pdb_probe, primary_ids)
        # 10EP/10EQ comparten EC/proteina con 10EO; 103L..109L con 102L.
        if not pdb_probe and ec == "3.4.21.-":
            probe_summary = "inferred_from_10EO: " + summarize_probe(
                probes.get("10EO.pdb", {}), primary_ids
            )
        if not pdb_probe and ec == "3.2.1.17":
            probe_summary = "inferred_from_102L: " + summarize_probe(
                probes.get("102L.pdb", {}), primary_ids
            )

        cause, subcause, evidence = classify(
            pdb, audit, ec, stats, mapping_ids, primary_ids, pdb_probe, probe_summary
        )
        rows.append(
            {
                "pdb": pdb,
                "original_label": row.get("label", ""),
                "audited_status": (audit or {}).get("label_status", ""),
                "audited_recommended_label": (audit or {}).get("recommended_label", ""),
                "ec": ec,
                "uniprot": uniprot,
                "ec_in_mcsa_mapping": "yes" if mapping_ids else "no",
                "mcsa_ids_for_ec": ",".join(str(i) for i in mapping_ids),
                "mcsa_ids_without_template": ",".join(str(i) for i in mapping_without_template),
                "templates_total": str(stats["total"]),
                "templates_eff_ge3": str(stats["eff_ge3"]),
                "templates_eff_lt3": str(stats["eff_lt3"]),
                "templates_cross_ec_sifts_only": str(stats.get("cross_total", 0)),
                "templates_cross_ec_eff_ge3": str(stats.get("cross_eff_ge3", 0)),
                "max_effective_size": str(stats["max_eff"]),
                "f2_hit": "no",
                "cause": cause,
                "subcause": subcause,
                "evidence": evidence,
                "probe": probe_summary,
            }
        )

    rows.sort(key=lambda r: (TAXONOMY.index(r["cause"]), r["pdb"]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(rows[0].keys()) if rows else [
        "pdb", "cause", "subcause", "evidence", "probe"
    ]
    with args.out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    counts = Counter(r["cause"] for r in rows)
    print(f"[out] {args.out} ({len(rows)} positivos sin hit)", file=sys.stderr)
    for cause in TAXONOMY:
        print(f"[cause] {cause}: {counts.get(cause, 0)}", file=sys.stderr)
    print(
        f"[context] {len(positives)} positivos, {len(positives) - len(no_hit)} con hit F2, "
        f"{len(no_hit)} sin hit; mapping={len(mapping)} MCSA, "
        f"{len(inv)} EC unicas, {len(catalog)} plantillas .pdb",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
