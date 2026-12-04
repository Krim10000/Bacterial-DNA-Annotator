"""Cola de plegado: qué proteínas se analizan con ESMFold.

Estas proteínas **no** son una categoría aparte: son proteínas del catálogo
cuya estructura se calcula con ESMFold porque no existe en una base
preexistente (AFDB o PDB experimental). El proveedor de cómputo (Kaggle,
Modal, una GPU local) es un detalle de ejecución y se anota como
``compute_venue``, no como origen del dato.

Por eso el artefacto central se llama ``esmfold_catalog`` y no «kaggler». Los
nombres antiguos ``kaggler_*.tsv`` se conservan sólo como espejo de
compatibilidad mientras los scripts 99/102/105/126/134 los siguen leyendo.

Lo que produce este módulo es la **decisión**: de las dianas desconocidas, qué
proteínas (a) no tienen estructura, (b) no tienen homólogo aprovechable y
(c) por tanto sí merecen un plegado de novo. Las que tienen un homólogo a
≥30 % de identidad y ≥70 % de cobertura se marcan como ``template`` y **no**
deberían gastar GPU.

Salidas (bajo ``ctx.out_root``):

- ``esmfold_queue/queue.tsv``   una fila por diana sin estructura
- ``esmfold_queue/summary.json`` conteos y criterios aplicados
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import statistics
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

#: Panel enlatado de dianas desconocidas (universo "panel", reproducible).
TARGETS = Path("metabolism/targets/UNCHAR_UNIQUE_3931.tsv")
#: Inventario AFDB ya descargado: excluye del plegado lo que ya tiene modelo.
AFDB_CATALOG = Path("metabolism/targets/afdb_catalog.tsv")
#: Raíz de los proteomas deducidos (universo "proteomas").
PROTEOMES = "annotations_ab_initio"
#: Catálogo ESMFold vigente y su espejo heredado.
CATALOG = Path("sigma/structures/esmfold_catalog.tsv")
LEGACY_CATALOG = Path("sigma/structures/kaggler_catalog.tsv")
#: Anotación funcional por genoma (aporta pident y cobertura del homólogo).
PROTEIN_PATHS = "annotations_ab_initio/{genome}/protein_paths.tsv"

COLUMNS = ("uniprot", "genome", "protein_id", "length", "has_homolog",
           "needs_fold", "priority", "reason", "sequence_sha256")
SCHEMA = "esmfold_queue/1"
#: Umbrales de homología para considerar que hay plantilla utilizable.
MIN_PIDENT, MIN_COVERAGE = 30.0, 0.70
#: Por debajo de esta longitud el pLDDT bajo suele ser desorden, no fallo.
SHORT_PROTEIN = 150


def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _sequences(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    if not path.is_file():
        return out
    key, chunks = None, []
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if key is not None:
                    out[key] = "".join(chunks)
                key, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line)
    if key is not None:
        out[key] = "".join(chunks)
    return {k: v.rstrip("*") for k, v in out.items()}


def _homologs(data_root: Path, genome: str) -> dict[str, tuple[float, float]]:
    """``protein_id -> (pident, cobertura)`` del mejor homólogo Swiss-Prot."""
    out: dict[str, tuple[float, float]] = {}
    for row in _read_tsv(data_root / PROTEIN_PATHS.format(genome=genome)):
        pid = row.get("protein_id", "")
        try:
            out[pid] = (float(row.get("pident") or 0), float(row.get("coverage") or 0))
        except ValueError:
            continue
    return out


def _proteome_path(data_root: Path, genome: str) -> Path | None:
    """FASTA del proteoma deducido de una especie, si existe."""
    for cand in (Path(data_root) / PROTEOMES / genome / "proteins.faa",
                 Path(data_root) / "regulation" / genome / "proteins.faa"):
        if cand.is_file():
            return cand
    return None


def _unknown_in_proteomes(data_root: Path) -> list[dict[str, str]]:
    """Desconocidas de TODOS los proteomas deducidos, deducidas por ``uniprot``.

    Es el universo que no depende de una foto fija: si mañana entra un genoma
    nuevo, sus proteínas sin anotar aparecen aquí sin tocar nada más. Se queda
    la primera aparición (orden de genoma) para cada accesión.
    """
    base = Path(data_root) / PROTEOMES
    if not base.is_dir():
        return []
    seen: dict[str, dict[str, str]] = {}
    for genome_dir in sorted(p for p in base.iterdir() if p.is_dir()):
        paths = genome_dir / "protein_paths.tsv"
        if not paths.is_file():
            continue
        with paths.open(encoding="utf-8", errors="replace", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                label = row.get("label", "")
                toward = row.get("evidence_toward", "")
                if not (label.startswith("C_")
                        or toward in {"unknown", "uncharacterized_family"}):
                    continue
                uniprot = (row.get("uniprot") or "").strip()
                if not uniprot or uniprot in seen:
                    continue
                seen[uniprot] = {"uniprot": uniprot,
                                 "genome": genome_dir.name,
                                 "protein_id": (row.get("protein_id") or "").strip()}
    return list(seen.values())


def _afdb_accessions(data_root: Path) -> set[str]:
    """Accesiones con modelo AFDB ya descargado."""
    path = Path(data_root) / AFDB_CATALOG
    if not path.is_file():
        return set()
    return {(r.get("accession") or r.get("uniprot") or "").strip()
            for r in _read_tsv(path)} - {""}


def covered_accessions(data_root: Path) -> set[str]:
    """Accesiones que ya tienen estructura utilizable (ESMFold o AFDB)."""
    covered = {r.get("accession", "") for r in _read_tsv(data_root / CATALOG)}
    covered |= {r.get("accession", "") for r in _read_tsv(data_root / LEGACY_CATALOG)}
    covered |= _afdb_accessions(data_root)
    covered.discard("")
    for row in _read_tsv(data_root / TARGETS):
        pdb = str(row.get("pdb") or "").strip()
        if pdb and Path(pdb).exists():
            covered.add(row.get("uniprot", ""))
    covered.discard("")
    return covered


def build_queue(data_root: Path, universe: str = "proteomas"
                ) -> tuple[list[dict[str, str]], dict[str, Any]]:
    """Decide qué proteínas plegar y con qué prioridad, sin ejecutar nada.

    ``universe="proteomas"`` (por defecto) recorre todos los proteomas
    deducidos: un genoma nuevo entra solo. ``universe="panel"`` reproduce el
    universo del panel enlatado, útil para comparar cifras históricas.
    """
    if universe not in {"proteomas", "panel"}:
        raise ValueError(f"universo inválido: {universe!r}")
    if universe == "proteomas":
        targets = _unknown_in_proteomes(data_root)
    else:
        targets = _read_tsv(data_root / TARGETS)
    covered = covered_accessions(data_root)
    cache: dict[str, dict[str, str]] = {}
    homolog_cache: dict[str, dict[str, tuple[float, float]]] = {}
    rows: list[dict[str, str]] = []
    for target in targets:
        uniprot = str(target.get("uniprot") or "").strip()
        if not uniprot or uniprot in covered:
            continue
        genome = str(target.get("genome") or "").strip()
        pid = str(target.get("protein_id") or "").strip()
        if genome not in cache:
            cache[genome] = _sequences(
                data_root / "annotations_ab_initio" / genome / "proteins.faa")
        if genome not in homolog_cache:
            homolog_cache[genome] = _homologs(data_root, genome)
        seq = cache[genome].get(pid, "")
        pident, coverage = homolog_cache[genome].get(pid, (0.0, 0.0))
        has_homolog = pident >= MIN_PIDENT and coverage >= MIN_COVERAGE
        length = len(seq)
        if has_homolog:
            priority, reason = 3, "template_homolog"
        elif length and length <= SHORT_PROTEIN:
            priority, reason = 2, "short_no_homolog_disorder_risk"
        else:
            priority, reason = 1, "denovo_no_homolog"
        rows.append({
            "uniprot": uniprot, "genome": genome, "protein_id": pid,
            "length": str(length), "has_homolog": "true" if has_homolog else "false",
            "needs_fold": "false" if has_homolog else "true",
            "priority": str(priority), "reason": reason,
            "sequence_sha256": _sha(seq) if seq else "",
        })
    rows.sort(key=lambda r: (int(r["priority"]), -int(r["length"] or 0), r["uniprot"]))
    lengths = [int(r["length"]) for r in rows if r["length"]]
    summary = {
        "module": "esmfold_queue",
        "schema": SCHEMA,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "universe": universe,
        "rows": len(rows),
        "needs_fold": sum(1 for r in rows if r["needs_fold"] == "true"),
        "template_first": sum(1 for r in rows if r["has_homolog"] == "true"),
        "genomes": len({r["genome"] for r in rows}),
        "median_length": statistics.median(lengths) if lengths else 0,
        "max_length": max(lengths) if lengths else 0,
        "by_priority": dict(sorted(Counter(r["priority"] for r in rows).items())),
        "criteria": {
            "min_pident": MIN_PIDENT, "min_coverage": MIN_COVERAGE,
            "short_protein": SHORT_PROTEIN,
            "source": "esmfold",
            "note": "compute_venue (kaggle/modal/local) no define el origen",
        },
        "limits": [
            "Needs_fold=false no significa que haya estructura: significa que hay un homólogo con el que modelar por plantilla.",
            "La prioridad ordena coste, no interés biológico.",
        ],
    }
    return rows, summary


def write_batch(rows: list[dict[str, str]], data_root: Path, out_dir: Path,
                name: str, size: int = 100, min_len: int = 151,
                max_len: int = 300, priority: str = "1") -> tuple[Path, Path]:
    """Escribe un lote plegable: FASTA + manifiesto, listo para Kaggle.

    Filtra por prioridad y longitud, deduplica por ``sequence_sha256`` y ordena
    por longitud (lo barato primero). Devuelve ``(fasta, manifest)``.
    """
    import gzip
    picks, seen = [], set()
    for row in rows:
        if row.get("priority") != priority:
            continue
        length = int(row.get("length") or 0)
        if not (min_len <= length <= max_len):
            continue
        if row.get("needs_fold") != "true":
            continue
        h = row.get("sequence_sha256") or row["uniprot"]
        if h in seen:
            continue
        seen.add(h)
        picks.append(row)
    picks.sort(key=lambda r: int(r["length"]))
    picks = picks[:size] if size else picks
    out_dir.mkdir(parents=True, exist_ok=True)
    fasta, lines = out_dir / f"{name}.fa", []
    manifest_rows = []
    cache: dict[str, dict[str, str]] = {}
    for row in picks:
        genome = row["genome"]
        if genome not in cache:
            path = _proteome_path(data_root, genome)
            seqs: dict[str, str] = {}
            if path is not None:
                key, chunks = None, []
                with path.open("r", encoding="utf-8", errors="replace") as fh:
                    for line in fh:
                        line = line.rstrip()
                        if line.startswith(">"):
                            if key is not None:
                                seqs[key] = "".join(chunks)
                            key, chunks = line[1:].split()[0], []
                        elif line:
                            chunks.append(line)
                if key is not None:
                    seqs[key] = "".join(chunks)
            cache[genome] = seqs
        seq = cache[genome].get(row["protein_id"], "").rstrip("*")
        if not seq:
            continue
        lines.append(f">{row['uniprot']}\n{seq}\n")
        manifest_rows.append({k: row.get(k, "") for k in
                              ("uniprot", "genome", "protein_id", "length",
                               "priority", "reason", "sequence_sha256")})
    fasta.write_text("".join(lines), encoding="utf-8")
    manifest = out_dir / f"{name}_manifest.tsv"
    with manifest.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(manifest_rows[0]) if manifest_rows
                                else ["uniprot"], delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest_rows)
    return fasta, manifest


def write_queue(rows: list[dict[str, str]], out_dir: Path, summary: dict) -> tuple[Path, Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv = out_dir / "queue.tsv"
    with tsv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    path = out_dir / "summary.json"
    summary = {**summary, "tsv": str(tsv), "summary_path": str(path)}
    path.write_text(json.dumps(summary, indent=1, ensure_ascii=False) + "\n",
                    encoding="utf-8")
    return tsv, path


def _status(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    proteomes = (root / PROTEOMES).is_dir()
    panel = (root / TARGETS).is_file()
    if not (proteomes or panel):
        return ModuleStatus(False, ("no hay proteomas ni panel de dianas",),
                            {"mode": "catalog"})
    return ModuleStatus(True, detail={"proteomes": proteomes, "panel": panel,
                                      "mode": "catalog", "gpu": False})


@credit("SRC:esmfold", role="plegado de proteínas")
@credit("SRC:afdb", "SRC:pdb", role="estructuras de referencia")
def _run(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    universe = str(ctx.config.get("universe") or "proteomas")
    rows, summary = build_queue(ctx.data_root, universe)
    out_dir = ctx.out_root / "esmfold_queue"
    tsv, path = write_queue(rows, out_dir, summary)
    ctx.log(f"esmfold_queue: {summary['rows']} dianas sin estructura, "
            f"{summary['needs_fold']} a plegar, {summary['template_first']} con plantilla.")
    return ModuleResult("esmfold_queue", True,
                        outputs={"queue": tsv, "summary": path},
                        metrics={k: summary[k] for k in (
                            "universe", "rows", "needs_fold", "template_first",
                            "genomes", "median_length", "by_priority")})


def _selftest() -> str:
    assert _sha("MKV") == hashlib.sha256(b"MKV").hexdigest()
    assert "needs_fold" in COLUMNS and "compute_venue" not in COLUMNS
    assert build_queue.__defaults__ == ("proteomas",)
    assert "sequence_sha256" in COLUMNS
    return "cola, hash y universo por proteomas OK"


MODULE = Module(
    id="esmfold_queue",
    name="Cola de plegado ESMFold",
    summary="Decide qué proteínas del catálogo se pliegan con ESMFold: las que "
            "no tienen estructura ni homólogo aprovechable. Kaggle/Modal es "
            "sólo el sitio de cómputo.",
    order=36,
    category="estructura",
    scope="catalog",
    modes=("catalog",),
    version="1.0.0",
    consumes=("targets_unchar",),
    produces=("esmfold_queue",),
    options=(
        Option("universe", "Universo de proteínas", "select", "proteomas",
               choices=("proteomas", "panel"),
               help="proteomas: todos los proteomas deducidos (los genomas "
                    "nuevos entran solos). panel: dianas enlatadas de 3931."),
        Option("min_pident", "Identidad mínima para plantilla (%)", "float",
               MIN_PIDENT, min=0, max=100, step=5,
               help="Por encima de este umbral se recomienda plantilla, no plegado."),
        Option("min_coverage", "Cobertura mínima para plantilla", "float",
               MIN_COVERAGE, min=0, max=1, step=0.05),
    ),
    docs="modules/esmfold_queue/README.md",
    input_kind=None,
    run_label="Calcular cola de plegado",
    deliverable="esmfold_queue",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "segundos; sólo lee tablas y FASTA",
)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, default=PROJECT_ROOT / "data")
    parser.add_argument("--out-root", type=Path, default=PROJECT_ROOT / "out")
    parser.add_argument("--universe", default="proteomas",
                        choices=("proteomas", "panel"))
    parser.add_argument("--batch", default="", metavar="NAME",
                        help="escribe un lote plegable (p. ej. set_053) y sale")
    parser.add_argument("--batch-size", type=int, default=100)
    parser.add_argument("--min-len", type=int, default=151)
    parser.add_argument("--max-len", type=int, default=300)
    parser.add_argument("--batch-priority", default="1")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    rows, summary = build_queue(args.data_root, args.universe)
    write_queue(rows, args.out_root / "esmfold_queue", summary)
    if args.batch:
        fasta, manifest = write_batch(
            rows, args.data_root, args.data_root / "sigma/structures/esmfold_batches",
            args.batch, args.batch_size, args.min_len, args.max_len,
            args.batch_priority)
        n = sum(1 for line in fasta.read_text().splitlines() if line.startswith(">"))
        print(json.dumps({"batch": args.batch, "proteins": n,
                          "fasta": str(fasta), "manifest": str(manifest)},
                         indent=1, ensure_ascii=False))
        return 0
    if args.json:
        print(json.dumps(summary, indent=2, ensure_ascii=False))
    else:
        print(f"dianas={summary['rows']} a_plegar={summary['needs_fold']} "
              f"plantilla={summary['template_first']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
