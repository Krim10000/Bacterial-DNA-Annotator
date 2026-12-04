"""Símbolos de genes desde GFF local.

Une ``regulation/<genoma>/genes.tsv`` con un GFF local de referencia o ab
initio. No descarga datos ni infiere función desde la secuencia: solo recupera
``gene=``/``Name=``/``locus_tag=``/``product=`` ya presentes en la anotación.
"""
from __future__ import annotations

import gzip
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.dna_topology.tableio import read_tsv, write_tsv

MODULE_ID = "gene_symbols"
VERSION = "0.1.0"
STATUS_KEPT = "kept"
STATUS_RECOVERED = "recovered"
STATUS_UNRESOLVED = "unresolved"
STATUS_CONFLICT = "conflict"
STATUS_NOT_CHECKED = "not_checked"

FIELDS = (
    "genome", "gene_id", "locus_tag", "contig", "start", "end", "strand",
    "gene_name_before", "gene_name_after", "product_before", "product_after",
    "source", "method", "status", "confidence", "evidence", "notes",
)

_GENERIC = re.compile(r"^(cds[_-]|hypothetical|uncharacterized|putative|$)",
                      re.IGNORECASE)
_ACCESSION = re.compile(r"^[A-Z]{2,}_?\d", re.IGNORECASE)

_OPTIONS = (
    Option("min_overlap", "Solape mínimo", "float", 0.50,
           help="Fracción del gen cubierta por la feature GFF.", min=0.01,
           max=1.0),
    Option("require_same_strand", "Exigir misma hebra", "bool", True,
           help="No cruzar genes de hebras opuestas."),
    Option("keep_existing", "Conservar nombres existentes", "bool", True,
           help="No reemplazar un gene_name ya poblado."),
    Option("max_genes", "Máximo de genes", "int", 0,
           help="0 = todos.", min=0, max=100000),
)


def _gff_paths(data_root: Path, genome: str) -> list[tuple[Path, str]]:
    return [
        (data_root / "reference_genomes" / genome /
         f"{genome}_genomic.gff.gz", "reference_gff"),
        (data_root / "raw" / f"{genome}_genomic.gff.gz", "raw_gff"),
        (data_root / "annotations_ab_initio" / genome /
         "annotation.gff3", "ab_initio_gff"),
    ]


def _attrs(text: str) -> dict[str, str]:
    out = {}
    for item in text.split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        out[key] = value
    return out


def _parse_gff(path: Path, source: str) -> list[dict[str, Any]]:
    opener = gzip.open if path.suffix == ".gz" else open
    rows = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in {"gene", "CDS", "mRNA"}:
                continue
            attrs = _attrs(parts[8])
            symbol = (attrs.get("gene") or attrs.get("Name")
                      or attrs.get("locus_tag") or "").strip()
            if not symbol or _ACCESSION.match(symbol):
                symbol = (attrs.get("locus_tag") or symbol).strip()
            if not symbol:
                continue
            try:
                start, end = int(parts[3]), int(parts[4])
            except ValueError:
                continue
            rows.append({
                "contig": parts[0], "start": start, "end": end,
                "strand": -1 if parts[6] == "-" else 1,
                "symbol": symbol,
                "locus_tag": attrs.get("locus_tag", ""),
                "product": attrs.get("product", ""),
                "source": source,
            })
    return rows


def _strand(value: Any) -> int:
    return -1 if str(value or "+").strip() in {"-", "-1", "-1.0"} else 1


def _overlap(a1: int, a2: int, b1: int, b2: int) -> int:
    return max(0, min(a2, b2) - max(a1, b1) + 1)


def _is_generic(name: str) -> bool:
    return bool(_GENERIC.match((name or "").strip()))


def _recover(genes: list[dict[str, str]], features: list[dict[str, Any]],
             params: dict[str, Any]) -> tuple[list[dict[str, Any]], dict[str, int]]:
    # Índices por contig y por locus_tag/ID.
    by_contig: dict[str, list[dict[str, Any]]] = {}
    by_tag: dict[str, list[dict[str, Any]]] = {}
    for feat in features:
        by_contig.setdefault(feat["contig"], []).append(feat)
        if feat["locus_tag"]:
            by_tag.setdefault(feat["locus_tag"], []).append(feat)
    rows = []
    counts: Counter = Counter()
    for gene in genes[:params["max_genes"] or len(genes)]:
        before = (gene.get("gene_name") or "").strip()
        product_before = (gene.get("product") or "").strip()
        locus = (gene.get("locus_tag") or "").strip()
        gene_id = (gene.get("gene_id") or "").strip()
        if before and not _is_generic(before) and params["keep_existing"]:
            counts[STATUS_KEPT] += 1
            rows.append({
                "genome": gene.get("genome", ""), "gene_id": gene_id,
                "locus_tag": locus, "contig": gene.get("contig", ""),
                "start": gene.get("start", ""), "end": gene.get("end", ""),
                "strand": gene.get("strand", ""),
                "gene_name_before": before, "gene_name_after": before,
                "product_before": product_before,
                "product_after": product_before,
                "source": "genes.tsv", "method": "kept",
                "status": STATUS_KEPT, "confidence": "high",
                "evidence": "gene_name ya presente", "notes": "",
            })
            continue
        try:
            gs, ge = int(gene["start"]), int(gene["end"])
        except (KeyError, ValueError):
            counts[STATUS_NOT_CHECKED] += 1
            rows.append({
                "genome": gene.get("genome", ""), "gene_id": gene_id,
                "locus_tag": locus, "contig": gene.get("contig", ""),
                "start": gene.get("start", ""), "end": gene.get("end", ""),
                "strand": gene.get("strand", ""),
                "gene_name_before": before, "gene_name_after": before,
                "product_before": product_before,
                "product_after": product_before,
                "source": "", "method": "no_coordinates",
                "status": STATUS_NOT_CHECKED, "confidence": "low",
                "evidence": "gen sin coordenadas", "notes": "",
            })
            continue
        candidates = by_tag.get(locus, [])
        if not candidates:
            candidates = by_contig.get(gene.get("contig", ""), [])
        matches = []
        for feat in candidates:
            if params["require_same_strand"] and \
                    _strand(gene.get("strand")) != feat["strand"]:
                continue
            ov = _overlap(gs, ge, feat["start"], feat["end"])
            if not ov:
                continue
            frac = ov / max(1, min(ge - gs + 1, feat["end"] - feat["start"] + 1))
            if frac >= params["min_overlap"]:
                matches.append((ov, feat))
        if not matches:
            counts[STATUS_UNRESOLVED] += 1
            rows.append({
                "genome": gene.get("genome", ""), "gene_id": gene_id,
                "locus_tag": locus, "contig": gene.get("contig", ""),
                "start": gene.get("start", ""), "end": gene.get("end", ""),
                "strand": gene.get("strand", ""),
                "gene_name_before": before, "gene_name_after": before,
                "product_before": product_before,
                "product_after": product_before,
                "source": "", "method": "no_overlap",
                "status": STATUS_UNRESOLVED, "confidence": "low",
                "evidence": "sin feature GFF con solape suficiente", "notes": "",
            })
            continue
        matches.sort(key=lambda item: item[0], reverse=True)
        best = matches[0][1]
        symbols = {feat["symbol"] for _ov, feat in matches}
        if len(symbols) > 1:
            counts[STATUS_CONFLICT] += 1
            status = STATUS_CONFLICT
            confidence = "low"
            note = f"múltiples símbolos: {','.join(sorted(symbols))}"
        else:
            counts[STATUS_RECOVERED] += 1
            status = STATUS_RECOVERED
            confidence = "high" if matches[0][0] >= 0.8 * min(
                ge - gs + 1, best["end"] - best["start"] + 1) else "medium"
            note = ""
        after = best["symbol"]
        product_after = product_before or (best["product"] or "").strip()
        rows.append({
            "genome": gene.get("genome", ""), "gene_id": gene_id,
            "locus_tag": locus, "contig": gene.get("contig", ""),
            "start": gene.get("start", ""), "end": gene.get("end", ""),
            "strand": gene.get("strand", ""),
            "gene_name_before": before, "gene_name_after": after,
            "product_before": product_before, "product_after": product_after,
            "source": best["source"], "method": "locus_tag" if by_tag.get(locus)
            else "coordinate_overlap",
            "status": status, "confidence": confidence,
            "evidence": f"GFF {best['source']}: {best['contig']}:"
                        f"{best['start']}-{best['end']}",
            "notes": note,
        })
    return rows, dict(counts)


def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = str(genome or "").strip()
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona una especie activa.")
    try:
        params = MODULE.config(ctx.config)
        data_root = Path(ctx.data_root)
        genes = read_tsv(data_root / "regulation" / genome / "genes.tsv")
        if not genes:
            return ModuleResult(MODULE_ID, False,
                                error=f"Sin genes.tsv para {genome}.")
        features = []
        source_used = ""
        for path, source in _gff_paths(data_root, genome):
            if path.exists():
                features = _parse_gff(path, source)
                source_used = str(path)
                if features:
                    break
        if not features:
            # Sin GFF: conservar lo que ya existe y marcar el resto.
            rows = []
            counts: Counter = Counter()
            for gene in genes[:params["max_genes"] or len(genes)]:
                name = (gene.get("gene_name") or "").strip()
                status = (STATUS_KEPT if name and not _is_generic(name)
                          else STATUS_NOT_CHECKED)
                counts[status] += 1
                rows.append({
                    "genome": gene.get("genome", ""),
                    "gene_id": gene.get("gene_id", ""),
                    "locus_tag": gene.get("locus_tag", ""),
                    "contig": gene.get("contig", ""),
                    "start": gene.get("start", ""), "end": gene.get("end", ""),
                    "strand": gene.get("strand", ""),
                    "gene_name_before": name, "gene_name_after": name,
                    "product_before": gene.get("product", ""),
                    "product_after": gene.get("product", ""),
                    "source": "genes.tsv", "method": "no_gff",
                    "status": status,
                    "confidence": "high" if status == STATUS_KEPT else "low",
                    "evidence": "sin GFF local; no se inventan símbolos",
                    "notes": "",
                })
        else:
            rows, counts = _recover(genes, features, params)
        outdir = Path(ctx.out_root) / MODULE_ID / genome
        outdir.mkdir(parents=True, exist_ok=True)
        table = outdir / "gene_symbols.tsv"
        summary = outdir / "summary.json"
        write_tsv(table, rows, FIELDS)
        payload = {
            "genome": genome, "version": VERSION, "source": source_used,
            "n_genes": len(rows), "counts": counts,
            "status": "recovered_from_local_gff",
            "warning": ("No se infiere función desde secuencia; solo se "
                        "copian símbolos del GFF local."),
        }
        summary.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n",
                           encoding="utf-8")
        ctx.results[MODULE_ID] = [outdir]
        return ModuleResult(
            MODULE_ID, True,
            outputs={"symbols": table, "summary": summary},
            metrics={"genes": len(rows), "recovered": counts.get(
                STATUS_RECOVERED, 0), "kept": counts.get(STATUS_KEPT, 0),
                "unresolved": counts.get(STATUS_UNRESOLVED, 0),
                "conflict": counts.get(STATUS_CONFLICT, 0)},
            warnings=(["Símbolos copiados del GFF local; no función inferida."]
                      if features else
                      ["Sin GFF local: solo se conservaron nombres existentes."]),
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult(MODULE_ID, False,
                            error=f"{type(exc).__name__}: {exc}")


def status_fn(data_root: Path) -> ModuleStatus:
    regulation = Path(data_root) / "regulation"
    reference = Path(data_root) / "reference_genomes"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    genomes = [d.name for d in sorted(regulation.iterdir())
               if d.is_dir() and (d / "genes.tsv").exists()]
    with_gff = []
    for genome in genomes:
        if any(path.exists() for path, _ in _gff_paths(Path(data_root), genome)):
            with_gff.append(genome)
    if not with_gff:
        return ModuleStatus(False, ("Sin genes.tsv + GFF local.",))
    return ModuleStatus(True, detail={
        "genomes_with_genes": len(genomes),
        "genomes_with_gff": len(with_gff),
        "examples": with_gff[:5],
        "hint": "copia símbolos del GFF; no infiere función",
    })


def selftest_fn() -> str:
    genes = [{"genome": "x", "gene_id": "g1", "locus_tag": "cds_1",
              "contig": "c", "start": "100", "end": "200", "strand": "1",
              "gene_name": "", "product": "hypothetical protein"}]
    feats = [{"contig": "c", "start": 100, "end": 200, "strand": 1,
              "symbol": "gyrB", "locus_tag": "AT_1",
              "product": "DNA gyrase subunit B", "source": "selftest"}]
    rows, counts = _recover(genes, feats, {"max_genes": 0, "min_overlap": 0.5,
                                           "require_same_strand": True,
                                           "keep_existing": True})
    assert rows[0]["gene_name_after"] == "gyrB"
    assert counts[STATUS_RECOVERED] == 1
    return "gene_symbols OK: recupera gyrB desde GFF sin inferir función"


MODULE = Module(
    id=MODULE_ID,
    name="Símbolos de genes desde GFF local",
    summary="Copia gene/Name/locus_tag/product desde un GFF local a genes.tsv; "
            "no infiere función desde secuencia.",
    order=56,
    category="anotación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("genes",),
    produces=("gene_symbols",),
    options=_OPTIONS,
    docs="modules/gene_symbols/README.md",
    input_kind="genome",
    run_label="Recuperar símbolos desde GFF",
    deliverable="gene_symbols",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma",
)
