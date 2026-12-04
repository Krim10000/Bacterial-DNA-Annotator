"""Contexto de supercoiling/torsión del ADN, sin estimar ΔLk desde secuencia.

Asimila:

- ``dna_topology.torsion``: mediciones ΔLk/Lk/σ y tabla de topoisomerasas;
- ``dna_topology.shape``: A-tracts, G4, repeticiones (contexto descriptivo);
- ``dna_architectural.nap``: presencia/ocupación de NAPs.

No mide supercoiling ni infiere ΔLk. Solo reporta medición declarada, presencia
génica y contexto; la presencia de una topoisomerasa no es actividad.
"""
from __future__ import annotations

import gzip
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.dna_architectural.nap import (
    NAP_FACTORS,
    canonical_nap,
    classify_occupancy,
    detect_nap_presence,
)
from modules.dna_topology.module import (
    _cut_window,
    extract_regions,
    load_genome_sequence,
    sequence_features,
)
from modules.dna_topology.shape import extended_features
from modules.dna_topology.tableio import read_tsv, write_tsv
from modules.dna_topology.torsion import (
    MEASUREMENTS_PATH,
    TOPOISOMERASES_PATH,
    resolve_measurement,
)

MODULE_ID = "dna_supercoiling"
VERSION = "0.1.0"
STATUS_CANDIDATE = "candidate"
STATUS_NO_EVIDENCE = "no_evidence"
STATUS_NOT_CHECKED = "not_checked"

NAP_OCCUPANCY_PATH = "regulation/{genome}/nap_occupancy.tsv"
_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")
_TOPO_RE = re.compile(
    r"\b(gyr[ab]|par[ce]|top[ab]|topoisomerase|dna gyrase|gyrase)\b",
    re.IGNORECASE,
)
_INVERTASE_RE = re.compile(
    r"\b(fimb|fime|hin|gin|cin|invertase|recombinase)\b", re.IGNORECASE)

_OPTIONS = (
    Option("window", "Ventana regulatoria (pb)", "int", 300,
           help="Ventana aguas arriba para features descriptivas.", min=20,
           max=2000),
    Option("max_regions", "Máximo de regiones", "int", 200,
           help="Límite de regiones procesadas.", min=1, max=5000),
    Option("nearby_bp", "Radio de topoisomerasas cercanas (pb)", "int", 10000,
           help="Solo contexto; no implica actividad en la región.", min=0,
           max=100000),
)

CONTEXT_FIELDS = (
    "genome", "region_id", "contig", "start", "end", "strand",
    "window_bp", "valid_bp",
    "topoisomerase_genes", "topoisomerase_nearby", "topo_status",
    "delta_lk", "delta_lk_method", "delta_lk_status",
    "nap_factors", "nap_presence_status", "nap_binding_status",
    "at_frac", "gc_skew", "a_tract_phase_coherence", "g4_proxy_per_kb",
    "repeat_density_proxy", "status", "claim_level", "evidence", "limits",
)

CANDIDATE_FIELDS = (
    "genome", "region_id", "mechanism", "status", "metric_value",
    "metric_kind", "evidence", "limits", "source",
)

GENE_FIELDS = (
    "rank", "genome", "gene", "gene_id", "gene_operon", "gene_strand",
    "gene_start", "gene_end", "upstream_region_id", "upstream_start",
    "upstream_end", "upstream_length_bp", "orientation", "promoter_overlap",
    "gene_context", "protein_class", "class_confidence", "topoisomerase_nearby", "nap_factors", "a_tract_phase_coherence",
    "g4_proxy_per_kb", "repeat_density_proxy", "delta_lk",
    "delta_lk_status", "score", "tier", "status", "claim_level",
    "evidence", "limits",
)

INTERGENIC_FIELDS = (
    "rank", "genome", "region_id", "contig", "start", "end", "length_bp",
    "left_gene", "right_gene", "left_strand", "right_strand",
    "orientation", "operon_left", "operon_right", "promoter_overlap",
    "gene_context", "protein_class", "class_confidence", "topoisomerase_nearby", "nap_factors", "at_frac", "gc_skew",
    "a_tract_phase_coherence", "g4_proxy_per_kb", "repeat_density_proxy",
    "delta_lk", "delta_lk_status", "score", "tier", "status",
    "claim_level", "evidence", "limits",
)


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    return {option.key: option.clean(raw.get(option.key, option.default))
            for option in _OPTIONS}


def _seq_contig(seqs: dict[str, str], contig: str) -> str:
    """Los GBFF pueden usar NC_000913 y los operones NC_000913.3."""
    if contig in seqs:
        return contig
    base = contig.split(".")[0]
    for key in seqs:
        if key == base or key.split(".")[0] == base:
            return key
    return contig


def _gff_paths(data_root: Path, genome: str) -> list[Path]:
    return [
        data_root / "reference_genomes" / genome / f"{genome}_genomic.gff.gz",
        data_root / "raw" / f"{genome}_genomic.gff.gz",
        data_root / "annotations_ab_initio" / genome / "annotation.gff3",
    ]


def _read_gff(path: Path) -> list[dict[str, Any]]:
    opener = gzip.open if path.suffix == ".gz" else open
    rows = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9 or parts[2] not in {"gene", "CDS"}:
                continue
            attrs = {}
            for item in parts[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attrs[key] = value
            symbol = (attrs.get("gene") or attrs.get("Name")
                      or attrs.get("locus_tag") or "")
            if not symbol:
                continue
            try:
                start, end = int(parts[3]), int(parts[4])
            except ValueError:
                continue
            rows.append({"contig": parts[0], "start": start, "end": end,
                         "symbol": symbol,
                         "locus_tag": attrs.get("locus_tag", ""),
                         "product": attrs.get("product", "")})
    return rows


def _load_symbol_table(data_root: Path, genome: str,
                       genes: list[dict[str, str]],
                       out_root: Path | None = None) -> list[dict[str, str]]:
    """Prefiere out/gene_symbols/<genoma>/gene_symbols.tsv si existe."""
    root = Path(out_root) if out_root is not None else data_root.parent / "out"
    path = root / "gene_symbols" / genome / "gene_symbols.tsv"
    if not path.exists():
        return []
    by_id: dict[str, dict[str, str]] = {}
    for row in read_tsv(path):
        gid = (row.get("gene_id") or "").strip()
        if gid:
            by_id[gid] = row
    out = []
    for gene in genes:
        row = dict(gene)
        hit = by_id.get((row.get("gene_id") or "").strip())
        if hit:
            if (hit.get("gene_name_after") or "").strip():
                row["gene_name"] = hit["gene_name_after"].strip()
            if (hit.get("product_after") or "").strip():
                row["product"] = hit["product_after"].strip()
        out.append(row)
    return out


def _load_protein_classes(data_root: Path, genome: str,
                          out_root: Path | None = None) -> dict[str, dict[str, str]]:
    root = Path(out_root) if out_root is not None else data_root.parent / "out"
    path = root / "catalog_protein_classifier" / genome / "predictions.tsv"
    if not path.exists():
        return {}
    by_id: dict[str, dict[str, str]] = {}
    for row in read_tsv(path):
        for key in ("gene_id", "protein_id", "gene_name"):
            value = (row.get(key) or "").strip()
            if value:
                by_id.setdefault(value, row)
    return by_id


def _attach_classes(genes: list[dict[str, str]],
                    classes: dict[str, dict[str, str]]) -> list[dict[str, str]]:
    out = []
    for gene in genes:
        row = dict(gene)
        hit = (classes.get((row.get("gene_id") or "").strip())
               or classes.get((row.get("protein_id") or "").strip())
               or classes.get((row.get("gene_name") or "").strip()))
        if hit:
            row["protein_class"] = (hit.get("protein_class") or "").strip()
            row["protein_subclass"] = (hit.get("protein_subclass") or "").strip()
            row["class_confidence"] = (hit.get("confidence") or "").strip()
            row["class_evidence"] = (hit.get("evidence") or "").strip()
        out.append(row)
    return out


def _enrich_gene_symbols(data_root: Path, genome: str,
                         genes: list[dict[str, str]],
                         out_root: Path | None = None) -> list[dict[str, str]]:
    """Completa gene_name/product desde gene_symbols o GFF local."""
    from_symbols = _load_symbol_table(data_root, genome, genes, out_root)
    if from_symbols:
        return from_symbols
    for path in _gff_paths(data_root, genome):
        if not path.exists():
            continue
        features = _read_gff(path)
        if not features:
            continue
        out = []
        for gene in genes:
            row = dict(gene)
            name = (row.get("gene_name") or "").strip()
            if not name or name.startswith("cds_") or name == "hypothetical protein":
                try:
                    gs, ge = int(row["start"]), int(row["end"])
                except (KeyError, ValueError):
                    out.append(row)
                    continue
                best = None
                for feat in features:
                    if feat["contig"] != row.get("contig"):
                        continue
                    overlap = min(ge, feat["end"]) - max(gs, feat["start"]) + 1
                    if overlap <= 0:
                        continue
                    if best is None or overlap > best[0]:
                        best = (overlap, feat)
                if best:
                    row["gene_name"] = best[1]["symbol"]
                    if not (row.get("product") or "").strip():
                        row["product"] = best[1]["product"]
            out.append(row)
        return out
    return genes


def _topoisomerase_genes(data_root: Path, genome: str,
                         genes: list[dict[str, str]] | None = None) -> list[dict[str, str]]:
    rows = genes if genes is not None else read_tsv(
        data_root / "regulation" / genome / "genes.tsv")
    out = []
    for row in rows:
        text = " ".join(str(row.get(k) or "") for k in
                        ("gene_name", "gene", "product", "gene_id"))
        if (not _TOPO_RE.search(text)
                or "inhibitor" in text.lower()
                or "inhibidor" in text.lower()):
            continue
        out.append({
            "gene": (row.get("gene_name") or row.get("gene") or "").strip(),
            "product": (row.get("product") or "").strip(),
            "contig": (row.get("contig") or "").strip(),
            "start": str(row.get("start") or ""),
            "end": str(row.get("end") or ""),
        })
    return out


def _nearby(topos: list[dict[str, str]], region: dict[str, Any],
            radius: int) -> list[str]:
    out = []
    try:
        start = int(region["start"])
        end = int(region["end"])
    except (KeyError, TypeError, ValueError):
        return out
    for topo in topos:
        if topo["contig"] != region.get("contig"):
            continue
        try:
            gs, ge = int(topo["start"]), int(topo["end"])
        except ValueError:
            continue
        if min(abs(gs - start), abs(gs - end),
               abs(ge - start), abs(ge - end)) <= radius:
            out.append(topo["gene"])
    return sorted(set(out))


def _topo_activity(data_root: Path, genome: str) -> dict[str, dict[str, str]]:
    rows = read_tsv(data_root / TOPOISOMERASES_PATH.format(genome=genome))
    out: dict[str, dict[str, str]] = {}
    for row in rows:
        region = str(row.get("region_id") or "").strip()
        kind = str(row.get("evidence_kind") or "").strip().lower()
        if region and kind in {"activity", "susceptibility"}:
            out[region] = row
    return out


def _nap_context(data_root: Path, genome: str) -> tuple[
        list[str], str, list[dict[str, str]], bool]:
    tf = read_tsv(data_root / "tf_candidates" / genome / "tf_candidates.tsv")
    factors = [row["factor"] for row in detect_nap_presence(tf)]
    occupancy_path = data_root / NAP_OCCUPANCY_PATH.format(genome=genome)
    occupancy = read_tsv(occupancy_path)
    presence_status = STATUS_CANDIDATE if factors else STATUS_NO_EVIDENCE
    return factors, presence_status, occupancy, occupancy_path.exists()


def _intergenic_regions(genes: list[dict[str, str]],
                        max_regions: int) -> list[dict[str, Any]]:
    by_contig: dict[str, list[dict[str, str]]] = {}
    for gene in genes:
        try:
            int(gene.get("start") or 0), int(gene.get("end") or 0)
        except ValueError:
            continue
        by_contig.setdefault(gene.get("contig", ""), []).append(gene)
    out: list[dict[str, Any]] = []
    for contig, group in by_contig.items():
        group = sorted(group, key=lambda g: int(g["start"]))
        for left, right in zip(group, group[1:]):
            start = int(left["end"]) + 1
            end = int(right["start"]) - 1
            if end - start + 1 < 20:
                continue
            out.append({"contig": contig, "start": start, "end": end,
                        "left": left, "right": right})
            if len(out) >= max_regions:
                return out
    return out


def _operon_by_gene(data_root: Path, genome: str) -> dict[str, str]:
    rows = read_tsv(data_root / "regulation" / genome / "operon_genes.tsv")
    out = {}
    for row in rows:
        gid = str(row.get("gene_id") or "").strip()
        op = str(row.get("operon_id") or "").strip()
        if gid and op:
            out[gid] = op
    return out


def _strand(value: Any) -> int:
    text = str(value or "+").strip()
    return -1 if text in {"-", "-1", "-1.0"} else 1


def _orientation(left: dict[str, str], right: dict[str, str]) -> str:
    a = _strand(left.get("strand"))
    b = _strand(right.get("strand"))
    if a > 0 and b < 0:
        return "convergent"
    if a < 0 and b > 0:
        return "divergent"
    return "tandem"


def _promoter_overlap(region: dict[str, Any], operons: list[dict[str, str]],
                      radius: int = 500) -> bool:
    center = (region["start"] + region["end"]) // 2
    for op in operons:
        if op.get("contig") != region["contig"]:
            continue
        try:
            tss = (int(op["start"]) if _strand(op.get("strand")) >= 0
                   else int(op["end"]))
        except (KeyError, TypeError, ValueError):
            continue
        if abs(center - tss) <= radius:
            return True
    return False


def _intergenic_candidates(data_root: Path, genome: str, seqs: dict[str, str],
                           topos: list[dict[str, str]],
                           nap_factors: list[str], genes: list[dict[str, str]],
                           operons: list[dict[str, str]],
                           measurements: list[dict[str, str]],
                           params: dict[str, Any]) -> list[dict[str, Any]]:
    gene_operon = _operon_by_gene(data_root, genome)
    measure_by_region: dict[str, list[dict[str, str]]] = {}
    for row in measurements:
        rid = str(row.get("region_id") or "").strip()
        if rid:
            measure_by_region.setdefault(rid, []).append(row)
    rows: list[dict[str, Any]] = []
    for index, region in enumerate(_intergenic_regions(genes, params["max_regions"])):
        rid = f"intergenic:{region['contig']}:{region['start']}-{region['end']}"
        contig_key = _seq_contig(seqs, region["contig"])
        seq = seqs.get(contig_key, "")
        window = seq[region["start"] - 1:region["end"]] if seq else ""
        values = extended_features(window) if window else {}
        basic = sequence_features(window) if window else {}
        left = region["left"]
        right = region["right"]
        orientation = _orientation(left, right)
        nearby = _nearby(topos, region, params["nearby_bp"])
        promoter = _promoter_overlap(region, operons)
        measured = measure_by_region.get(rid, [])
        resolved = [resolve_measurement(row) for row in measured]
        good = [item for item in resolved if item.get("ok")]
        delta = good[0] if good else None
        delta_status = STATUS_CANDIDATE if delta else STATUS_NOT_CHECKED
        gene_text = " ".join([
            str(left.get("gene_name") or ""), str(left.get("product") or ""),
            str(right.get("gene_name") or ""), str(right.get("product") or ""),
        ])
        gene_context = []
        if _TOPO_RE.search(gene_text):
            gene_context.append("topoisomerase_gene")
        if canonical_nap(str(left.get("gene_name") or ""),
                         str(left.get("product") or ""),
                         str(right.get("gene_name") or ""),
                         str(right.get("product") or "")):
            gene_context.append("nap_gene")
        if _INVERTASE_RE.search(gene_text):
            gene_context.append("invertase_or_recombinase")
        class_boosts = [_gene_boost(left), _gene_boost(right)]
        class_boost = max((b for b, _ in class_boosts), default=0.0)
        class_contexts = [c for _b, cs in class_boosts for c in cs]
        score = (2.0 if orientation in {"convergent", "divergent"} else 0.5)
        score += class_boost
        if "topoisomerase_gene" in gene_context:
            score += 2.0
        if "nap_gene" in gene_context:
            score += 3.0
        if "invertase_or_recombinase" in gene_context:
            score += 0.8
        score += min(2.0, (region["end"] - region["start"] + 1) / 500.0)
        if values.get("a_tract_phase_coherence") is not None:
            score += 0.5 if values["a_tract_phase_coherence"] >= 0.5 else 0.0
        if values.get("g4_motif_count"):
            score += 0.5
        if nearby:
            score += 1.0
        if nap_factors:
            score += 0.3
        if promoter:
            score += 0.3
        if delta:
            score += 3.0
        if not window:
            status = STATUS_NOT_CHECKED
            tier = "not_checked"
            claim = "not_checked"
        elif delta:
            status = STATUS_CANDIDATE
            tier = "measured"
            claim = "measured_delta_lk"
        elif score >= 3.0:
            status = STATUS_CANDIDATE
            tier = "A_twin_domain" if orientation in {"convergent", "divergent"} else "B_context"
            claim = "twin_domain_context" if tier == "A_twin_domain" else "sequence_context"
        else:
            status = STATUS_NO_EVIDENCE
            tier = "B_context"
            claim = "sequence_context"
        rows.append({
            "genome": genome, "region_id": rid, "contig": region["contig"],
            "start": region["start"], "end": region["end"],
            "length_bp": region["end"] - region["start"] + 1,
            "left_gene": (left.get("gene_name") or left.get("gene_id") or "").strip(),
            "right_gene": (right.get("gene_name") or right.get("gene_id") or "").strip(),
            "left_strand": left.get("strand", ""),
            "right_strand": right.get("strand", ""),
            "orientation": orientation,
            "operon_left": gene_operon.get((left.get("gene_id") or "").strip(), ""),
            "operon_right": gene_operon.get((right.get("gene_id") or "").strip(), ""),
            "promoter_overlap": promoter,
            "gene_context": ",".join(dict.fromkeys(gene_context + class_contexts)),
            "protein_class": ",".join(dict.fromkeys(
                str(left.get("protein_class") or "") for _ in [0]
                if left.get("protein_class"))),
            "class_confidence": left.get("class_confidence", ""),
            "topoisomerase_nearby": ",".join(nearby),
            "nap_factors": ",".join(nap_factors),
            "at_frac": basic.get("at_frac"), "gc_skew": basic.get("gc_skew"),
            "a_tract_phase_coherence": values.get("a_tract_phase_coherence"),
            "g4_proxy_per_kb": values.get("g4_proxy_per_kb"),
            "repeat_density_proxy": values.get("repeat_density_proxy"),
            "delta_lk": delta["delta_lk"] if delta else "",
            "delta_lk_status": delta_status,
            "score": round(score, 3), "tier": tier, "status": status,
            "claim_level": claim,
            "evidence": (f"orientación={orientation}; largo={region['end']-region['start']+1}; "
                         f"topo_cerca={','.join(nearby) or 'NA'}; "
                         f"promotor={promoter}; ΔLk={'medido' if delta else 'no'}"),
            "limits": ("Contexto de región intergénica; no mide supercoiling. "
                       "Orientación y features son contexto, no mecanismo."),
        })
    rows.sort(key=lambda row: row["score"], reverse=True)
    for rank, row in enumerate(rows, 1):
        row["rank"] = rank
    return rows


def _gene_boost(gene: dict[str, str]) -> tuple[float, list[str]]:
    text = " ".join(str(gene.get(k) or "") for k in
                    ("gene_name", "product", "gene_id"))
    contexts: list[str] = []
    boost = 0.0
    if _TOPO_RE.search(text):
        contexts.append("topoisomerase_gene")
        boost += 2.0
    if canonical_nap(str(gene.get("gene_name") or ""),
                     str(gene.get("product") or "")):
        contexts.append("nap_gene")
        boost += 3.0
    if _INVERTASE_RE.search(text):
        contexts.append("invertase_or_recombinase")
        boost += 0.8
    cls = str(gene.get("protein_class") or "").strip()
    conf = str(gene.get("class_confidence") or "").strip().lower()
    weights = {
        "helicase_topoisomerase": 2.0,
        "NAP": 3.0,
        "recombinase": 0.8,
        "DNA_repair": 0.5,
        "DNA_polymerase": 0.5,
        "DNA_ligase": 0.5,
        "ssDNA_binding": 0.3,
        "restriction_modification": 0.5,
        "nuclease_other": 0.2,
        "TF": 0.2,
        "sigma": 0.2,
    }
    if cls in weights and conf in {"high", "medium"}:
        boost += weights[cls]
        contexts.append(f"class:{cls}")
    return boost, contexts


def _gene_candidates(genes: list[dict[str, str]],
                     intergenic: list[dict[str, Any]],
                     operon_by_gene: dict[str, str] | None = None) -> list[dict[str, Any]]:
    """Cada gen -> su intergénico upstream (o el más cercano)."""
    by_contig: dict[str, list[dict[str, Any]]] = {}
    for row in intergenic:
        by_contig.setdefault(row["contig"], []).append(row)
    rows: list[dict[str, Any]] = []
    for gene in genes:
        name = (gene.get("gene_name") or gene.get("gene_id") or "").strip()
        if not name:
            continue
        contig = gene.get("contig", "")
        strand = _strand(gene.get("strand"))
        try:
            gstart, gend = int(gene["start"]), int(gene["end"])
        except (KeyError, ValueError):
            continue
        candidates = by_contig.get(contig, [])
        if strand >= 0:
            upstream = [row for row in candidates
                        if row.get("right_gene", "").casefold() == name.casefold()
                        and row["end"] <= gstart]
            upstream.sort(key=lambda row: row["end"], reverse=True)
        else:
            upstream = [row for row in candidates
                        if row.get("left_gene", "").casefold() == name.casefold()
                        and row["start"] >= gend]
            upstream.sort(key=lambda row: row["start"])
        if not upstream:
            continue
        up = upstream[0]
        op = (operon_by_gene or {}).get((gene.get("gene_id") or "").strip(), "")
        boost, contexts = _gene_boost(gene)
        score = float(up.get("score") or 0) + boost
        status = up.get("status", STATUS_NO_EVIDENCE)
        tier = up.get("tier", "B_context")
        claim = up.get("claim_level", "sequence_context")
        if boost:
            status = STATUS_CANDIDATE
            tier = "A_gene_context"
            claim = "gene_context"
        rows.append({
            "genome": up["genome"], "gene": name,
            "gene_id": (gene.get("gene_id") or "").strip(),
            "gene_operon": op or (up.get("operon_left", "") if strand < 0
                                  else up.get("operon_right", "")),
            "gene_strand": strand, "gene_start": gstart, "gene_end": gend,
            "upstream_region_id": up["region_id"],
            "upstream_start": up["start"], "upstream_end": up["end"],
            "upstream_length_bp": up["length_bp"],
            "orientation": up["orientation"],
            "promoter_overlap": up["promoter_overlap"],
            "gene_context": ",".join(filter(None, [
                str(up.get("gene_context") or ""), ",".join(contexts)])),
            "protein_class": gene.get("protein_class", ""),
            "class_confidence": gene.get("class_confidence", ""),
            "topoisomerase_nearby": up["topoisomerase_nearby"],
            "nap_factors": up["nap_factors"],
            "a_tract_phase_coherence": up["a_tract_phase_coherence"],
            "g4_proxy_per_kb": up["g4_proxy_per_kb"],
            "repeat_density_proxy": up["repeat_density_proxy"],
            "delta_lk": up["delta_lk"],
            "delta_lk_status": up["delta_lk_status"],
            "score": round(score, 3), "tier": tier,
            "status": status, "claim_level": claim,
            "evidence": f"gen={name}; upstream={up['region_id']}; "
                        + up["evidence"],
            "limits": up["limits"],
        })
    # Propagación a genes del mismo operón que no tienen intergénico propio.
    by_operon: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        if row.get("gene_operon"):
            by_operon.setdefault(row["gene_operon"], []).append(row)
    existing = {(row.get("gene_id") or "").strip() for row in rows}
    for gene in genes:
        gid = (gene.get("gene_id") or "").strip()
        if gid in existing:
            continue
        op = (operon_by_gene or {}).get(gid, "")
        if not op or op not in by_operon:
            continue
        template = by_operon[op][0]
        row = dict(template)
        boost, contexts = _gene_boost(gene)
        row.update({
            "gene": (gene.get("gene_name") or gid).strip(),
            "gene_id": gid, "gene_operon": op,
            "gene_strand": _strand(gene.get("strand")),
            "gene_start": int(gene.get("start") or 0),
            "gene_end": int(gene.get("end") or 0),
            "evidence": f"gen={gene.get('gene_name') or gid}; "
                        f"operón={op}; upstream={template['upstream_region_id']}; "
                        + template.get("evidence", ""),
        })
        if boost:
            row["score"] = round(float(row.get("score") or 0) + boost, 3)
            row["status"] = STATUS_CANDIDATE
            row["tier"] = "A_gene_context"
            row["claim_level"] = "gene_context"
            row["gene_context"] = ",".join(contexts)
        rows.append(row)
    rows.sort(key=lambda row: float(row["score"]), reverse=True)
    for rank, row in enumerate(rows, 1):
        row["rank"] = rank
    return rows


def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = str(genome or "").strip()
    if not genome or not _GENOME_RE.match(genome):
        return ModuleResult(MODULE_ID, False, error="Genoma inválido.")
    try:
        params = _params(ctx.config)
        data_root = Path(ctx.data_root)
        regions = extract_regions(data_root, genome, params["max_regions"])
        if not regions:
            return ModuleResult(MODULE_ID, False,
                                error="Sin regiones (operons.tsv/genes.tsv).")
        seqs, provenance = load_genome_sequence(data_root, genome)
        all_genes_raw = read_tsv(
            data_root / "regulation" / genome / "genes.tsv")
        all_genes = _enrich_gene_symbols(
            data_root, genome, all_genes_raw, Path(ctx.out_root))
        classes = _load_protein_classes(data_root, genome, Path(ctx.out_root))
        all_genes = _attach_classes(all_genes, classes)
        topos = _topoisomerase_genes(data_root, genome, all_genes)
        activity = _topo_activity(data_root, genome)
        measurements = read_tsv(
            data_root / MEASUREMENTS_PATH.format(genome=genome))
        measure_by_region: dict[str, list[dict[str, str]]] = {}
        for row in measurements:
            rid = str(row.get("region_id") or "").strip()
            if rid:
                measure_by_region.setdefault(rid, []).append(row)
        nap_factors, nap_presence, nap_occupancy, nap_table = _nap_context(
            data_root, genome)
        all_operons = read_tsv(data_root / "regulation" / genome / "operons.tsv")

        rows: list[dict[str, Any]] = []
        candidates: list[dict[str, Any]] = []
        status_counts: Counter = Counter()
        for region in regions:
            rid = region["region_id"]
            seq_contig = _seq_contig(seqs, region["contig"])
            region_for_seq = dict(region, contig=seq_contig)
            window, _start, _end, why = _cut_window(
                region_for_seq, seqs, params["window"])
            values = extended_features(window) if window else {}
            basic = sequence_features(window) if window else {}
            measured = measure_by_region.get(rid, [])
            resolved = [resolve_measurement(row) for row in measured]
            good = [item for item in resolved if item.get("ok")]
            if good:
                delta = good[0]
                delta_status = STATUS_CANDIDATE
                delta_value = delta["delta_lk"]
                delta_method = delta["method"]
                claim = "measured_delta_lk"
                evidence = (f"ΔLk medido={delta_value:.3f}; "
                            f"método={delta_method}")
            else:
                delta_status = STATUS_NOT_CHECKED
                delta_value = ""
                delta_method = ""
                claim = "not_checked"
                evidence = ("Sin medición de ΔLk; no se estima desde "
                            "secuencia." if not measurements
                            else "Medición ausente o no usable.")
            topo_act = activity.get(rid)
            if topo_act:
                topo_status = STATUS_CANDIDATE
                evidence += (f"; topoisomerasa medida="
                             f"{topo_act.get('gene', 'NA')}")
            elif topos:
                topo_status = STATUS_NOT_CHECKED
                evidence += ("; presencia génica de topoisomerasas, "
                             "no actividad")
            else:
                topo_status = STATUS_NO_EVIDENCE
                evidence += "; sin topoisomerasas anotadas"
            nearby = _nearby(topos, region, params["nearby_bp"])
            nap_statuses = [
                classify_occupancy(nap_occupancy, table_present=nap_table,
                                   region_id=rid, factor=factor)["binding_status"]
                for factor in nap_factors
            ]
            if not nap_table:
                nap_binding = STATUS_NOT_CHECKED
            elif STATUS_CANDIDATE in nap_statuses:
                nap_binding = STATUS_CANDIDATE
            elif nap_statuses:
                nap_binding = STATUS_NO_EVIDENCE
            else:
                nap_binding = STATUS_NOT_CHECKED
            if topo_status == STATUS_CANDIDATE:
                claim = "topoisomerase_activity"
            if delta_status == STATUS_CANDIDATE:
                claim = "measured_delta_lk"
            overall = (STATUS_CANDIDATE
                       if STATUS_CANDIDATE in {delta_status, topo_status}
                       else STATUS_NOT_CHECKED)
            status_counts[overall] += 1
            row = {
                "genome": genome, "region_id": rid,
                "contig": region["contig"], "start": region["start"],
                "end": region["end"], "strand": region["strand"],
                "window_bp": params["window"],
                "valid_bp": values.get("valid_bp", len(window)),
                "topoisomerase_genes": ",".join(t["gene"] for t in topos),
                "topoisomerase_nearby": ",".join(nearby),
                "topo_status": topo_status,
                "delta_lk": delta_value, "delta_lk_method": delta_method,
                "delta_lk_status": delta_status,
                "nap_factors": ",".join(nap_factors),
                "nap_presence_status": nap_presence,
                "nap_binding_status": nap_binding,
                "at_frac": basic.get("at_frac"),
                "gc_skew": basic.get("gc_skew"),
                "a_tract_phase_coherence": values.get(
                    "a_tract_phase_coherence"),
                "g4_proxy_per_kb": values.get("g4_proxy_per_kb"),
                "repeat_density_proxy": values.get("repeat_density_proxy"),
                "status": overall, "claim_level": claim,
                "evidence": evidence,
                "limits": ("ΔLk solo si está medido; presencia de "
                           "topoisomerasa ≠ actividad; features de secuencia "
                           "son contexto, no supercoiling."),
            }
            rows.append(row)
            candidates.extend([
                {"genome": genome, "region_id": rid,
                 "mechanism": "delta_lk", "status": delta_status,
                 "metric_value": delta_value, "metric_kind": "delta_lk",
                 "evidence": evidence, "limits": "No se estima desde secuencia.",
                 "source": MEASUREMENTS_PATH.format(genome=genome)},
                {"genome": genome, "region_id": rid,
                 "mechanism": "topoisomerase_context",
                 "status": topo_status,
                 "metric_value": len(nearby), "metric_kind": "count_nearby",
                 "evidence": f"cercanas={','.join(nearby) or 'NA'}; "
                             "presencia no es actividad",
                 "limits": "No se infiere actividad por nombre.",
                 "source": TOPOISOMERASES_PATH.format(genome=genome)},
                {"genome": genome, "region_id": rid,
                 "mechanism": "nap_context", "status": nap_binding,
                 "metric_value": len(nap_factors), "metric_kind": "count",
                 "evidence": f"NAPs presentes={','.join(nap_factors) or 'NA'}",
                 "limits": "Presencia/ocupación no es unión funcional.",
                 "source": NAP_OCCUPANCY_PATH.format(genome=genome)},
            ])
        intergenic = _intergenic_candidates(
            data_root, genome, seqs, topos, nap_factors, all_genes,
            all_operons, measurements, params)
        gene_candidates = _gene_candidates(
            all_genes, intergenic, _operon_by_gene(data_root, genome))
        outdir = Path(ctx.out_root) / MODULE_ID / genome
        outdir.mkdir(parents=True, exist_ok=True)
        context_path = outdir / "supercoiling_context.tsv"
        candidates_path = outdir / "supercoiling_candidates.tsv"
        intergenic_path = outdir / "supercoiling_intergenic_candidates.tsv"
        gene_path = outdir / "supercoiling_gene_candidates.tsv"
        summary_path = outdir / "summary.json"
        write_tsv(context_path, rows, CONTEXT_FIELDS)
        write_tsv(candidates_path, candidates, CANDIDATE_FIELDS)
        write_tsv(intergenic_path, intergenic, INTERGENIC_FIELDS)
        write_tsv(gene_path, gene_candidates, GENE_FIELDS)
        summary = {
            "genome": genome, "version": VERSION,
            "source": str(provenance.get("path", "")),
            "regions": len(regions), "intergenic_regions": len(intergenic),
            "intergenic_candidates": sum(
                1 for row in intergenic if row["status"] == STATUS_CANDIDATE),
            "gene_candidates": sum(
                1 for row in gene_candidates if row["status"] == STATUS_CANDIDATE),
            "topoisomerase_genes": len(topos),
            "measurements_table": bool(measurements),
            "nap_factors": nap_factors,
            "status": dict(status_counts),
            "claim_level": "measured_delta_lk | topoisomerase_activity | "
                           "not_checked",
            "warning": "No se estima supercoiling desde secuencia.",
        }
        summary_path.write_text(
            json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8")
        ctx.results[MODULE_ID] = [outdir]
        return ModuleResult(
            MODULE_ID, True,
            outputs={"context": context_path,
                     "candidates": candidates_path,
                     "intergenic": intergenic_path,
                     "gene_candidates": gene_path,
                     "summary": summary_path},
            metrics={"regions": len(regions),
                     "intergenic_regions": len(intergenic),
                     "intergenic_candidates": sum(
                         1 for row in intergenic
                         if row["status"] == STATUS_CANDIDATE),
                     "gene_candidates": sum(
                         1 for row in gene_candidates
                         if row["status"] == STATUS_CANDIDATE),
                     "topoisomerase_genes": len(topos),
                     "delta_lk_measured": sum(
                         1 for r in rows
                         if r["delta_lk_status"] == STATUS_CANDIDATE),
                     "topo_activity": sum(
                         1 for r in rows if r["topo_status"] == STATUS_CANDIDATE),
                     "candidate": status_counts[STATUS_CANDIDATE],
                     "not_checked": status_counts[STATUS_NOT_CHECKED]},
            warnings=["ΔLk solo se reporta si está medido.",
                      "Presencia de topoisomerasa no es actividad.",
                      "Las features de secuencia son contexto, no supercoiling."],
        )
    except Exception as exc:  # noqa: BLE001
        return ModuleResult(MODULE_ID, False,
                            error=f"{type(exc).__name__}: {exc}")


def status_fn(data_root: Path) -> ModuleStatus:
    regulation = Path(data_root) / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    genomes = [d.name for d in sorted(regulation.iterdir())
               if d.is_dir() and (d / "operons.tsv").exists()]
    if not genomes:
        return ModuleStatus(False, ("Sin operons.tsv.",))
    return ModuleStatus(True, detail={
        "genomes_with_operons": len(genomes), "examples": genomes[:5],
        "hint": "contexto de torsión; no estima ΔLk desde secuencia",
    })


def selftest_fn() -> str:
    from modules.dna_topology.torsion import resolve_measurement
    row = {"measure": "delta_lk", "value": "-6.0", "method": "test",
           "source": "selftest"}
    out = resolve_measurement(row)
    assert out["ok"] and out["delta_lk"] == -6.0
    assert out["metric_kind"] == "delta_lk_measured"
    return ("supercoiling: ΔLk medido y contexto separados; "
            "sin estimación desde secuencia")


MODULE = Module(
    id=MODULE_ID,
    name="Supercoiling y torsión del ADN",
    summary="Contexto de torsión y regiones intergénicas candidatas: "
            "ΔLk medido, topoisomerasas, NAPs y genes; no estima "
            "supercoiling desde secuencia.",
    order=55,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("operons", "tf_candidates", "genes"),
    produces=("supercoiling_context",),
    options=_OPTIONS,
    docs="modules/dna_supercoiling/README.md",
    input_kind="genome",
    run_label="Analizar contexto de supercoiling",
    deliverable="supercoiling_context",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por 200 regiones",
)
