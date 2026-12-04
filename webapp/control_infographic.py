"""Infografía interactiva de un lazo de control bacteriano.

Objetivo
--------
Sustituir la tarjeta estática de ``control_view._infographic`` por una figura
SVG clicable, buscable y exportable.  Todo se construye desde archivos locales:
no hay CDN, peticiones de red ni estructuras inventadas.

La pieza central es ``build_subject``: convierte las aristas de
``modules.control_loops.module.build`` en un modelo pequeño (ADN, promotor,
TF, enzima, metabolito/efector, condición y faltantes).  El dibujo y el panel
de detalle se derivan de ese modelo, de modo que lo que se ve y lo que se
exporta cuentan la misma historia.

Límites (visibles en la interfaz)
---------------------------------
- Un lazo es una hipótesis causal, nunca una confirmación experimental.
- ``motif``/``candidate`` no se muestran como ``documented``.
- La ruta metabólica se infiere de EC/producto cuando no hay aristas curadas.
- Una estructura local predicha no demuestra función ni cierre una brecha.
"""
from __future__ import annotations

import csv
import gzip
import html
import json
import math
import re
import sys
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any, Iterable, Sequence

import pandas as pd
import streamlit as st

try:  # importación normal dentro de la app (webapp/ en sys.path)
    from i18n import tr as _tr  # type: ignore
except Exception:  # pragma: no cover - importación como paquete o aislado
    try:
        from .i18n import tr as _tr  # type: ignore
    except Exception:
        def _tr(text: Any) -> Any:  # type: ignore
            return text

# Se reutiliza el lector de PDB de structure_viewer si está disponible.  El
# visor 3D de ese módulo depende de py3Dmol/stmol (no instalados aquí) y puede
# inyectar JavaScript externo; para mantener la figura sin CDN se usa el visor
# Cα local de este módulo.  Así no se inventa ninguna estructura.
try:
    from structure_viewer import available as _sv_available  # type: ignore
    from structure_viewer import _read_pdb as _sv_read_pdb  # type: ignore
except Exception:  # pragma: no cover
    try:
        from .structure_viewer import available as _sv_available  # type: ignore
        from .structure_viewer import _read_pdb as _sv_read_pdb  # type: ignore
    except Exception:
        _sv_available = None  # type: ignore
        _sv_read_pdb = None  # type: ignore


def _t(text: Any) -> Any:
    try:
        return _tr(text)
    except Exception:
        return text


# ---------------------------------------------------------------------------
# Paleta y constantes de presentación
# ---------------------------------------------------------------------------
COLORS = {
    "strong": ("#e8f7ee", "#1b7f4b", "#0f5132"),
    "weak": ("#fff7e6", "#b45309", "#7c2d12"),
    "incomplete": ("#fef2f2", "#b91c1c", "#7f1d1d"),
    "documented": ("#e8f7ee", "#1b7f4b", "#14532d"),
    "curated_case": ("#e6fffb", "#0f766e", "#134e4a"),
    "motif": ("#fff7e6", "#b45309", "#78350f"),
    "candidate": ("#f1f5f9", "#64748b", "#334155"),
    "external_candidate": ("#f1f5f9", "#64748b", "#334155"),
    "structural": ("#f3e8ff", "#7e22ce", "#581c87"),
    "unknown": ("#f8fafc", "#94a3b8", "#475569"),
    "missing": ("#fff1f2", "#e11d48", "#881337"),
    "operon": ("#e0efff", "#1d4ed8", "#1e3a8a"),
    "enzyme": ("#e0efff", "#1d4ed8", "#1e3a8a"),
    "transporter": ("#dcfce7", "#0f766e", "#134e4a"),
    "regulator": ("#ffe8cc", "#d97706", "#7c2d12"),
    "sigma": ("#ede9fe", "#6d28d9", "#4c1d95"),
    "effector": ("#fce7f3", "#be185d", "#831843"),
}

STATUS_LABEL = {
    "documented": "documentado",
    "curated_case": "caso curado",
    "motif": "motivo/PWM",
    "candidate": "candidato",
    "external_candidate": "candidato externo",
    "structural": "estructural",
    "unknown": "sin evidencia",
    "missing": "falta",
    "no disponible": "no disponible",
}

STATE_LABEL = {
    "strong": "fuerte",
    "weak": "débil",
    "incomplete": "incompleto",
}

SVG_W = 1200
SVG_H = 800

_WEBAPP_DIR = Path(__file__).resolve().parent
_COMPONENT_DIR = _WEBAPP_DIR / "components" / "genome_track"

try:
    from streamlit.components.v1 import declare_component
except Exception:  # pragma: no cover
    declare_component = None  # type: ignore

_INFographic_CLICK = None
try:  # El componente genérico del navegador ya habla el protocolo local.
    if declare_component is not None and _COMPONENT_DIR.is_dir():
        _INFographic_CLICK = declare_component(
            "control_infographic_click", path=str(_COMPONENT_DIR)
        )
except Exception:  # pragma: no cover - en tests o sin frontend
    _INFographic_CLICK = None


# ---------------------------------------------------------------------------
# Lectura local
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return []


def _read_json(path: Path) -> Any:
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _as_int(value: Any, default: int = 0) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return default


def _text(value: Any) -> str:
    return str(value or "").strip()


def _edict(item: Any) -> dict:
    return item.__dict__ if hasattr(item, "__dict__") else dict(item)


def _short(value: Any, limit: int = 36) -> str:
    s = " ".join(_text(value).split())
    return s if len(s) <= limit else s[: max(1, limit - 1)] + "…"


def _norm_status(status: str) -> str:
    s = _text(status).lower()
    return s if s in STATUS_LABEL else "unknown"


def _status_label(status: str) -> str:
    return STATUS_LABEL.get(_norm_status(status), _text(status) or "sin evidencia")


def _status_color(status: str) -> tuple[str, str, str]:
    return COLORS.get(_norm_status(status), COLORS["unknown"])


def _state_color(state: str) -> tuple[str, str, str]:
    return COLORS.get(state, COLORS["unknown"])


def _coord(start: int, end: int, strand: int = 1) -> str:
    if not start and not end:
        return ""
    sign = "+" if strand >= 0 else "−"
    return f"{start:,}–{end:,} ({sign})".replace(",", ".")


def _fmt_num(value: Any, digits: int = 3) -> str:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return _text(value)
    if math.isnan(x) or math.isinf(x):
        return ""
    return f"{x:.{digits}g}"


@lru_cache(maxsize=12)
def _load_data_cached(data_root_str: str, genome: str) -> tuple[pd.DataFrame, dict]:
    """Carga ``control_view._data`` sin duplicar la lógica de rutas.

    Se cachea en memoria porque cada rerun de Streamlit no debe reconstruir
    ~2.800 aristas.  La clave incluye la raíz de datos y el genoma.
    """
    try:
        from control_view import _data  # type: ignore
    except ImportError:  # pragma: no cover
        from webapp.control_view import _data  # type: ignore
    return _data(Path(data_root_str), genome)


def _load_data(
    data_root: Path,
    genome: str,
    *,
    df: pd.DataFrame | None = None,
    res: dict | None = None,
) -> tuple[pd.DataFrame, dict]:
    if df is not None and res is not None and not df.empty:
        return df, res
    try:
        return _load_data_cached(str(Path(data_root).resolve()), genome)
    except Exception:
        try:
            from control_view import _data  # type: ignore
        except ImportError:  # pragma: no cover
            from webapp.control_view import _data  # type: ignore
        return _data(Path(data_root), genome)


@lru_cache(maxsize=20)
def _load_tables(data_root_str: str, genome: str) -> dict[str, Any]:
    """Tablas pequeñas por genoma: operones, genes, sigma, sitios TF."""
    root = Path(data_root_str)
    reg = root / "regulation" / genome
    sig = root / "sigma" / genome

    operons = _read_tsv(reg / "operons.tsv")
    genes = _read_tsv(reg / "genes.tsv")
    operon_genes = _read_tsv(reg / "operon_genes.tsv")
    sigma_prom = _read_tsv(sig / "sigma_promoters.tsv")
    sigma_factors = _read_tsv(sig / "sigma_factors.tsv")

    op_by_id = {r.get("operon_id", ""): r for r in operons if r.get("operon_id")}
    gene_by_id = {r.get("gene_id", ""): r for r in genes if r.get("gene_id")}
    gene_by_name: dict[str, dict[str, str]] = {}
    for r in genes:
        name = _text(r.get("gene_name")).lower()
        if name:
            gene_by_name.setdefault(name, r)

    og_by_op: dict[str, list[dict[str, str]]] = {}
    for r in operon_genes:
        op = r.get("operon_id", "")
        if op:
            og_by_op.setdefault(op, []).append(r)
    for rows in og_by_op.values():
        rows.sort(key=lambda r: _as_int(r.get("position"), 10**9))

    sigma_by_op = {r.get("operon_id", ""): r for r in sigma_prom if r.get("operon_id")}
    sigma_factor_by_type: dict[str, dict[str, str]] = {}
    for r in sigma_factors:
        typ = _text(r.get("sigma_type") or r.get("sigma"))
        if typ:
            sigma_factor_by_type.setdefault(typ, r)

    sites: dict[tuple[str, str], dict] = {}
    regulon = _read_json(reg / "regulon.json") or {}
    for edge in regulon.get("edges") or []:
        tf = _text(edge.get("tf"))
        op = _text(edge.get("target_operon"))
        if tf and op:
            sites[(tf.lower(), op)] = edge

    return {
        "operons": op_by_id,
        "genes": gene_by_id,
        "genes_by_name": gene_by_name,
        "operon_genes": og_by_op,
        "sigma_promoters": sigma_by_op,
        "sigma_factors": sigma_factor_by_type,
        "regulon_sites": sites,
        "regulon_rows": list(regulon.get("edges") or []),
    }


@lru_cache(maxsize=1)
def _assembly_names(data_root_str: str) -> dict[str, str]:
    root = Path(data_root_str)
    out: dict[str, str] = {}
    path = root / "assembly_summary.txt"
    for row in _read_tsv(path):
        acc = _text(row.get("# assembly_accession") or row.get("assembly_accession"))
        name = _text(row.get("organism_name"))
        if acc and name:
            out[acc] = name
    return out


@lru_cache(maxsize=1)
def _reference_meta(data_root_str: str) -> dict[str, dict]:
    data = _read_json(Path(data_root_str) / "reference_genomes.json")
    if not isinstance(data, list):
        return {}
    return {str(x.get("id")): x for x in data if x.get("id")}


def _species_options(data_root: Path, current: str) -> list[tuple[str, str]]:
    """Lista ordenada ``(genoma, etiqueta)`` de genomas con operones."""
    root = Path(data_root)
    reg = root / "regulation"
    genomes: list[str] = []
    if reg.is_dir():
        for p in reg.iterdir():
            if p.is_dir() and (p / "operons.tsv").exists():
                genomes.append(p.name)
    if current and current not in genomes:
        genomes.append(current)

    ref_meta = _reference_meta(str(root.resolve()))
    assemblies = _assembly_names(str(root.resolve()))
    labels: list[tuple[str, str]] = []
    for g in genomes:
        ref = ref_meta.get(g) or {}
        name = _text(ref.get("species"))
        strain = _text(ref.get("strain"))
        if name:
            label = f"{name} {strain}".strip()
        else:
            acc = g.split("_ASM", 1)[0] if g.startswith("GCF_") else ""
            label = assemblies.get(acc, "")
            if label:
                label = f"{label} · {acc}"
        if not label:
            label = g
        if g == "ecoli_k12":
            label = "Escherichia coli K-12 MG1655"
        labels.append((g, f"{label} · {g}" if g not in label else label))
    labels.sort(key=lambda x: x[1].lower())
    return labels


# ---------------------------------------------------------------------------
# Modelo
# ---------------------------------------------------------------------------
@dataclass
class _EdgeView:
    source: str
    target: str
    type: str
    sign: str
    condition: str
    status: str
    confidence: str
    evidence: tuple[str, ...]
    source_ref: str
    citation: str
    mechanism: str
    site: str = ""
    site_distance: str = ""
    site_mismatches: str = ""
    site_source: str = ""


@dataclass
class _Gene:
    gene_id: str
    name: str
    start: int = 0
    end: int = 0
    strand: int = 1
    product: str = ""
    ec: str = ""
    family: str = ""
    acc: str = ""
    is_enzyme: bool = False
    is_transporter: bool = False
    membership: str = ""
    node_id: str = ""


@dataclass
class _Regulator:
    tf: str
    gene: _Gene | None
    sign: str
    role: str
    family: str
    status: str
    confidence: str
    site: str
    site_distance: str
    site_mismatches: str
    site_source: str
    condition: str
    node_id: str
    edges: list[_EdgeView] = field(default_factory=list)
    entraf: dict = field(default_factory=dict)


@dataclass
class _Effector:
    kind: str
    label: str
    node_id: str
    status: str
    condition: str
    edges: list[_EdgeView] = field(default_factory=list)


@dataclass
class _RegulonTarget:
    operon_id: str
    label: str
    sigma: str
    tf_sign: str
    edge_status: str


@dataclass
class _Ref:
    key: str
    kind: str  # loop | operon | regulon
    label: str
    genome: str
    operon_id: str
    operon_label: str
    sigma: str
    pathway: str
    state: str
    loop_id: str
    search_text: str
    n_genes: int
    has_loop: bool
    score: tuple = ()


@dataclass
class _Subject:
    key: str
    kind: str
    genome: str
    operon_id: str
    operon_label: str
    contig: str
    start: int
    end: int
    strand: int
    n_genes: int
    sigma: str
    sigma_class: str
    sigma_status: str
    sigma_confidence: str
    pathway: str
    pathway_display: str
    loop_id: str
    loop_status: str
    loop_suspicion: str
    state: str
    state_label: str
    state_reason: str
    condition: str
    missing: list[str] = field(default_factory=list)
    genes: list[_Gene] = field(default_factory=list)
    regulators: list[_Regulator] = field(default_factory=list)
    sigma_edges: list[_EdgeView] = field(default_factory=list)
    pathway_edges: list[_EdgeView] = field(default_factory=list)
    all_edges: list[_EdgeView] = field(default_factory=list)
    enzymes: list[_Gene] = field(default_factory=list)
    effectors: list[_Effector] = field(default_factory=list)
    sigma_promoter: dict = field(default_factory=dict)
    operon_row: dict = field(default_factory=dict)
    regulon_targets: list[_RegulonTarget] = field(default_factory=list)
    validation: list[dict] = field(default_factory=list)
    source_refs: list[str] = field(default_factory=list)
    citations: list[str] = field(default_factory=list)
    search_text: str = ""
    label: str = ""
    structure_note: str = ""


# ---------------------------------------------------------------------------
# Construcción de evidencias y sujetos
# ---------------------------------------------------------------------------
def _edge_view(edge: Any, tables: dict, genome: str) -> _EdgeView:
    e = _edict(edge)
    source = _text(e.get("source"))
    target = _text(e.get("target"))
    typ = _text(e.get("type"))
    site = ""
    dist = ""
    mm = ""
    site_source = ""
    if typ == "tf_regulon" and source.startswith("tf:") and target.startswith("operon:"):
        tf = source.split("tf:", 1)[-1]
        op = target.split("operon:", 1)[-1]
        raw = (tables.get("regulon_sites") or {}).get((tf.lower(), op))
        if raw:
            site = _text(raw.get("site"))
            dist = _text(raw.get("dist_to_start"))
            mm = _text(raw.get("mismatches"))
            if site:
                site_source = "regulon.json"
        if not site:
            blob = " ".join([_text(e.get("citation")), " ".join(e.get("evidence") or ())])
            m = re.search(r"site=([ACGTNacgtn]+)", blob)
            if m:
                site = m.group(1).upper()
                site_source = "evidence"
            m = re.search(r"dist=(-?\d+)", blob)
            if m and not dist:
                dist = m.group(1)
            m = re.search(r"mm=(\d+)", blob)
            if m and not mm:
                mm = m.group(1)
    return _EdgeView(
        source=source,
        target=target,
        type=typ,
        sign=_text(e.get("sign")) or "unknown",
        condition=_text(e.get("condition")),
        status=_norm_status(_text(e.get("status"))),
        confidence=_text(e.get("confidence")) or "low",
        evidence=tuple(str(x) for x in (e.get("evidence") or ()) if str(x).strip()),
        source_ref=_text(e.get("source_ref")),
        citation=_text(e.get("citation")),
        mechanism=_text(e.get("mechanism")),
        site=site,
        site_distance=dist,
        site_mismatches=mm,
        site_source=site_source,
    )


def _gene_from_row(
    row: dict[str, str] | None,
    fallback: dict[str, str] | None = None,
    *,
    membership: str = "",
) -> _Gene | None:
    r = dict(fallback or {})
    if row:
        r.update({k: v for k, v in row.items() if _text(v)})
    gid = _text(r.get("gene_id"))
    if not gid:
        return None
    name = _text(r.get("gene_name")) or _text(r.get("locus_tag")) or gid
    product = _text(r.get("product"))
    ec = _text(r.get("ec"))
    p = product.lower()
    is_enzyme = bool(ec) or any(
        x in p for x in ("ase", "synthase", "synthetase", "dehydrogen", "reductase",
                         "oxidase", "hydrolase", "transferase", "isomerase",
                         "kinase", "phosphatase", "protease", "lyase", "ligase")
    )
    is_transporter = any(
        x in p for x in ("transporter", "permease", "porin", "abc ", "channel",
                         "pump", "symport", "antiport")
    )
    return _Gene(
        gene_id=gid,
        name=name,
        start=_as_int(r.get("start")),
        end=_as_int(r.get("end")),
        strand=1 if str(r.get("strand", "1")) in {"1", "+", "+1"} else -1,
        product=product,
        ec=ec,
        family=_text(r.get("fam")) or _text(r.get("family")),
        acc=_text(r.get("acc")),
        is_enzyme=is_enzyme,
        is_transporter=is_transporter,
        membership=membership or ("ec" if ec else "product"),
        node_id=f"gene:{gid}",
    )


def _genes_for_operon(
    genome: str, op_id: str, operon_row: dict, tables: dict
) -> list[_Gene]:
    out: list[_Gene] = []
    seen: set[str] = set()
    og_rows = (tables.get("operon_genes") or {}).get(op_id, [])
    for r in og_rows:
        gid = _text(r.get("gene_id"))
        g = _gene_from_row((tables.get("genes") or {}).get(gid), r)
        if g and g.gene_id not in seen:
            seen.add(g.gene_id)
            out.append(g)
    if out:
        return out
    gene_ids = [x.strip() for x in _text(operon_row.get("genes")).split(",") if x.strip()]
    gene_names = [x.strip() for x in _text(operon_row.get("gene_names")).split(",") if x.strip()]
    for i, gid in enumerate(gene_ids):
        fallback = {"gene_id": gid, "gene_name": gene_names[i] if i < len(gene_names) else ""}
        g = _gene_from_row((tables.get("genes") or {}).get(gid), fallback)
        if g and g.gene_id not in seen:
            seen.add(g.gene_id)
            out.append(g)
    return out


def _choose_sigma_edge(edges: Sequence[_EdgeView]) -> _EdgeView | None:
    if not edges:
        return None
    rank = {"documented": 0, "motif": 1, "candidate": 2, "unknown": 3}
    return sorted(edges, key=lambda e: (rank.get(e.status, 9), e.confidence != "high"))[0]


def _tf_role(sign: str, entraf: dict | None = None) -> str:
    role = _text((entraf or {}).get("role")).lower()
    if "repressor" in role and "activator" not in role:
        return "represor"
    if "activator" in role and "repressor" not in role:
        return "activador"
    if sign == "-":
        return "represor"
    if sign == "+":
        return "activador"
    return "regulador (signo no demostrado)"


def _entraf_for(data_root: Path, genome: str, tf: str) -> dict:
    @lru_cache(maxsize=4)
    def _load(root_str: str) -> dict[str, list[dict]]:
        rows = _read_tsv(Path(root_str) / "regulatory" / "entraf_entries.tsv")
        idx: dict[str, list[dict]] = {}
        for r in rows:
            name = _text(r.get("gene_name")).lower()
            if name:
                idx.setdefault(name, []).append(r)
        return idx

    try:
        idx = _load(str(Path(data_root).resolve()))
    except Exception:
        return {}
    candidates = idx.get(tf.lower(), [])
    if not candidates:
        return {}
    # Preferir la misma especie.
    for r in candidates:
        if _text(r.get("genome_match")) == genome:
            return r
    for r in candidates:
        org = _text(r.get("organism")).lower()
        if genome.replace("_", " ") in org or genome in org:
            return r
    return candidates[0]


def _tf_family_from_candidates(data_root: Path, genome: str, tf: str) -> dict:
    @lru_cache(maxsize=8)
    def _load(root_str: str, g: str) -> dict[str, dict]:
        rows = _read_tsv(Path(root_str) / "tf_candidates" / g / "tf_candidates.tsv")
        out: dict[str, dict] = {}
        for r in rows:
            name = _text(r.get("gene")).lower()
            if name:
                out.setdefault(name, r)
        return out

    try:
        return _load(str(Path(data_root).resolve()), genome).get(tf.lower(), {})
    except Exception:
        return {}


def _regulators_from_edges(
    data_root: Path,
    genome: str,
    tf_edges: Sequence[_EdgeView],
    tables: dict,
) -> list[_Regulator]:
    by_tf: dict[str, list[_EdgeView]] = {}
    for e in tf_edges:
        if e.source.startswith("tf:"):
            by_tf.setdefault(e.source.split("tf:", 1)[-1], []).append(e)
    out: list[_Regulator] = []
    for tf, edges in by_tf.items():
        rank = {"documented": 0, "curated_case": 0, "motif": 1, "candidate": 2,
                "external_candidate": 2, "unknown": 3}
        primary = sorted(edges, key=lambda e: rank.get(e.status, 9))[0]
        entraf = _entraf_for(data_root, genome, tf)
        cand = _tf_family_from_candidates(data_root, genome, tf)
        family = _text(entraf.get("family")) or _text(cand.get("tf_family"))
        if not family or family.lower() == "other":
            family = "sin familia anotada localmente"
        gene_row = (tables.get("genes_by_name") or {}).get(tf.lower())
        gene = _gene_from_row(gene_row) if gene_row else None
        site = next((e.site for e in edges if e.site), "")
        dist = next((e.site_distance for e in edges if e.site_distance), "")
        mm = next((e.site_mismatches for e in edges if e.site_mismatches), "")
        site_source = next((e.site_source for e in edges if e.site_source), "")
        out.append(
            _Regulator(
                tf=tf,
                gene=gene,
                sign=primary.sign,
                role=_tf_role(primary.sign, entraf),
                family=family,
                status=primary.status,
                confidence=primary.confidence,
                site=site,
                site_distance=dist,
                site_mismatches=mm,
                site_source=site_source,
                condition=primary.condition,
                node_id=f"tf:{tf}",
                edges=list(edges),
                entraf=entraf,
            )
        )
    return sorted(out, key=lambda r: (r.status != "documented", r.tf.lower()))


def _effectors_from_edges(
    edges: Sequence[_EdgeView], regulators: Sequence[_Regulator]
) -> list[_Effector]:
    tf_names = {r.tf for r in regulators}
    out: dict[str, _Effector] = {}
    for e in edges:
        if e.target.startswith("tf:") and e.target.split("tf:", 1)[-1] in tf_names:
            if e.type not in {"metabolite_modulates", "condition_enables", "protein_modulates"}:
                continue
            kind = e.source.split(":", 1)[0] if ":" in e.source else "metabolito"
            label = e.source.split(":", 1)[-1]
            out.setdefault(
                e.source,
                _Effector(
                    kind=kind,
                    label=label,
                    node_id=e.source,
                    status=e.status,
                    condition=e.condition,
                    edges=[],
                ),
            )
            out[e.source].edges.append(e)
    order = {"condition": 0, "protein": 1, "metabolite": 2}
    return sorted(out.values(), key=lambda x: (order.get(x.kind, 9), x.label.lower()))


def _pick_enzymes(genes: Sequence[_Gene], edges: Sequence[_EdgeView]) -> list[_Gene]:
    curated: dict[str, str] = {}
    for e in edges:
        if e.type == "enzyme_produces" and e.source.startswith("gene:"):
            curated[e.source.split("gene:", 1)[-1]] = "enzyme_produces"
    by_id = {g.gene_id: g for g in genes}
    out: list[_Gene] = []
    for gid, why in curated.items():
        g = by_id.get(gid)
        if g:
            g.membership = why
            out.append(g)
    for g in genes:
        if g.gene_id in {x.gene_id for x in out}:
            continue
        if g.ec:
            g.membership = "ec"
            out.append(g)
    # Sin EC ni arista curada no se afirma una enzima: el producto puede ser
    # un transportador, una polimerasa o una proteína estructural.
    return out[:6]


def _missing_for(
    loop: Any,
    sigma: str,
    regulators: Sequence[_Regulator],
    enzymes: Sequence[_Gene],
    effectors: Sequence[_Effector],
    condition: str,
) -> list[str]:
    missing: list[str] = []
    if loop is not None:
        missing.extend(str(x) for x in (getattr(loop, "missing", ()) or ()))
    if not sigma or sigma in {"sin sigma", "sin asignación"}:
        missing.append("sigma/promotor asignado")
    if not regulators:
        missing.append("TF con arista al operón")
    if not enzymes:
        missing.append("enzima del operón")
    if not effectors:
        missing.append("metabolito/efector que cierre el lazo")
    if not condition:
        missing.append("condición")
    seen: set[str] = set()
    out: list[str] = []
    for m in missing:
        m = _text(m)
        if m and m.lower() not in seen:
            seen.add(m.lower())
            out.append(m)
    return out


def _state_for(
    loop: Any,
    sigma: str,
    regulators: Sequence[_Regulator],
    enzymes: Sequence[_Gene],
    effectors: Sequence[_Effector],
    missing: Sequence[str],
) -> tuple[str, str]:
    if loop is not None:
        status = _text(getattr(loop, "status", ""))
        suspicion = _text(getattr(loop, "suspicion", ""))
        if status == "incomplete":
            return "incomplete", "El lazo no se cierra: falta una pieza de la ruta o la dirección."
        if suspicion == "strong_suspicion" and not missing:
            return "strong", "Todas las piezas del lazo tienen evidencia documentada o curada."
        if suspicion == "strong_suspicion":
            return "weak", "Hay buena evidencia regulatoria, pero faltan piezas del lazo."
        return "weak", "Hay evidencia parcial (motivo/candidato); no es una confirmación."
    if not regulators or not sigma:
        return "incomplete", "Sin TF o sin promotor asignado no se puede dibujar un lazo."
    if enzymes or effectors:
        return "weak", "Hay evidencia regulatoria, pero no hay un lazo curado que lo cierre."
    return "incomplete", "Hay regulación anotada, pero falta la ruta que cerraría el lazo."


def _pathway_display(
    pathway: str, enzymes: Sequence[_Gene], effectors: Sequence[_Effector], loop: Any
) -> str:
    if enzymes:
        names = ", ".join(g.name for g in enzymes[:3])
        if effectors:
            eff = ", ".join(x.label for x in effectors[:2])
            return f"{names} → {eff}"
        return names
    if effectors:
        return " → ".join(x.label for x in effectors[:2])
    if pathway and pathway not in {"otra/sin ruta", "sin ruta"}:
        return pathway
    return "sin ruta inferida"


def _loop_operon_ids(loop: Any) -> list[str]:
    ids: list[str] = []
    for node in getattr(loop, "nodes", ()) or ():
        n = _text(node)
        if "operon:" in n:
            rest = n.split("operon:", 1)[-1]
            rest = rest.split("→", 1)[0].strip()
            if rest:
                ids.append(rest)
        elif ":" in n and not n.startswith(("tf:", "gene:", "sigma:", "metabolite:",
                                            "condition:", "protein:")):
            if _text(getattr(loop, "loop_id", "")) == "fur_regulon":
                ids.append(n)
    return list(dict.fromkeys(ids))


def _edges_for_loop(res: dict, loop: Any, genome: str, tables: dict) -> list[_EdgeView]:
    nodes: set[str] = set()
    for node in getattr(loop, "nodes", ()) or ():
        for part in str(node).split("→"):
            part = part.strip()
            if part:
                nodes.add(part)
    op_ids = set(_loop_operon_ids(loop))
    out: list[_EdgeView] = []
    for raw in res.get("edges", ()) or ():
        ev = _edge_view(raw, tables, genome)
        relevant = ev.source in nodes or ev.target in nodes
        if not relevant and ev.target.startswith("operon:"):
            relevant = ev.target.split("operon:", 1)[-1] in op_ids
        if not relevant and ev.source.startswith("operon:"):
            relevant = ev.source.split("operon:", 1)[-1] in op_ids
        if relevant:
            out.append(ev)
    # Promotores del operón principal, aunque no estén en loop.nodes.
    for ev in _all_edge_views(res, tables, genome):
        if ev.type == "sigma_promoter" and ev.target.startswith("operon:"):
            if ev.target.split("operon:", 1)[-1] in op_ids:
                out.append(ev)
    return _dedupe_edges(out)


def _edges_for_operon(res: dict, op_id: str, genome: str, tables: dict) -> list[_EdgeView]:
    all_edges = _all_edge_views(res, tables, genome)
    out: list[_EdgeView] = []
    tf_nodes: set[str] = set()
    gene_nodes: set[str] = set()
    for ev in all_edges:
        if ev.target == f"operon:{op_id}":
            out.append(ev)
            if ev.source.startswith("tf:"):
                tf_nodes.add(ev.source)
        if ev.source == f"operon:{op_id}":
            out.append(ev)
            if ev.target.startswith("gene:"):
                gene_nodes.add(ev.target)
    # Efector -> TF.
    for ev in all_edges:
        if ev.target in tf_nodes:
            out.append(ev)
        if ev.source in gene_nodes:
            out.append(ev)
    return _dedupe_edges(out)


def _all_edge_views(res: dict, tables: dict, genome: str) -> list[_EdgeView]:
    # No se muta ``res`` (lo comparte control_view): se reconstruye la lista de
    # vistas, que es barata frente a volver a leer las tablas.
    return [_edge_view(raw, tables, genome) for raw in res.get("edges", ()) or ()]


def _dedupe_edges(edges: Iterable[_EdgeView]) -> list[_EdgeView]:
    out: dict[tuple, _EdgeView] = {}
    for e in edges:
        out[(e.source, e.target, e.type, e.sign, e.status)] = e
    return list(out.values())


def _state_reason_short(state: str) -> str:
    return {
        "strong": "evidencia documentada/curada en todas las piezas",
        "weak": "evidencia parcial: el lazo no está confirmado",
        "incomplete": "faltan piezas para cerrar el lazo",
    }.get(state, "")


def _build_loop_subject(
    data_root: Path,
    genome: str,
    ref: _Ref,
    loop: Any,
    df: pd.DataFrame,
    res: dict,
    tables: dict,
) -> _Subject:
    op_ids = _loop_operon_ids(loop)
    primary = op_ids[0] if op_ids else ""
    row = (tables.get("operons") or {}).get(primary)
    if row is None:
        # Fallback al dataframe ya cargado.
        hit = df[df["operon_id"] == primary]
        row = hit.iloc[0].to_dict() if not hit.empty else {}
    genes = _genes_for_operon(genome, primary, row, tables)
    edges = _edges_for_loop(res, loop, genome, tables)
    tf_edges = [e for e in edges if e.type == "tf_regulon"]
    sigma_edges = [e for e in edges if e.type == "sigma_promoter"]
    sigma_edge = _choose_sigma_edge(sigma_edges)
    df_row = df[df["operon_id"] == primary]
    dfd = df_row.iloc[0].to_dict() if not df_row.empty else {}
    sigma = _text(dfd.get("sigma")) or (sigma_edge.source.split("sigma:", 1)[-1] if sigma_edge else "")
    sigma_class = _text(dfd.get("sigma_class")) or "sin clase"
    sigma_status = _text(dfd.get("sigma_status")) or (sigma_edge.status if sigma_edge else "no disponible")
    sigma_conf = _text(dfd.get("sigma_confidence")) or (sigma_edge.confidence if sigma_edge else "low")
    regulators = _regulators_from_edges(data_root, genome, tf_edges, tables)
    effectors = _effectors_from_edges(edges, regulators)
    enzymes = _pick_enzymes(genes, edges)
    condition = _text(getattr(loop, "condition", "")) or next(
        (e.condition for e in tf_edges if e.condition), ""
    )
    missing = _missing_for(loop, sigma, regulators, enzymes, effectors, condition)
    if (_text(getattr(loop, "status", "")) == "incomplete"
            and enzymes
            and not any(e.type == "enzyme_produces" for e in edges)):
        missing.append("arista curada enzima→metabolito")
    state, reason = _state_for(loop, sigma, regulators, enzymes, effectors, missing)
    pathway = _text(dfd.get("pathway")) or "sin ruta"
    subject = _Subject(
        key=ref.key,
        kind="loop",
        genome=genome,
        operon_id=primary,
        operon_label=_text(row.get("label")) or _text(dfd.get("label")) or primary,
        contig=_text(row.get("contig")) or _text(dfd.get("contig")),
        start=_as_int(row.get("start"), _as_int(dfd.get("start"))),
        end=_as_int(row.get("end"), _as_int(dfd.get("end"))),
        strand=_as_int(row.get("strand"), _as_int(dfd.get("strand"), 1)),
        n_genes=_as_int(row.get("n_genes"), _as_int(dfd.get("n_genes"))),
        sigma=sigma or "sin sigma",
        sigma_class=sigma_class,
        sigma_status=sigma_status,
        sigma_confidence=sigma_conf,
        pathway=pathway,
        pathway_display=_pathway_display(pathway, enzymes, effectors, loop),
        loop_id=_text(getattr(loop, "loop_id", "")),
        loop_status=_text(getattr(loop, "status", "")),
        loop_suspicion=_text(getattr(loop, "suspicion", "")),
        state=state,
        state_label=STATE_LABEL[state],
        state_reason=reason,
        condition=condition,
        missing=missing,
        genes=genes,
        regulators=regulators,
        sigma_edges=sigma_edges,
        all_edges=edges,
        enzymes=enzymes,
        effectors=effectors,
        sigma_promoter=(tables.get("sigma_promoters") or {}).get(primary, {}),
        operon_row=row,
        validation=[
            v for v in (res.get("validation") or [])
            if _text(v.get("operon_id")) == primary
        ],
        source_refs=sorted({e.source_ref for e in edges if e.source_ref}),
        citations=sorted({e.citation for e in edges if e.citation}),
        label=f"{ref.loop_id} · {_text(row.get('label')) or primary} · {STATE_LABEL[state]}",
        search_text=ref.search_text,
    )
    subject.pathway_edges = [
        e for e in edges
        if e.type in {"operon_encodes", "enzyme_produces", "metabolite_modulates",
                      "protein_modulates", "condition_enables"}
    ]
    return subject


def _build_regulon_subject(
    data_root: Path,
    genome: str,
    ref: _Ref,
    loop: Any,
    df: pd.DataFrame,
    res: dict,
    tables: dict,
) -> _Subject:
    op_ids = _loop_operon_ids(loop)
    targets: list[_RegulonTarget] = []
    tf = "Fur"
    for node in getattr(loop, "nodes", ()) or ():
        pass
    for e in res.get("edges", ()) or ():
        ev = _edge_view(e, tables, genome)
        if ev.type == "tf_regulon" and ev.target.startswith("operon:"):
            op = ev.target.split("operon:", 1)[-1]
            if op in op_ids:
                row = (tables.get("operons") or {}).get(op) or {}
                df_hit = df[df["operon_id"] == op]
                dfd = df_hit.iloc[0].to_dict() if not df_hit.empty else {}
                targets.append(
                    _RegulonTarget(
                        operon_id=op,
                        label=_text(row.get("label")) or _text(dfd.get("label")) or op,
                        sigma=_text(dfd.get("sigma")),
                        tf_sign=ev.sign,
                        edge_status=ev.status,
                    )
                )
    targets = list({t.operon_id: t for t in targets}.values())
    effectors = [
        _Effector(
            kind=e.source.split(":", 1)[0],
            label=e.source.split(":", 1)[-1],
            node_id=e.source,
            status=e.status,
            condition=e.condition,
            edges=[e],
        )
        for e in (_all_edge_views(res, tables, genome))
        if e.target == f"tf:{tf}" and e.type in {"metabolite_modulates", "condition_enables"}
    ]
    condition = _text(getattr(loop, "condition", ""))
    missing = [str(x) for x in (getattr(loop, "missing", ()) or ()) if _text(x)]
    if not effectors:
        missing.append("metabolito/efector del regulón")
    if not condition:
        missing.append("condición")
    missing = list(dict.fromkeys(missing))
    state, reason = _state_for(loop, "", [], [], effectors, missing)
    return _Subject(
        key=ref.key,
        kind="regulon",
        genome=genome,
        operon_id="",
        operon_label=f"regulón {tf} ({len(targets)} operones)",
        contig="",
        start=0,
        end=0,
        strand=1,
        n_genes=0,
        sigma="",
        sigma_class="",
        sigma_status="no disponible",
        sigma_confidence="",
        pathway="regulón",
        pathway_display="Fe2+ → Fur (regulón)",
        loop_id=_text(getattr(loop, "loop_id", "")),
        loop_status=_text(getattr(loop, "status", "")),
        loop_suspicion=_text(getattr(loop, "suspicion", "")),
        state=state,
        state_label=STATE_LABEL[state],
        state_reason=reason,
        condition=condition,
        missing=missing,
        regulators=[
            _Regulator(
                tf=tf,
                gene=_gene_from_row((tables.get("genes_by_name") or {}).get(tf.lower())),
                sign="unknown",
                role="regulador (dirección individual no demostrada)",
                family="FUR",
                status="documented",
                confidence="medium",
                site="",
                site_distance="",
                site_mismatches="",
                site_source="",
                condition=condition,
                node_id=f"tf:{tf}",
            )
        ],
        effectors=effectors,
        regulon_targets=targets,
        validation=[],
        source_refs=["regulondb/gt/gt_tus.tsv", "control_loops/case"],
        citations=[e.citation for e in _all_edge_views(res, tables, genome)
                   if e.citation and (e.target in {f"operon:{x}" for x in op_ids}
                                      or e.target == f"tf:{tf}")],
        label=f"{ref.loop_id} · regulón Fur ({len(targets)} operones) · {STATE_LABEL[state]}",
        search_text=ref.search_text,
    )


def _build_operon_subject(
    data_root: Path,
    genome: str,
    ref: _Ref,
    df: pd.DataFrame,
    res: dict,
    tables: dict,
) -> _Subject:
    op = ref.operon_id
    row = (tables.get("operons") or {}).get(op) or {}
    df_hit = df[df["operon_id"] == op]
    dfd = df_hit.iloc[0].to_dict() if not df_hit.empty else {}
    genes = _genes_for_operon(genome, op, row, tables)
    edges = _edges_for_operon(res, op, genome, tables)
    tf_edges = [e for e in edges if e.type == "tf_regulon"]
    sigma_edges = [e for e in edges if e.type == "sigma_promoter"]
    sigma_edge = _choose_sigma_edge(sigma_edges)
    sigma = _text(dfd.get("sigma")) or (sigma_edge.source.split("sigma:", 1)[-1] if sigma_edge else "")
    regulators = _regulators_from_edges(data_root, genome, tf_edges, tables)
    effectors = _effectors_from_edges(edges, regulators)
    enzymes = _pick_enzymes(genes, edges)
    condition = next((e.condition for e in tf_edges if e.condition), "")
    missing = _missing_for(None, sigma, regulators, enzymes, effectors, condition)
    state, reason = _state_for(None, sigma, regulators, enzymes, effectors, missing)
    subject = _Subject(
        key=ref.key,
        kind="operon",
        genome=genome,
        operon_id=op,
        operon_label=_text(row.get("label")) or _text(dfd.get("label")) or op,
        contig=_text(row.get("contig")) or _text(dfd.get("contig")),
        start=_as_int(row.get("start"), _as_int(dfd.get("start"))),
        end=_as_int(row.get("end"), _as_int(dfd.get("end"))),
        strand=_as_int(row.get("strand"), _as_int(dfd.get("strand"), 1)),
        n_genes=_as_int(row.get("n_genes"), _as_int(dfd.get("n_genes"))),
        sigma=sigma or "sin sigma",
        sigma_class=_text(dfd.get("sigma_class")) or "sin clase",
        sigma_status=_text(dfd.get("sigma_status")) or (sigma_edge.status if sigma_edge else "no disponible"),
        sigma_confidence=_text(dfd.get("sigma_confidence")) or (sigma_edge.confidence if sigma_edge else "low"),
        pathway=_text(dfd.get("pathway")) or "sin ruta",
        pathway_display=_pathway_display(_text(dfd.get("pathway")), enzymes, effectors, None),
        loop_id="",
        loop_status="",
        loop_suspicion="",
        state=state,
        state_label=STATE_LABEL[state],
        state_reason=reason,
        condition=condition,
        missing=missing,
        genes=genes,
        regulators=regulators,
        sigma_edges=sigma_edges,
        all_edges=edges,
        enzymes=enzymes,
        effectors=effectors,
        sigma_promoter=(tables.get("sigma_promoters") or {}).get(op, {}),
        operon_row=row,
        validation=[
            v for v in (res.get("validation") or [])
            if _text(v.get("operon_id")) == op
        ],
        source_refs=sorted({e.source_ref for e in edges if e.source_ref}),
        citations=sorted({e.citation for e in edges if e.citation}),
        label=f"{_text(row.get('label')) or op} · {sigma or 'sin sigma'} · {STATE_LABEL[state]}",
        search_text=ref.search_text,
    )
    subject.pathway_edges = [
        e for e in edges
        if e.type in {"operon_encodes", "enzyme_produces", "metabolite_modulates",
                      "protein_modulates", "condition_enables"}
    ]
    return subject


def build_subject(
    data_root: Path,
    genome: str,
    ref: _Ref,
    df: pd.DataFrame,
    res: dict,
    *,
    tables: dict | None = None,
) -> _Subject:
    """Construye el modelo de un lazo, operón o regulón."""
    tables = tables or _load_tables(str(Path(data_root).resolve()), genome)
    loop = next((l for l in (res.get("loops") or [])
                 if _text(getattr(l, "loop_id", "")) == ref.loop_id), None) if ref.loop_id else None
    if ref.kind == "regulon" and loop is not None:
        return _build_regulon_subject(data_root, genome, ref, loop, df, res, tables)
    if ref.kind == "loop" and loop is not None:
        return _build_loop_subject(data_root, genome, ref, loop, df, res, tables)
    return _build_operon_subject(data_root, genome, ref, df, res, tables)


# ---------------------------------------------------------------------------
# Listado, búsqueda y filtros
# ---------------------------------------------------------------------------
def _operon_lookup(df: pd.DataFrame, genome: str, tables: dict) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for op_id, row in (tables.get("operons") or {}).items():
        out[op_id] = row
    for row in df.to_dict("records"):
        op = _text(row.get("operon_id"))
        if op and op not in out:
            out[op] = row
    return out


def _compute_operon_state(
    op_id: str,
    tf_edges: Sequence[_EdgeView],
    sigma: str,
    genes: Sequence[_Gene] | None = None,
    enzymes: Sequence[_Gene] | None = None,
) -> tuple[str, str]:
    if not sigma or sigma == "sin sigma":
        return "incomplete", "sin promotor asignado"
    if not tf_edges:
        return "incomplete", "sin TF con evidencia"
    statuses = {e.status for e in tf_edges}
    if statuses and statuses <= {"documented", "curated_case"}:
        return "weak", "TF documentado; lazo no curado"
    return "weak", "TF candidato/motivo; no confirmado"


def _make_refs(
    data_root: Path,
    genome: str,
    df: pd.DataFrame,
    res: dict,
    *,
    query: str = "",
    sigmas: Sequence[str] | None = None,
    pathways: Sequence[str] | None = None,
    states: Sequence[str] | None = None,
) -> tuple[list[_Ref], int]:
    tables = _load_tables(str(Path(data_root).resolve()), genome)
    op_lookup = _operon_lookup(df, genome, tables)
    tf_by_op: dict[str, list[_EdgeView]] = {}
    for raw in res.get("edges", ()) or ():
        ev = _edge_view(raw, tables, genome)
        if ev.type == "tf_regulon" and ev.target.startswith("operon:"):
            tf_by_op.setdefault(ev.target.split("operon:", 1)[-1], []).append(ev)
    tf_by_op = {k: _dedupe_edges(v) for k, v in tf_by_op.items()}

    refs: list[_Ref] = []
    loop_primary: set[str] = set()
    for loop in res.get("loops", ()) or ():
        lid = _text(getattr(loop, "loop_id", ""))
        op_ids = _loop_operon_ids(loop)
        if lid == "fur_regulon":
            targets = []
            for op in op_ids:
                row = op_lookup.get(op, {})
                targets.append(_text(row.get("label")) or op)
            state, _ = _state_for(loop, "", [], [], [], [])
            text = " ".join([genome, "fur", "regulon", "hierro", "Fe2+", " ".join(targets[:30])]).lower()
            refs.append(
                _Ref(
                    key=f"regulon:{lid}",
                    kind="regulon",
                    label=f"Regulón Fur · {len(op_ids)} operones · {STATE_LABEL[state]}",
                    genome=genome,
                    operon_id="",
                    operon_label="regulón Fur",
                    sigma="",
                    pathway="regulón",
                    state=state,
                    loop_id=lid,
                    search_text=text,
                    n_genes=0,
                    has_loop=True,
                    score=(0, 0, 0),
                )
            )
            continue
        if not op_ids:
            continue
        op = op_ids[0]
        loop_primary.add(op)
        df_hit = df[df["operon_id"] == op]
        dfd = df_hit.iloc[0].to_dict() if not df_hit.empty else {}
        row = op_lookup.get(op) or dfd
        label = _text(row.get("label")) or _text(dfd.get("label")) or op
        tfs = sorted({e.source.split("tf:", 1)[-1] for e in tf_by_op.get(op, [])})
        sigma = _text(dfd.get("sigma"))
        pathway = _text(dfd.get("pathway")) or "sin ruta"
        condition = _text(getattr(loop, "condition", ""))
        # Estado rápido: el modelo completo se calcula al seleccionar.
        if _text(getattr(loop, "status", "")) == "incomplete":
            state = "incomplete"
        elif _text(getattr(loop, "suspicion", "")) == "strong_suspicion":
            state = "strong"
        else:
            state = "weak"
        text = " ".join([
            genome, lid, label, op, sigma, pathway, condition,
            _text(row.get("gene_names")), " ".join(tfs), "lazo",
        ]).lower()
        refs.append(
            _Ref(
                key=f"loop:{lid}",
                kind="loop",
                label=f"{lid} · {label} · σ{sigma.replace('sigma', '') if sigma else '?'} · {STATE_LABEL[state]}",
                genome=genome,
                operon_id=op,
                operon_label=label,
                sigma=sigma,
                pathway=pathway,
                state=state,
                loop_id=lid,
                search_text=text,
                n_genes=_as_int(row.get("n_genes"), _as_int(dfd.get("n_genes"))),
                has_loop=True,
                score=(0,),
            )
        )

    for row in df.to_dict("records"):
        op = _text(row.get("operon_id"))
        if not op:
            continue
        label = _text(row.get("label")) or op
        sigma = _text(row.get("sigma"))
        pathway = _text(row.get("pathway")) or "sin ruta"
        tfs = sorted({e.source.split("tf:", 1)[-1] for e in tf_by_op.get(op, [])})
        state, why = _compute_operon_state(op, tf_by_op.get(op, []), sigma)
        row2 = op_lookup.get(op, row)
        gene_names = _text(row2.get("gene_names"))
        text = " ".join([
            genome, label, op, sigma, _text(row.get("sigma_class")),
            pathway, gene_names, " ".join(tfs), why,
            "en lazo" if op in loop_primary else "",
        ]).lower()
        has_loop = op in loop_primary
        refs.append(
            _Ref(
                key=f"operon:{op}",
                kind="operon",
                label=f"{label} · {sigma or 'sin sigma'} · {pathway}"
                      + (" · en lazo" if has_loop else ""),
                genome=genome,
                operon_id=op,
                operon_label=label,
                sigma=sigma,
                pathway=pathway,
                state=state,
                loop_id="",
                search_text=text,
                n_genes=_as_int(row.get("n_genes")),
                has_loop=has_loop,
                score=(1 if has_loop else 2, -len(tf_by_op.get(op, [])),
                       -_as_int(row.get("n_genes"))),
            )
        )

    # Orden: lazos primero (fuertes antes que incompletos), luego operones
    # con más evidencia. El primer elemento es el que se muestra al entrar.
    state_rank = {"strong": 0, "weak": 1, "incomplete": 2}
    refs.sort(key=lambda r: (
        0 if r.kind in {"loop", "regulon"} else 1,
        state_rank.get(r.state, 3),
        r.score,
        r.label.lower(),
    ))
    total = len(refs)
    q = _text(query).lower()
    tokens = [t for t in re.split(r"\s+", q) if t]
    sig_set = {x for x in (sigmas or []) if x}
    path_set = {x for x in (pathways or []) if x}
    state_set = {x for x in (states or []) if x}
    out: list[_Ref] = []
    for ref in refs:
        if tokens and not all(t in ref.search_text for t in tokens):
            continue
        if sig_set and ref.sigma not in sig_set:
            continue
        if path_set and ref.pathway not in path_set:
            continue
        if state_set and ref.state not in state_set:
            continue
        out.append(ref)
    return out, total


# ---------------------------------------------------------------------------
# SVG
# ---------------------------------------------------------------------------
def _esc(value: Any) -> str:
    return html.escape(str(value), quote=True)


def _svg_text(
    x: float,
    y: float,
    text: Any,
    *,
    size: int = 12,
    weight: str = "normal",
    fill: str = "#0f172a",
    anchor: str = "start",
    cls: str = "",
    family: str = "Inter, system-ui, -apple-system, 'Segoe UI', sans-serif",
) -> str:
    klass = f' class="{cls}"' if cls else ""
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="{family}" '
        f'font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}"{klass}>{_esc(text)}</text>'
    )


def _wrap_lines(text: str, max_chars: int, max_lines: int = 3) -> list[str]:
    words = _text(text).split()
    if not words:
        return []
    lines: list[str] = []
    cur = ""
    for w in words:
        candidate = (cur + " " + w).strip()
        if len(candidate) <= max_chars:
            cur = candidate
        else:
            if cur:
                lines.append(cur)
            cur = w
            if len(lines) >= max_lines:
                break
    if cur and len(lines) < max_lines:
        lines.append(cur)
    if len(lines) == max_lines and len(" ".join(words)) > sum(len(x) for x in lines):
        lines[-1] = lines[-1][: max(1, max_chars - 1)].rstrip() + "…"
    return lines


def _path(points: Sequence[tuple[float, float]], close: bool = False) -> str:
    if not points:
        return ""
    d = f"M {points[0][0]:.1f} {points[0][1]:.1f}"
    for x, y in points[1:]:
        d += f" L {x:.1f} {y:.1f}"
    if close:
        d += " Z"
    return d


def _curve(
    x1: float, y1: float, x2: float, y2: float, *, bend: float = 0.0
) -> str:
    mx = (x1 + x2) / 2.0
    my = (y1 + y2) / 2.0 + bend
    return f"M {x1:.1f} {y1:.1f} Q {mx:.1f} {my:.1f} {x2:.1f} {y2:.1f}"


def _node_style(status: str) -> tuple[str, str, str]:
    return _status_color(status)


def _dna_y(x: float, x0: float = 330, x1: float = 1120) -> float:
    span = max(1.0, x1 - x0)
    return 160 + 9 * math.sin((x - x0) / span * math.pi * 2.2)


def _render_svg(subject: _Subject, *, mode: str = "aprender") -> str:
    """Genera un SVG autocontenido (sin fuentes ni recursos externos)."""
    if subject.kind == "regulon":
        return _render_regulon_svg(subject, mode=mode)

    researcher = mode == "investigar"
    parts: list[str] = []
    parts.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {SVG_W} {SVG_H}" '
        f'width="100%" role="img" aria-label="Infografía del control del operón '
        f'{_esc(subject.operon_label)}">'
        f'<title>Infografía del control del operón {_esc(subject.operon_label)}</title>'
    )
    parts.append(
        """<defs>
        <marker id="ciArrowDoc" viewBox="0 0 10 10" refX="9" refY="5"
          markerWidth="7" markerHeight="7" orient="auto-start-reverse">
          <path d="M 0 0 L 10 5 L 0 10 z" fill="#1b7f4b"/>
        </marker>
        <marker id="ciArrowMotif" viewBox="0 0 10 10" refX="9" refY="5"
          markerWidth="7" markerHeight="7" orient="auto-start-reverse">
          <path d="M 0 0 L 10 5 L 0 10 z" fill="#b45309"/>
        </marker>
        <marker id="ciArrowGray" viewBox="0 0 10 10" refX="9" refY="5"
          markerWidth="7" markerHeight="7" orient="auto-start-reverse">
          <path d="M 0 0 L 10 5 L 0 10 z" fill="#64748b"/>
        </marker>
        <marker id="ciTBar" viewBox="0 0 12 12" refX="1" refY="6"
          markerWidth="8" markerHeight="12" orient="auto-start-reverse">
          <path d="M 2 1 L 2 11" stroke="#b91c1c" stroke-width="2.4" stroke-linecap="round"/>
        </marker>
        <marker id="ciTBarMotif" viewBox="0 0 12 12" refX="1" refY="6"
          markerWidth="8" markerHeight="12" orient="auto-start-reverse">
          <path d="M 2 1 L 2 11" stroke="#b45309" stroke-width="2.4" stroke-linecap="round"/>
        </marker>
        <marker id="ciDot" viewBox="0 0 8 8" refX="4" refY="4"
          markerWidth="7" markerHeight="7">
          <circle cx="4" cy="4" r="2.4" fill="#64748b"/>
        </marker>
        <filter id="ciShadow" x="-20%" y="-20%" width="140%" height="140%">
          <feDropShadow dx="0" dy="1.5" stdDeviation="2" flood-opacity="0.12"/>
        </filter>
        <style>
          .hit { cursor: pointer; }
          .hit:hover .box, .hit:focus .box { stroke: #0f172a; stroke-width: 2.2; }
          .hit:hover .lbl, .hit:focus .lbl { text-decoration: underline; }
          .node { filter: url(#ciShadow); }
          .muted { fill: #64748b; }
          .mono { font-family: 'SFMono-Regular', Consolas, 'Liberation Mono', monospace; }
        </style>
        </defs>"""
    )
    parts.append(f'<rect x="0" y="0" width="{SVG_W}" height="{SVG_H}" fill="#ffffff"/>')

    # Cabecera
    parts.append(_svg_text(40, 38, "Lazo de control bacteriano", size=22, weight="700"))
    parts.append(
        _svg_text(
            40, 60,
            f"{subject.genome} · {subject.operon_label} · {_coord(subject.start, subject.end, subject.strand)}",
            size=11, fill="#475569",
        )
    )
    if researcher:
        parts.append(_svg_text(40, 78, f"Operón: {subject.operon_id}", size=10, fill="#64748b", cls="mono"))
    # Estado
    fill, stroke, ink = _state_color(subject.state)
    parts.append(
        f'<g><rect x="880" y="24" width="280" height="64" rx="12" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="1.6"/>'
        f'{_svg_text(896, 48, "Estado: " + subject.state_label.upper(), size=13, weight="700", fill=ink)}'
        f'{_svg_text(896, 66, _short(subject.state_reason if researcher else {"strong": "todas las piezas tienen evidencia", "weak": "evidencia parcial; no confirmado", "incomplete": "faltan piezas"}.get(subject.state, subject.state_reason), 44), size=8.5, fill=ink)}'
        f'</g>'
    )
    if subject.kind == "operon":
        parts.append(
            _svg_text(40, 92, "Sin lazo curado: se muestra un operón con evidencia disponible.",
                      size=10, fill="#9a3412")
        )
    elif subject.loop_id:
        if researcher:
            loop_line = (f"Lazo {subject.loop_id} · "
                         f"{subject.loop_status or 'sin estado'} · "
                         f"{subject.loop_suspicion or 'sin sospecha'}")
        else:
            loop_line = f"Lazo {subject.loop_id} · {subject.state_label}"
        parts.append(_svg_text(40, 100, loop_line, size=10.5, fill="#475569"))

    # ADN
    parts.append(_render_dna(subject, researcher=researcher))

    # Sigma y promotor
    parts.append(_render_sigma_and_sites(subject, researcher=researcher))

    # Reguladores
    parts.append(_render_regulators(subject, researcher=researcher))

    # Ruta
    parts.append(_render_pathway(subject, researcher=researcher))

    # Condición y faltantes
    parts.append(_render_condition_and_missing(subject, researcher=researcher))

    # Leyenda
    parts.append(_render_legend(researcher=researcher))

    parts.append("</svg>")
    return "".join(parts)


def _render_dna(subject: _Subject, *, researcher: bool) -> str:
    out: list[str] = []
    x0, x1 = 330.0, 1120.0
    # Dos hebras sinusoidales y peldaños.
    top_pts = [(x, _dna_y(x) - 7) for x in range(330, 1121, 12)]
    bot_pts = [(x, _dna_y(x) + 7) for x in range(330, 1121, 12)]
    out.append(
        f'<path d="{_path(top_pts)}" fill="none" stroke="#93c5fd" stroke-width="3" stroke-linecap="round"/>'
    )
    out.append(
        f'<path d="{_path(bot_pts)}" fill="none" stroke="#60a5fa" stroke-width="3" stroke-linecap="round"/>'
    )
    for x in range(340, 1120, 24):
        y = _dna_y(x)
        out.append(
            f'<line x1="{x}" y1="{y-6:.1f}" x2="{x}" y2="{y+6:.1f}" stroke="#bfdbfe" stroke-width="1"/>'
        )
    # Etiquetas 5'/3'
    out.append(_svg_text(318, 202, "5′", size=13, weight="700", fill="#1d4ed8", anchor="middle"))
    out.append(_svg_text(1132, 202, "3′", size=13, weight="700", fill="#1d4ed8", anchor="middle"))
    out.append(
        _svg_text(725, 218, "ADN · hebra " + ("+" if subject.strand >= 0 else "−"),
                  size=10, fill="#475569", anchor="middle")
    )

    # Promotor
    px, pw = 348.0, 112.0
    out.append(
        f'<rect x="{px}" y="{_dna_y(px+pw/2)-29:.1f}" width="{pw}" height="58" rx="10" '
        f'fill="#fef3c7" stroke="#f59e0b" stroke-width="1.5"/>'
    )
    out.append(_svg_text(px + pw / 2, _dna_y(px + pw / 2) - 14, "promotor", size=10, weight="700",
                         fill="#92400e", anchor="middle"))
    # Cajas -35/-10 solo si el promotor coincide con el sigma elegido.
    sp = subject.sigma_promoter or {}
    row_sigma = _text(sp.get("sigma"))
    boxes_ok = bool(sp) and (not subject.sigma or row_sigma == subject.sigma)
    if boxes_ok:
        seq35 = _short(_text(sp.get("upstream_box")), 10)
        seq10 = _short(_text(sp.get("downstream_box")), 10)
        out.append(_svg_text(px + 6, _dna_y(px + pw / 2) + 12, "-35", size=8.5, fill="#92400e"))
        out.append(_svg_text(px + 54, _dna_y(px + pw / 2) + 12, "-10", size=8.5, fill="#92400e"))
        out.append(_svg_text(px + 6, _dna_y(px + pw / 2) + 24, seq35 or "—", size=8.5,
                             fill="#78350f", cls="mono"))
        out.append(_svg_text(px + 54, _dna_y(px + pw / 2) + 24, seq10 or "—", size=8.5,
                             fill="#78350f", cls="mono"))
    # Si no hay cajas para el sigma elegido se omite el detalle en la figura:
    # el panel de la ficha lo explica para no mezclar una PWM de otro sigma.

    # Genes
    genes = subject.genes[:8]
    show_gene_details = researcher and len(genes) <= 5
    gx0, gx1 = 480.0, 1110.0
    n = max(1, len(genes))
    gap = 8.0
    width = max(34.0, (gx1 - gx0 - gap * (n - 1)) / n)
    for i, g in enumerate(genes):
        x = gx0 + i * (width + gap)
        y = _dna_y(x + width / 2)
        h = 22.0
        fill, stroke, ink = _node_style(
            "curated_case" if g.membership == "enzyme_produces" else
            ("motif" if g.ec else "candidate")
        )
        if g.is_enzyme:
            fill, stroke, ink = COLORS["enzyme"]
        elif g.is_transporter:
            fill, stroke, ink = COLORS["transporter"]
        else:
            fill, stroke, ink = ("#f1f5f9", "#64748b", "#334155")
        if subject.strand >= 0:
            pts = [(x, y - h/2), (x + width - 12, y - h/2), (x + width, y),
                   (x + width - 12, y + h/2), (x, y + h/2)]
        else:
            pts = [(x, y), (x + 12, y - h/2), (x + width, y - h/2),
                   (x + width, y + h/2), (x + 12, y + h/2)]
        title = f"Gen {g.name} · {g.product or 'producto no anotado'}"
        if g.ec:
            title += f" · EC {g.ec}"
        out.append(
            f'<g class="hit" data-kind="node" data-id="{_esc(g.node_id)}" tabindex="0" role="button">'
            f'<title>{_esc(title)}</title>'
            f'<polygon class="box" points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in pts)}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="1.3"/>'
        )
        label = g.name
        if len(label) > 10:
            label = label[:9] + "…"
        out.append(_svg_text(x + width/2, y + 3.5, label, size=9.5, weight="700",
                             fill=ink, anchor="middle"))
        if show_gene_details:
            out.append(
                _svg_text(x + width/2, y + 31,
                          f"EC {g.ec}" if g.ec else (g.product[:18] if g.product else ""),
                          size=7.5, fill="#475569", anchor="middle")
            )
        out.append("</g>")
    if len(subject.genes) > len(genes):
        out.append(_svg_text(gx1 - 4, _dna_y(gx1) + 48, f"+{len(subject.genes)-len(genes)} genes",
                             size=9, fill="#475569", anchor="end"))
    if not subject.genes:
        out.append(_svg_text(725, _dna_y(725) + 34, "sin genes anotados", size=10,
                             fill="#b91c1c", anchor="middle"))
    if researcher:
        out.append(
            _svg_text(480, 234, f"contig {subject.contig} · {subject.n_genes} genes · "
                                 f"coordenadas {subject.start}–{subject.end}",
                      size=8.5, fill="#64748b")
        )
    return "".join(out)


def _render_sigma_and_sites(subject: _Subject, *, researcher: bool) -> str:
    out: list[str] = []
    px = 404.0
    y = 96.0
    if subject.sigma and subject.sigma not in {"sin sigma", "sin asignación"}:
        fill, stroke, ink = _status_color(subject.sigma_status)
        label = subject.sigma.replace("sigma", "σ")
        title = f"Sigma {subject.sigma} · {subject.sigma_class} · {_status_label(subject.sigma_status)}"
        out.append(
            f'<g class="hit" data-kind="node" data-id="{_esc("sigma:" + subject.sigma)}" '
            f'tabindex="0" role="button"><title>{_esc(title)}</title>'
            f'<rect class="box" x="{px-44}" y="{y-24}" width="88" height="40" rx="20" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>'
            f'{_svg_text(px, y-2, label, size=14, weight="700", fill=ink, anchor="middle")}'
            f'{_svg_text(px, y+12, _short(subject.sigma_class, 18), size=8, fill=ink, anchor="middle")}'
            f'</g>'
        )
        out.append(
            f'<path d="M {px} {y+18} Q {px} {y+38} {px} {y+46}" fill="none" '
            f'stroke="{stroke}" stroke-width="1.4" marker-end="url(#ciArrowGray)"/>'
        )
        if researcher:
            out.append(
                _svg_text(px + 54, y + 4, f"{_status_label(subject.sigma_status)} · {subject.sigma_confidence}",
                          size=8, fill="#475569")
            )
    else:
        out.append(
            f'<g><rect x="{px-58}" y="{y-24}" width="116" height="40" rx="20" fill="#fff1f2" '
            f'stroke="#e11d48" stroke-width="1.4" stroke-dasharray="4 3"/>'
            f'{_svg_text(px, y-2, "σ ?", size=14, weight="700", fill="#9f1239", anchor="middle")}'
            f'{_svg_text(px, y+12, "sin promotor asignado", size=7.5, fill="#9f1239", anchor="middle")}'
            f'</g>'
        )

    # Sitios TF: solo se dibujan los que existen; si no hay ninguno, una nota
    # compacta evita llenar la figura de cajas "no registrado".
    regs = subject.regulators[:3]
    with_site = [r for r in regs if r.site]
    for i, reg in enumerate(with_site):
        x = 470 + i * 130
        yy = 268
        fill, stroke, ink = _status_color(reg.status)
        label = f"{reg.tf}: {_short(reg.site, 16)}"
        title = f"Sitio de unión de {reg.tf}: {reg.site}"
        out.append(
            f'<g class="hit" data-kind="node" data-id="{_esc(reg.node_id)}" tabindex="0" role="button">'
            f'<title>{_esc(title)}</title>'
            f'<rect class="box" x="{x-56}" y="{yy}" width="112" height="24" rx="7" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="1"/>'
            f'{_svg_text(x, yy+16, _short(label, 22), size=8, fill=ink, anchor="middle")}'
            f'</g>'
            f'<line x1="{x}" y1="{yy}" x2="{x}" y2="{_dna_y(x)+28:.1f}" stroke="{stroke}" '
            f'stroke-width="0.9" stroke-dasharray="2 2"/>'
        )
    if regs and not with_site:
        out.append(_svg_text(725, 272, "sitios TF no registrados en los datos locales",
                             size=9, fill="#64748b", anchor="middle"))
    if not regs:
        out.append(_svg_text(725, 272, "sin TF con sitio de unión local", size=9,
                             fill="#b91c1c", anchor="middle"))
    return "".join(out)


def _regulator_box(reg: _Regulator, x: float, y: float) -> str:
    fill, stroke, ink = _status_color(reg.status)
    w, h = 215.0, 96.0
    site_txt = f"sitio {_short(reg.site, 18)}" if reg.site else "sitio no registrado"
    site_ink = "#334155" if reg.site else "#64748b"
    out: list[str] = [
        f'<g class="hit" data-kind="node" data-id="{_esc(reg.node_id)}" tabindex="0" role="button">'
        f'<title>{_esc(reg.tf + " · " + reg.role + " · " + _status_label(reg.status))}</title>'
        f'<rect class="box node" x="{x}" y="{y}" width="{w}" height="{h}" rx="13" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="1.8"/>'
        f'{_svg_text(x+14, y+24, reg.tf, size=17, weight="700", fill=ink)}'
        f'{_svg_text(x+14, y+42, _short(reg.role, 30), size=9.5, weight="600", fill=ink)}'
        f'{_svg_text(x+14, y+58, _short(reg.family, 30), size=8.5, fill="#475569")}'
        f'{_svg_text(x+14, y+73, _status_label(reg.status), size=8, fill="#475569")}'
        f'{_svg_text(x+14, y+88, site_txt, size=7.5, fill=site_ink, cls="mono" if reg.site else "")}'
        f'</g>'
    ]
    return "".join(out)


def _regulator_arrow(reg: _Regulator, x: float, y: float, px: float, py: float) -> str:
    """Flecha TF → promotor con signo y estado."""
    if reg.sign == "-":
        color = "#b91c1c" if reg.status in {"documented", "curated_case"} else "#b45309"
        marker = "ciTBar" if reg.status in {"documented", "curated_case"} else "ciTBarMotif"
        dash = ""
        verb = "reprime"
    elif reg.sign == "+":
        color = "#1b7f4b" if reg.status in {"documented", "curated_case"} else "#b45309"
        marker = "ciArrowDoc" if reg.status in {"documented", "curated_case"} else "ciArrowMotif"
        dash = ""
        verb = "activa"
    else:
        color = "#64748b"
        marker = "ciDot"
        dash = ' stroke-dasharray="5 4"'
        verb = "signo ?"
    d = _curve(x, y, px, py, bend=-40)
    sign_txt = "−" if reg.sign == "-" else "+" if reg.sign == "+" else "?"
    out = [
        f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2" '
        f'marker-end="url(#{marker})"{dash}/>',
        _svg_text(x + 2, y - 5, sign_txt, size=14, weight="700", fill=color),
    ]
    return "".join(out)


def _render_regulators(subject: _Subject, *, researcher: bool) -> str:
    out: list[str] = []
    regs = subject.regulators[:2]
    if not regs:
        out.append(
            f'<g><rect x="60" y="300" width="215" height="96" rx="13" fill="#fff1f2" '
            f'stroke="#e11d48" stroke-width="1.5" stroke-dasharray="5 4"/>'
            f'{_svg_text(74, 326, "TF no identificado", size=15, weight="700", fill="#9f1239")}'
            f'{_svg_text(74, 346, "sin arista TF→operón local", size=9, fill="#9f1239")}'
            f'{_svg_text(74, 366, "no se afirma regulación", size=8, fill="#9f1239")}'
            f'{_svg_text(74, 382, "sitio no registrado", size=7.5, fill="#9f1239")}'
            f'</g>'
        )
        out.append(
            f'<path d="{_curve(275, 348, 348, 160, bend=-30)}" fill="none" stroke="#94a3b8" '
            f'stroke-width="1.5" stroke-dasharray="5 4" marker-end="url(#ciDot)"/>'
        )
        return "".join(out)
    y0 = 300 if len(regs) == 1 else 280
    for i, reg in enumerate(regs):
        y = y0 + i * 108
        out.append(_regulator_box(reg, 60, y))
        out.append(_regulator_arrow(reg, 275, y + 48, 348, 160 + i * 8))
    if len(subject.regulators) > len(regs):
        out.append(_svg_text(60, y0 + len(regs) * 108 - 6,
                             f"+{len(subject.regulators)-len(regs)} reguladores",
                             size=9, fill="#475569"))
    if researcher:
        out.append(_svg_text(60, 255, "reguladores (clic para ficha)", size=9, fill="#475569"))
    return "".join(out)


def _pathway_box(
    x: float, y: float, w: float, h: float, title: str, lines: Sequence[str],
    *, status: str, node_id: str = "", subtitle: str = "",
) -> str:
    fill, stroke, ink = _status_color(status)
    out: list[str] = []
    if node_id:
        out.append(
            f'<g class="hit" data-kind="node" data-id="{_esc(node_id)}" tabindex="0" role="button">'
            f'<title>{_esc(title)}</title>'
        )
    out.append(
        f'<rect class="box" x="{x}" y="{y}" width="{w}" height="{h}" rx="12" '
        f'fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>'
        f'{_svg_text(x+14, y+22, title, size=13, weight="700", fill=ink)}'
    )
    if subtitle:
        out.append(_svg_text(x+14, y+38, _short(subtitle, 48), size=8.5, fill="#475569"))
    yy = y + (52 if subtitle else 40)
    for line in lines[:4]:
        out.append(_svg_text(x+14, yy, _short(line, 52), size=9, fill="#334155"))
        yy += 13
    if node_id:
        out.append("</g>")
    return "".join(out)


def _render_pathway(subject: _Subject, *, researcher: bool) -> str:
    out: list[str] = []
    # Operón → enzima
    mid_x = 600.0
    out.append(
        f'<path d="{_curve(mid_x, 205, mid_x, 410, bend=18)}" fill="none" stroke="#1d4ed8" '
        f'stroke-width="1.8" marker-end="url(#ciArrowGray)"/>'
    )
    out.append(_svg_text(mid_x + 8, 330, "se transcribe y traduce", size=9, fill="#1d4ed8"))
    # Enzimas
    if subject.enzymes:
        lines = [
            (f"{g.name} · EC {g.ec}" if (researcher and g.ec) else g.name)
            for g in subject.enzymes[:4]
        ]
        status = "curated_case" if any(g.membership == "enzyme_produces" for g in subject.enzymes) else "motif"
        out.append(
            _pathway_box(430, 410, 300, 112, "Enzima(s) del operón", lines,
                         status=status,
                         subtitle=("arista curada del caso" if status == "curated_case" else "producto anotado / EC")
                         if researcher else "enzima anotada")
        )
    else:
        out.append(
            _pathway_box(430, 410, 300, 112, "Enzima no anotada", ["sin EC ni producto enzimático"],
                         status="missing", subtitle="falta una pieza de la ruta")
        )
    # Enzima → metabolito/efector
    out.append(
        f'<path d="{_curve(430, 466, 330, 570, bend=30)}" fill="none" stroke="#be185d" '
        f'stroke-width="1.6" stroke-dasharray="5 4" marker-end="url(#ciArrowGray)"/>'
    )
    out.append(_svg_text(356, 505, "produce / activa" if subject.enzymes else "paso no demostrado",
                         size=8.5, fill="#9d174d"))
    # Efectores
    if subject.effectors:
        lines = [f"{x.label} ({x.kind})" for x in subject.effectors[:4]]
        status = "documented" if any(x.status in {"documented", "curated_case"} for x in subject.effectors) else "motif"
        out.append(
            _pathway_box(70, 525, 260, 105, "Metabolito / efector", lines,
                         status=status, subtitle="cierra el lazo si la condición se cumple")
        )
    else:
        out.append(
            _pathway_box(70, 525, 260, 105, "Efector no registrado", ["sin metabolito o condición local"],
                         status="missing", subtitle="no se puede cerrar el lazo")
        )
    # Efector → TF: entra por el borde inferior del último regulador dibujado.
    if subject.regulators:
        regs = subject.regulators[:2]
        y0 = 300 if len(regs) == 1 else 280
        ty = y0 + (len(regs) - 1) * 108 + 96
        out.append(
            f'<path d="M 200 525 L 200 {ty}" fill="none" stroke="#be185d" stroke-width="1.8" '
            f'marker-end="url(#ciArrowGray)"/>'
        )
        out.append(_svg_text(208, 508, "modula al regulador" if not researcher else "modula a los TF",
                             size=8.5, fill="#9d174d"))
    # Flecha de cierre conceptual
    out.append(
        f'<path d="M 330 575 Q 300 690 275 600" fill="none" stroke="#94a3b8" '
        f'stroke-width="1" stroke-dasharray="2 4"/>'
    )
    if researcher:
        out.append(_svg_text(430, 548, "ruta inferida por EC/producto" if not subject.pathway_edges else "ruta desde aristas",
                             size=8, fill="#64748b"))
    return "".join(out)


def _render_condition_and_missing(subject: _Subject, *, researcher: bool) -> str:
    out: list[str] = []
    # Condición
    cond = subject.condition or "condición no registrada"
    fill = "#eef2ff" if subject.condition else "#fff1f2"
    stroke = "#4f46e5" if subject.condition else "#e11d48"
    out.append(
        f'<rect x="430" y="600" width="690" height="52" rx="12" fill="{fill}" '
        f'stroke="{stroke}" stroke-width="1.3"/>'
        f'{_svg_text(446, 621, "Condición anotada" if subject.condition else "Condición no registrada", size=9, weight="700", fill="{stroke}")}'
        f'{_svg_text(446, 639, _short(cond, 104), size=11, fill="#1e1b4b" if subject.condition else "#9f1239")}'
    )
    if not subject.condition:
        out.append(_svg_text(1120, 639, "no se afirma un lazo funcional", size=8.5,
                             fill="#9f1239", anchor="end"))
    # Faltantes
    if subject.missing:
        lines = subject.missing[:4]
        out.append(
            f'<g><rect x="430" y="662" width="690" height="{16+len(lines)*12}" rx="10" '
            f'fill="#fff7ed" stroke="#f59e0b" stroke-width="1"/>'
            f'{_svg_text(444, 680, "Qué falta para cerrar el lazo", size=9, weight="700", fill="#92400e")}'
        )
        yy = 694
        for m in lines:
            out.append(_svg_text(458, yy, "• " + _short(m, 94), size=8.5, fill="#7c2d12"))
            yy += 12
        out.append("</g>")
    else:
        out.append(
            _svg_text(430, 682,
                      "No faltan piezas en el modelo; aun así es una hipótesis, no una confirmación."
                      if researcher else "No faltan piezas, pero es una hipótesis: no es una confirmación.",
                      size=8.5, fill="#166534")
        )
    if researcher:
        out.append(_svg_text(40, 640, "Procedencia:", size=9, weight="700", fill="#475569"))
        src = ", ".join(subject.source_refs[:3]) or "sin fuente registrada"
        out.append(_svg_text(40, 654, _short(src, 46), size=8, fill="#64748b"))
        if len(subject.source_refs) > 3:
            out.append(_svg_text(40, 667, f"+{len(subject.source_refs)-3} fuentes", size=8, fill="#64748b"))
    return "".join(out)


def _render_legend(*, researcher: bool) -> str:
    out: list[str] = []
    y = 772
    out.append(_svg_text(40, y, "Leyenda", size=10, weight="700", fill="#0f172a"))
    items = [
        ("documented", "documentado"),
        ("motif", "motivo/PWM"),
        ("candidate", "candidato"),
        ("missing", "falta"),
    ]
    x = 110
    for key, label in items:
        fill, stroke, ink = _status_color(key)
        out.append(
            f'<rect x="{x}" y="{y-10}" width="12" height="12" rx="3" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="1.2"/>'
            f'{_svg_text(x+18, y, label, size=8.5, fill="#334155")}'
        )
        x += 105
    out.append(_svg_text(560, y, "→ activa", size=8.5, fill="#1b7f4b"))
    out.append(_svg_text(630, y, "⊣ reprime", size=8.5, fill="#b91c1c"))
    out.append(_svg_text(715, y, "⇢ signo no demostrado", size=8.5, fill="#64748b"))
    if researcher:
        out.append(_svg_text(900, y, "clic en un nodo = ficha y evidencia", size=8.5, fill="#64748b"))
    else:
        out.append(_svg_text(900, y, "clic en un gen/proteína = explicación", size=8.5, fill="#64748b"))
    return "".join(out)


def _render_regulon_svg(subject: _Subject, *, mode: str = "aprender") -> str:
    researcher = mode == "investigar"
    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {SVG_W} {SVG_H}" '
        f'width="100%" role="img" aria-label="Regulón Fur">'
        '<title>Regulón Fur</title>',
        '<defs><marker id="ciArrowDoc" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" '
        'markerHeight="7" orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="#1b7f4b"/></marker>'
        '<marker id="ciTBar" viewBox="0 0 12 12" refX="1" refY="6" markerWidth="8" markerHeight="12" '
        'orient="auto-start-reverse"><path d="M 2 1 L 2 11" stroke="#b91c1c" stroke-width="2.4" '
        'stroke-linecap="round"/></marker>'
        '<marker id="ciDot" viewBox="0 0 8 8" refX="4" refY="4" markerWidth="7" markerHeight="7">'
        '<circle cx="4" cy="4" r="2.4" fill="#64748b"/></marker></defs>',
        f'<rect x="0" y="0" width="{SVG_W}" height="{SVG_H}" fill="#ffffff"/>',
        _svg_text(40, 38, "Regulón Fur: muchos operones, una condición", size=21, weight="700"),
        _svg_text(40, 60, "El módulo no afirma dirección individual para cada operón; el signo queda unknown.",
                  size=10.5, fill="#475569"),
    ]
    fill, stroke, ink = _state_color(subject.state)
    parts.append(
        f'<rect x="880" y="24" width="280" height="64" rx="12" fill="{fill}" stroke="{stroke}" stroke-width="1.6"/>'
        f'{_svg_text(896, 48, "Estado: " + subject.state_label.upper(), size=13, weight="700", fill=ink)}'
        f'{_svg_text(896, 66, _short(subject.state_reason if researcher else {"strong": "todas las piezas tienen evidencia", "weak": "evidencia parcial; no confirmado", "incomplete": "faltan piezas"}.get(subject.state, subject.state_reason), 52), size=8.5, fill=ink)}'
    )
    # Fur
    if subject.regulators:
        reg = subject.regulators[0]
        parts.append(_regulator_box(reg, 60, 300))
        parts.append(
            f'<path d="{_curve(275, 341, 390, 150, bend=-25)}" fill="none" stroke="#64748b" '
            f'stroke-width="1.8" stroke-dasharray="5 4" marker-end="url(#ciDot)"/>'
        )
        parts.append(_svg_text(285, 245, "asociación documentada · dirección individual ?",
                               size=8.5, fill="#64748b"))
    # ADN con varios operones
    parts.append(f'<path d="M 390 150 L 1120 150" stroke="#93c5fd" stroke-width="3"/>')
    parts.append(f'<path d="M 390 158 L 1120 158" stroke="#60a5fa" stroke-width="3"/>')
    targets = subject.regulon_targets[:6]
    for i, t in enumerate(targets):
        x = 420 + i * 115
        fill2, stroke2, ink2 = _status_color(t.edge_status)
        parts.append(
            f'<g class="hit" data-kind="node" data-id="{_esc("operon:" + t.operon_id)}" tabindex="0" role="button">'
            f'<title>{_esc(t.label + " · " + _status_label(t.edge_status))}</title>'
            f'<polygon class="box" points="{x},142 {x+86},142 {x+98},154 {x+86},166 {x},166" '
            f'fill="{fill2}" stroke="{stroke2}" stroke-width="1.4"/>'
            f'{_svg_text(x+45, 157, _short(t.label, 12), size=8.5, weight="700", fill=ink2, anchor="middle")}'
            f'</g>'
            f'<path d="M 275 330 Q {x+40} 250 {x+40} 170" fill="none" stroke="#64748b" '
            f'stroke-width="1.1" stroke-dasharray="4 4" marker-end="url(#ciDot)"/>'
        )
    if len(subject.regulon_targets) > len(targets):
        parts.append(_svg_text(1120, 190, f"+{len(subject.regulon_targets)-len(targets)} operones",
                               size=9, fill="#475569", anchor="end"))
    # Efector
    parts.append(
        _pathway_box(70, 525, 260, 100, "Efector", ["Fe2+ (ión)"], status="documented",
                     subtitle="condición: hierro bajo")
    )
    parts.append('<path d="M 200 525 L 200 382" fill="none" stroke="#be185d" stroke-width="1.8" marker-end="url(#ciArrowDoc)"/>')
    parts.append(_svg_text(208, 470, "modula a Fur", size=8.5, fill="#9d174d"))
    parts.append(
        f'<rect x="430" y="600" width="690" height="52" rx="12" fill="#eef2ff" stroke="#4f46e5" stroke-width="1.3"/>'
        f'{_svg_text(446, 621, "Condición anotada", size=9, weight="700", fill="#4f46e5")}'
        f'{_svg_text(446, 639, _short(subject.condition or "hierro bajo", 104), size=11, fill="#1e1b4b")}'
    )
    if subject.missing:
        parts.append(
            f'<rect x="430" y="662" width="690" height="{18+min(4,len(subject.missing))*13}" rx="10" '
            f'fill="#fff7ed" stroke="#f59e0b" stroke-width="1"/>'
            f'{_svg_text(444, 680, "Qué falta para cerrar el lazo", size=9, weight="700", fill="#92400e")}'
        )
        yy = 694
        for m in subject.missing[:4]:
            parts.append(_svg_text(458, yy, "• " + _short(m, 94), size=8.5, fill="#7c2d12"))
            yy += 13
    parts.append(_render_legend(researcher=researcher))
    parts.append("</svg>")
    return "".join(parts)


# ---------------------------------------------------------------------------
# Estructura local: visor 3D mínimo sin CDN
# ---------------------------------------------------------------------------
def _read_structure_text(path: Path) -> str:
    if _sv_read_pdb is not None:
        try:
            return _sv_read_pdb(path)
        except Exception:
            pass
    try:
        if path.suffix.lower() == ".gz":
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                return fh.read()
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def _pdb_ca_chains(text: str, max_atoms: int = 2400) -> list[list[list[float]]]:
    chains: dict[str, list[list[float]]] = {}
    for line in text.splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom = line[12:16].strip()
        if atom != "CA":
            continue
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        chain = line[21].strip() or "_"
        chains.setdefault(chain, []).append([x, y, z])
    out = list(chains.values())
    if sum(len(c) for c in out) > max_atoms:
        step = max(1, sum(len(c) for c in out) // max_atoms)
        out = [c[::step] for c in out]
    return out


def _structure_candidates(
    data_root: Path, genome: str, accessions: Sequence[str], gene_id: str = ""
) -> list[Path]:
    root = Path(data_root)
    accs = []
    for a in accessions:
        a = _text(a).upper()
        if not a:
            continue
        accs.append(a)
        if "." in a:
            accs.append(a.split(".", 1)[0])
    accs = list(dict.fromkeys(accs))
    paths: list[Path] = []
    base_dirs = [
        root / "structures" / "afdb" / genome,
        root / "structures" / "afdb",
        root / "sigma" / "structures" / "sigma_afdb",
        root / "sigma" / "structures" / "pdb",
        root / "sigma" / "mapping" / "pdb",
        root / "metabolism" / "targets" / "afdb25k",
        root / "metabolism" / "targets" / "esmfold_kaggle",
        root / "metabolism" / "targets" / "structures",
    ]
    for d in base_dirs:
        if not d.is_dir():
            continue
        for a in accs:
            for suffix in (".pdb", ".pdb.gz", ".cif", ".cif.gz"):
                p = d / f"{a}{suffix}"
                if p.is_file():
                    paths.append(p)
    if gene_id:
        for d in (root / "structures" / "afdb" / genome,
                  root / "sigma" / "structures" / "pdb"):
            if d.is_dir():
                for suffix in (".pdb", ".pdb.gz"):
                    p = d / f"{gene_id}{suffix}"
                    if p.is_file():
                        paths.append(p)
    # Sin duplicados, conservando orden.
    return list(dict.fromkeys(paths))


def _structure_label(path: Path, data_root: Path) -> str:
    try:
        return str(path.relative_to(data_root))
    except ValueError:
        return str(path)


def _render_structure_panel(
    data_root: Path,
    genome: str,
    title: str,
    gene: _Gene | None,
    entraf: dict | None = None,
) -> None:
    accessions = []
    if gene:
        accessions.extend([gene.acc, gene.gene_id])
    if entraf:
        accessions.append(_text(entraf.get("uniprot_id")))
    accessions = [a for a in accessions if a]
    paths = _structure_candidates(
        data_root, genome, accessions, gene_id=(gene.gene_id if gene else "")
    )
    if not paths:
        st.caption(
            _t("Sin estructura 3D local para {name}. No se inventa ni se descarga ninguna.")
            .format(name=title)
        )
        pdb_id = _text((entraf or {}).get("pdb"))
        if pdb_id and pdb_id != "-":
            st.caption(
                _t("PDB citado en ENTRAF: {pdb}. No hay archivo local; no se visualiza.")
                .format(pdb=pdb_id)
            )
        return

    path = paths[0]
    text = _read_structure_text(path)
    st.markdown(
        f"**{_t('Estructura local')}:** `{_structure_label(path, data_root)}` "
        f"· {len(text)//1024} KB"
    )
    st.caption(
        _t("Coordenadas locales. Una estructura predicha (AFDB/ESMFold/PDB) no "
           "confirma función, sustrato, interfaz ni cierre de brecha.")
    )
    if path.suffix.lower() in {".pdb", ".gz"} or text.lstrip().startswith(("ATOM", "HEADER")):
        chains = _pdb_ca_chains(text)
        if chains:
            _render_ca_viewer(chains, title=title, key=path.name)
        else:
            st.info(_t("El archivo no contiene una traza Cα legible."))
    else:
        st.info(_t("Formato mmCIF: se muestra el archivo, no un visor 3D embebido."))
    if text:
        st.download_button(
            "⬇️ " + _t("Descargar coordenadas"),
            text.encode("utf-8"),
            file_name=path.name.replace(".gz", ""),
            mime="chemical/x-pdb",
            key=f"ci_pdb_dl_{genome}_{path.name}_{title}",
        )
    if _sv_available is not None:
        try:
            ok, why = _sv_available()
            if ok:
                st.caption(
                    _t("structure_viewer está disponible; esta figura usa el visor Cα "
                       "local para no depender de JavaScript externo.")
                )
            else:
                st.caption(
                    _t("structure_viewer no está disponible aquí ({why}); "
                       "se usa el visor Cα local.").format(why=why)
                )
        except Exception:
            pass


def _ca_viewer_html(chains: list[list[list[float]]]) -> str:
    """HTML autocontenido de la traza Cα (sin CDN, sin librerías)."""
    payload = json.dumps(chains, separators=(",", ":"))
    html_doc = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8">
<style>
  html,body{{margin:0;background:#0b1220;color:#e2e8f0;font-family:system-ui,sans-serif}}
  #wrap{{position:relative;width:100%;height:340px;overflow:hidden;border-radius:12px}}
  canvas{{display:block;width:100%;height:100%;cursor:grab;touch-action:none}}
  canvas:active{{cursor:grabbing}}
  #hud{{position:absolute;left:12px;top:10px;font-size:11px;color:#94a3b8;background:rgba(15,23,42,.72);
       padding:6px 9px;border-radius:8px;pointer-events:none}}
  #btns{{position:absolute;right:10px;top:8px;display:flex;gap:6px}}
  button{{background:#1e293b;color:#e2e8f0;border:1px solid #334155;border-radius:7px;
          padding:5px 9px;font-size:11px;cursor:pointer}}
  button:hover{{background:#334155}}
</style></head>
<body><div id="wrap"><canvas id="cv"></canvas>
<div id="hud">Traza Cα · arrastra para rotar · rueda para zoom</div>
<div id="btns"><button id="reset">⟲</button><button id="auto">auto</button></div>
</div>
<script>
const chains={payload};
const cv=document.getElementById('cv'), ctx=cv.getContext('2d');
let rx=-0.35, ry=0.6, zoom=1, auto=false, drag=false, lx=0, ly=0;
let all=[]; chains.forEach(c=>c.forEach(p=>all.push(p)));
let cx=0,cy=0,cz=0; all.forEach(p=>{{cx+=p[0];cy+=p[1];cz+=p[2];}});
if(all.length){{cx/=all.length;cy/=all.length;cz/=all.length;}}
let rad=1; all.forEach(p=>{{rad=Math.max(rad,Math.hypot(p[0]-cx,p[1]-cy,p[2]-cz));}});
function resize(){{
  const dpr=window.devicePixelRatio||1, r=cv.getBoundingClientRect();
  cv.width=Math.max(320,r.width*dpr); cv.height=Math.max(240,r.height*dpr);
  ctx.setTransform(dpr,0,0,dpr,0,0); draw();
}}
function rot(p){{
  let x=p[0]-cx,y=p[1]-cy,z=p[2]-cz;
  let c=Math.cos(ry),s=Math.sin(ry); let x1=x*c+z*s, z1=-x*s+z*c;
  c=Math.cos(rx);s=Math.sin(rx); let y1=y*c-z1*s, z2=y*s+z1*c;
  return [x1,y1,z2];
}}
function draw(){{
  const w=cv.clientWidth,h=cv.clientHeight; ctx.clearRect(0,0,w,h);
  const bg=ctx.createRadialGradient(w/2,h/2,10,w/2,h/2,Math.max(w,h)/1.2);
  bg.addColorStop(0,'#111c33'); bg.addColorStop(1,'#070d18'); ctx.fillStyle=bg; ctx.fillRect(0,0,w,h);
  const scale=Math.min(w,h)*0.42/rad*zoom;
  ctx.lineCap='round'; ctx.lineJoin='round';
  chains.forEach((c,ci)=>{{
    let prev=null;
    c.forEach((p,i)=>{{
      const q=rot(p); const px=w/2+q[0]*scale, py=h/2+q[1]*scale;
      if(prev){{
        const depth=Math.max(0,Math.min(1,(q[2]/rad+1)/2));
        ctx.strokeStyle=`hsl(${{205+ci*47}},70%,${{38+depth*24}}%)`;
        ctx.lineWidth=0.7+depth*1.5; ctx.beginPath(); ctx.moveTo(prev[0],prev[1]); ctx.lineTo(px,py); ctx.stroke();
      }}
      prev=[px,py];
      if(i%18===0){{ ctx.fillStyle=`hsl(${{205+ci*47}},80%,65%)`; ctx.beginPath(); ctx.arc(px,py,1.3,0,6.283); ctx.fill(); }}
    }});
  }});
  ctx.fillStyle='#64748b'; ctx.font='10px system-ui'; ctx.fillText(chains.length+' cadena(s) · '+all.length+' Cα',12,h-10);
}}
function tick(){{ if(auto){{ ry+=0.008; draw(); requestAnimationFrame(tick); }} }}
cv.addEventListener('pointerdown',e=>{{drag=true;lx=e.clientX;ly=e.clientY;cv.setPointerCapture(e.pointerId);}});
cv.addEventListener('pointermove',e=>{{ if(!drag)return; ry+=(e.clientX-lx)*0.01; rx+=(e.clientY-ly)*0.01; lx=e.clientX;ly=e.clientY; draw(); }});
cv.addEventListener('pointerup',()=>{{drag=false;}});
cv.addEventListener('wheel',e=>{{e.preventDefault();zoom*=e.deltaY<0?1.1:0.9;zoom=Math.max(0.4,Math.min(4,zoom));draw();}},{{passive:false}});
document.getElementById('reset').onclick=()=>{{rx=-0.35;ry=0.6;zoom=1;draw();}};
document.getElementById('auto').onclick=()=>{{auto=!auto;if(auto)tick();}};
window.addEventListener('resize',resize); resize();
</script></body></html>"""
    return html_doc


def _render_ca_viewer(chains: list[list[list[float]]], *, title: str, key: str) -> None:
    st.components.v1.html(_ca_viewer_html(chains), height=360, scrolling=False)


# ---------------------------------------------------------------------------
# Tablas y exportación
# ---------------------------------------------------------------------------
def _edge_rows(subject: _Subject) -> list[dict]:
    rows = []
    for e in subject.all_edges:
        rows.append({
            "section": "edge",
            "source": e.source,
            "target": e.target,
            "type": e.type,
            "sign": e.sign,
            "status": e.status,
            "confidence": e.confidence,
            "condition": e.condition,
            "evidence": ";".join(e.evidence),
            "source_ref": e.source_ref,
            "citation": e.citation,
            "mechanism": e.mechanism,
            "site": e.site,
            "site_distance": e.site_distance,
            "site_mismatches": e.site_mismatches,
            "site_source": e.site_source,
        })
    return rows


def _subject_frame(subject: _Subject) -> pd.DataFrame:
    rows: list[dict] = [{
        "section": "meta",
        "genome": subject.genome,
        "operon_id": subject.operon_id,
        "operon_label": subject.operon_label,
        "loop_id": subject.loop_id,
        "state": subject.state,
        "loop_status": subject.loop_status,
        "suspicion": subject.loop_suspicion,
        "condition": subject.condition,
        "sigma": subject.sigma,
        "sigma_class": subject.sigma_class,
        "sigma_status": subject.sigma_status,
        "pathway": subject.pathway,
        "pathway_display": subject.pathway_display,
        "contig": subject.contig,
        "start": subject.start,
        "end": subject.end,
        "strand": subject.strand,
        "n_genes": subject.n_genes,
        "missing": "; ".join(subject.missing),
        "citations": "; ".join(subject.citations),
    }]
    for g in subject.genes:
        rows.append({
            "section": "gene",
            "source": g.node_id,
            "source_ref": "operon_genes.tsv / genes.tsv",
            "target": subject.operon_id,
            "type": "operon_encodes",
            "label": g.name,
            "product": g.product,
            "ec": g.ec,
            "family": g.family,
            "acc": g.acc,
            "start": g.start,
            "end": g.end,
            "strand": g.strand,
            "status": "documented" if g.membership == "enzyme_produces" else "candidate",
            "condition": subject.condition,
        })
    for r in subject.regulators:
        rows.append({
            "section": "regulator",
            "source": r.node_id,
            "type": "tf",
            "label": r.tf,
            "product": r.gene.product if r.gene else "",
            "family": r.family,
            "role": r.role,
            "sign": r.sign,
            "status": r.status,
            "confidence": r.confidence,
            "site": r.site,
            "site_distance": r.site_distance,
            "site_mismatches": r.site_mismatches,
            "condition": r.condition,
            "citations": r.entraf.get("citation", "") if r.entraf else "",
        })
    for e in subject.effectors:
        rows.append({
            "section": "effector",
            "source": e.node_id,
            "type": e.kind,
            "label": e.label,
            "status": e.status,
            "condition": e.condition,
        })
    rows.extend(_edge_rows(subject))
    for m in subject.missing:
        rows.append({"section": "missing", "label": m, "status": "missing"})
    df = pd.DataFrame(rows)
    return df.fillna("")


def _tsv_bytes(df: pd.DataFrame) -> bytes:
    return df.to_csv(sep="\t", index=False).encode("utf-8")


def _download_row(subject: _Subject, svg: str) -> None:
    frame = _subject_frame(subject)
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{subject.genome}_{subject.operon_label or subject.key}")
    c1, c2 = st.columns(2)
    with c1:
        st.download_button(
            "⬇️ " + _t("Exportar evidencia (TSV)"),
            _tsv_bytes(frame),
            file_name=f"{safe}_control.tsv",
            mime="text/tab-separated-values",
            key=f"ci_tsv_{subject.genome}_{subject.key}",
        )
    with c2:
        st.download_button(
            "⬇️ " + _t("Exportar figura (SVG)"),
            svg.encode("utf-8"),
            file_name=f"{safe}_control.svg",
            mime="image/svg+xml",
            key=f"ci_svg_{subject.genome}_{subject.key}",
        )


# ---------------------------------------------------------------------------
# Detalle
# ---------------------------------------------------------------------------
def _node_label(subject: _Subject, node_id: str) -> str:
    if node_id.startswith("tf:"):
        tf = node_id.split("tf:", 1)[-1]
        reg = next((r for r in subject.regulators if r.tf == tf), None)
        return f"TF {tf}" + (f" · {reg.role}" if reg else "")
    if node_id.startswith("sigma:"):
        sig = node_id.split("sigma:", 1)[-1]
        return f"Factor sigma {sig.replace('sigma', 'σ')}"
    if node_id.startswith("gene:"):
        gid = node_id.split("gene:", 1)[-1]
        g = next((g for g in subject.genes if g.gene_id == gid), None)
        if g:
            return f"Gen {g.name}" + (f" · EC {g.ec}" if g.ec else "")
        return "Gen"
    if node_id.startswith("metabolite:"):
        return "Metabolito " + node_id.split("metabolite:", 1)[-1]
    if node_id.startswith("condition:"):
        return "Condición " + node_id.split("condition:", 1)[-1]
    if node_id.startswith("protein:"):
        return "Proteína " + node_id.split("protein:", 1)[-1]
    if node_id.startswith("operon:"):
        op = node_id.split("operon:", 1)[-1]
        t = next((t for t in subject.regulon_targets if t.operon_id == op), None)
        return f"Operón {t.label if t else subject.operon_label}"
    return node_id


def _node_options(subject: _Subject) -> list[str]:
    opts: list[str] = []
    for r in subject.regulators:
        opts.append(r.node_id)
    if subject.sigma and subject.sigma not in {"sin sigma", "sin asignación"}:
        opts.append(f"sigma:{subject.sigma}")
    for g in subject.enzymes:
        opts.append(g.node_id)
    for g in subject.genes:
        if g.node_id not in opts:
            opts.append(g.node_id)
    for e in subject.effectors:
        opts.append(e.node_id)
    if subject.operon_id:
        opts.append(f"operon:{subject.operon_id}")
    for t in subject.regulon_targets:
        opts.append(f"operon:{t.operon_id}")
    return list(dict.fromkeys(opts))


def _evidence_table(rows: Sequence[_EdgeView] | Sequence[dict], *, label: str = "") -> None:
    if not rows:
        st.caption(_t("Sin aristas de evidencia para este nodo."))
        return
    data = []
    for e in rows:
        if isinstance(e, _EdgeView):
            data.append({
                "source": e.source, "target": e.target, "type": e.type,
                "sign": e.sign, "status": e.status, "confidence": e.confidence,
                "condition": e.condition, "site": e.site,
                "evidence": ";".join(e.evidence), "source_ref": e.source_ref,
                "citation": e.citation,
            })
        else:
            data.append(dict(e))
    st.dataframe(pd.DataFrame(data).fillna(""), width="stretch", hide_index=True)


def _render_node_detail(
    data_root: Path,
    subject: _Subject,
    node_id: str,
    *,
    mode: str,
) -> None:
    researcher = mode == "investigar"
    st.markdown(f"### {_node_label(subject, node_id)}")
    if node_id.startswith("tf:"):
        _detail_tf(data_root, subject, node_id.split("tf:", 1)[-1], researcher=researcher)
    elif node_id.startswith("sigma:"):
        _detail_sigma(data_root, subject, node_id.split("sigma:", 1)[-1], researcher=researcher)
    elif node_id.startswith("gene:"):
        _detail_gene(data_root, subject, node_id.split("gene:", 1)[-1], researcher=researcher)
    elif node_id.startswith(("metabolite:", "condition:", "protein:")):
        _detail_effector(subject, node_id, researcher=researcher)
    elif node_id.startswith("operon:"):
        _detail_operon(data_root, subject, node_id.split("operon:", 1)[-1], researcher=researcher)
    else:
        st.caption(_t("Nodo sin ficha específica."))


def _detail_tf(data_root: Path, subject: _Subject, tf: str, *, researcher: bool) -> None:
    reg = next((r for r in subject.regulators if r.tf == tf), None)
    if reg is None:
        st.info(_t("Ese TF no está en el sujeto actual."))
        return
    c1, c2, c3 = st.columns(3)
    c1.metric(_t("Signo"), {"-": "− represión", "+": "+ activación"}.get(reg.sign, "? sin demostrar"))
    c2.metric(_t("Estado"), _status_label(reg.status))
    c3.metric(_t("Confianza"), reg.confidence or "—")
    st.markdown(
        f"**{_t('Familia')}:** {reg.family}  \n"
        f"**{_t('Rol')}:** {reg.role}  \n"
        f"**{_t('Condición')}:** {reg.condition or subject.condition or _t('no registrada')}"
    )
    if reg.gene:
        st.markdown(
            f"**{_t('Gen')}:** {reg.gene.name} (`{reg.gene.gene_id}`)  \n"
            f"**{_t('Coordenadas')}:** {_coord(reg.gene.start, reg.gene.end, reg.gene.strand)}"
            f" · {reg.gene.product or _t('producto no anotado')}"
        )
    if reg.site:
        st.markdown(
            f"**{_t('Sitio de unión')}:** `{reg.site}`"
            + (f" · {_t('distancia')} {reg.site_distance}" if reg.site_distance else "")
            + (f" · {_t('mismatches')} {reg.site_mismatches}" if reg.site_mismatches else "")
            + (f" · {reg.site_source}" if reg.site_source else "")
        )
    else:
        st.caption(_t("Sitio de unión no registrado en los datos locales; no se inventa."))
    if researcher:
        st.markdown(f"**{_t('Evidencia')}**")
        _evidence_table(reg.edges)
        if reg.entraf:
            st.caption(
                _t("ENTRAF: {family} · rol {role} · PDB citado {pdb} · PMID {pmid}").format(
                    family=reg.entraf.get("family", "—"), role=reg.entraf.get("role", "—"),
                    pdb=reg.entraf.get("pdb", "—"), pmid=reg.entraf.get("pubmed", "—"),
                )
            )
    else:
        st.info(
            _t("Lectura para aprender: el signo registrado es {sign}. "
               "No se afirma que el lazo esté confirmado; revisa la condición y las piezas faltantes.")
            .format(sign={"-": "represión (−)", "+": "activación (+)"}.get(reg.sign, "desconocido (?)"))
        )
    _render_structure_panel(data_root, subject.genome, f"TF {reg.tf}", reg.gene, reg.entraf)


def _detail_sigma(data_root: Path, subject: _Subject, sigma: str, *, researcher: bool) -> None:
    row = _text(subject.sigma_promoter.get("sigma"))
    sp = subject.sigma_promoter if (not sigma or row == sigma) else {}
    c1, c2, c3 = st.columns(3)
    c1.metric(_t("Clase"), subject.sigma_class or "—")
    c2.metric(_t("Estado"), _status_label(subject.sigma_status))
    c3.metric(_t("Confianza"), subject.sigma_confidence or "—")
    if sp:
        st.markdown(
            f"**-35:** `{sp.get('upstream_box', '—')}` · "
            f"**-10:** `{sp.get('downstream_box', '—')}` · "
            f"**spacer:** {sp.get('spacer', '—')}  \n"
            f"**score:** {_fmt_num(sp.get('score'))} · **p:** {_fmt_num(sp.get('pvalue'))}  \n"
            f"**origen:** `sigma_promoters.tsv`"
        )
    else:
        st.caption(
            _t("No hay cajas -35/-10 para este sigma en el operón; "
               "la fila PWM disponible corresponde a otro sigma y no se usa como si fuera este.")
        )
    if researcher:
        _evidence_table(subject.sigma_edges)
        if subject.sigma_promoter:
            st.caption(
                _t("Alternativas PWM disponibles; no se eligen por sí solas: ")
                + _short(subject.sigma_promoter.get("alternatives", ""), 300)
            )
    # Estructura del factor sigma.
    gene = None
    tables = _load_tables(str(Path(data_root).resolve()), subject.genome)
    for r in (tables.get("sigma_factors") or {}).values():
        if _text(r.get("sigma_type")) == sigma:
            gid = _text(r.get("gene_id"))
            gene = _gene_from_row((tables.get("genes") or {}).get(gid), {"gene_id": gid,
                                                                        "gene_name": r.get("gene_name"),
                                                                        "product": r.get("product")})
            break
    _render_structure_panel(data_root, subject.genome, f"sigma {sigma}", gene)


def _detail_gene(data_root: Path, subject: _Subject, gid: str, *, researcher: bool) -> None:
    g = next((g for g in subject.genes if g.gene_id == gid), None)
    if g is None:
        st.info(_t("Ese gen no está en el sujeto actual."))
        return
    st.markdown(
        f"**{_t('Producto')}:** {g.product or _t('no anotado')}  \n"
        f"**EC:** {g.ec or '—'}  \n"
        f"**{_t('Familia')}:** {g.family or _t('sin familia anotada')}  \n"
        f"**{_t('Coordenadas')}:** {_coord(g.start, g.end, g.strand)}  \n"
        f"**{_t('Accesión')}:** {g.acc or '—'}"
    )
    if not g.ec and not g.is_enzyme:
        st.caption(_t("El producto no tiene EC ni coincide con una enzima anotada; no se afirma función enzimática."))
    if researcher:
        rows = [e for e in subject.all_edges
                if g.node_id in {e.source, e.target}
                or e.target == f"operon:{subject.operon_id}"]
        _evidence_table(rows)
    _render_structure_panel(data_root, subject.genome, f"gen {g.name}", g)


def _detail_effector(subject: _Subject, node_id: str, *, researcher: bool) -> None:
    eff = next((e for e in subject.effectors if e.node_id == node_id), None)
    if eff:
        st.markdown(
            f"**{_t('Tipo')}:** {eff.kind}  \n"
            f"**{_t('Estado')}:** {_status_label(eff.status)}  \n"
            f"**{_t('Condición')}:** {eff.condition or subject.condition or _t('no registrada')}"
        )
        if researcher:
            _evidence_table(eff.edges)
    else:
        st.caption(_t("Nodo de condición/efector sin aristas adicionales."))
    st.caption(_t("Un efector no demuestra por sí solo el cierre del lazo."))


def _detail_operon(data_root: Path, subject: _Subject, op_id: str, *, researcher: bool) -> None:
    if op_id != subject.operon_id:
        t = next((t for t in subject.regulon_targets if t.operon_id == op_id), None)
        if t:
            st.markdown(
                f"**{t.label}** · {_t('signo individual')}: "
                f"{t.tf_sign if t.tf_sign != 'unknown' else '?'} · "
                f"{_status_label(t.edge_status)}"
            )
            st.caption(_t("El regulón no infiere dirección individual; use el selector para abrir este operón."))
        return
    st.markdown(
        f"**{_t('Coordenadas')}:** {_coord(subject.start, subject.end, subject.strand)}  \n"
        f"**{_t('Genes')}:** {len(subject.genes)}  \n"
        f"**{_t('Sigma')}:** {subject.sigma or '—'} ({_status_label(subject.sigma_status)})  \n"
        f"**{_t('Ruta')}:** {subject.pathway} · {subject.pathway_display}  \n"
        f"**{_t('Condición')}:** {subject.condition or _t('no registrada')}"
    )
    if not researcher:
        return
    genes = [{
        "gen": g.name, "gene_id": g.gene_id, "producto": g.product, "EC": g.ec,
        "start": str(g.start), "end": str(g.end), "strand": str(g.strand),
        "acc": g.acc,
    } for g in subject.genes]
    if genes:
        st.dataframe(pd.DataFrame(genes).astype(str), width="stretch", hide_index=True)
    _evidence_table(subject.all_edges)
    if subject.validation:
        st.markdown(_t("**Validación K-12 (RegulonDB GT)**"))
        st.dataframe(pd.DataFrame(subject.validation).fillna("").astype(str),
                     width="stretch", hide_index=True)
    if subject.missing:
        st.warning(_t("Faltan: ") + "; ".join(subject.missing))


# ---------------------------------------------------------------------------
# UI principal
# ---------------------------------------------------------------------------
def _reset_dependent_state() -> None:
    for key in ("ci_subject", "ci_node", "ci_last_click_ts"):
        st.session_state.pop(key, None)
    # Las claves de filtros llevan época; al subirla se descartan solas.
    st.session_state["ci_epoch"] = _as_int(st.session_state.get("ci_epoch"), 0) + 1


def _species_selector(data_root: Path, parent_genome: str) -> str:
    options = _species_options(data_root, parent_genome)
    labels = {g: lab for g, lab in options}
    if not labels:
        return parent_genome
    if st.session_state.get("ci_parent") != parent_genome:
        st.session_state["ci_parent"] = parent_genome
        st.session_state["ci_species"] = parent_genome
        _reset_dependent_state()
    current = st.session_state.get("ci_species") or parent_genome
    if current not in labels:
        current = parent_genome if parent_genome in labels else options[0][0]
        st.session_state["ci_species"] = current
    elif "ci_species" not in st.session_state:
        st.session_state["ci_species"] = current
    ids = list(labels)
    selected = st.selectbox(
        _t("Especie / genoma de la infografía"),
        ids,
        format_func=lambda g: labels.get(g, g),
        key="ci_species",
        help=_t("Cambiar aquí no altera las otras pestañas; reinicia los selectores de la infografía."),
    )
    if selected != st.session_state.get("ci_species_applied"):
        st.session_state["ci_species_applied"] = selected
        _reset_dependent_state()
        st.session_state.pop("ci_subject", None)
        st.session_state.pop("ci_node", None)
    st.caption(
        _t("Solo se listan genomas con tabla de operones. El resto no tiene lazos ni operones que dibujar.")
    )
    return selected


def _filters(genome: str, df: pd.DataFrame) -> tuple[str, list[str], list[str], list[str]]:
    epoch = _as_int(st.session_state.get("ci_epoch"), 0)
    q = st.text_input(
        _t("Buscar gen, operón, TF o ruta"),
        value="",
        key=f"ci_query_{epoch}",
        placeholder=_t("p. ej. lacI, lacZYA, triptófano, transporte…"),
    )
    sigmas = sorted({x for x in df.get("sigma", pd.Series(dtype=str)).tolist() if _text(x)})
    pathways = sorted({x for x in df.get("pathway", pd.Series(dtype=str)).tolist() if _text(x)})
    c1, c2, c3 = st.columns(3)
    with c1:
        pick_sig = st.multiselect(
            _t("Sigma"), sigmas, default=sigmas, key=f"ci_sigma_{epoch}"
        )
    with c2:
        pick_path = st.multiselect(
            _t("Ruta/función"), pathways, default=pathways, key=f"ci_path_{epoch}"
        )
    with c3:
        pick_state = st.multiselect(
            _t("Estado"),
            ["strong", "weak", "incomplete"],
            default=["strong", "weak", "incomplete"],
            format_func=lambda s: STATE_LABEL.get(s, s),
            key=f"ci_state_{epoch}",
        )
    if q:
        st.caption(_t("Buscando en: genes, operones, TFs, rutas, condiciones y estados."))
    return q, pick_sig, pick_path, pick_state


def _select_subject(
    data_root: Path, genome: str, df: pd.DataFrame, res: dict
) -> tuple[_Ref | None, list[_Ref], int]:
    q, sig, path, states = _filters(genome, df)
    refs, total = _make_refs(
        data_root, genome, df, res, query=q, sigmas=sig, pathways=path, states=states
    )
    if not refs:
        st.warning(
            _t("No hay lazos/operones que coincidan. Prueba a borrar la búsqueda o ampliar los filtros.")
        )
        return None, [], total
    limit = 300
    shown = refs[:limit]
    labels = [r.key for r in shown]
    label_map = {r.key: r.label for r in shown}
    prev = st.session_state.get("ci_subject")
    if prev not in labels:
        st.session_state.pop("ci_subject", None)
    kwargs = {} if "ci_subject" in st.session_state else {"index": 0}
    selected = st.selectbox(
        _t("Lazo / operón / regulón"),
        labels,
        format_func=lambda k: label_map.get(k, k),
        key="ci_subject",
        **kwargs,
    )
    ref = next((r for r in shown if r.key == selected), shown[0])
    if ref.key != st.session_state.get("ci_subject_applied"):
        st.session_state["ci_subject_applied"] = ref.key
        st.session_state.pop("ci_node", None)
        st.session_state.pop("ci_last_click_ts", None)
    st.caption(
        _t("Mostrando {n} de {total} coincidencias.").format(n=len(shown), total=total)
        + ("" if total <= limit else " " + _t("Escribe para acotar la búsqueda."))
    )
    return ref, shown, total


def _parse_click(
    clicked: Any, node_options: Sequence[str]
) -> str | None:
    """Traduce el valor del componente a un ``node_id`` válido."""
    if not isinstance(clicked, dict):
        return None
    ts = clicked.get("ts")
    if ts and ts == st.session_state.get("ci_last_click_ts"):
        return None
    node_id = _text(clicked.get("id"))
    if not node_id:
        kind = _text(clicked.get("kind"))
        raw_id = _text(clicked.get("id"))
        if kind and raw_id:
            node_id = f"{kind}:{raw_id}"
    if node_id and node_id in node_options:
        if ts:
            st.session_state["ci_last_click_ts"] = ts
        return node_id
    return None


def render(
    data_root: Path,
    genome: str | None = None,
    *,
    res: dict | None = None,
    df: pd.DataFrame | None = None,
) -> None:
    """Dibuja la infografía interactiva y sus paneles.

    ``res``/``df`` son opcionales: ``control_view`` ya los calcula y puede
    pasarlos para evitar una segunda construcción.  Si se omite ``genome`` o
    el genoma no tiene operones, se informa sin romper la pestaña.
    """
    st.markdown("#### Infografía interactiva del control")
    st.caption(
        _t("Figura local, sin CDN: ADN → promotor → TF → ruta → condición. "
           "Haz clic en un nodo para ver su ficha. No es una confirmación experimental.")
    )
    if not genome:
        st.info(_t("Selecciona una especie activa para dibujar su control."))
        return
    data_root = Path(data_root)
    if not (data_root / "regulation" / genome / "operons.tsv").exists():
        st.warning(
            _t("El genoma {g} no tiene tabla de operones; no hay una infografía que dibujar. "
               "Elige otra especie con operones.").format(g=genome)
        )
        # Aun así se ofrece el selector para no dejar la pestaña sin salida.
        _species_selector(data_root, genome)
        return

    c1, c2 = st.columns([3, 2])
    with c1:
        selected_genome = _species_selector(data_root, genome)
    with c2:
        mode = st.radio(
            _t("Modo"),
            ["aprender", "investigar"],
            horizontal=True,
            format_func=lambda m: _t("Aprender") if m == "aprender" else _t("Investigar"),
            key="ci_mode",
        )
    try:
        if selected_genome == genome and df is not None and res is not None and not df.empty:
            data = (df, res)
        else:
            data = _load_data(data_root, selected_genome)
    except Exception as exc:  # noqa: BLE001
        st.error(_t("No se pudieron cargar los datos: {e}").format(e=exc))
        return
    sdf, sres = data
    if sdf.empty:
        st.info(_t("Este genoma no tiene operones anotados."))
        return

    ref, shown, total = _select_subject(data_root, selected_genome, sdf, sres)
    if ref is None:
        return
    try:
        subject = build_subject(data_root, selected_genome, ref, sdf, sres)
    except Exception as exc:  # noqa: BLE001
        st.error(_t("No se pudo construir el modelo del lazo: {e}").format(e=exc))
        return

    svg = _render_svg(subject, mode=mode)
    node_options = _node_options(subject)
    click_key = f"ci_click_{selected_genome}_{subject.key}_{mode}"
    clicked_value = None
    if _INFographic_CLICK is not None:
        try:
            clicked_value = _INFographic_CLICK(
                svg=svg, show_hint=False, key=click_key
            )
        except Exception:
            clicked_value = None
    clicked = _parse_click(clicked_value, node_options)
    if clicked:
        st.session_state["ci_node"] = clicked
    # Respaldo por URL (el componente navega con ?sel=... si no hay rerun).
    try:
        qsel = _text(st.query_params.get("sel"))
        # El componente de navegador usa ``sel=<kind>:<id>``; aquí el kind es
        # "node" y el id ya incluye el tipo (tf:, gene:, …).
        if qsel.startswith("node:"):
            qsel = qsel.split("node:", 1)[-1]
        if (qsel and qsel in node_options
                and qsel != st.session_state.get("ci_query_sel_seen")):
            st.session_state["ci_node"] = qsel
            st.session_state["ci_query_sel_seen"] = qsel
    except Exception:
        pass

    # Cabecera visual + métricas
    color_fill, color_stroke, color_ink = _state_color(subject.state)
    st.markdown(
        f"<div style='border:1px solid {color_stroke};background:{color_fill};"
        f"border-radius:14px;padding:10px 14px;margin:6px 0 12px 0'>"
        f"<b>{_esc(subject.operon_label)}</b> · {_esc(subject.genome)} · "
        f"<span style='color:{color_ink};font-weight:700'>{_esc(subject.state_label)}</span>"
        f"<br><span style='font-size:0.9em;color:{color_ink}'>{_esc(subject.state_reason)}</span>"
        f"</div>",
        unsafe_allow_html=True,
    )
    m1, m2, m3, m4 = st.columns(4)
    m1.metric(_t("Sigma"), subject.sigma.replace("sigma", "σ") if subject.sigma else "—")
    m2.metric(_t("Reguladores"), len(subject.regulators))
    m3.metric(_t("Enzimas"), len(subject.enzymes))
    m4.metric(_t("Faltantes"), len(subject.missing))

    # La figura: el componente ya se dibujó en la llamada anterior.
    if _INFographic_CLICK is None:
        st.components.v1.html(svg, height=840, scrolling=False)

    st.caption(
        _t("Clic en un gen, TF, sigma o efector. El panel de abajo muestra evidencia local; "
           "el SVG se puede descargar.")
    )

    # Complemento físico: solo si la infografía muestra un loop con caso de ADN.
    # No es una pestaña ni un selector; no reemplaza el grafo causal.
    try:
        import loop_design_view as _loop_design_view
        _loop_design_view.render_complementary(
            subject, data_root, selected_genome)
    except Exception as exc:  # noqa: BLE001
        st.caption(
            _t("No se pudo dibujar el loop de ADN complementario: {e}").format(
                e=exc))

    # Selector nativo de nodo (accesible y respaldo del clic).
    if node_options:
        current = st.session_state.get("ci_node")
        if current not in node_options:
            st.session_state.pop("ci_node", None)
        kwargs = {} if "ci_node" in st.session_state else {"index": 0}
        node = st.radio(
            _t("Inspeccionar nodo"),
            node_options,
            format_func=lambda n: _node_label(subject, n),
            horizontal=False,
            key="ci_node",
            **kwargs,
        )
    else:
        node = ""

    # Detalle
    if node:
        with st.container(border=True):
            _render_node_detail(data_root, subject, node, mode=mode)

    # Exportaciones
    st.markdown("---")
    _download_row(subject, svg)

    if mode == "investigar":
        with st.expander(_t("Evidencia y procedencia (tabla completa)"), expanded=False):
            st.dataframe(_subject_frame(subject).astype(str), width="stretch", hide_index=True)
            if subject.validation:
                st.markdown(_t("**Validación K-12 contra RegulonDB GT**"))
                st.dataframe(pd.DataFrame(subject.validation).fillna("").astype(str),
                             width="stretch", hide_index=True)
            st.markdown(_t("**Fuentes locales**"))
            st.code("\n".join(subject.source_refs or ["sin fuentes registradas"]), language="text")
            st.caption(
                _t("La ruta metabólica se infiere de EC/producto cuando no hay aristas curadas. "
                   "Un lazo es una hipótesis causal.")
            )
    else:
        with st.expander(_t("¿Cómo leer este dibujo?"), expanded=True):
            a, b, c = st.columns(3)
            a.markdown(
                "**1. ADN**\n\nLos genes del operón se dibujan como flechas. "
                "La dirección indica la hebra. El promotor es la caja amarilla."
            )
            b.markdown(
                "**2. Regulador**\n\nEl TF se une al promotor. "
                "→ activa; ⊣ reprime; ⇢ el signo no está demostrado."
            )
            c.markdown(
                "**3. Ruta y condición**\n\nLa enzima produce un metabolito o "
                "cambia una condición. El lazo solo se cierra si la condición se cumple."
            )
            st.caption(
                _t("Colores: verde = documentado; ámbar = motivo/candidato; rojo = falta. "
                   "Un color no es una prueba experimental.")
            )


def _selftest() -> str:
    """Comprobación sin Streamlit de los datos, el SVG y las exportaciones."""
    root = Path(__file__).resolve().parents[1]
    data = root / "data"
    if not (data / "regulation" / "ecoli_k12" / "operons.tsv").exists():
        return "sin datos (se omite selftest)"
    df, res = _load_data(data, "ecoli_k12")
    refs, _ = _make_refs(data, "ecoli_k12", df, res)
    assert refs, "sin referencias para K-12"
    lac_ref = next((r for r in refs if r.loop_id == "lac"), None)
    assert lac_ref is not None, "no se encontró el lazo lac"
    lac = build_subject(data, "ecoli_k12", lac_ref, df, res)
    assert lac.state == "strong", lac.state
    assert any(r.tf == "LacI" for r in lac.regulators), "falta LacI"
    assert lac.enzymes and lac.effectors, "faltan enzima/efector en lac"
    svg = _render_svg(lac, mode="investigar")
    assert svg.startswith("<svg") and "</svg>" in svg, "SVG inválido"
    assert "lacZ" in svg and "LacI" in svg, "faltan etiquetas en el SVG"
    tsv = _tsv_bytes(_subject_frame(lac))
    assert b"LacI" in tsv and b"operon_id" in tsv, "TSV incompleto"
    # Búsqueda por TF y por gen.
    refs_tf, _ = _make_refs(data, "ecoli_k12", df, res, query="LacI")
    assert refs_tf, "la búsqueda por TF no devolvió nada"
    refs_gene, _ = _make_refs(data, "ecoli_k12", df, res, query="lacZ")
    assert refs_gene, "la búsqueda por gen no devolvió nada"
    # Genoma sin lazos curados.
    df2, res2 = _load_data(data, "paeruginosa")
    refs2, _ = _make_refs(data, "paeruginosa", df2, res2)
    assert refs2, "sin operones para paeruginosa"
    subj2 = build_subject(data, "paeruginosa", refs2[0], df2, res2)
    assert subj2.kind == "operon" and subj2.state in {"weak", "incomplete"}
    svg2 = _render_svg(subj2, mode="aprender")
    assert svg2.startswith("<svg"), "SVG inválido en genoma sin lazos"
    # Estructura local conocida (sigma70 de K-12) y ausencia de invención.
    struct = _structure_candidates(data, "ecoli_k12", ["P00579"])
    assert struct, "no se encontró la estructura local de sigma70"
    fake = _structure_candidates(data, "ecoli_k12", ["NO_EXISTE_123"])
    assert not fake, "se inventó una estructura inexistente"
    # Regulón Fur.
    fur_ref = next((r for r in refs if r.kind == "regulon"), None)
    if fur_ref:
        fur = build_subject(data, "ecoli_k12", fur_ref, df, res)
        assert fur.regulon_targets, "regulón Fur vacío"
        assert _render_svg(fur, mode="aprender").startswith("<svg")
    return "OK: K-12 lac strong, búsqueda, SVGs, TSV, estructuras y regulón Fur"


if __name__ == "__main__":  # pragma: no cover
    print(_selftest())
