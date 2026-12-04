"""Consenso de efectores TF: curación, ortología y contexto.

El módulo no crea evidencia nueva. Junta las tres fuentes de la Fase 1,
deduplica por TF/efector y aplica una prioridad explícita:

``curated_reference > ortholog_candidate > context_candidate > structural_candidate``

Cuando dos fuentes proponen efectores distintos, **no se elige en silencio**:
se conserva la mejor fila, se agregan todas las fuentes y se escribe la
discrepancia en ``tf_effector_conflicts.tsv``. Un consenso no es un efector
demostrado.
"""
from __future__ import annotations

import csv
import json
import re
import tempfile
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "effector_consensus"

#: Contrato canónico común de la cadena de efectores (Fase 1).
CANONICAL_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "reference_tf", "organism", "source_taxon",
    "effector", "effector_type", "ion", "condition", "sign", "mechanism",
    "source", "pmid", "identity", "coverage", "evalue", "evidence",
    "claim_level", "status", "n_sources", "sources", "conflict",
)

#: ``source_labels`` conserva las etiquetas originales (PRODORIC, RegulonDB,
#: rutas, etc.) aunque ``sources`` enumere los módulos que aportaron la fila.
OUTPUT_COLUMNS: tuple[str, ...] = CANONICAL_COLUMNS + ("source_labels",)

CONFLICT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "chosen_effector", "chosen_claim_level",
    "alternative_effector", "alternative_claim_level", "conflict_type",
    "source", "sources", "source_labels", "n_sources", "details", "evidence",
)

#: Prioridad fija de la Fase 1. El número mayor gana.
CLAIM_PRIORITY = {
    "curated_reference": 4,
    "ortholog_candidate": 3,
    "context_candidate": 2,
    "structural_candidate": 1,
    "functional_prior": 3,
    "holo_structure": 5,
    "ligand_candidate": 2,
}
CLAIM_ORDER = ("holo_structure", "curated_reference", "ortholog_candidate",
               "functional_prior", "ligand_candidate", "context_candidate",
               "structural_candidate")

#: Etiquetas de genoma que significan "catálogo, no genoma local".
CATALOG_GENOMES = frozenset({"__catalog__", "all", "catalog", "*"})

#: Módulos de entrada y nivel que aportan.
SOURCE_SPECS = (
    ("effector_curated", "curated_reference", None),
    ("effector_regprecise", "curated_reference", "effector_regprecise.tsv"),
    ("effector_orthology", "ortholog_candidate", "tf_effector_orthology.tsv"),
    ("functional_prior", "functional_prior", "functional_prior.tsv"),
    ("effector_uniprot", "functional_prior", "effector_uniprot.tsv"),
    ("holo_ligand_evidence", "holo_structure", "holo_ligand_evidence.tsv"),
    ("tf_ligand_evidence", "ligand_candidate", "tf_ligand_edges.tsv"),
    ("effector_context", "context_candidate", "tf_effector_context.tsv"),
)

#: Estados de entrada que no aportan un efector.
NON_EVIDENCE_STATUSES = frozenset({"no_data", "not_checked"})

_NOISE_VALUES = frozenset({"", "unknown", "?", "na", "n/a", "-", "none",
                           "sin_dato", "not_checked", "no_data"})
_SIGN_MAP = {
    "+": "+", "activated": "+", "activation": "+", "activado": "+",
    "positive": "+", "up": "+",
    "-": "-", "repressed": "-", "repression": "-", "reprimido": "-",
    "negative": "-", "down": "-",
    "bend": "bend", "dual": "dual", "unknown": "unknown",
}
_SPLIT_RE = re.compile(r"[;,]")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _list(value: Any) -> list[str]:
    text = _text(value)
    if not text:
        return []
    return [part.strip() for part in _SPLIT_RE.split(text) if part.strip()]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", errors="replace", newline="") as fh:
        return [row for row in csv.DictReader(fh, delimiter="\t")
                if any(_text(v) for v in row.values())]


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              columns: tuple[str, ...]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: row.get(column, "") for column in columns})


def _norm_tf(value: Any) -> str:
    return " ".join(_text(value).split()).casefold()


def _norm_effector(value: Any) -> str:
    return " ".join(_text(value).split()).casefold()


def _norm_sign(value: Any) -> str:
    text = _text(value)
    return _SIGN_MAP.get(text.casefold(), text.casefold() or "")


def _unique(values: Iterable[Any]) -> list[str]:
    return sorted({_text(v) for v in values if _text(v)})


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    return sep.join(_unique(values))


# ---------------------------------------------------------------------------
# Carga y normalización de las tres fuentes
# ---------------------------------------------------------------------------
def _source_paths(out_root: Path, genome: str) -> dict[str, Path]:
    return {
        "effector_curated": out_root / "effector_curated" / "effector_curated.tsv",
        "effector_regprecise": out_root / "effector_regprecise" / "effector_regprecise.tsv",
        "effector_orthology": (out_root / "effector_orthology" / genome /
                               "tf_effector_orthology.tsv"),
        "effector_context": (out_root / "effector_context" / genome /
                             "tf_effector_context.tsv"),
        "effector_uniprot": (out_root / "effector_uniprot" / genome /
                             "effector_uniprot.tsv"),
        "functional_prior": (out_root / "functional_prior" / genome /
                             "functional_prior.tsv"),
        "holo_ligand_evidence": (out_root / "holo_ligand_evidence" / genome /
                                 "holo_ligand_evidence.tsv"),
        "tf_ligand_evidence": (out_root / "tf_ligand_evidence" / genome /
                               "tf_ligand_edges.tsv"),
        "effector_structure": (out_root / "effector_structure" / genome /
                               "tf_effector_structure.tsv"),
    }


def _normalize_row(row: Mapping[str, Any], *, module: str,
                   claim_level: str, genome: str) -> dict[str, Any] | None:
    tf = _first(row, "tf", "regulator", "tf_name", "reference_tf")
    if not tf:
        return None
    effector = _first(row, "effector", "effector_name", "efector",
                      "metabolite", "ligand")
    status = _first(row, "status", "estado").casefold()
    return {
        "genome": _first(row, "genome", "genome_id") or genome,
        "tf": tf,
        "tf_key": _norm_tf(tf),
        "reference_tf": _first(row, "reference_tf", "ref_tf"),
        "organism": _first(row, "organism", "organismo"),
        "source_taxon": _first(row, "source_taxon", "taxon"),
        "effector": effector,
        "effector_key": _norm_effector(effector),
        "effector_type": _first(row, "effector_type", "efector_type", "type"),
        "ion": _first(row, "ion", "metal"),
        "condition": _first(row, "condition", "condicion"),
        "sign": _norm_sign(_first(row, "sign", "regulation", "effect")),
        "mechanism": _first(row, "mechanism", "mecanismo"),
        "source": _first(row, "source", "fuente", "source_module"),
        "pmid": _first(row, "pmid", "pmid_list"),
        "identity": _first(row, "identity", "pident", "identity_pct"),
        "coverage": _first(row, "coverage", "qcov", "query_coverage"),
        "evalue": _first(row, "evalue", "e_value"),
        "evidence": _first(row, "evidence", "evidencia"),
        "status_in": status,
        "conflict_in": _first(row, "conflict"),
        "n_sources_in": _first(row, "n_sources"),
        "sources_in": _first(row, "sources"),
        "module": module,
        "claim_level": claim_level,
        "priority": CLAIM_PRIORITY[claim_level],
    }


def _catalog_allowed(row: Mapping[str, Any], genome: str,
                     local_tfs: set[str]) -> tuple[bool, str]:
    """Decide si una fila curada de catálogo aplica al genoma consultado.

    Una fila ``__catalog__``/``all`` no declara genoma local. Solo se enlaza
    por **nombre de TF** con la lista local; nunca se copia el catálogo
    completo a todos los genomas.
    """
    row_genome = _first(row, "genome", "genome_id")
    row_tf = _norm_tf(_first(row, "tf", "regulator", "tf_name",
                             "reference_tf"))
    if row_genome == genome:
        return True, "genome"
    if row_genome in CATALOG_GENOMES or not row_genome:
        if row_tf and row_tf in local_tfs:
            return True, "catalog_by_tf_name"
        return False, "catalog_without_local_tf"
    return False, "other_genome"


def _load_edges(out_root: Path, genome: str, data_root: Path,
                warnings: list[str]) -> tuple[
                    list[dict[str, Any]], dict[str, dict[str, Any]]]:
    paths = _source_paths(out_root, genome)
    local_tfs: set[str] = set()
    local_display: dict[str, str] = {}

    # Lista local de TF para enlazar filas de catálogo. Primero las fuentes por
    # genoma; si no alcanzan, el regulón local (si existe).
    for module, claim, _filename in SOURCE_SPECS[1:]:
        path = paths[module]
        if not path.exists():
            continue
        for row in read_tsv(path):
            row_genome = _first(row, "genome", "genome_id")
            if row_genome and row_genome != genome:
                continue
            tf = _first(row, "tf", "regulator", "tf_name", "reference_tf")
            if tf:
                key = _norm_tf(tf)
                local_tfs.add(key)
                local_display.setdefault(key, tf)
    # El regulón local completa la lista, aunque existan ortología/contexto:
    # sus salidas pueden cubrir solo candidatos y dejar fuera TF del regulón.
    regulon = data_root / "regulation" / genome / "regulon.json"
    if regulon.exists():
        try:
            payload = json.loads(regulon.read_text(encoding="utf-8"))
            raw = payload.get("edges") if isinstance(payload, dict) else payload
            for edge in raw or []:
                if not isinstance(edge, dict):
                    continue
                tf = _first(edge, "tf", "regulator")
                if tf:
                    key = _norm_tf(tf)
                    local_tfs.add(key)
                    local_display.setdefault(key, tf)
        except (OSError, ValueError):
            warnings.append(
                f"No se pudo leer {regulon}; no se usa como lista local.")

    edges: list[dict[str, Any]] = []
    seen: set[tuple[Any, ...]] = set()
    infos: dict[str, dict[str, Any]] = {}
    for module, claim, _filename in SOURCE_SPECS:
        path = paths[module]
        rows = read_tsv(path) if path.exists() else []
        info: dict[str, Any] = {
            "path": str(path),
            "present": path.exists(),
            "claim_level": claim,
            "n_rows": len(rows),
            "n_used": 0,
            "n_catalog_linked": 0,
            "n_other_genome": 0,
            "n_catalog_unlinked": 0,
        }
        if not path.exists():
            infos[module] = info
            continue
        for raw in rows:
            if module == "effector_curated" or module == "effector_regprecise":
                allowed, reason = _catalog_allowed(raw, genome, local_tfs)
                if not allowed:
                    if reason == "catalog_without_local_tf":
                        info["n_catalog_unlinked"] += 1
                    else:
                        info["n_other_genome"] += 1
                    continue
                if reason == "catalog_by_tf_name":
                    info["n_catalog_linked"] += 1
            else:
                row_genome = _first(raw, "genome", "genome_id")
                if row_genome and row_genome != genome:
                    info["n_other_genome"] += 1
                    continue
            edge = _normalize_row(raw, module=module, claim_level=claim,
                                  genome=genome)
            if edge is None:
                continue
            # Deduplicación exacta dentro de la fuente. No se colapsan dos
            # organismos distintos del mismo TF/efector: se conservan ambos
            # en evidence y en source_labels.
            key = (module, edge["tf_key"], edge["effector_key"],
                   edge["organism"], edge["source"], edge["sign"],
                   edge["effector_type"], edge["condition"], edge["ion"])
            if key in seen:
                continue
            seen.add(key)
            edge["source_labels"] = _unique(
                _list(edge["source"]) + _list(edge["sources_in"]))
            edges.append(edge)
            info["n_used"] += 1
        infos[module] = info

    if infos["effector_curated"]["present"] and (
            infos["effector_curated"]["n_catalog_unlinked"] > 0):
        warnings.append(
            f"{infos['effector_curated']['n_catalog_unlinked']} fila(s) de "
            "catálogo curado no se enlazaron a un TF local; no se copian al "
            "genoma.")
    if (not local_tfs and infos["effector_curated"]["present"]
            and infos["effector_curated"]["n_catalog_unlinked"] > 0):
        warnings.append(
            "No hay lista local de TF (ortología/contexto/regulón): las filas "
            "de catálogo no se asignan a este genoma.")
    structure_path = paths["effector_structure"]
    infos["effector_structure"] = {
        "path": str(structure_path),
        "present": structure_path.exists(),
        "claim_level": "structural_candidate",
        "implemented": False,
        "n_rows": 0,
        "n_used": 0,
    }
    if structure_path.exists():
        warnings.append(
            "effector_structure existe pero no está implementado en Fase 1; "
            "no se lee ni se usa como evidencia.")
    for module in ("effector_curated", "effector_regprecise", "effector_orthology",
                   "effector_uniprot", "functional_prior", "holo_ligand_evidence",
                   "tf_ligand_evidence", "effector_context"):
        if not infos[module]["present"]:
            warnings.append(
                f"Sin salida de {module}; el consenso se construye con las "
                "fuentes disponibles.")
    return edges, {"sources": infos, "local_tfs": local_tfs,
                   "local_display": local_display, "paths": paths}


# ---------------------------------------------------------------------------
# Consenso
# ---------------------------------------------------------------------------
def _sort_key(edge: Mapping[str, Any]) -> tuple[Any, ...]:
    return (-int(edge["priority"]), edge["module"], edge["source"],
            edge["organism"], edge["effector_key"], edge["tf_key"])


def _pick(rows: Iterable[Mapping[str, Any]], field: str, *,
          allow_unknown: bool = False) -> str:
    ordered = sorted(rows, key=_sort_key)
    for row in ordered:
        value = _text(row.get(field))
        if field == "sign":
            value = _norm_sign(value)
        if not value or (not allow_unknown and value.casefold() in _NOISE_VALUES):
            continue
        return value
    if allow_unknown and field == "sign":
        for row in ordered:
            if _text(row.get(field)):
                return _norm_sign(row.get(field))
    return ""


def _value_set(rows: Iterable[Mapping[str, Any]], field: str) -> set[str]:
    values: set[str] = set()
    for row in rows:
        value = _text(row.get(field))
        if field == "sign":
            value = _norm_sign(value)
            if value and value.casefold() not in {"", "unknown", "?", "na",
                                                  "n/a", "none"}:
                values.add(value)
            continue
        if value and value.casefold() not in _NOISE_VALUES:
            values.add(value)
    return values


def _row_sources(rows: Iterable[Mapping[str, Any]]) -> tuple[str, str]:
    ordered = sorted(rows, key=_sort_key)
    modules = list(dict.fromkeys(row["module"] for row in ordered))
    labels: list[str] = []
    for row in ordered:
        labels.extend(row.get("source_labels") or [])
        if row.get("source"):
            labels.append(row["source"])
    return ";".join(modules), ";".join(_unique(labels))


def _n_sources(sources: str, rows: Iterable[Mapping[str, Any]]) -> int:
    """Módulos que apoyan la fila, sin perder el ``n_sources`` de la fuente.

    Un curado puede traer ``PRODORIC;RegulonDB`` en una sola fila; su
    ``n_sources`` ya vale 2. A la inversa, curado y ortología pueden compartir
    ``PRODORIC``: sumar etiquetas duplicaría la misma fuente. Se toma el mayor
    entre módulos distintos y el ``n_sources`` declarado por las filas.
    """
    modules = [part for part in (sources or "").split(";") if part]
    count = len(set(modules))
    for row in rows:
        # Solo el catálogo curado declara fuentes bibliográficas en
        # ``n_sources``. En contexto/ortología ese campo cuenta tablas o
        # módulos, y sumarlo inflaría el consenso.
        if row.get("module") != "effector_curated":
            continue
        try:
            count = max(count, int(float(_text(row.get("n_sources_in")))))
        except (TypeError, ValueError):
            continue
    return count


def _aggregate_row(genome: str, tf: str, chosen_rows: list[dict[str, Any]],
                   claim_level: str, *, status: str,
                   conflict: str) -> dict[str, str]:
    best = [row for row in chosen_rows
            if row["priority"] == CLAIM_PRIORITY[claim_level]] or chosen_rows
    sources, labels = _row_sources(chosen_rows)
    row = {column: "" for column in OUTPUT_COLUMNS}
    row.update({
        "genome": genome,
        "tf": tf,
        "reference_tf": _pick(chosen_rows, "reference_tf"),
        "organism": _pick(chosen_rows, "organism"),
        "source_taxon": _pick(chosen_rows, "source_taxon"),
        "effector": _pick(chosen_rows, "effector"),
        "effector_type": _pick(chosen_rows, "effector_type"),
        "ion": _pick(chosen_rows, "ion"),
        "condition": _pick(chosen_rows, "condition"),
        "sign": (_pick(chosen_rows, "sign", allow_unknown=True)
                 or ("unknown" if any(_text(row.get("sign"))
                                      for row in chosen_rows) else "")),
        "mechanism": _pick(chosen_rows, "mechanism"),
        "source": _pick(best, "source") or best[0]["module"],
        "pmid": _join_unique(p for row in chosen_rows
                             for p in _list(row["pmid"])),
        "identity": _pick(chosen_rows, "identity"),
        "coverage": _pick(chosen_rows, "coverage"),
        "evalue": _pick(chosen_rows, "evalue"),
        "evidence": " || ".join(
            f"{row['module']}[{row.get('source') or 'sin_fuente'}]:"
            f"{row.get('evidence') or 'sin_evidencia'}"
            for row in sorted(chosen_rows, key=_sort_key)),
        "claim_level": claim_level,
        "status": status,
        "n_sources": str(_n_sources(sources, chosen_rows)),
        "sources": sources,
        "source_labels": labels,
        "conflict": conflict,
    })
    return row


def _state_row(genome: str, tf: str, rows: list[dict[str, Any]],
               status: str) -> dict[str, str]:
    sources, labels = _row_sources(rows)
    row = {column: "" for column in OUTPUT_COLUMNS}
    row.update({
        "genome": genome,
        "tf": tf,
        "evidence": " || ".join(
            f"{item['module']}[{item.get('source') or 'sin_fuente'}]:"
            f"{item.get('evidence') or item.get('status_in') or 'sin_dato'}"
            for item in rows),
        "claim_level": "",
        "status": status,
        "n_sources": str(_n_sources(sources, rows)),
        "sources": sources,
        "source_labels": labels,
        "conflict": "no",
    })
    return row


def _conflict_record(genome: str, tf: str, *,
                     chosen_effector: str, chosen_claim: str,
                     alternative_effector: str, alternative_claim: str,
                     conflict_type: str, rows: list[dict[str, Any]],
                     details: str) -> dict[str, str]:
    sources, labels = _row_sources(rows)
    return {
        "genome": genome,
        "tf": tf,
        "chosen_effector": chosen_effector,
        "chosen_claim_level": chosen_claim,
        "alternative_effector": alternative_effector,
        "alternative_claim_level": alternative_claim,
        "conflict_type": conflict_type,
        "source": (sources.split(";")[0] if sources else ""),
        "sources": sources,
        "source_labels": labels,
        "n_sources": str(_n_sources(sources, rows)),
        "details": details,
        "evidence": " || ".join(
            f"{row['module']}[{row.get('source') or 'sin_fuente'}]:"
            f"{row.get('evidence') or 'sin_evidencia'}"
            for row in sorted(rows, key=_sort_key)),
    }


def _attribute_conflicts(chosen_rows: list[dict[str, Any]],
                         attrs: tuple[str, ...]) -> list[tuple[str, set[str]]]:
    out: list[tuple[str, set[str]]] = []
    for attr in attrs:
        values = _value_set(chosen_rows, attr)
        if len(values) > 1:
            out.append((attr, values))
    return out


def build(out_root: Path, genome: str, data_root: Path, *,
          include_no_data: bool = True,
          strict_attributes: bool = True) -> dict[str, Any]:
    """Construye las filas de consenso y conflictos, sin escribir en disco."""
    if (not genome or "/" in genome or "\\" in genome
            or genome in {".", ".."}):
        raise ValueError(f"genoma inválido: {genome!r}")
    out_root = Path(out_root)
    data_root = Path(data_root)
    warnings: list[str] = []
    edges, meta = _load_edges(out_root, genome, data_root, warnings)
    infos = meta["sources"]
    if not any(infos[module]["present"]
               for module in ("effector_curated", "effector_orthology",
                              "effector_context")):
        raise FileNotFoundError(
            "No hay ninguna fuente de efectores: se esperaba "
            "out/effector_curated/effector_curated.tsv, "
            "out/effector_orthology/<genoma>/tf_effector_orthology.tsv o "
            "out/effector_context/<genoma>/tf_effector_context.tsv.")

    groups: dict[str, list[dict[str, Any]]] = {}
    display: dict[str, str] = dict(meta["local_display"])
    for edge in edges:
        groups.setdefault(edge["tf_key"], []).append(edge)
        display.setdefault(edge["tf_key"], edge["tf"])

    rows_out: list[dict[str, str]] = []
    conflicts: list[dict[str, str]] = []
    for tf_key in sorted(groups, key=str.casefold):
        tf = display.get(tf_key, groups[tf_key][0]["tf"])
        group = groups[tf_key]
        valid = [edge for edge in group
                 if edge["effector"] and edge["status_in"]
                 not in NON_EVIDENCE_STATUSES]
        if not valid:
            status = ("not_checked"
                      if any(edge["status_in"] == "not_checked" for edge in group)
                      else "no_data")
            if include_no_data:
                rows_out.append(_state_row(genome, tf, group, status))
            continue

        best_priority = max(edge["priority"] for edge in valid)
        best_claim = next(claim for claim, priority in CLAIM_PRIORITY.items()
                          if priority == best_priority)
        best = [edge for edge in valid if edge["priority"] == best_priority]
        best_effectors = sorted({edge["effector_key"] for edge in best})

        if len(best_effectors) == 1:
            chosen_key = best_effectors[0]
            chosen_rows = [edge for edge in valid
                           if edge["effector_key"] == chosen_key]
            chosen_best = [edge for edge in chosen_rows
                           if edge["priority"] == best_priority]
            attrs = _pick_attrs(chosen_best or chosen_rows)
            conflict_types: list[str] = []
            other_rows = [edge for edge in valid
                          if edge["effector_key"] != chosen_key]
            if other_rows:
                conflict_types.append("different_effector")
            if strict_attributes:
                for attr, values in _attribute_conflicts(
                        chosen_rows, ("sign", "effector_type", "ion",
                                      "condition")):
                    conflict_types.append(f"different_{attr}")
                    chosen_value = attrs.get(attr, "")
                    for value in sorted(values):
                        if value == chosen_value:
                            continue
                        value_rows = [edge for edge in chosen_rows
                                      if _text(edge.get(attr)) and (
                                          _norm_sign(edge.get(attr))
                                          if attr == "sign"
                                          else _text(edge.get(attr))) == value]
                        if not value_rows:
                            continue
                        conflicts.append(_conflict_record(
                            genome, tf,
                            chosen_effector=chosen_rows[0]["effector"],
                            chosen_claim=best_claim,
                            alternative_effector=chosen_rows[0]["effector"],
                            alternative_claim=next(
                                (claim for claim, priority
                                 in CLAIM_PRIORITY.items()
                                 if priority == max(r["priority"]
                                                    for r in value_rows)),
                                best_claim),
                            conflict_type=f"different_{attr}",
                            rows=value_rows,
                            details=(f"attr={attr};chosen="
                                     f"{chosen_value or '(vacío)'};"
                                     f"alternative={value};"
                                     "no se borra la fuente"),
                        ))
            input_conflict = [edge for edge in chosen_rows
                              if _text(edge["conflict_in"]).casefold()
                              not in {"", "no", "false", "0"}]
            if input_conflict:
                conflict_types.append("input_conflict")
                for edge in input_conflict:
                    conflicts.append(_conflict_record(
                        genome, tf,
                        chosen_effector=edge["effector"],
                        chosen_claim=best_claim,
                        alternative_effector=edge["effector"],
                        alternative_claim=edge["claim_level"],
                        conflict_type="input_conflict",
                        rows=[edge],
                        details=f"conflict={edge['conflict_in']}",
                    ))
            if other_rows:
                by_effector: dict[str, list[dict[str, Any]]] = {}
                for edge in other_rows:
                    by_effector.setdefault(edge["effector_key"],
                                           []).append(edge)
                for other_key, other_group in sorted(by_effector.items()):
                    alternative_claim = next(
                        (claim for claim, priority in CLAIM_PRIORITY.items()
                         if priority == max(e["priority"] for e in other_group)),
                        "")
                    for module in sorted({e["module"] for e in other_group}):
                        module_rows = [e for e in other_group
                                       if e["module"] == module]
                        conflicts.append(_conflict_record(
                            genome, tf,
                            chosen_effector=chosen_rows[0]["effector"],
                            chosen_claim=best_claim,
                            alternative_effector=module_rows[0]["effector"],
                            alternative_claim=alternative_claim,
                            conflict_type="different_effector",
                            rows=module_rows,
                            details=(
                                f"prioridad_elegida={best_claim};"
                                f"prioridad_alternativa={alternative_claim};"
                                "se conserva la fuente alternativa"),
                        ))
            is_conflict = bool(conflict_types)
            rows_out.append(_aggregate_row(
                genome, tf, chosen_rows, best_claim,
                status="conflict" if is_conflict else "consensus",
                conflict="yes" if is_conflict else "no"))
            continue

        # Empate en el mejor nivel: no se elige arbitrariamente un efector.
        by_effector: dict[str, list[dict[str, Any]]] = {}
        for edge in valid:
            by_effector.setdefault(edge["effector_key"], []).append(edge)
        for other_key, other_group in sorted(by_effector.items()):
            alternative_claim = next(
                (claim for claim, priority in CLAIM_PRIORITY.items()
                 if priority == max(e["priority"] for e in other_group)),
                "")
            for module in sorted({e["module"] for e in other_group}):
                module_rows = [e for e in other_group if e["module"] == module]
                conflicts.append(_conflict_record(
                    genome, tf,
                    chosen_effector="",
                    chosen_claim=best_claim,
                    alternative_effector=module_rows[0]["effector"],
                    alternative_claim=alternative_claim,
                    conflict_type="tie_at_best_level",
                    rows=module_rows,
                    details=("empate en el mejor nivel; no hay efector "
                             "único elegido"),
                ))
        for chosen_key in best_effectors:
            chosen_rows = [edge for edge in valid
                           if edge["effector_key"] == chosen_key]
            chosen_best = [edge for edge in chosen_rows
                           if edge["priority"] == best_priority]
            attrs = _pick_attrs(chosen_best or chosen_rows)
            if strict_attributes:
                for attr, values in _attribute_conflicts(
                        chosen_rows, ("sign", "effector_type", "ion",
                                      "condition")):
                    for value in sorted(values):
                        if value == attrs.get(attr, ""):
                            continue
                        value_rows = [edge for edge in chosen_rows
                                      if _text(edge.get(attr)) and (
                                          _norm_sign(edge.get(attr))
                                          if attr == "sign"
                                          else _text(edge.get(attr))) == value]
                        if value_rows:
                            conflicts.append(_conflict_record(
                                genome, tf,
                                chosen_effector=chosen_rows[0]["effector"],
                                chosen_claim=best_claim,
                                alternative_effector=chosen_rows[0]["effector"],
                                alternative_claim=best_claim,
                                conflict_type=f"different_{attr}",
                                rows=value_rows,
                                details=(f"tie_at_best_level;attr={attr};"
                                         f"chosen={attrs.get(attr, '')};"
                                         f"alternative={value}"),
                            ))
            rows_out.append(_aggregate_row(
                genome, tf, chosen_rows, best_claim,
                status="conflict", conflict="yes"))

    rows_out.sort(key=lambda row: (row["tf"].casefold(),
                                   row["effector"].casefold(),
                                   row["status"]))
    conflicts.sort(key=lambda row: (row["tf"].casefold(),
                                    row["alternative_effector"].casefold(),
                                    row["conflict_type"], row["source"]))
    summary = _summary(genome, rows_out, conflicts, infos, meta, warnings)
    return {"rows": rows_out, "conflicts": conflicts, "summary": summary}


def _pick_attrs(rows: list[dict[str, Any]]) -> dict[str, str]:
    return {
        "sign": _pick(rows, "sign", allow_unknown=True) or "unknown",
        "effector_type": _pick(rows, "effector_type"),
        "ion": _pick(rows, "ion"),
        "condition": _pick(rows, "condition"),
    }


def _summary(genome: str, rows: list[dict[str, str]],
             conflicts: list[dict[str, str]],
             infos: dict[str, dict[str, Any]], meta: dict[str, Any],
             warnings: list[str]) -> dict[str, Any]:
    by_status: dict[str, int] = {}
    by_claim: dict[str, int] = {}
    by_source: dict[str, int] = {}
    for row in rows:
        by_status[row["status"]] = by_status.get(row["status"], 0) + 1
        if row["claim_level"]:
            by_claim[row["claim_level"]] = by_claim.get(row["claim_level"], 0) + 1
        for module in _list(row["sources"]):
            by_source[module] = by_source.get(module, 0) + 1
    conflict_types: dict[str, int] = {}
    for record in conflicts:
        key = record["conflict_type"]
        conflict_types[key] = conflict_types.get(key, 0) + 1
    n_tfs = len({row["tf"].casefold() for row in rows})
    n_candidates = sum(1 for row in rows if row["effector"])
    if not rows:
        warnings.append(
            "No hay TF en las fuentes disponibles para este genoma; la tabla "
            "queda vacía. No se inventan filas.")
    warnings.append(
        "El consenso no demuestra el efector: agrega fuentes y hace visible "
        "el conflicto.")
    warnings.append(
        "No hay gold universal TF→efector; el benchmark es partial/no_gold.")
    if infos["effector_structure"]["present"]:
        warnings.append(
            "structural_candidate no se implementó en Fase 1; "
            "effector_structure se declara pero no se usa.")
    return {
        "module": MODULE_ID,
        "genome": genome,
        "claim_level_priority": list(CLAIM_ORDER),
        "benchmark": {
            "status": "partial",
            "gold": False,
            "metric": "cobertura y conflictos",
            "note": "No hay gold universal TF→efector; no se reporta F1.",
        },
        "inputs": {
            module: {
                "path": infos[module]["path"],
                "present": infos[module]["present"],
                "n_rows": infos[module]["n_rows"],
                "n_used": infos[module]["n_used"],
                "n_catalog_linked": infos[module].get("n_catalog_linked", 0),
                "n_catalog_unlinked": infos[module].get(
                    "n_catalog_unlinked", 0),
                "n_other_genome": infos[module].get("n_other_genome", 0),
                "claim_level": infos[module]["claim_level"],
            }
            for module in ("effector_curated", "effector_orthology",
                           "effector_context", "effector_structure")
        },
        "n_tfs": n_tfs,
        "n_rows": len(rows),
        "n_candidates": n_candidates,
        "n_consensus": by_status.get("consensus", 0),
        "n_conflict": by_status.get("conflict", 0),
        "n_no_data": by_status.get("no_data", 0),
        "n_not_checked": by_status.get("not_checked", 0),
        "n_conflict_records": len(conflicts),
        "n_conflict_tfs": len({record["tf"].casefold()
                               for record in conflicts}),
        "by_status": dict(sorted(by_status.items())),
        "by_claim_level": dict(sorted(by_claim.items())),
        "by_source_module": dict(sorted(by_source.items())),
        "by_conflict_type": dict(sorted(conflict_types.items())),
        "local_tfs": len(meta["local_tfs"]),
        "structure_implemented": False,
        "structure_input_present": infos["effector_structure"]["present"],
        "warnings": list(dict.fromkeys(warnings)),
    }


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    candidates = []
    project_root = root.parent
    for path in (
            root / "out" / "effector_curated" / "effector_curated.tsv",
            project_root / "out" / "effector_curated" / "effector_curated.tsv",
            project_root / "out" / "effector_orthology",
            project_root / "out" / "effector_context"):
        if path.exists():
            candidates.append(str(path))
    return ModuleStatus(
        True,
        detail={
            "hint": "consume out/effector_curated, out/effector_orthology y "
                    "out/effector_context; no recalcula fuentes",
            "found": candidates,
        },
    )


@credit("SRC:prodoric", "SRC:regulondb", "SRC:kegg", role="efectores curados y rutas")
@credit("SRC:rhea", "SRC:uniprot", role="reacciones y anotación")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    config = dict(ctx.config or {})
    try:
        result = build(
            Path(ctx.out_root), genome, Path(ctx.data_root),
            include_no_data=bool(config.get("include_no_data", True)),
            strict_attributes=bool(config.get("strict_attributes", True)),
        )
    except (FileNotFoundError, ValueError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / MODULE_ID / genome
    outdir.mkdir(parents=True, exist_ok=True)
    edges_path = outdir / "tf_effector_edges.tsv"
    conflicts_path = outdir / "tf_effector_conflicts.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(edges_path, result["rows"], OUTPUT_COLUMNS)
    write_tsv(conflicts_path, result["conflicts"], CONFLICT_COLUMNS)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [edges_path, conflicts_path, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"edges": edges_path, "table": edges_path,
                 "conflicts": conflicts_path, "summary": summary_path},
        metrics={
            "n_tfs": summary["n_tfs"],
            "n_rows": summary["n_rows"],
            "n_consensus": summary["n_consensus"],
            "n_conflict": summary["n_conflict"],
            "n_no_data": summary["n_no_data"],
            "n_not_checked": summary["n_not_checked"],
            "n_conflict_records": summary["n_conflict_records"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "out"
        data = Path(tmp) / "data"
        genome = "g"
        curated = out / "effector_curated"
        orth = out / "effector_orthology" / genome
        context = out / "effector_context" / genome
        curated.mkdir(parents=True)
        orth.mkdir(parents=True)
        context.mkdir(parents=True)
        header = ("genome\ttf\treference_tf\torganism\tsource_taxon\teffector\t"
                  "effector_type\tion\tcondition\tsign\tmechanism\tsource\t"
                  "pmid\tidentity\tcoverage\tevalue\tevidence\tclaim_level\t"
                  "status\tn_sources\tsources\tconflict\n")
        (curated / "effector_curated.tsv").write_text(
            header +
            "__catalog__\tFnr\tFnr\tEscherichia coli\tEscherichia coli\t"
            "Oxygen\tcondition\t\t\t-\t\tPRODORIC\t\t\t\t\tcurated\t"
            "curated_reference\tcurated_reference\t1\tPRODORIC\t\n",
            encoding="utf-8")
        (orth / "tf_effector_orthology.tsv").write_text(
            header +
            "g\tFNR\tFnr\tEscherichia coli\tEscherichia coli\tOxygen\t"
            "condition\t\t\t-\t\tPRODORIC\t\t\t\t\tortholog\t"
            "ortholog_candidate\ttransferred\t1\tPRODORIC\t\n",
            encoding="utf-8")
        (context / "tf_effector_context.tsv").write_text(
            header +
            "g\tFNR\t\t\t\tnitrate\tmetabolite\t\t\tunknown\t\t"
            "curated_pathways\t\t\t\t\tcontext\tcontext_candidate\t"
            "context_candidate\t1\tcurated_pathways\tno\n",
            encoding="utf-8")
        result = build(out, genome, data)
        rows = result["rows"]
        assert len(rows) == 1, rows
        assert rows[0]["tf"] == "FNR", rows[0]
        assert rows[0]["effector"] == "Oxygen"
        assert rows[0]["claim_level"] == "curated_reference"
        assert rows[0]["status"] == "conflict"
        assert rows[0]["conflict"] == "yes"
        assert "effector_curated" in rows[0]["sources"]
        assert "effector_orthology" in rows[0]["sources"]
        assert result["conflicts"]
        assert any(record["alternative_effector"] == "nitrate"
                   and record["sources"] == "effector_context"
                   for record in result["conflicts"])
        assert result["summary"]["structure_implemented"] is False
    return ("effector_consensus OK: prioridad curado>ortólogo>contexto, "
            "dedupe, conflicto conservado y sin gold")


MODULE = Module(
    id=MODULE_ID,
    name="Consenso de efectores",
    summary="Cruza efectores curados, ortología y contexto; deduplica, "
            "aplica prioridad y conserva conflictos sin borrar fuentes.",
    order=40,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version="0.1.0",
    options=(
        Option("include_no_data", "Incluir TF sin datos", "bool", True,
               help="Emite una fila no_data/not_checked para cada TF sin "
                    "efector en ninguna fuente."),
        Option("strict_attributes", "Conflicto por atributos", "bool", True,
               help="Marca conflicto si signo, tipo, ion o condición difieren "
                    "entre fuentes del mismo efector."),
    ),
    docs="modules/effector_consensus/README.md",
    input_kind="genome",
    run_label="Construir consenso de efectores",
    consumes=("effector_curated", "tf_effector_orthology",
             "tf_effector_context", "tf_effector_structure",
             "regulon",),
    produces=("effector_consensus",),
    deliverable="effector_consensus",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "CANONICAL_COLUMNS", "CATALOG_GENOMES", "CLAIM_ORDER", "CLAIM_PRIORITY",
    "CONFLICT_COLUMNS", "MODULE", "MODULE_ID", "OUTPUT_COLUMNS", "build",
    "read_tsv", "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
