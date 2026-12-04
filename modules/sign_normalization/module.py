"""Normalización de la semántica del signo regulatorio.

El proyecto usa ``sign`` para dos relaciones distintas:

``sign_target``
    Efecto del **TF sobre el operón**. ``+`` activa, ``-`` reprime.

``sign_effector``
    Efecto del **efector sobre la actividad del TF**. ``+`` activa al TF,
    ``-`` lo inhibe.

``effector_consensus`` publica un único ``sign`` que puede venir de
``regulation=repressed/activated`` (efecto sobre el target) o de
``active_conformation`` (forma activa del TF). Ese signo **no** es
automáticamente ``sign_effector``. Este módulo:

- separa ambos signos;
- normaliza alias de TF y de efector (``Tryptophan`` ≡ ``L-tryptophan``,
  ``cAMP`` ≡ ``cyclic-AMP``);
- reutiliza ``regulation=...`` solo como evidencia de regulación del target,
  nunca como ``sign_effector``;
- usa ``active_conformation`` cuando la fuente declara explícitamente que el
  complejo TF–efector es la forma que une ADN;
- acepta un ``functional_prior.tsv`` opcional y un prior funcional mínimo,
  revisable, para los casos canónicos (TrpR, AraC);
- conserva el conflicto si no puede resolverlo.

El módulo no crea evidencia nueva de unión ni de metabolismo. Un signo
normalizado es ``normalized_prior``/``soft``, no un lazo demostrado.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Mapping

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "sign_normalization"
VERSION = "0.1.0"

#: Contrato de salida. El orden es estable y forma parte de la API.
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "effector", "sign_target", "sign_effector",
    "cycle_sign", "sign_semantics", "sources", "conflict", "evidence",
    "claim_level", "status",
)

#: Texto fijo que documenta la semántica en cada fila. No depende del caso.
SIGN_SEMANTICS = (
    "sign_target=TF->operon(+activates,-represses);"
    "sign_effector=effector->TF(+activates,-inhibits);"
    "cycle_sign=sign_target*sign_effector;"
    "source_sign=regulation(rejected as target semantics)"
)

#: Prior funcional mínimo y revisable. No es una lista de casos por genoma:
#: son dos anotaciones funcionales canónicas, con fuente y nota, que se pueden
#: desactivar con ``use_builtin_prior=false``. Si se desactivan, TrpR conserva
#: el signo que sostenga ``active_conformation`` y AraC queda ``unknown``.
BUILTIN_FUNCTIONAL_PRIORS: tuple[dict[str, Any], ...] = (
    {
        "tf": "TrpR",
        "effector": "L-tryptophan",
        "effector_keys": frozenset({"ltryptophan", "tryptophan"}),
        "role": "repressor",
        "sign_effector": "+",
        "source": "UniProt/GO",
        "evidence": (
            "anotación funcional: TrpR es represor transcripcional de ADN y "
            "L-triptófano es su correpresor; el complejo TrpR-Trp es la forma "
            "activa que reprime trpLEDCBA"
        ),
    },
    {
        "tf": "AraC",
        "effector": "Arabinose",
        "effector_keys": frozenset({"arabinose", "larabinose"}),
        "role": "activator",
        "sign_effector": "+",
        "source": "UniProt/GO",
        "evidence": (
            "anotación funcional: AraC activa araBAD en presencia de "
            "L-arabinosa; arabinosa estabiliza la forma activa del activador"
        ),
    },
)

#: Alias de nomenclatura. La clave es el texto compacto (minúsculas y solo
#: alfanuméricos); el valor es el nombre canónico que se publica.
#: No se inventan equivalencias biológicas: solo se unifican grafías del mismo
#: metabolito.
EXPLICIT_EFFECTOR_ALIASES: dict[str, str] = {
    "tryptophan": "L-tryptophan",
    "ltryptophan": "L-tryptophan",
    "ltrp": "L-tryptophan",
    "camp": "3',5'-cyclic AMP",
    "cyclicamp": "3',5'-cyclic AMP",
    "35cyclicamp": "3',5'-cyclic AMP",
    "cyclic adenosine monophosphate": "3',5'-cyclic AMP",
}

_PLUS_TOKENS = frozenset({"+", "activated", "activation", "activates",
                          "positive", "up", "1", "true"})
_MINUS_TOKENS = frozenset({"-", "repressed", "repression", "represses",
                           "negative", "down", "-1", "false"})
_ROLE_ACTIVATOR = frozenset({"activator", "activador", "activating",
                             "activator protein", "positive"})
_ROLE_REPRESSOR = frozenset({"repressor", "represor", "repressing",
                             "repressor protein", "negative"})
_ROLE_DUAL = frozenset({"dual", "dual regulator", "dual-regulator",
                        "both", "ambos"})

_TF_COLUMNS = ("tf", "regulator", "regulador", "tf_name", "factor",
               "transcription_factor")
_EFFECTOR_COLUMNS = ("effector", "efector", "metabolite", "metabolito",
                     "ligand", "ligando", "molecule")
_ROLE_COLUMNS = ("role", "rol", "function_role", "regulator_role")
_SIGN_EFFECTOR_COLUMNS = ("sign_effector", "effector_sign",
                          "signo_efector", "efector_sign")
_SIGN_TARGET_COLUMNS = ("sign_target", "target_sign", "signo_target")
_SOURCE_COLUMNS = ("source", "sources", "fuente", "fuentes")
_EVIDENCE_COLUMNS = ("evidence", "evidencia", "detail", "detalle")
_CLAIM_COLUMNS = ("claim_level", "claim", "nivel")
_STATUS_COLUMNS = ("status", "estado")
_MECHANISM_COLUMNS = ("mechanism", "mecanismo", "relation", "relacion")

_REGULATION_RE = re.compile(r"\bregulation\s*=\s*([^;|\]]+)", re.IGNORECASE)
_ACTIVE_CONFORMATION_RE = re.compile(
    r"\bactive_conformation\s*=\s*([^;|\]]+)", re.IGNORECASE)
_INACTIVE_RE = re.compile(
    r"non[- ]?dna[- ]?binding|inactive|not\s+dna[- ]?binding|"
    r"apoprotein|apo[- ]?form|without\s+ligand",
    re.IGNORECASE)
_ACTIVE_RE = re.compile(
    r"dna[- ]?binding|transcriptional|repressor|activator|"
    r"dual\s+regulator|holo",
    re.IGNORECASE)

_WS_RE = re.compile(r"\s+")
_NON_ALNUM_RE = re.compile(r"[^a-z0-9]+")
_SPLIT_RE = re.compile(r"[;|]")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    return str(value or "").strip()


def _clean(value: Any) -> str:
    """Limpia un nombre sin cambiar su identidad biológica."""
    text = _text(value)
    text = text.replace("\u2010", "-").replace("\u2011", "-")
    text = text.replace("\u2012", "-").replace("\u2013", "-")
    text = text.replace("\u2014", "-").replace("\u2212", "-")
    text = text.replace("\u00a0", " ")
    return _WS_RE.sub(" ", text).strip()


def _compact(value: Any) -> str:
    """Clave de comparación: minúsculas y solo alfanuméricos."""
    return _NON_ALNUM_RE.sub("", _clean(value).casefold())


def _tf_key(value: Any) -> str:
    return _compact(value)


def _first(row: Mapping[str, Any], *keys: str) -> str:
    for key in keys:
        value = _text(row.get(key))
        if value:
            return value
    return ""


def _unique(values: Iterable[Any]) -> list[str]:
    return sorted({_text(v) for v in values if _text(v)})


def _join_unique(values: Iterable[Any], sep: str = ";") -> str:
    return sep.join(_unique(values))


def _short(value: Any, limit: int = 160) -> str:
    text = _WS_RE.sub(" ", _text(value).replace("\t", " ").replace("\n", " "))
    return text if len(text) <= limit else text[: limit - 3].rstrip() + "..."


def _norm_sign(value: Any) -> str:
    token = _clean(value).casefold()
    if token in _PLUS_TOKENS:
        return "+"
    if token in _MINUS_TOKENS:
        return "-"
    return ""


def _norm_role(value: Any) -> str:
    token = _clean(value).casefold()
    if token in _ROLE_ACTIVATOR:
        return "activator"
    if token in _ROLE_REPRESSOR:
        return "repressor"
    if token in _ROLE_DUAL:
        return "dual"
    return ""


def _role_from_sign(sign: str) -> str:
    return {"+": "activator", "-": "repressor"}.get(sign, "")


def _cycle_sign(sign_target: str, sign_effector: str,
                conflict: bool) -> str:
    if conflict or sign_target not in {"+", "-"}:
        return "unknown"
    if sign_effector not in {"+", "-"}:
        return "unknown"
    return "+" if sign_target == sign_effector else "-"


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


# ---------------------------------------------------------------------------
# Alias de efectores
# ---------------------------------------------------------------------------
class EffectorAliases:
    """Resuelve alias de metabolito contra una tabla ChEBI local.

    No descarga nada. Si la tabla falta, sigue funcionando con los alias
    explícitos y conserva la grafía de la fuente.
    """

    def __init__(self, chebi_path: Path | None = None) -> None:
        self.by_name: dict[str, tuple[str, str]] = {}
        self.present = False
        self.n_rows = 0
        self.path = chebi_path
        if chebi_path is None or not Path(chebi_path).exists():
            return
        self.present = True
        for line in Path(chebi_path).read_text(
                encoding="utf-8", errors="replace").splitlines():
            if not line.strip():
                continue
            parts = line.split("\t", 1)
            if len(parts) != 2:
                continue
            chebi_id, raw_name = parts[0].strip(), _clean(parts[1])
            if not chebi_id or not raw_name:
                continue
            self.n_rows += 1
            self.by_name.setdefault(raw_name.casefold(), (chebi_id, raw_name))

    def resolve(self, raw: Any) -> dict[str, str]:
        """Devuelve ``display``, ``key``, ``via`` y ``chebi_id``."""
        clean = _clean(raw)
        if not clean:
            return {"display": "", "key": "", "via": "", "chebi_id": ""}
        compact = _compact(clean)
        if compact in EXPLICIT_EFFECTOR_ALIASES:
            display = EXPLICIT_EFFECTOR_ALIASES[compact]
            via = "explicit_alias"
            chebi_id = ""
            for candidate in (display, clean):
                hit = self.by_name.get(_clean(candidate).casefold())
                if hit:
                    chebi_id = hit[0]
                    break
            return {"display": display, "key": _compact(display),
                    "via": via, "chebi_id": chebi_id}
        hit = self.by_name.get(clean.casefold())
        if hit:
            return {"display": hit[1], "key": _compact(hit[1]),
                    "via": "chebi", "chebi_id": hit[0]}
        return {"display": clean, "key": compact, "via": "verbatim",
                "chebi_id": ""}

    def describe(self) -> dict[str, Any]:
        return {
            "path": str(self.path) if self.path else "",
            "present": self.present,
            "n_rows": self.n_rows,
            "n_names": len(self.by_name),
            "explicit_aliases": dict(sorted(
                EXPLICIT_EFFECTOR_ALIASES.items())),
        }


# ---------------------------------------------------------------------------
# Entradas
# ---------------------------------------------------------------------------
def _input_paths(out_root: Path, data_root: Path,
                 genome: str) -> dict[str, Path]:
    return {
        "regulon": data_root / "regulation" / genome / "regulon.json",
        "effector_consensus": (out_root / "effector_consensus" / genome /
                               "tf_effector_edges.tsv"),
        "functional_prior": (out_root / "functional_prior" / genome /
                             "functional_prior.tsv"),
        "tf_ligand_evidence": (out_root / "tf_ligand_evidence" / genome /
                               "tf_ligand_edges.tsv"),
        "chebi": data_root / "metabolism" / "tsv" / "chebiId_name.tsv",
    }


def _load_regulon(path: Path, warnings: list[str]) -> dict[str, Any]:
    info: dict[str, Any] = {"path": str(path), "present": path.exists(),
                            "n_rows": 0, "n_used": 0}
    by_tf: dict[str, dict[str, Any]] = {}
    if not path.exists():
        warnings.append(
            "No existe regulon.json: sign_target queda unknown; no se "
            "inventan aristas TF->operón.")
        return {"by_tf": by_tf, "info": info}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        warnings.append(f"regulon.json ilegible: {exc}")
        info["present"] = False
        return {"by_tf": by_tf, "info": info}
    edges = payload.get("edges") if isinstance(payload, dict) else payload
    if not isinstance(edges, list):
        warnings.append("regulon.json no contiene una lista de edges.")
        return {"by_tf": by_tf, "info": info}
    info["n_rows"] = len(edges)
    for edge in edges:
        if not isinstance(edge, Mapping):
            continue
        tf = _first(edge, "tf", "regulator", "factor")
        key = _tf_key(tf)
        if not key:
            continue
        raw_sign = _clean(edge.get("sign"))
        sign = _norm_sign(raw_sign)
        record = by_tf.setdefault(key, {
            "tf": tf,
            "signs": Counter(),
            "ignored_signs": Counter(),
            "sources": set(),
            "statuses": set(),
            "targets": [],
            "evidence": [],
            "n_edges": 0,
        })
        record["n_edges"] += 1
        record["sources"].add(_first(edge, "source", "fuente", "source_db"))
        status = _first(edge, "status", "estado")
        if status:
            record["statuses"].add(status)
        target = _first(edge, "target_operon", "operon", "target",
                        "target_label", "target_gene")
        if target:
            record["targets"].append(target)
        note = _first(edge, "evidence", "evidencia")
        if note:
            record["evidence"].append(note)
        if sign:
            record["signs"][sign] += 1
            info["n_used"] += 1
        elif raw_sign:
            record["ignored_signs"][raw_sign.casefold()] += 1
    return {"by_tf": by_tf, "info": info}


def _parse_consensus_evidence(evidence: str, effector: str,
                              raw_effector: str = "") -> dict[str, Any]:
    """Extrae semántica del texto de ``effector_consensus``.

    ``regulation=...`` se marca como regulación del target: se conserva como
    evidencia, pero no se reutiliza como ``sign_effector``. Se compara el
    efector crudo y el canónico: ``cyclic-AMP`` casa con la conformación
    ``CRP-cyclic-AMP`` aunque su alias canónico sea ``3',5'-cyclic AMP``.
    """
    regulations: list[str] = []
    conformations: list[str] = []
    active_signals: list[str] = []
    notes: list[str] = []
    effector_keys = {_compact(effector), _compact(raw_effector)}
    effector_keys.discard("")
    for match in _REGULATION_RE.finditer(evidence or ""):
        token = _clean(match.group(1))
        if token:
            regulations.append(token)
    for match in _ACTIVE_CONFORMATION_RE.finditer(evidence or ""):
        conformation = _clean(match.group(1))
        if not conformation:
            continue
        conformations.append(conformation)
        conf_key = _compact(conformation)
        if not any(eff_key in conf_key for eff_key in effector_keys):
            continue
        if _INACTIVE_RE.search(conformation):
            active_signals.append("-")
            notes.append("active_conformation=inactiva")
        elif _ACTIVE_RE.search(conformation):
            active_signals.append("+")
            notes.append("active_conformation=forma_activa")
        else:
            active_signals.append("+")
            notes.append("active_conformation=complejo_mencionado")
    return {
        "regulations": _unique(regulations),
        "conformations": _unique(conformations),
        "active_signals": _unique(active_signals),
        "notes": _unique(notes),
    }


def _load_effector_consensus(path: Path, warnings: list[str],
                             aliases: EffectorAliases) -> dict[str, Any]:
    info: dict[str, Any] = {"path": str(path), "present": path.exists(),
                            "n_rows": 0, "n_used": 0, "n_alias_merges": 0,
                            "n_rejected_regulation_signs": 0}
    alias_merges: set[str] = set()
    groups: dict[tuple[str, str], dict[str, Any]] = {}
    if not path.exists():
        warnings.append(
            "No existe tf_effector_edges.tsv: solo se normalizará sign_target.")
        return {"groups": groups, "info": info, "tf_display": {}}
    rows = read_tsv(path)
    info["n_rows"] = len(rows)
    tf_display: dict[str, str] = {}
    for row in rows:
        tf = _first(row, *_TF_COLUMNS)
        key = _tf_key(tf)
        if not key:
            continue
        tf_display.setdefault(key, tf)
        raw_effector = _first(row, *_EFFECTOR_COLUMNS)
        resolved = aliases.resolve(raw_effector)
        if not resolved["key"]:
            continue
        eff_key = resolved["key"]
        sign = _norm_sign(_first(row, "sign", "signo", "effect", "efecto"))
        evidence = _first(row, *_EVIDENCE_COLUMNS)
        parsed = _parse_consensus_evidence(evidence, resolved["display"],
                                           raw_effector)
        source = _first(row, *_SOURCE_COLUMNS)
        claim = _first(row, *_CLAIM_COLUMNS)
        status = _first(row, *_STATUS_COLUMNS)
        conflict = _first(row, "conflict", "conflicto").casefold() == "yes"
        group = groups.setdefault((key, eff_key), {
            "tf": tf,
            "effector": resolved["display"],
            "effector_key": eff_key,
            "rows": [],
            "aliases": set(),
            "sources": set(),
            "claims": set(),
            "statuses": set(),
            "consensus_conflict": False,
            "active_signals": [],
            "regulations": [],
            "conformations": [],
            "evidence_notes": [],
            "via": set(),
            "chebi_ids": set(),
        })
        group["rows"].append({
            "tf": tf,
            "effector": raw_effector,
            "resolved": resolved["display"],
            "sign": sign,
            "source": source,
            "claim": claim,
            "status": status,
            "conflict": conflict,
            "parsed": parsed,
        })
        if _compact(raw_effector) != eff_key:
            transform = f"{_clean(raw_effector)}->{resolved['display']}"
            group["aliases"].add(transform)
            if resolved["via"] == "explicit_alias":
                alias_merges.add(transform)
        if resolved["via"]:
            group["via"].add(resolved["via"])
        if resolved["chebi_id"]:
            group["chebi_ids"].add(resolved["chebi_id"])
        for source_item in _unique(_SPLIT_RE.split(source)):
            group["sources"].add(source_item)
        if claim:
            group["claims"].add(claim)
        if status:
            group["statuses"].add(status)
        if conflict:
            group["consensus_conflict"] = True
        group["active_signals"].extend(parsed["active_signals"])
        group["regulations"].extend(parsed["regulations"])
        group["conformations"].extend(parsed["conformations"])
        group["evidence_notes"].extend(parsed["notes"])
        if parsed["regulations"]:
            info["n_rejected_regulation_signs"] += 1
        info["n_used"] += 1
    # ``_unique`` sobre listas al final.
    for group in groups.values():
        group["active_signals"] = _unique(group["active_signals"])
        group["regulations"] = _unique(group["regulations"])
        group["conformations"] = _unique(group["conformations"])
        group["evidence_notes"] = _unique(group["evidence_notes"])
    info["n_alias_merges"] = len(alias_merges)
    info["alias_examples"] = sorted(alias_merges)
    return {"groups": groups, "info": info, "tf_display": tf_display}


def _prior_sign_from_mechanism(role: str, mechanism: str) -> str:
    """Deduce un signo solo si la fuente declara el mecanismo explícitamente."""
    relation = _clean(mechanism).casefold()
    if not relation:
        return ""
    if relation in {"corepressor", "co-repressor", "corepresor"}:
        return "+" if role in {"repressor", "dual"} else ""
    if relation in {"coactivator", "co-activator", "coactivador", "agonist",
                    "agonista"}:
        return "+" if role in {"activator", "dual"} else ""
    if relation in {"inhibitor", "inhibidor", "antagonist", "antagonista"}:
        return "-"
    if relation in {"inducer", "inductor"}:
        if role == "repressor":
            return "-"
        if role in {"activator", "dual"}:
            return "+"
    return ""


def _load_functional_prior(path: Path, warnings: list[str],
                           aliases: EffectorAliases,
                           genome: str) -> dict[str, Any]:
    info: dict[str, Any] = {"path": str(path), "present": path.exists(),
                            "n_rows": 0, "n_used": 0, "n_sign_effector": 0,
                            "n_other_genome": 0}
    records: list[dict[str, Any]] = []
    if not path.exists():
        return {"records": records, "info": info}
    rows = read_tsv(path)
    info["n_rows"] = len(rows)
    for row in rows:
        row_genome = _first(row, "genome", "genoma")
        if row_genome and row_genome not in {genome, "__catalog__", "all",
                                             "catalog"}:
            info["n_other_genome"] += 1
            continue
        tf = _first(row, *_TF_COLUMNS)
        key = _tf_key(tf)
        if not key:
            continue
        raw_effector = _first(row, *_EFFECTOR_COLUMNS)
        resolved = aliases.resolve(raw_effector)
        if not resolved["key"]:
            continue
        role = _norm_role(_first(row, *_ROLE_COLUMNS))
        has_explicit_sign = any(
            key in row for key in _SIGN_EFFECTOR_COLUMNS)
        if has_explicit_sign:
            sign_effector = _norm_sign(
                _first(row, *_SIGN_EFFECTOR_COLUMNS))
        elif _first(row, *_SIGN_TARGET_COLUMNS):
            # Un ``sign`` genérico junto a ``sign_target`` es ambiguo: no se
            # reutiliza como signo del efector.
            sign_effector = ""
        else:
            sign_effector = _norm_sign(_first(row, "sign", "signo"))
        mechanism = _first(row, *_MECHANISM_COLUMNS)
        if not sign_effector and role and mechanism:
            sign_effector = _prior_sign_from_mechanism(role, mechanism)
        sign_target = _norm_sign(_first(row, *_SIGN_TARGET_COLUMNS))
        record = {
            "tf": tf,
            "tf_key": key,
            "effector": resolved["display"],
            "effector_key": resolved["key"],
            "role": role,
            "sign_effector": sign_effector,
            "sign_target": sign_target,
            "mechanism": mechanism,
            "source": _first(row, *_SOURCE_COLUMNS) or "functional_prior",
            "evidence": _first(row, *_EVIDENCE_COLUMNS),
            "claim_level": _first(row, *_CLAIM_COLUMNS) or "normalized_prior",
            "status": _first(row, *_STATUS_COLUMNS) or "soft",
            "builtin": False,
            "aliases": (f"{_clean(raw_effector)}->{resolved['display']}"
                        if _compact(raw_effector) != resolved["key"] else ""),
            "chebi_id": resolved["chebi_id"],
        }
        records.append(record)
        info["n_used"] += 1
        if sign_effector:
            info["n_sign_effector"] += 1
    return {"records": records, "info": info}


def _builtin_prior_records() -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for prior in BUILTIN_FUNCTIONAL_PRIORS:
        eff_display = _clean(prior["effector"])
        records.append({
            "tf": prior["tf"],
            "tf_key": _tf_key(prior["tf"]),
            "effector": eff_display,
            "effector_key": _compact(eff_display),
            "effector_keys": set(prior["effector_keys"]),
            "role": prior["role"],
            "sign_effector": prior["sign_effector"],
            "sign_target": "",
            "mechanism": "corepressor" if prior["role"] == "repressor"
                          else "coactivator",
            "source": prior["source"],
            "evidence": prior["evidence"],
            "claim_level": "normalized_prior",
            "status": "soft",
            "builtin": True,
            "aliases": "",
            "chebi_id": "",
        })
    return records


def _load_ligand_evidence(path: Path, warnings: list[str],
                          aliases: EffectorAliases) -> dict[str, Any]:
    info: dict[str, Any] = {"path": str(path), "present": path.exists(),
                            "n_rows": 0, "n_used": 0, "n_ligands": 0}
    by_pair: dict[tuple[str, str], dict[str, Any]] = {}
    if not path.exists():
        return {"by_pair": by_pair, "info": info}
    rows = read_tsv(path)
    info["n_rows"] = len(rows)
    for row in rows:
        tf = _first(row, *_TF_COLUMNS)
        key = _tf_key(tf)
        if not key:
            continue
        raw_ligand = _first(row, "ligand", "ligando", *_EFFECTOR_COLUMNS)
        if not raw_ligand:
            continue
        for piece in _SPLIT_RE.split(raw_ligand):
            resolved = aliases.resolve(piece)
            if not resolved["key"]:
                continue
            pair = (key, resolved["key"])
            status = _first(row, *_STATUS_COLUMNS)
            claim = _first(row, *_CLAIM_COLUMNS)
            entry = by_pair.get(pair)
            if entry is None:
                by_pair[pair] = {
                    "tf": tf,
                    "effector": resolved["display"],
                    "effector_key": resolved["key"],
                    "ligand": _clean(piece),
                    "status": status,
                    "claim_level": claim,
                    "source": _first(row, *_SOURCE_COLUMNS) or "tf_ligand_evidence",
                    "evidence": _first(row, *_EVIDENCE_COLUMNS),
                }
                info["n_ligands"] += 1
            elif status.casefold() == "ligand_candidate" and \
                    entry["status"].casefold() != "ligand_candidate":
                entry["status"] = status
                entry["claim_level"] = claim
            info["n_used"] += 1
    return {"by_pair": by_pair, "info": info}


# ---------------------------------------------------------------------------
# Construcción
# ---------------------------------------------------------------------------
def _target_summary(record: Mapping[str, Any]) -> dict[str, Any]:
    signs: Counter = record.get("signs", Counter())
    plus, minus = signs.get("+", 0), signs.get("-", 0)
    sign = ""
    if plus and not minus:
        sign = "+"
    elif minus and not plus:
        sign = "-"
    conflict = bool(plus and minus)
    role = _role_from_sign(sign)
    return {
        "sign": sign or "unknown",
        "plus": plus,
        "minus": minus,
        "conflict": conflict,
        "role": role,
    }


def _prior_applies(prior: Mapping[str, Any], effector_key: str) -> bool:
    keys = prior.get("effector_keys")
    if keys:
        return effector_key in keys
    return effector_key == prior.get("effector_key")


def _resolve_effector_sign(group: Mapping[str, Any],
                           prior_records: list[dict[str, Any]],
                           conflict_notes: list[str]) -> dict[str, Any]:
    candidates: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for signal in group.get("active_signals", []):
        if signal in {"+", "-"}:
            candidates[signal].append({
                "kind": "active_conformation",
                "source": "effector_consensus",
                "evidence": "active_conformation",
            })
    for prior in prior_records:
        sign = _norm_sign(prior.get("sign_effector"))
        if sign:
            candidates[sign].append({
                "kind": "functional_prior",
                "source": prior.get("source") or "functional_prior",
                "evidence": prior.get("evidence") or "",
                "builtin": bool(prior.get("builtin")),
                "claim_level": prior.get("claim_level") or "",
            })
    if not candidates:
        return {"sign": "", "conflict": False, "candidates": {},
                "normalized_prior": False}
    if len(candidates) > 1:
        conflict_notes.append(
            "sign_effector en conflicto: "
            + " vs ".join(sorted(candidates)))
        return {"sign": "", "conflict": True,
                "candidates": {k: v for k, v in candidates.items()},
                "normalized_prior": False}
    sign = next(iter(candidates))
    evidence_items = candidates[sign]
    # Un prior builtin solo no basta para claim normalized_prior: se marca
    # soft. Si ``active_conformation`` o un prior externo lo sostiene, sube.
    normalized_prior = any(
        item["kind"] != "functional_prior" or not item.get("builtin")
        for item in evidence_items)
    return {"sign": sign, "conflict": False, "candidates": dict(candidates),
            "normalized_prior": normalized_prior,
            "evidence_items": evidence_items}


def _row_evidence(parts: Iterable[str], limit: int = 2400) -> str:
    text = " | ".join(_short(part, 360) for part in parts if _text(part))
    return _short(text, limit)


def build(out_root: Path, genome: str, data_root: Path, *,
          include_no_effector: bool = True,
          use_functional_prior: bool = True,
          use_builtin_prior: bool = True,
          use_ligand_evidence: bool = True,
          include_binding_only: bool = False) -> dict[str, Any]:
    """Construye ``tf_sign_normalization.tsv`` y su resumen, sin escribir."""
    if (not genome or "/" in genome or "\\" in genome
            or genome in {".", ".."}):
        raise ValueError(f"genoma inválido: {genome!r}")
    out_root = Path(out_root)
    data_root = Path(data_root)
    warnings: list[str] = []
    paths = _input_paths(out_root, data_root, genome)
    aliases = EffectorAliases(paths["chebi"] if paths["chebi"].exists() else None)

    regulon = _load_regulon(paths["regulon"], warnings)
    consensus = _load_effector_consensus(paths["effector_consensus"],
                                         warnings, aliases)
    prior = _load_functional_prior(paths["functional_prior"], warnings,
                                   aliases, genome) if use_functional_prior \
        else {"records": [], "info": {"path": str(paths["functional_prior"]),
                                      "present": False, "n_rows": 0,
                                      "n_used": 0}}
    ligand = _load_ligand_evidence(paths["tf_ligand_evidence"], warnings,
                                   aliases) if use_ligand_evidence \
        else {"by_pair": {}, "info": {"path": str(paths["tf_ligand_evidence"]),
                                      "present": False, "n_rows": 0,
                                      "n_used": 0}}
    builtin = _builtin_prior_records() if use_builtin_prior else []
    if (not regulon["info"]["present"]
            and not consensus["info"]["present"]
            and not prior["info"]["present"]):
        raise FileNotFoundError(
            "No hay entradas para normalizar: se esperaba "
            "data/regulation/<genoma>/regulon.json, "
            "out/effector_consensus/<genoma>/tf_effector_edges.tsv o "
            "out/functional_prior/<genoma>/functional_prior.tsv.")

    tf_display: dict[str, str] = {}
    for key, record in regulon["by_tf"].items():
        tf_display.setdefault(key, record["tf"])
    for key, name in consensus["tf_display"].items():
        tf_display.setdefault(key, name)
    for record in prior["records"]:
        tf_display.setdefault(record["tf_key"], record["tf"])
    for record in builtin:
        tf_display.setdefault(record["tf_key"], record["tf"])
    for (key, _), entry in ligand["by_pair"].items():
        tf_display.setdefault(key, entry["tf"])

    # Prior por TF/efector, agrupado por clave de efector canónica.
    prior_target_by_tf: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for record in list(prior["records"]) + list(builtin):
        if record.get("sign_target"):
            prior_target_by_tf[record["tf_key"]].append(record)

    # Grupos: (tf_key, effector_key).
    groups: dict[tuple[str, str], dict[str, Any]] = dict(consensus["groups"])
    # Un prior puede señalar un par que el consenso no publicó.
    for record in prior["records"]:
        pair = (record["tf_key"], record["effector_key"])
        if pair not in groups:
            groups[pair] = {
                "tf": record["tf"],
                "effector": record["effector"],
                "effector_key": record["effector_key"],
                "rows": [],
                "aliases": set(),
                "sources": set(),
                "claims": set(),
                "statuses": set(),
                "consensus_conflict": False,
                "active_signals": [],
                "regulations": [],
                "conformations": [],
                "evidence_notes": [],
                "via": {"functional_prior"},
                "chebi_ids": set(),
            }
    # Ligandos: solo crean fila si ``include_binding_only``.
    for (tf_key, eff_key), entry in ligand["by_pair"].items():
        pair = (tf_key, eff_key)
        if pair in groups:
            continue
        if not include_binding_only:
            continue
        groups[pair] = {
            "tf": entry["tf"],
            "effector": entry["effector"],
            "effector_key": eff_key,
            "rows": [],
            "aliases": set(),
            "sources": {"tf_ligand_evidence"},
            "claims": {entry.get("claim_level", "")} - {""},
            "statuses": {entry.get("status", "")} - {""},
            "consensus_conflict": False,
            "active_signals": [],
            "regulations": [],
            "conformations": [],
            "evidence_notes": [],
            "via": {"tf_ligand_evidence"},
            "chebi_ids": set(),
            "ligand_only": True,
        }

    # TFs sin efector (solo regulón) y TFs sin regulón (solo efector).
    handled_tfs = {key for key, _ in groups}
    rows_out: list[dict[str, str]] = []
    n_target_conflicts = 0
    n_effector_sign_conflicts = 0
    n_consensus_conflict_rows = 0
    n_target_prior_only_rows = 0
    n_rejected_regulation = consensus["info"].get(
        "n_rejected_regulation_signs", 0)
    n_alias_merges = consensus["info"].get("n_alias_merges", 0)

    def _target_for(tf_key: str) -> dict[str, Any]:
        record = regulon["by_tf"].get(tf_key)
        if record is None:
            base = {"sign": "unknown", "plus": 0, "minus": 0,
                    "conflict": False, "role": "", "sources": set()}
        else:
            base = {**_target_summary(record), "sources": set()}
            if base["sign"] in {"+", "-"}:
                base["sources"].add("regulon")
        prior_targets = prior_target_by_tf.get(tf_key, [])
        prior_signs = {_norm_sign(p.get("sign_target")) for p in prior_targets}
        prior_signs.discard("")
        if prior_signs:
            if len(prior_signs) > 1:
                base = {**base, "sign": "unknown", "conflict": True,
                        "role": ""}
            elif base["sign"] == "unknown":
                base = {**base, "sign": next(iter(prior_signs)),
                        "role": _role_from_sign(next(iter(prior_signs)))}
                base["sources"].add("functional_prior")
            elif base["sign"] != next(iter(prior_signs)):
                base = {**base, "sign": "unknown", "conflict": True,
                        "role": ""}
            else:
                base["sources"].add("functional_prior")
        return base

    def _target_evidence(tf_key: str) -> tuple[str, str]:
        record = regulon["by_tf"].get(tf_key)
        prior_targets = prior_target_by_tf.get(tf_key, [])
        parts: list[str] = []
        sources: set[str] = set()
        if record is not None:
            signs = record["signs"]
            ignored = record["ignored_signs"]
            targets = _unique(record["targets"])
            target_text = ",".join(targets[:3])
            if len(targets) > 3:
                target_text += f",+{len(targets) - 3}"
            parts.append(
                "regulon["
                f"edges={record['n_edges']};plus={signs.get('+', 0)};"
                f"minus={signs.get('-', 0)};"
                f"ignored={dict(ignored) or '-'};"
                f"sources={_join_unique(record['sources']) or '-'};"
                f"status={_join_unique(record['statuses']) or '-'};"
                f"targets={target_text or '-'}]")
            sources.add("regulon")
        for prior_record in prior_targets:
            parts.append(
                "functional_prior["
                f"source={prior_record.get('source') or 'none'};"
                f"sign_target={prior_record.get('sign_target') or 'none'};"
                f"target_source=soft_prior;"
                f"builtin={prior_record.get('builtin')}]")
            sources.add("functional_prior")
        return " | ".join(parts), ";".join(sorted(sources))

    def _consensus_evidence(group: Mapping[str, Any]) -> tuple[str, str]:
        parts: list[str] = []
        sources: set[str] = set()
        for index, row in enumerate(group.get("rows", [])):
            if index >= 3:
                parts.append(f"consensus[...+{len(group['rows']) - 3} filas]")
                break
            parsed = row.get("parsed", {})
            regs = parsed.get("regulations", [])
            conff = parsed.get("conformations", [])
            signals = parsed.get("active_signals", [])
            notes = parsed.get("notes", [])
            if signals:
                semantics = "active_conformation"
            elif regs:
                semantics = "target_regulation(rejected)"
            else:
                semantics = "no_sign"
            if signals:
                active_text = ",".join(signals) + "(" + ";".join(notes) + ")"
            elif conff:
                active_text = "mencionada_sin_efector"
            else:
                active_text = "none"
            parts.append(
                "consensus["
                f"tf={row.get('tf')};effector={row.get('effector')};"
                f"sign={row.get('sign') or 'none'};"
                f"semantics={semantics};"
                f"source={row.get('source') or 'none'};"
                f"claim={row.get('claim') or 'none'};"
                f"status={row.get('status') or 'none'};"
                f"conflict={'yes' if row.get('conflict') else 'no'};"
                f"regulation={','.join(regs) or 'none'};"
                f"active={active_text}]")
            if row.get("source"):
                sources.add(row["source"])
        for extra in group.get("evidence_notes", []):
            parts.append(f"consensus_note[{extra}]")
        if group.get("consensus_conflict"):
            parts.append("consensus_conflict[yes]")
        if group.get("rows"):
            sources.add("effector_consensus")
        return " | ".join(parts), ";".join(sorted(sources))

    def _prior_evidence(prior_records: list[dict[str, Any]]) -> tuple[str, str]:
        parts: list[str] = []
        sources: set[str] = set()
        for record in prior_records:
            parts.append(
                "functional_prior["
                f"builtin={'yes' if record.get('builtin') else 'no'};"
                f"source={record.get('source') or 'none'};"
                f"role={record.get('role') or 'none'};"
                f"sign_effector={record.get('sign_effector') or 'none'};"
                f"mechanism={record.get('mechanism') or 'none'};"
                f"note={_short(record.get('evidence') or 'none', 120)}]")
            sources.add("functional_prior")
        return " | ".join(parts), ";".join(sorted(sources))

    def _ligand_evidence(pair: tuple[str, str]) -> tuple[str, str]:
        entry = ligand["by_pair"].get(pair)
        if not entry:
            return "", ""
        return (
            "tf_ligand_evidence["
            f"ligand={entry.get('ligand') or '-'};"
            f"status={entry.get('status') or '-'};"
            f"claim={entry.get('claim_level') or '-'};"
            f"note={_short(entry.get('evidence') or '-', 100)}]",
            "tf_ligand_evidence")

    def _alias_evidence(group: Mapping[str, Any],
                        prior_records: list[dict[str, Any]]) -> str:
        pieces: list[str] = list(group.get("aliases", []))
        for record in prior_records:
            if record.get("aliases"):
                pieces.append(record["aliases"])
        for chebi_id in sorted(group.get("chebi_ids", [])):
            pieces.append(f"chebi={chebi_id}")
        return " | ".join(
            f"alias[{piece}]" for piece in _unique(pieces)) if pieces else ""

    def _row_for(tf_key: str, group: Mapping[str, Any] | None) -> dict[str, str]:
        nonlocal n_target_conflicts, n_effector_sign_conflicts
        nonlocal n_consensus_conflict_rows, n_target_prior_only_rows
        tf_name = tf_display.get(tf_key, (group or {}).get("tf") or tf_key)
        target = _target_for(tf_key)
        target_sign = target["sign"]
        target_conflict = bool(target["conflict"])
        target_from_regulon = "regulon" in target.get("sources", set())
        if target_sign in {"+", "-"} and not target_from_regulon:
            n_target_prior_only_rows += 1
        if target_conflict:
            n_target_conflicts += 1
        conflict_notes: list[str] = []
        if target_conflict:
            conflict_notes.append("sign_target en conflicto (+ y -)")

        effector = ""
        eff_key = ""
        group = group or {}
        if group:
            effector = group.get("effector") or ""
            eff_key = group.get("effector_key") or ""
        prior_records: list[dict[str, Any]] = []
        if group:
            for record in list(prior["records"]) + list(builtin):
                if record["tf_key"] != tf_key:
                    continue
                if _prior_applies(record, eff_key):
                    prior_records.append(record)

        eff_resolution = {"sign": "", "conflict": False,
                          "normalized_prior": False,
                          "evidence_items": []}
        if group:
            eff_resolution = _resolve_effector_sign(
                group, prior_records, conflict_notes)
        sign_effector = eff_resolution.get("sign") or "unknown"
        eff_conflict = bool(eff_resolution.get("conflict"))
        if eff_conflict:
            n_effector_sign_conflicts += 1

        # Rol declarado vs. sign_target: si choca, no se fuerza el ciclo.
        declared_roles = _unique(
            _norm_role(record.get("role")) for record in prior_records)
        declared = next((role for role in declared_roles
                         if role in {"activator", "repressor"}), "")
        if (declared and target_sign in {"+", "-"}
                and declared != _role_from_sign(target_sign)
                and "dual" not in declared_roles):
            conflict_notes.append(
                f"role={declared} vs sign_target={target_sign}")
            if not eff_conflict:
                eff_conflict = True

        # ``effector_consensus`` puede marcar conflicto por alias o por
        # regulation del target. Esos signos no son ``sign_effector``; se
        # conservan como evidencia y se cuentan aparte, sin heredar el
        # conflicto de una semántica distinta.
        if group.get("consensus_conflict"):
            n_consensus_conflict_rows += 1
        conflict = bool(conflict_notes or target_conflict or eff_conflict)
        cycle = _cycle_sign(target_sign, sign_effector, conflict)

        if not effector:
            status = "no_effector"
        elif conflict:
            status = "conflict"
        elif target_sign in {"+", "-"} and sign_effector in {"+", "-"}:
            status = "normalized"
        elif group.get("ligand_only"):
            status = "binding_only"
        else:
            status = "partial"

        if conflict or status in {"no_effector", "binding_only"}:
            claim_level = "soft"
        elif (target_sign in {"+", "-"} and sign_effector in {"+", "-"}
              and target_from_regulon
              and eff_resolution.get("normalized_prior")):
            claim_level = "normalized_prior"
        else:
            claim_level = "soft"

        evidence_parts: list[str] = []
        sources: set[str] = set()
        target_note, target_sources = _target_evidence(tf_key)
        if target_note:
            evidence_parts.append(target_note)
            sources.update(filter(None, target_sources.split(";")))
        if group:
            cons_note, cons_sources = _consensus_evidence(group)
            if cons_note:
                evidence_parts.append(cons_note)
                for source in cons_sources.split(";"):
                    if source in {"effector_consensus"}:
                        sources.add(source)
            prior_note, prior_sources = _prior_evidence(prior_records)
            if prior_note:
                evidence_parts.append(prior_note)
                sources.add("functional_prior")
            ligand_note, ligand_source = _ligand_evidence((tf_key, eff_key))
            if ligand_note:
                evidence_parts.append(ligand_note)
                sources.add(ligand_source)
            alias_note = _alias_evidence(group, prior_records)
            if alias_note:
                evidence_parts.append(alias_note)
        for note in conflict_notes:
            evidence_parts.append(f"conflict[{note}]")
        if eff_resolution.get("evidence_items"):
            evidence_parts.append(
                "sign_effector_candidates["
                + ",".join(sorted(eff_resolution.get("candidates", {})))
                + "]")
        if status == "no_effector":
            evidence_parts.append("effector[none]")

        return {
            "genome": genome,
            "tf": tf_name,
            "effector": effector,
            "sign_target": target_sign,
            "sign_effector": sign_effector,
            "cycle_sign": cycle,
            "sign_semantics": SIGN_SEMANTICS,
            "sources": ";".join(sorted(sources)),
            "conflict": "yes" if conflict else "no",
            "evidence": _row_evidence(evidence_parts),
            "claim_level": claim_level,
            "status": status,
        }

    # Una fila por (TF, efector). Si no hay efector y se pide, una fila vacía.
    for (tf_key, _eff_key), group in sorted(groups.items()):
        rows_out.append(_row_for(tf_key, group))
    if include_no_effector:
        for tf_key in sorted(set(regulon["by_tf"]) - handled_tfs):
            rows_out.append(_row_for(tf_key, None))

    rows_out.sort(key=lambda row: (_tf_key(row["tf"]),
                                   _compact(row["effector"])))
    n_tfs = len({_tf_key(row["tf"]) for row in rows_out})
    status_counts = Counter(row["status"] for row in rows_out)
    claim_counts = Counter(row["claim_level"] for row in rows_out)
    target_counts = Counter(row["sign_target"] for row in rows_out)
    effector_counts = Counter(row["sign_effector"] for row in rows_out)
    cycle_counts = Counter(row["cycle_sign"] for row in rows_out)

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "generated_at": datetime.now(timezone.utc).isoformat(
            timespec="seconds"),
        "n_tfs": n_tfs,
        "n_rows": len(rows_out),
        "n_normalized": status_counts.get("normalized", 0),
        "n_partial": status_counts.get("partial", 0),
        "n_conflict": status_counts.get("conflict", 0),
        "n_no_effector": status_counts.get("no_effector", 0),
        "n_binding_only": status_counts.get("binding_only", 0),
        "n_alias_merges": n_alias_merges,
        "n_rejected_regulation_signs": n_rejected_regulation,
        "n_target_conflict_rows": n_target_conflicts,
        "n_effector_sign_conflict_rows": n_effector_sign_conflicts,
        "n_consensus_conflict_rows": n_consensus_conflict_rows,
        "n_target_prior_only_rows": n_target_prior_only_rows,
        "by_status": dict(sorted(status_counts.items())),
        "by_claim_level": dict(sorted(claim_counts.items())),
        "by_sign_target": dict(sorted(target_counts.items())),
        "by_sign_effector": dict(sorted(effector_counts.items())),
        "by_cycle_sign": dict(sorted(cycle_counts.items())),
        "inputs": {
            "regulon": regulon["info"],
            "effector_consensus": consensus["info"],
            "functional_prior": prior["info"],
            "tf_ligand_evidence": ligand["info"],
            "chebi": aliases.describe(),
        },
        "options": {
            "include_no_effector": include_no_effector,
            "use_functional_prior": use_functional_prior,
            "use_builtin_prior": use_builtin_prior,
            "use_ligand_evidence": use_ligand_evidence,
            "include_binding_only": include_binding_only,
        },
        "rules": [
            "sign_target = efecto del TF sobre el operón (+ activa, - reprime)",
            "sign_effector = efecto del efector sobre la actividad del TF "
            "(+ activa, - inhibe)",
            "regulation=repressed/activated NO se usa como sign_effector",
            "alias de efector se normaliza antes de comparar",
            "active_conformation que nombra el complejo TF-efector como forma "
            "activa sostiene sign_effector=+; 'inactiva' sostiene -",
            "functional_prior puede aportar sign_effector; el prior mínimo "
            "(TrpR/AraC) es soft y se puede desactivar",
            "si dos semánticas explícitas discrepan, sign=unknown y "
            "conflict=yes",
            "cycle_sign = sign_target * sign_effector; unknown si hay "
            "conflicto",
        ],
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "metric": "cobertura, signos resueltos y conflictos; no F1",
            "note": "No hay gold universal de semántica del signo. "
                    "normalized_prior/soft no es un lazo demostrado.",
        },
        "limitations": [
            "No crea evidencia de unión efector-TF; solo normaliza y "
            "reclasifica la evidencia existente.",
            "sign_target se agrega por TF; un regulador dual puede requerir "
            "una fila por operón (no implementado).",
            "El prior funcional mínimo (TrpR, AraC) es revisable y no cubre "
            "otros TF.",
            "No descarga ChEBI, UniProt, GO ni RegulonDB.",
        ],
        "warnings": warnings,
    }
    return {"rows": rows_out, "summary": summary, "paths": paths,
            "aliases": aliases.describe()}


# ---------------------------------------------------------------------------
# Integración con la GUI / registro
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    found = []
    for path in (
            root / "regulation",
            root / "metabolism" / "tsv" / "chebiId_name.tsv",
            root.parent / "out" / "effector_consensus"):
        if path.exists():
            found.append(str(path))
    return ModuleStatus(
        True,
        detail={
            "hint": "consume data/regulation/<genoma>/regulon.json, "
                    "out/effector_consensus, out/functional_prior y "
                    "out/tf_ligand_evidence; no recalcula fuentes",
            "found": found,
        },
    )


@credit("SRC:regulondb", "SRC:prodoric", role="curaduría regulatoria")
@credit("SRC:chebi", "SRC:uniprot", "SRC:go", role="metabolitos y anotación")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    config = dict(ctx.config or {})
    try:
        result = build(
            Path(ctx.out_root), genome, Path(ctx.data_root),
            include_no_effector=bool(config.get("include_no_effector", True)),
            use_functional_prior=bool(
                config.get("use_functional_prior", True)),
            use_builtin_prior=bool(config.get("use_builtin_prior", True)),
            use_ligand_evidence=bool(
                config.get("use_ligand_evidence", True)),
            include_binding_only=bool(
                config.get("include_binding_only", False)),
        )
    except (FileNotFoundError, ValueError, OSError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / MODULE_ID / genome
    outdir.mkdir(parents=True, exist_ok=True)
    table_path = outdir / "tf_sign_normalization.tsv"
    summary_path = outdir / "summary.json"
    write_tsv(table_path, result["rows"], OUTPUT_COLUMNS)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [table_path, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table_path, "tsv": table_path,
                 "sign_normalization": table_path,
                 "summary": summary_path, "summary_json": summary_path},
        metrics={
            "n_tfs": summary["n_tfs"],
            "n_rows": summary["n_rows"],
            "n_normalized": summary["n_normalized"],
            "n_partial": summary["n_partial"],
            "n_conflict": summary["n_conflict"],
            "n_no_effector": summary["n_no_effector"],
            "n_binding_only": summary["n_binding_only"],
            "n_alias_merges": summary["n_alias_merges"],
            "n_rejected_regulation_signs": summary[
                "n_rejected_regulation_signs"],
        },
        warnings=list(summary["warnings"]),
    )


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        out, data = root / "out", root / "data"
        genome = "g1"
        _write_json(data / "regulation" / genome / "regulon.json", {
            "genome": genome,
            "edges": [
                {"tf": "TrpR", "target_operon": "g1:op1", "target_label": "trpLEDCBA",
                 "sign": "-", "source": "documented", "status": "validated",
                 "evidence": "synthetic"},
                {"tf": "AraC", "target_operon": "g1:op2", "target_label": "araBAD",
                 "sign": "+", "source": "documented", "status": "validated",
                 "evidence": "synthetic"},
            ],
        })
        _write_text(
            out / "effector_consensus" / genome / "tf_effector_edges.tsv",
            "genome\ttf\teffector\tsign\tsource\tevidence\tclaim_level\t"
            "status\tsources\tconflict\n"
            "g1\ttrpR\tL-tryptophan\t-\tRegulonDB\t"
            "active_conformation=DNA-binding transcriptional repressor "
            "TrpR-L-tryptophan\tcurated_reference\tconsensus\t"
            "effector_curated\tno\n"
            "g1\ttrpR\tTryptophan\t+\tPRODORIC\tregulation=activated\t"
            "curated_reference\tconsensus\teffector_curated\tno\n"
            "g1\taraC\tArabinose\t-\tPRODORIC\tregulation=repressed\t"
            "curated_reference\tconsensus\teffector_curated\tno\n")
        result = build(out, genome, data)
        rows = result["rows"]
        by_tf = {row["tf"]: row for row in rows}
        assert by_tf["TrpR"]["sign_target"] == "-", by_tf["TrpR"]
        assert by_tf["TrpR"]["sign_effector"] == "+", by_tf["TrpR"]
        assert by_tf["TrpR"]["cycle_sign"] == "-", by_tf["TrpR"]
        assert by_tf["TrpR"]["effector"] == "L-tryptophan", by_tf["TrpR"]
        assert by_tf["AraC"]["sign_target"] == "+", by_tf["AraC"]
        assert by_tf["AraC"]["sign_effector"] == "+", by_tf["AraC"]
        assert by_tf["AraC"]["cycle_sign"] == "+", by_tf["AraC"]
        assert by_tf["AraC"]["conflict"] == "no", by_tf["AraC"]
        unknown = build(out, genome, data, use_builtin_prior=False)
        ara = {row["tf"]: row for row in unknown["rows"]}["AraC"]
        assert ara["sign_effector"] == "unknown", ara
        return ("sign_normalization OK: TrpR -/+ -> -, AraC +/+ -> +, "
                "alias L-tryptophan/Tryptophan, regulation no reutilizado y "
                "sin red")


def _write_text(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


def _write_json(path: Path, payload: Any) -> Path:
    return _write_text(path, json.dumps(payload, ensure_ascii=False,
                                        indent=2) + "\n")


MODULE = Module(
    id=MODULE_ID,
    name="Normalización de signos",
    summary="Separa sign_target (TF->operón) de sign_effector "
            "(efector->TF), normaliza alias y conserva conflictos sin forzar "
            "biología.",
    order=41,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    options=(
        Option("include_no_effector", "Incluir TF sin efector", "bool", True,
               help="Emite una fila con effector vacío para cada TF del "
                    "regulón que no tenga efector en las fuentes."),
        Option("use_functional_prior", "Usar functional_prior", "bool", True,
               help="Lee out/functional_prior/<genoma>/functional_prior.tsv "
                    "si existe."),
        Option("use_builtin_prior", "Usar prior funcional mínimo", "bool",
               True,
               help="Aplica la anotación funcional revisable de TrpR y AraC. "
                    "Desactivarla deja AraC en unknown si no hay otra "
                    "evidencia."),
        Option("use_ligand_evidence", "Usar evidencia de ligando", "bool",
               True,
               help="Adjunta tf_ligand_evidence como apoyo de identidad; no "
                    "lo convierte en signo."),
        Option("include_binding_only", "Incluir solo unión", "bool", False,
               help="Emite filas para pares TF-ligando que solo tienen "
                    "evidencia de unión, con sign_effector unknown."),
    ),
    docs="modules/sign_normalization/README.md",
    input_kind="genome",
    run_label="Normalizar signos TF/efector",
    consumes=("regulon", "effector_consensus", "tf_ligand_evidence",
             "functional_prior", "chebi_names",),
    produces=("sign_normalization",),
    deliverable="sign_normalization",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)

__all__ = [
    "BUILTIN_FUNCTIONAL_PRIORS", "EXPLICIT_EFFECTOR_ALIASES", "MODULE",
    "MODULE_ID", "OUTPUT_COLUMNS", "SIGN_SEMANTICS", "VERSION",
    "build", "read_tsv", "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
