"""Evidencia computacional de fosforilación en factores de transcripción.

Este módulo **no demuestra fosforilación in vivo**. Emite un *prior* por
proteína: detecta dominios asociados a fosforilación (REC/CheY, HisKA, HAMP,
PAS, GAF), busca motivos de fósforo (DxxD/DD, H-box) y, cuando puede, infiere
la quinasa cognata por contexto de operón o por un prior de literatura.

Reglas de diseño:

- ``claim_level=computational_prior`` en todas las filas.
- ``status=candidate`` solo si hay un dominio aceptor y un residuo candidato;
  el resto queda ``not_checked`` (no es un negativo).
- El estado ``phosphorylated_candidate`` se escribe en la columna ``state``;
  no significa que la proteína esté fosforilada en la célula.
- No se descarga nada: HMMER solo se usa si ``hmmsearch`` y el panel local
  ``data/db/pfam/panel_domain_closure.hmm`` existen. Si no, se cae a motivos y
  anotación textual.
- No se afirma unión a ADN, regulación ni función. No se toca ningún otro
  módulo, dato ni crédito.
"""
from __future__ import annotations

import csv
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "ptm_evidence"
VERSION = "0.1.0"

CLAIM_LEVEL = "computational_prior"
STATUS_CANDIDATE = "candidate"
STATUS_NOT_CHECKED = "not_checked"
STATE_PHOSPHO = "phosphorylated_candidate"
STATE_NOT_CHECKED = "not_checked"

PTM_ASPARTATE = "phospho_aspartate"
PTM_HISTIDINE = "phospho_histidine"
PTM_SERINE = "phospho_serine"
PTM_THREONINE = "phospho_threonine"
PTM_NONE = "none"

#: Orden estable de columnas. ``state`` se añade al final para conservar el
#: contrato pedido (genome..status) y hacer explícito el estado interno.
FIELDS = (
    "genome",
    "tf",
    "protein_id",
    "ptm_type",
    "domain",
    "residue",
    "kinase",
    "condition",
    "evidence",
    "claim_level",
    "status",
    "state",
)

GENES_PATH = "regulation/{genome}/genes.tsv"
PROTEINS_PATH = "regulation/{genome}/proteins.faa"
TF_PATH = "tf_candidates/{genome}/tf_candidates.tsv"
OPERON_GENES_PATH = "regulation/{genome}/operon_genes.tsv"
FUNCTIONAL_PATH = "annotations_ab_initio/{genome}/functional.tsv"
DOMAINS_PATH = "regulatory/ptm/receiver_domains.tsv"
PANEL_HMM = "db/pfam/panel_domain_closure.hmm"

LABEL_PATHS = (
    "labels/go_mf_cc/{genome}/gene_go.tsv",
    "labels/go_bp/{genome}/gene_bp.tsv",
    "labels/gene_evidence/{genome}.tsv",
)

#: Modelos del panel local que se traducen a dominios de este módulo.
HMM_DOMAIN_MAP = {
    "Response_reg": {"domain": "REC", "pfam": "PF00072", "family": "response_regulator"},
    "HAMP": {"domain": "HAMP", "pfam": "PF00672", "family": "linker"},
    "PAS_4": {"domain": "PAS", "pfam": "PF00989", "family": "sensor"},
    "PAS_9": {"domain": "PAS", "pfam": "PF00989", "family": "sensor"},
}

#: Dominios que aceptan fosfato y el residuo esperado.
ACCEPTOR_DOMAINS = {"REC", "CheY", "HisKA"}
CONTEXT_DOMAINS = {"HAMP", "PAS", "GAF"}

#: Priors de literatura para las tres estados pedidos y algunos RR frecuentes.
#: Se usan solo si no hay una quinasa en el mismo operón o en los genes vecinos.
KINASE_PRIORS = {
    "spo0a": "KinA/KinB/KinC/KinD/KinE/KinF",
    "agra": "AgrC",
    "phop": "PhoR/PhoQ",
    "phob": "PhoR",
    "ompr": "EnvZ",
    "narl": "NarX/NarQ",
    "uvry": "BarA",
    "arca": "ArcB",
    "coma": "ComP",
    "degu": "DegS",
    "resd": "ResE",
    "chey": "CheA",
}

CONDITION_PRIORS = {
    "spo0a": "esporulación",
    "agra": "quorum sensing",
    "phop": "limitación de Mg2+/fosfato",
    "phob": "limitación de fosfato",
    "ompr": "osmolaridad",
    "narl": "nitrato/nitrito",
    "uvry": "fase estacionaria",
    "arca": "redox",
    "coma": "competencia",
    "degu": "competencia/proteasas",
    "resd": "respiración",
    "chey": "quimiotaxis",
}

#: Nombres de quinasas cognatas conocidas; se buscan en genes.tsv/operón.
COGNATE_KINASE_NAMES = {
    "phop": ("phor", "phoq"),
    "phob": ("phor",),
    "agra": ("agrc",),
    "coma": ("comp",),
    "degu": ("degs",),
    "resd": ("rese",),
    "ompr": ("envz",),
    "narl": ("narx", "narq"),
    "uvry": ("bara",),
    "arca": ("arcb",),
    "spo0a": ("kina", "kinb", "kinc", "kind", "kine", "kinf"),
}

KINASE_RE = re.compile(
    r"(sensor histidine kinase|histidine kinase|sensor kinase|"
    r"two-component sensor|HATPase|HisKA|phosphorelay sensor)", re.I)
RR_RE = re.compile(
    r"(response regulator|two-component|phosphorelay|~\s*P\b)", re.I)
HISK_RE = re.compile(
    r"(histidine kinase|sensor kinase|HisKA|HATPase|two-component sensor|"
    r"phosphorelay sensor)", re.I)
ST_KINASE_RE = re.compile(
    r"(serine[/ -]?threonine kinase|ser[/ -]?thr kinase|protein kinase|"
    r"ST kinase)", re.I)
PHOSPHO_LABEL_RE = re.compile(
    r"(phospho|kinase|response regulator|two-component|phosphorelay)", re.I)

DXXD_RE = re.compile(r"D[^D]{2}D")
DD_RE = re.compile(r"[DE][DE]")
HBOX_RE = re.compile(r"[LIVMF]{2,4}H[KR]")
HBOX_RE2 = re.compile(r"H[KR][LIVMF]{2,4}")
GAF_LIKE_RE = re.compile(r"G[^G]{1,3}G[^G]{1,4}G")
ANNOT_DOMAINS = (
    ("HAMP", re.compile(r"\bHAMP\b", re.I)),
    ("PAS", re.compile(r"\bPAS\b", re.I)),
    ("GAF", re.compile(r"\bGAF\b", re.I)),
)

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")


_OPTIONS = (
    Option(
        "use_hmmer", "Usar HMMER con el panel local", "bool", True,
        help="Ejecuta hmmsearch sobre data/db/pfam/panel_domain_closure.hmm "
             "si existe; no descarga modelos. Si falta, usa motivos.",
    ),
    Option(
        "hmmer_cpu", "Hilos CPU para HMMER", "int", 2,
        help="Solo afecta la búsqueda local de dominios.", min=1, max=8,
    ),
    Option(
        "hmmer_timeout", "Timeout HMMER (s)", "int", 180,
        help="Si se agota, se cae a la detección por motivos.", min=10,
        max=3600,
    ),
    Option(
        "use_labels", "Usar etiquetas GO locales", "bool", True,
        help="Lee data/labels/go_*/<genoma>/ y gene_evidence/<genoma>.tsv "
             "si existen; no usa red.",
    ),
    Option(
        "use_functional", "Usar functional.tsv ab initio", "bool", True,
        help="Lee data/annotations_ab_initio/<genoma>/functional.tsv si "
             "existe; solo aporta texto de evidencia.",
    ),
    Option(
        "include_not_checked", "Incluir filas not_checked", "bool", True,
        help="Si se desactiva, la tabla solo conserva candidatos; el resumen "
             "sigue contando los no comprobados.",
    ),
    Option(
        "max_tfs", "Máximo de TFs", "int", 0,
        help="0 = todos los TFs candidatos del genoma.", min=0, max=100000,
    ),
)


# ---------------------------------------------------------------------------
# Utilidades de E/S
# ---------------------------------------------------------------------------


def _clean(value: Any) -> str:
    text = str(value or "").replace("\t", " ").replace("\n", " ")
    text = text.replace("\r", " ")
    return re.sub(r"\s+", " ", text).strip()


def _clip(value: Any, limit: int = 320) -> str:
    text = _clean(value)
    return text if len(text) <= limit else text[: limit - 1] + "…"


def _lower(value: Any) -> str:
    return _clean(value).lower()


def _join_evidence(parts: Iterable[str]) -> str:
    seen: list[str] = []
    for part in parts:
        text = _clean(part).strip("; ")
        if text and text not in seen:
            seen.append(text)
    return "; ".join(seen)


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: Iterable[dict[str, Any]],
              fields: Sequence[str] = FIELDS) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fields), delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _clean(row.get(key)) for key in fields})


def read_fasta(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    name: str | None = None
    buf: list[str] = []
    if not path.exists():
        return out
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(">"):
            if name:
                out[name] = "".join(buf).upper()
            name = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return out


def _normalize_id(value: Any) -> str:
    text = _clean(value)
    if "|" in text:
        text = text.split("|")[-1]
    text = re.sub(r"_(?:transcribed|protein)$", "", text)
    return text


def _strip_uniprot(text: str) -> str:
    return re.sub(r"^sp\|[^|]+\|[^ ]+\s+", "", _clean(text))


# ---------------------------------------------------------------------------
# Tabla de dominios
# ---------------------------------------------------------------------------


def load_domains_table(path: Path) -> dict[str, dict[str, str]]:
    """Lee ``receiver_domains.tsv``; devuelve ``{}`` si no existe."""
    rows = read_tsv(path)
    out: dict[str, dict[str, str]] = {}
    for row in rows:
        domain = _clean(row.get("domain"))
        if not domain:
            continue
        out[domain] = {key: _clean(value) for key, value in row.items()}
    return out


# ---------------------------------------------------------------------------
# Patrones y motivos
# ---------------------------------------------------------------------------


def _find_dxxd(seq: str) -> list[dict[str, Any]]:
    """Devuelve motivos DxxD (D-x-x-D) en los primeros 220 aa."""
    out: list[dict[str, Any]] = []
    for match in DXXD_RE.finditer(seq.upper()[:220]):
        out.append({
            "kind": "DxxD",
            "start": match.start() + 1,
            "end": match.end(),
            "residue": f"D{match.start() + 1}",
        })
    return out


def _find_dd_patch(seq: str) -> dict[str, Any] | None:
    """Par ácido DD/DE/ED/EE en los primeros 25 aa (parche ácido).

    Si el Asp es el segundo residuo del par (p. ej. ``ED``), se reporta ese
    Asp. El motivo es una firma de dominio, no la asignación del sitio aceptor.
    """
    match = DD_RE.search(seq.upper()[:25])
    if not match:
        return None
    pair = match.group()
    if pair[0] == "D":
        residue = f"D{match.start() + 1}"
    elif pair[1] == "D":
        residue = f"D{match.start() + 2}"
    else:
        return None
    return {
        "kind": "DD",
        "start": match.start() + 1,
        "end": match.end(),
        "residue": residue,
    }


def _find_receiver_motifs(seq: str) -> list[dict[str, Any]]:
    motifs: list[dict[str, Any]] = []
    dd = _find_dd_patch(seq)
    if dd:
        motifs.append(dd)
    motifs.extend(_find_dxxd(seq))
    return motifs


def _find_hbox(seq: str) -> dict[str, Any] | None:
    """H-box laxa: hidrofóbicos + H + K/R (o H-K/R + hidrofóbicos)."""
    s = seq.upper()
    for regex in (HBOX_RE, HBOX_RE2):
        for match in regex.finditer(s):
            chunk = match.group()
            offset = chunk.find("H")
            if offset < 0:
                continue
            return {
                "kind": "H-box",
                "start": match.start() + offset + 1,
                "end": match.end(),
                "residue": f"H{match.start() + offset + 1}",
            }
    return None


def _find_st_site(seq: str) -> dict[str, Any] | None:
    """Ser/Thr cerca de K/R; solo se usa si la anotación dice quinasa S/T."""
    s = seq.upper()
    for match in re.finditer(r"[ST]", s):
        window = s[max(0, match.start() - 4): match.start() + 5]
        if "K" in window or "R" in window:
            residue = f"{match.group()}{match.start() + 1}"
            return {"kind": "S/T", "start": match.start() + 1,
                    "end": match.end(), "residue": residue}
    return None


def _rec_like(seq: str) -> bool:
    """Patrón conservador de receptor de respuesta (sin HMM).

    Exige parche ácido N-terminal, un Asp en la ventana catalítica, un Ser/Thr
    conservado y una Lys en el núcleo. Es un respaldo: no sustituye a HMMER.
    """
    s = seq.upper()
    if not 90 <= len(s) <= 450:
        return False
    if not DD_RE.search(s[:25]):
        return False
    if "D" not in s[35:90]:
        return False
    if not re.search(r"[ST]", s[55:115]):
        return False
    if "K" not in s[80:145]:
        return False
    return True


def _pick_receiver_residue(seq: str,
                           domains: Sequence[dict[str, Any]]) -> tuple[str, str]:
    """Devuelve ``(residuo, descripción_del_motivo)`` sin afirmar sitio exacto."""
    dd = _find_dd_patch(seq)
    if dd:
        return dd["residue"], f"par ácido DD {dd['start']}-{dd['end']}"
    dxxd = _find_dxxd(seq)
    for motif in dxxd:
        if motif["start"] <= 40:
            return motif["residue"], (
                f"motivo DxxD {motif['start']}-{motif['end']}")
    if dxxd:
        motif = dxxd[0]
        return motif["residue"], f"motivo DxxD {motif['start']}-{motif['end']}"
    for domain in domains:
        if domain.get("domain") not in {"REC", "CheY"}:
            continue
        start = int(domain.get("start") or 1)
        end = int(domain.get("end") or len(seq))
        window = seq.upper()[max(0, start - 1):end]
        idx = window.find("D")
        if idx >= 0:
            position = start + idx
            return f"D{position}", (
                f"Asp en ventana {start}-{end} (sin DxxD/DD)")
    for idx, char in enumerate(seq.upper()[:150]):
        if char == "D":
            return f"D{idx + 1}", "primer Asp en los primeros 150 aa"
    return "", "sin Asp candidata"


# ---------------------------------------------------------------------------
# Anotación textual y etiquetas opcionales
# ---------------------------------------------------------------------------


def _looks_like_rr(tf_row: dict[str, Any], product: str,
                   labels: Sequence[str]) -> bool:
    if _lower(tf_row.get("tf_family")) == "response_regulator":
        return True
    if "~p" in _lower(tf_row.get("gene")):
        return True
    text = " ".join((
        _clean(tf_row.get("diamond_target")),
        _clean(tf_row.get("component_evidence")),
        _clean(tf_row.get("evidence")),
        _clean(product),
    ))
    if RR_RE.search(text):
        return True
    return any("response regulator" in _lower(term)
               or "phosphorelay" in _lower(term) for term in labels)


def _looks_like_hisk(tf_row: dict[str, Any], product: str) -> bool:
    text = " ".join((
        _clean(tf_row.get("tf_family")),
        _clean(tf_row.get("diamond_target")),
        _clean(tf_row.get("component_evidence")),
        _clean(product),
    ))
    return bool(HISK_RE.search(text))


def _looks_like_st_kinase(tf_row: dict[str, Any], product: str) -> bool:
    text = " ".join((
        _clean(tf_row.get("tf_family")),
        _clean(tf_row.get("diamond_target")),
        _clean(tf_row.get("component_evidence")),
        _clean(product),
    ))
    return bool(ST_KINASE_RE.search(text))


def _family_only_eligible(tf_row: dict[str, Any], gene: str,
                          annotation: str) -> bool:
    """TF de familia RR/``~P`` sin dominio detectable.

    No se aplica a conectores, inhibidores ni fosfatasas: la familia sola no
    demuestra un dominio receptor.
    """
    family = _lower(tf_row.get("tf_family"))
    tilde = "~p" in _lower(gene)
    if family != "response_regulator" and not tilde:
        return False
    text = _lower(annotation)
    blocked = ("connector", "inhibitor", "phosphatase", "phosphatasa")
    return not any(word in text for word in blocked)


def _load_labels(data_root: Path, genome: str,
                 ids: set[str], genes: set[str]) -> tuple[dict[str, list[str]],
                                                          list[str]]:
    """Etiquetas GO/evidencia locales opcionales, filtradas a fosforilación."""
    by_id: dict[str, list[str]] = {}
    sources: list[str] = []
    for template in LABEL_PATHS:
        path = data_root / template.format(genome=genome)
        if not path.exists():
            continue
        sources.append(str(path))
        for row in read_tsv(path):
            raw_id = (row.get("gene_id") or row.get("protein_id")
                      or row.get("gene_name") or "")
            gene = _lower(row.get("gene_name") or row.get("gene"))
            if _normalize_id(raw_id) not in ids and gene not in genes:
                continue
            term = _clean(row.get("term_name") or row.get("go_name")
                          or row.get("go_id") or row.get("evidence"))
            if not term or not PHOSPHO_LABEL_RE.search(term):
                continue
            key = _normalize_id(raw_id) or gene
            if term not in by_id.setdefault(key, []):
                by_id[key].append(term)
    return by_id, sources


def _load_functional(data_root: Path, genome: str) -> tuple[dict[str, str],
                                                            str]:
    """``functional.tsv`` opcional; devuelve descripciones por id."""
    path = data_root / FUNCTIONAL_PATH.format(genome=genome)
    if not path.exists():
        return {}, ""
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    rows = [row for row in rows if any(_clean(cell) for cell in row)]
    if not rows:
        return {}, ""
    header = [_lower(cell) for cell in rows[0]]
    header_mode = any(token in header for token in
                      ("protein_id", "gene_id", "gene", "product",
                       "function", "description", "query"))
    by_id: dict[str, str] = {}
    if header_mode:
        for raw in rows[1:]:
            row = dict(zip(rows[0], raw))
            pid = _normalize_id(row.get("protein_id") or row.get("gene_id")
                                or row.get("query"))
            description = _strip_uniprot(
                row.get("product") or row.get("function")
                or row.get("description") or row.get("stitle") or "")
            if pid and description:
                by_id.setdefault(pid, description)
    else:
        for row in rows:
            if len(row) < 3:
                continue
            pid = _normalize_id(row[0])
            description = _strip_uniprot(row[-1])
            if pid and description:
                by_id.setdefault(pid, description)
    return by_id, str(path)


# ---------------------------------------------------------------------------
# HMMER local (sin descargas)
# ---------------------------------------------------------------------------


def _parse_domtbl(path: Path) -> dict[str, list[dict[str, Any]]]:
    hits: dict[str, list[dict[str, Any]]] = {}
    if not path.exists():
        return hits
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        fields = line.split()
        if len(fields) < 22:
            continue
        model = fields[3]
        if model not in HMM_DOMAIN_MAP:
            continue
        try:
            full_evalue = float(fields[6])
            full_score = float(fields[7])
            i_evalue = float(fields[12])
            dom_score = float(fields[13])
            env_from = int(fields[19])
            env_to = int(fields[20])
        except (ValueError, IndexError):
            continue
        hits.setdefault(fields[0], []).append({
            "model": model,
            "full_evalue": full_evalue,
            "full_score": full_score,
            "i_evalue": i_evalue,
            "score": dom_score,
            "start": env_from,
            "end": env_to,
        })
    return hits


def _best_domain_hits(hits: dict[str, list[dict[str, Any]]]
                      ) -> dict[str, list[dict[str, Any]]]:
    best: dict[str, dict[str, dict[str, Any]]] = {}
    for pid, rows in hits.items():
        per_model = best.setdefault(pid, {})
        for row in rows:
            current = per_model.get(row["model"])
            if current is None or row["score"] > current["score"]:
                per_model[row["model"]] = row
    return {pid: list(models.values()) for pid, models in best.items()}


def _run_hmmer(data_root: Path, sequences: dict[str, str],
               cpu: int, timeout: int) -> tuple[dict[str, list[dict[str, Any]]],
                                                dict[str, Any]]:
    panel = data_root / PANEL_HMM
    info: dict[str, Any] = {
        "requested": True,
        "used": False,
        "panel": str(panel) if panel.exists() else "",
        "reason": "",
        "proteins_scanned": len(sequences),
    }
    if not sequences:
        info["reason"] = "sin secuencias"
        return {}, info
    if shutil.which("hmmsearch") is None:
        info["reason"] = "hmmsearch no disponible"
        return {}, info
    if not panel.exists():
        info["reason"] = "panel local ausente"
        return {}, info
    with tempfile.TemporaryDirectory(prefix="ptm_evidence_") as tmp:
        faa = Path(tmp) / "candidates.faa"
        domtbl = Path(tmp) / "hits.domtbl"
        with faa.open("w", encoding="utf-8") as fh:
            for pid, seq in sequences.items():
                fh.write(f">{pid}\n{seq}\n")
        command = [
            "hmmsearch", "--domtblout", str(domtbl), "--noali",
            "--cpu", str(cpu), "--cut_ga", str(panel), str(faa),
        ]
        try:
            proc = subprocess.run(command, capture_output=True, text=True,
                                  timeout=timeout)
        except (OSError, subprocess.TimeoutExpired) as exc:
            info["reason"] = f"HMMER falló: {exc}"
            return {}, info
        if proc.returncode != 0:
            info["reason"] = f"HMMER código {proc.returncode}"
            return {}, info
        hits = _best_domain_hits(_parse_domtbl(domtbl))
        info["used"] = True
        info["reason"] = "ok"
        info["hits"] = sum(len(rows) for rows in hits.values())
        return hits, info


# ---------------------------------------------------------------------------
# Contexto genómico: quinasa y condición
# ---------------------------------------------------------------------------


def _build_operon_map(path: Path) -> tuple[dict[str, str], dict[str, list[dict[str, str]]]]:
    by_gene: dict[str, str] = {}
    by_operon: dict[str, list[dict[str, str]]] = {}
    for row in read_tsv(path):
        gene_id = _clean(row.get("gene_id"))
        operon = _clean(row.get("operon_id"))
        if not gene_id or not operon:
            continue
        by_gene[gene_id] = operon
        by_operon.setdefault(operon, []).append(row)
    return by_gene, by_operon


def _infer_kinase(gene: str, gene_id: str, genes: Sequence[dict[str, str]],
                  gene_index: dict[str, int],
                  genes_by_name: dict[str, dict[str, str]],
                  operon_by_gene: dict[str, str],
                  operon_by_id: dict[str, list[dict[str, str]]],
                  sensor_ids: set[str] | None = None,
                  sensor_names: set[str] | None = None) -> str:
    gene_key = _lower(gene)
    sensor_ids = sensor_ids or set()
    sensor_names = sensor_names or set()

    def _is_kinase(row: dict[str, str]) -> bool:
        row_id = _clean(row.get("gene_id"))
        name = _lower(row.get("gene_name"))
        product = _clean(row.get("product"))
        return (row_id in sensor_ids or name in sensor_names
                or bool(KINASE_RE.search(f"{name} {product}")))

    # 1) Misma unidad de operón.
    operon = operon_by_gene.get(gene_id)
    for row in operon_by_id.get(operon, []):
        if _clean(row.get("gene_id")) == gene_id:
            continue
        name = _clean(row.get("gene_name"))
        if _is_kinase(row):
            return f"{name or 'kinase'} (mismo operón)"
        if name.lower() in COGNATE_KINASE_NAMES.get(gene_key, ()):
            return f"{name} (mismo operón)"

    # 2) Nombres cognatos conocidos en el genoma.
    found: list[str] = []
    for name in COGNATE_KINASE_NAMES.get(gene_key, ()):
        row = genes_by_name.get(name)
        if row:
            found.append(_clean(row.get("gene_name")) or name)
    if found:
        unique = list(dict.fromkeys(found))
        return f"{'/'.join(unique[:6])} (prior de contexto)"

    # 3) Prior de literatura declarado. Va antes de la vecindad porque un
    # vecino sensor puede pertenecer a otro sistema de dos componentes.
    prior = KINASE_PRIORS.get(gene_key)
    if prior:
        return f"{prior} (prior de literatura)"

    # 4) Vecinos ±3 en el orden de genes.tsv, solo si no hay prior.
    index = gene_index.get(gene_id)
    if index is not None:
        for offset in range(1, 4):
            for position in (index - offset, index + offset):
                if not 0 <= position < len(genes):
                    continue
                row = genes[position]
                name = _clean(row.get("gene_name"))
                if _is_kinase(row):
                    return f"{name or 'kinase'} (vecino)"
    return "unknown"


def _condition_for(gene: str, product: str,
                   component: str) -> str:
    key = _lower(gene)
    if key in CONDITION_PRIORS:
        return CONDITION_PRIORS[key]
    text = f"{product} {component}".lower()
    if "sporulation" in text or "esporul" in text:
        return "esporulación"
    if "quorum" in text or "virulence" in text:
        return "quorum sensing"
    if "phosphate" in text or "fosfato" in text:
        return "limitación de fosfato"
    if "osmolar" in text:
        return "osmolaridad"
    if "nitrate" in text or "nitrito" in text:
        return "nitrato/nitrito"
    if "competence" in text or "competencia" in text:
        return "competencia"
    return "unknown"


# ---------------------------------------------------------------------------
# Detección de dominios por proteína
# ---------------------------------------------------------------------------


def _detect_domains(tf_row: dict[str, Any], product: str,
                    seq: str, labels: Sequence[str],
                    hmmer_hits: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    domains: list[dict[str, Any]] = []
    seen: set[str] = set()

    for hit in hmmer_hits:
        model = hit.get("model")
        spec = HMM_DOMAIN_MAP.get(model)
        if not spec:
            continue
        domain = spec["domain"]
        if domain in seen:
            continue
        seen.add(domain)
        domains.append({
            "domain": domain,
            "pfam": spec["pfam"],
            "family": spec["family"],
            "source": "hmmer",
            "model": model,
            "score": hit.get("score"),
            "evalue": hit.get("i_evalue"),
            "start": hit.get("start"),
            "end": hit.get("end"),
            "evidence": (
                f"HMMER {model} score={hit.get('score', 0):.1f}, "
                f"i-Evalue={hit.get('i_evalue', 0):.1e}"),
        })

    rr_annot = _looks_like_rr(tf_row, product, labels)
    motifs = _find_receiver_motifs(seq)
    if "REC" not in seen and "CheY" not in seen:
        # Un motivo DxxD/DD aislado aparece en muchas proteínas: sin anotación
        # de receptor de respuesta no se usa como dominio REC. HMMER sí puede
        # detectar el dominio sin esa anotación.
        strong_motif = bool(
            motifs and motifs[0]["start"] <= 30 and len(seq) >= 120)
        if rr_annot and (_rec_like(seq) or strong_motif):
            domains.append({
                "domain": "REC",
                "pfam": "PF00072",
                "family": "response_regulator",
                "source": "motif",
                "start": motifs[0]["start"] if motifs else 1,
                "end": motifs[0]["end"] if motifs else min(len(seq), 130),
                "evidence": (
                    f"motivo {motifs[0]['kind']} {motifs[0]['start']}-"
                    f"{motifs[0]['end']}" if motifs else
                    "patrón conservador de receptor de respuesta"),
            })
            seen.add("REC")

    if "CheY" not in seen and ("REC" in seen) and len(seq) <= 160:
        for domain in domains:
            if domain["domain"] == "REC":
                domain["domain"] = "CheY"
                domain["evidence"] += "; receptor corto tipo CheY"
                seen.discard("REC")
                seen.add("CheY")
                break

    if "HisKA" not in seen:
        hbox = _find_hbox(seq)
        if hbox and (_looks_like_hisk(tf_row, product)
                     or "HAMP" in seen or "PAS" in seen):
            domains.append({
                "domain": "HisKA",
                "pfam": "PF00512",
                "family": "histidine_kinase",
                "source": "motif",
                "start": hbox["start"],
                "end": hbox["end"],
                "evidence": f"H-box en H{hbox['start']}",
            })
            seen.add("HisKA")

    text = " ".join((
        _clean(tf_row.get("diamond_target")),
        _clean(tf_row.get("component_evidence")),
        _clean(product),
    ))
    for domain, regex in ANNOT_DOMAINS:
        if domain in seen or not regex.search(text):
            continue
        domains.append({
            "domain": domain,
            "pfam": {"HAMP": "PF00672", "PAS": "PF00989",
                     "GAF": "PF01590"}[domain],
            "family": "sensor" if domain in {"PAS", "GAF"} else "linker",
            "source": "annotation",
            "evidence": f"anotación textual menciona {domain}",
        })
        seen.add(domain)

    # GAF solo por secuencia si hay contexto textual GAF/c-di-GMP y no hay HMM.
    if "GAF" not in seen and re.search(
            r"(c-?di-?GMP|cyclic di-?GMP|\bGAF\b)", text, re.I):
        if GAF_LIKE_RE.search(seq.upper()):
            domains.append({
                "domain": "GAF",
                "pfam": "PF01590",
                "family": "sensor",
                "source": "motif_weak",
                "evidence": "posible GAF por motivo G-x-G y anotación",
            })
            seen.add("GAF")

    return domains


def _domain_names(domains: Sequence[dict[str, Any]]) -> list[str]:
    names: list[str] = []
    for domain in domains:
        name = domain.get("domain", "")
        if name and name not in names:
            names.append(name)
    return names


def _candidate_evidence(domain: str, motif_description: str,
                        labels: Sequence[str],
                        hmmer: dict[str, Any] | None,
                        fallback_note: str = "") -> str:
    parts: list[str] = []
    if hmmer:
        parts.append(hmmer.get("evidence", ""))
    if motif_description:
        parts.append(motif_description)
    if fallback_note:
        parts.append(fallback_note)
    parts.append("residuo candidato; no se asigna el sitio aceptor exacto")
    if labels:
        parts.append("etiqueta: " + "; ".join(labels[:3]))
    parts.append("claim_level=computational_prior")
    parts.append("no demuestra fosforilación in vivo")
    return _join_evidence(parts)


def _not_checked_evidence(seq: str, domains: Sequence[dict[str, Any]]) -> str:
    if not seq:
        return "sin secuencia en proteins.faa; no comprobado"
    names = _domain_names(domains)
    if names:
        return (f"dominio(s) {', '.join(names)} sin residuo aceptor "
                "identificado; no comprobado")
    return ("sin dominio REC/CheY/HisKA/HAMP/PAS/GAF ni motivo DxxD/H-box; "
            "no comprobado")


# ---------------------------------------------------------------------------
# Registros y filas
# ---------------------------------------------------------------------------


def _is_relevant_tf(row: dict[str, str]) -> bool:
    candidate = _lower(row.get("tf_candidate"))
    family = _lower(row.get("tf_family"))
    architecture = _lower(row.get("architecture"))
    gene = _lower(row.get("gene"))
    if candidate in {"yes", "true", "1"}:
        return True
    if "~p" in gene:
        return True
    if family == "response_regulator" and candidate != "no" and (
            architecture in {"", "tf_like"}):
        return True
    return False


def _build_records(genome: str, genes: Sequence[dict[str, str]],
                   proteins: dict[str, str],
                   tf_rows: Sequence[dict[str, str]]) -> list[dict[str, Any]]:
    genes_by_id = {_clean(row.get("gene_id")): row for row in genes}
    records: list[dict[str, Any]] = []
    for tf_row in tf_rows:
        if not _is_relevant_tf(tf_row):
            continue
        pid = _clean(tf_row.get("protein_id")) or _clean(tf_row.get("gene_id"))
        gene_row = genes_by_id.get(pid, {})
        gene = (_clean(tf_row.get("gene")) or _clean(gene_row.get("gene_name"))
                or pid)
        product = (_clean(gene_row.get("product"))
                   or _clean(tf_row.get("diamond_target")))
        records.append({
            "genome": genome,
            "protein_id": pid,
            "gene": gene,
            "product": _strip_uniprot(product),
            "tf_row": tf_row,
            "sequence": proteins.get(pid, ""),
        })
    return records


def _row(genome: str, record: dict[str, Any], *,
         ptm_type: str, domain: str, residue: str, kinase: str,
         condition: str, evidence: str, status: str) -> dict[str, str]:
    return {
        "genome": genome,
        "tf": record["gene"] or record["protein_id"],
        "protein_id": record["protein_id"],
        "ptm_type": ptm_type,
        "domain": domain,
        "residue": residue,
        "kinase": kinase,
        "condition": condition,
        "evidence": _clip(evidence),
        "claim_level": CLAIM_LEVEL,
        "status": status,
        "state": (STATE_PHOSPHO if status == STATUS_CANDIDATE
                  else STATE_NOT_CHECKED),
    }


def _rows_for_record(genome: str, record: dict[str, Any], *,
                     genes: Sequence[dict[str, str]],
                     gene_index: dict[str, int],
                     genes_by_name: dict[str, dict[str, str]],
                     operon_by_gene: dict[str, str],
                     operon_by_id: dict[str, list[dict[str, str]]],
                     hmmer_hits: Sequence[dict[str, Any]],
                     labels: Sequence[str],
                     sensor_ids: set[str] | None = None,
                     sensor_names: set[str] | None = None
                     ) -> list[dict[str, str]]:
    tf_row = record["tf_row"]
    seq = record["sequence"]
    product = record["product"]
    annotation = _join_evidence([product, record.get("functional", "")])
    gene = record["gene"]
    kinase = _infer_kinase(
        gene, record["protein_id"], genes, gene_index, genes_by_name,
        operon_by_gene, operon_by_id, sensor_ids=sensor_ids,
        sensor_names=sensor_names,
    )
    condition = _condition_for(gene, annotation,
                               _clean(tf_row.get("component")))
    domains = _detect_domains(tf_row, annotation, seq, labels, hmmer_hits)
    names = _domain_names(domains)
    context = [name for name in names if name in CONTEXT_DOMAINS]

    if not seq:
        return [_row(genome, record, ptm_type=PTM_NONE, domain="missing",
                     residue="", kinase=kinase, condition=condition,
                     evidence=_not_checked_evidence(seq, domains),
                     status=STATUS_NOT_CHECKED)]

    rows: list[dict[str, str]] = []
    seen_rows: set[tuple[str, str, str]] = set()

    def add(ptm_type: str, domain: str, residue: str, evidence: str) -> None:
        key = (ptm_type, domain, residue)
        if key in seen_rows:
            return
        seen_rows.add(key)
        rows.append(_row(
            genome, record, ptm_type=ptm_type, domain=domain,
            residue=residue, kinase=kinase, condition=condition,
            evidence=evidence, status=STATUS_CANDIDATE,
        ))

    receiver = [d for d in domains if d.get("domain") in {"REC", "CheY"}]
    if receiver:
        residue, motif = _pick_receiver_residue(seq, receiver)
        base = receiver[0]["domain"]
        domain_field = ";".join([base] + [n for n in context if n != base])
        evidence = _candidate_evidence(
            base, motif, labels, receiver[0],
            fallback_note="" if receiver[0].get("source") == "hmmer"
            else "detección por secuencia (sin HMMER)") 
        add(PTM_ASPARTATE, domain_field, residue, evidence)

    hisk = [d for d in domains if d.get("domain") == "HisKA"]
    if hisk:
        hbox = _find_hbox(seq)
        residue = hbox["residue"] if hbox else ""
        if residue:
            domain_field = ";".join(["HisKA"] + [n for n in context
                                                if n != "HisKA"])
            evidence = _candidate_evidence(
                "HisKA", f"H-box {residue}", labels, hisk[0],
                fallback_note="" if hisk[0].get("source") == "hmmer"
                else "detección por motivo H-box")
            add(PTM_HISTIDINE, domain_field, residue, evidence)

    if _looks_like_st_kinase(tf_row, annotation):
        site = _find_st_site(seq)
        if site:
            ptm_type = PTM_SERINE if site["residue"].startswith("S") else PTM_THREONINE
            evidence = _candidate_evidence(
                "Ser/Thr_kinase", f"motivo S/T {site['residue']}", labels,
                None, fallback_note="anotación de quinasa Ser/Thr")
            add(ptm_type, "Ser/Thr_kinase", site["residue"], evidence)

    if rows:
        return rows

    if _family_only_eligible(tf_row, gene, annotation):
        evidence = _join_evidence([
            "familia response_regulator/~P anotada",
            "sin dominio REC/CheY/HisKA ni motivo DxxD/H-box detectable",
            "candidato de familia, no de dominio",
            "residuo no asignado",
            "claim_level=computational_prior",
            "no demuestra fosforilación in vivo",
        ])
        return [_row(genome, record, ptm_type=PTM_ASPARTATE,
                     domain="response_regulator_family", residue="unknown",
                     kinase=kinase, condition=condition, evidence=evidence,
                     status=STATUS_CANDIDATE)]

    domain_field = ";".join(names) if names else "none"
    return [_row(genome, record, ptm_type=PTM_NONE, domain=domain_field,
                 residue="", kinase=kinase, condition=condition,
                 evidence=_not_checked_evidence(seq, domains),
                 status=STATUS_NOT_CHECKED)]


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    return MODULE.config(config or {})


@credit("SRC:hmmer", "SRC:pfam", role="dominios")
@credit("SRC:go", "SRC:uniprot", role="ontología y anotación")
def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = _clean(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False,
                            error="Selecciona un genoma.")
    if (not _GENOME_RE.match(genome) or genome in {".", ".."}
            or ".." in genome):
        return ModuleResult(MODULE_ID, False,
                            error=f"Nombre de genoma inválido: {genome!r}.")

    params = _params(ctx.config)
    data_root = Path(ctx.data_root)
    genes_path = data_root / GENES_PATH.format(genome=genome)
    proteins_path = data_root / PROTEINS_PATH.format(genome=genome)
    tf_path = data_root / TF_PATH.format(genome=genome)

    genes = read_tsv(genes_path)
    if not genes:
        return ModuleResult(
            MODULE_ID, False,
            error=f"Sin genes para {genome}: falta {GENES_PATH.format(genome=genome)}.",
        )
    proteins = read_fasta(proteins_path)
    if not proteins:
        return ModuleResult(
            MODULE_ID, False,
            error=f"Sin proteínas para {genome}: falta "
                  f"{PROTEINS_PATH.format(genome=genome)}.",
        )
    tf_rows = read_tsv(tf_path)
    if not tf_rows:
        return ModuleResult(
            MODULE_ID, False,
            error=f"Sin tf_candidates.tsv para {genome}; este módulo solo "
                  "evalúa TFs candidatos.",
        )

    records = _build_records(genome, genes, proteins, tf_rows)
    if params["max_tfs"]:
        records = records[: params["max_tfs"]]

    domains_table = load_domains_table(data_root / DOMAINS_PATH)
    labels: dict[str, list[str]] = {}
    label_sources: list[str] = []
    if params["use_labels"]:
        ids = {_normalize_id(r["protein_id"]) for r in records}
        names = {_lower(r["gene"]) for r in records if r["gene"]}
        labels, label_sources = _load_labels(data_root, genome, ids, names)
    functional, functional_source = ({}, "")
    if params["use_functional"]:
        functional, functional_source = _load_functional(data_root, genome)
    for record in records:
        description = functional.get(_normalize_id(record["protein_id"]), "")
        record["functional"] = description
        if description and not record["product"]:
            record["product"] = description

    sequences = {record["protein_id"]: record["sequence"]
                 for record in records if record["sequence"]}
    if params["use_hmmer"]:
        hmmer_hits, hmmer_info = _run_hmmer(
            data_root, sequences, params["hmmer_cpu"], params["hmmer_timeout"])
    else:
        hmmer_hits, hmmer_info = {}, {
            "requested": False, "used": False, "reason": "desactivado",
            "panel": str(data_root / PANEL_HMM)
            if (data_root / PANEL_HMM).exists() else "",
            "proteins_scanned": len(sequences),
        }

    genes_by_name = {_lower(row.get("gene_name")): row
                     for row in genes if _clean(row.get("gene_name"))}
    gene_index = {_clean(row.get("gene_id")): idx
                  for idx, row in enumerate(genes)}
    operon_by_gene, operon_by_id = _build_operon_map(
        data_root / OPERON_GENES_PATH.format(genome=genome))

    sensor_ids: set[str] = set()
    sensor_names: set[str] = set()
    for row in tf_rows:
        text = " ".join((
            _clean(row.get("tf_family")),
            _clean(row.get("diamond_target")),
            _clean(row.get("component_evidence")),
        ))
        if _lower(row.get("tf_family")) == "sensor_kinase" or HISK_RE.search(text):
            pid = _clean(row.get("protein_id")) or _clean(row.get("gene_id"))
            if pid:
                sensor_ids.add(pid)
            name = _lower(row.get("gene"))
            if name:
                sensor_names.add(name)

    rows: list[dict[str, str]] = []
    for record in records:
        pid = record["protein_id"]
        labels_for = labels.get(_normalize_id(pid), [])
        if not labels_for:
            labels_for = labels.get(_lower(record["gene"]), [])
        rows.extend(_rows_for_record(
            genome, record,
            genes=genes, gene_index=gene_index, genes_by_name=genes_by_name,
            operon_by_gene=operon_by_gene, operon_by_id=operon_by_id,
            hmmer_hits=hmmer_hits.get(pid, []), labels=labels_for,
            sensor_ids=sensor_ids, sensor_names=sensor_names,
        ))

    output_rows = rows
    if not params["include_not_checked"]:
        output_rows = [row for row in rows
                       if row["status"] == STATUS_CANDIDATE]

    by_status = Counter(row["status"] for row in rows)
    by_ptm = Counter(row["ptm_type"] for row in rows)
    by_domain = Counter(row["domain"] for row in rows)
    by_state = Counter(row["state"] for row in rows)
    by_condition = Counter(row["condition"] for row in rows)
    candidates = by_status.get(STATUS_CANDIDATE, 0)

    outdir = ctx.out_root / MODULE_ID / genome
    table_path = outdir / "ptm_evidence.tsv"
    candidates_path = outdir / "ptm_candidates.tsv"
    summary_path = outdir / "ptm_evidence_summary.json"
    write_tsv(table_path, output_rows)
    write_tsv(candidates_path,
              [row for row in rows if row["status"] == STATUS_CANDIDATE])

    warnings = [
        "Todas las filas son computational_prior: no hay fosforilación in vivo "
        "demostrada.",
        "Un dominio REC/CheY/HisKA no demuestra que el TF esté fosforilado.",
        "not_checked no es un negativo: es ausencia de dominio/motivo "
        "evaluable.",
        "El benchmark es partial/no_gold: no se reporta F1 ni accuracy.",
    ]
    if not hmmer_info.get("used"):
        warnings.append(
            "HMMER no se usó: " + _clean(hmmer_info.get("reason"))
            + ". La detección queda limitada a motivos/anotación.")
    if not domains_table:
        warnings.append(
            f"Sin tabla local {DOMAINS_PATH}; se usan los dominios integrados "
            "en el módulo.")
    if params["use_labels"] and not label_sources:
        warnings.append("Sin etiquetas GO locales para este genoma.")
    if params["use_functional"] and not functional_source:
        warnings.append("Sin functional.tsv opcional para este genoma.")

    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "inputs": {
            "genes": str(genes_path),
            "proteins": str(proteins_path),
            "tf_candidates": str(tf_path),
            "domains_table": str(data_root / DOMAINS_PATH)
            if (data_root / DOMAINS_PATH).exists() else "",
            "labels": list(label_sources),
            "functional": functional_source,
        },
        "hmmer": hmmer_info,
        "domains_table": {
            "path": str(data_root / DOMAINS_PATH),
            "present": (data_root / DOMAINS_PATH).exists(),
            "domains": sorted(domains_table),
        },
        "tfs_total": len(records),
        "rows_written": len(output_rows),
        "candidates": candidates,
        "not_checked": by_status.get(STATUS_NOT_CHECKED, 0),
        "by_status": {key: by_status.get(key, 0)
                      for key in (STATUS_CANDIDATE, STATUS_NOT_CHECKED)},
        "by_state": {key: by_state.get(key, 0)
                     for key in (STATE_PHOSPHO, STATE_NOT_CHECKED)},
        "by_ptm_type": {
            key: by_ptm.get(key, 0)
            for key in (PTM_ASPARTATE, PTM_HISTIDINE, PTM_SERINE,
                        PTM_THREONINE, PTM_NONE)
        },
        "by_domain": dict(by_domain.most_common()),
        "by_condition": dict(by_condition.most_common()),
        "claim_level": CLAIM_LEVEL,
        "benchmark": {
            "status": "partial",
            "reference_status": "no_gold",
            "gold": False,
            "reference": ("K-12 y B. subtilis se usan como referencia parcial "
                          "de anotación; no son gold de fosforilación."),
            "note": ("Sin gold no se calcula F1, accuracy, precision, recall "
                     "ni AUC."),
        },
        "limits": [
            "No demuestra fosforilación in vivo ni unión a ADN.",
            "No asigna la Asp/His aceptora exacta: reporta un residuo "
            "candidato por motivo.",
            "La quinasa es contexto de operón/vecindad o un prior de "
            "literatura; no se verifica.",
            "HMMER solo lee el panel local; no descarga modelos.",
            "Las etiquetas GO y functional.tsv son evidencia indirecta.",
            "not_checked no es un negativo.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results[MODULE_ID] = [table_path, candidates_path]

    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table_path, "candidates": candidates_path,
                 "summary": summary_path},
        metrics={
            "tfs_total": len(records),
            "candidates": candidates,
            "not_checked": by_status.get(STATUS_NOT_CHECKED, 0),
            "by_ptm_type": summary["by_ptm_type"],
            "by_status": summary["by_status"],
            "hmmer_used": bool(hmmer_info.get("used")),
        },
        warnings=warnings,
    )


def status_fn(data_root: Path) -> ModuleStatus:
    regulation = Path(data_root) / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    genomes = sorted(
        directory.name for directory in regulation.iterdir()
        if directory.is_dir()
        and (directory / "genes.tsv").exists()
        and (directory / "proteins.faa").exists()
    )
    if not genomes:
        return ModuleStatus(
            False, ("Sin regulation/<genoma>/{genes.tsv,proteins.faa}.",))
    tf_dir = Path(data_root) / "tf_candidates"
    with_tf = [name for name in genomes
               if (tf_dir / name / "tf_candidates.tsv").exists()]
    if not with_tf:
        return ModuleStatus(
            False, ("Sin tf_candidates/<genoma>/tf_candidates.tsv.",))
    panel = Path(data_root) / PANEL_HMM
    domains_table = Path(data_root) / DOMAINS_PATH
    return ModuleStatus(True, detail={
        "hint": ("prior computacional; no demuestra fosforilación in vivo"),
        "genomes_with_genes_proteins": len(genomes),
        "genomes_with_tf_candidates": len(with_tf),
        "domains_table": str(domains_table) if domains_table.exists() else "",
        "domains_table_present": domains_table.exists(),
        "hmmsearch": shutil.which("hmmsearch") is not None,
        "panel_hmmer": str(panel) if panel.exists() else "",
        "panel_hmmer_present": panel.exists(),
        "examples": with_tf[:5],
    })


def selftest_fn() -> str:
    """Autoprueba sintética; sin red, sin datos reales, sin escribir."""
    motifs = _find_receiver_motifs("MEKIKVCVADDNRELVSLLSEYIEGQED")
    assert motifs and motifs[0]["kind"] == "DD", motifs
    assert motifs[0]["residue"].startswith("D"), motifs
    assert _find_dxxd("MADxxDQ")[0]["kind"] == "DxxD"
    hbox = _find_hbox("AALLAHKLL")
    assert hbox and hbox["residue"].startswith("H"), hbox
    assert _looks_like_rr({"tf_family": "response_regulator"}, "", [])
    assert _condition_for("spo0A", "", "") == "esporulación"
    assert _rec_like(
        "MEKIKVCVADDNRELVSLLSEYIEGQEDMEVIGVAYNGQECLSLFKEKDPDVLVL"
        "DIIMPHLDGLAVLERLRESDLKKQPNVIMLTAFGQEDVTKKAVDLGASYFILKP"
        "FDMENLVGHIRQVSGNASSVTHRAPSSQSSIIRSSQPEPKKKNLDASITSIIHE"
        "IGVPAHIKGYLYLREAISMVYNDIELLGSITKVLYPDIAKKFNTTASRVERAI"
        "RHAIEVAWSRGNIDSISSLFGYTVSMTKAKPTNSEFIAMVADKL"
    )
    assert _pick_receiver_residue("MEKIKVCVADDNREL", [])[0].startswith("D")
    return ("ptm_evidence OK: detecta REC/DxxD y H-box; no afirma "
            "fosforilación in vivo")


MODULE = Module(
    id=MODULE_ID,
    name="Evidencia PTM de fósforo en TFs",
    summary="Detecta dominios REC/CheY/HisKA/HAMP/PAS/GAF, motivos DxxD/H-box "
            "y residuos candidatos en TFs; emite phosphorylated_candidate "
            "como prior computacional, sin afirmar fosforilación in vivo.",
    order=58,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("genes", "proteins", "tf_candidates", "labels",
             "functional_annotation", "pfam_panel",),
    produces=("ptm_evidence",),
    options=_OPTIONS,
    docs="modules/ptm_evidence/README.md",
    input_kind="genome",
    run_label="Detectar fosforilación candidata",
    deliverable="ptm_evidence",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~2 s por genoma (HMMER local sobre TFs; sin red)",
)
