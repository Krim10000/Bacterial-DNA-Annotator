"""Lazos de control: grafo tipado y frases con evidencia.

No genera frases por LLM. Cada cláusula se apoya en una arista y declara su
fuente. En K-12 se prueban cuatro casos: lac, trp, SOS y Fur.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.control_loops.schema import Edge, Loop, Node

#: Hechos de los casos K-12. Son curados, no inferidos por nombre.
CASES = (
    {
        "id": "lac", "operon": "lacZYA", "tfs": ("LacI", "CRP"),
        "signs": {"LacI": "-", "CRP": "+"},
        "effectors": {"LacI": "allolactose", "CRP": "cyclic-AMP"},
        "enzyme": "lacZ", "aux": "",
        "condition": "lactosa presente; glucosa baja para CRP-cAMP",
        "citation": "RegulonDB; Gilbert & Maxam 1973; Busby & Ebright 1999",
    },
    {
        "id": "trp", "operon": "trpLEDCBA", "tfs": ("TrpR",),
        "signs": {"TrpR": "-"},
        "effectors": {"TrpR": "L-tryptophan"},
        "enzyme": "trpA", "aux": "",
        "condition": "triptófano alto",
        "citation": "RegulonDB; Gunsalus & Yanofsky 1980",
    },
    {
        "id": "sos", "operon": "sulA", "tfs": ("LexA",),
        "signs": {"LexA": "-"},
        "effectors": {"LexA": "DNA-damage"},
        "effector_types": {"LexA": "condition"},
        "enzyme": "", "aux": "RecA",
        "condition": "daño al ADN / SOS",
        "citation": "RegulonDB; Walker 1984; Little & Mount 1982",
    },
    {
        "id": "fur", "operon": "fepA", "tfs": ("Fur",),
        "signs": {"Fur": "-"},
        "effectors": {"Fur": "Fe2+"},
        "enzyme": "", "aux": "",
        "condition": "hierro bajo",
        "citation": "RegulonDB; Escolar et al. 1999",
    },
    {
        "id": "crp_glucose", "operon": "galETKM", "tfs": ("CRP",),
        "signs": {"CRP": "+"},
        "effectors": {"CRP": "cyclic-AMP"},
        "enzyme": "", "aux": "",
        "condition": "glucosa baja; cAMP alto",
        "citation": "RegulonDB; Busby & Ebright 1999",
    },
    {
        "id": "fnr_anaerobiosis", "operon": "narGHJI", "tfs": ("FNR",),
        "signs": {"FNR": "+"},
        "effectors": {"FNR": "oxygen"},
        "effector_types": {"FNR": "condition"},
        "enzyme": "", "aux": "",
        "condition": "anaerobiosis / nitrato",
        "citation": "RegulonDB; Eiglmeier et al. 1989",
    },
    {
        "id": "fur_regulon", "operon": "*", "tfs": ("Fur",),
        "signs": {"Fur": "-"}, "all_targets": True,
        "effectors": {"Fur": "Fe2+"},
        "enzyme": "", "aux": "",
        "condition": "hierro bajo",
        "citation": "RegulonDB GT; Escolar et al. 1999",
    },
)


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _regulon(path: Path) -> list[dict]:
    if not path.exists():
        return []
    try:
        return list(json.loads(path.read_text(encoding="utf-8")).get("edges") or [])
    except (OSError, ValueError):
        return []


def _status_from_regulon(e: dict) -> str:
    if e.get("source") == "documented" or e.get("status") == "validated":
        return "documented"
    if e.get("source") == "motif":
        return "motif"
    return "candidate"


def _sign(value: str) -> str:
    v = (value or "").strip()
    return v if v in {"+", "-"} else "unknown"


def _gt_tus(data_root: Path, genome: str) -> list[dict[str, str]]:
    if genome != "ecoli_k12":
        return []
    return _read(data_root / "regulondb" / "gt" / "gt_tus.tsv")


def _gt_tfs(data_root: Path, genome: str) -> dict[str, str]:
    if genome != "ecoli_k12":
        return {}
    out = {}
    for r in _read(data_root / "regulondb" / "gt" / "gt_tfs.tsv"):
        if r.get("name"):
            out[r["name"]] = (r.get("effector") or "").strip()
    return out


def _sigma_choice(row: dict[str, str]) -> tuple[str, str, str]:
    """Devuelve (sigma, status, confianza), marcando ambigüedad real."""
    if not row:
        return "sin asignación", "no disponible", "low"
    status = row.get("status", "no disponible")
    conf = row.get("confidence", "low")
    sigma = row.get("sigma", "sin asignación")
    if status in {"unresolved", "ambiguous"}:
        try:
            alts = json.loads(row.get("alternatives") or "[]")
        except ValueError:
            alts = []
        if len(alts) >= 2:
            top = sorted(alts, key=lambda x: float(x.get("score", 0)),
                         reverse=True)[:2]
            a, b = top
            if (float(b.get("score", 0)) >= 0.8 * float(a.get("score", 0))
                    or (float(a.get("pvalue", 1)) > 0.05
                        and float(b.get("pvalue", 1)) > 0.05)):
                return (f"{a.get('sigma')}/{b.get('sigma')}", "ambiguous",
                        "low")
    return sigma, status, conf


def _curated_promoters(data_root: Path, genome: str) -> dict[str, dict]:
    """Promotores curados de RegulonDB GT (K-12), por nombre de operón."""
    if genome != "ecoli_k12":
        return {}
    rows = _read(data_root / "regulondb" / "gt" / "gt_operon_tu_detail.tsv")
    by: dict[str, list[dict[str, str]]] = {}
    for r in rows:
        label = r.get("operon_name", "")
        sig = (r.get("sigma") or "").strip()
        if label and sig:
            by.setdefault(label, []).append(r)
    out = {}
    for label, rs in by.items():
        sigmas = sorted({r.get("sigma", "") for r in rs if r.get("sigma")})
        out[label] = {
            "sigmas": sigmas,
            "sigma": "/".join(sigmas) if len(sigmas) == 1 else "/".join(sigmas),
            "status": "documented" if len(sigmas) == 1 else "ambiguous_curated",
            "promoter": rs[0].get("promoter_name", ""),
            "tss": rs[0].get("tss", ""),
        }
    return out


def _find_gt_edge(genome: str, operon: dict[str, str], tf: str,
                  data_root: Path) -> dict[str, str] | None:
    genes = {x.strip() for x in (operon.get("genes") or "").split(",") if x}
    for r in _gt_tus(data_root, genome):
        tfs = {x.strip() for x in (r.get("tfs") or "").split(",") if x.strip()}
        if tf not in tfs:
            continue
        gt_genes = {x.strip() for x in (r.get("genes") or "").split(",") if x}
        if genes & gt_genes:
            return r
    return None


def _add_edge(edges: list[Edge], src: str, dst: str, typ: str, sign: str,
              **kw) -> None:
    edges.append(Edge(src, dst, typ, sign=sign, **kw))


def _pwm_edges(data_root: Path, genome: str) -> list[dict[str, str]]:
    path = data_root / "sigma" / genome / "pwm_edges.tsv"
    return _read(path) if path.exists() else []


def _external_edges(data_root: Path, genome: str) -> list[dict[str, str]]:
    return _read(data_root / "regulation" / genome / "external_edges.tsv")


def validate_k12(data_root: Path, genome: str, edges: list[Edge],
                  ops: list[dict[str, str]]) -> list[dict[str, str]]:
    """Contrasta aristas TF→operón con RegulonDB GT (solo K-12)."""
    if genome != "ecoli_k12":
        return []
    op_by_id = {r.get("operon_id", ""): r for r in ops}
    gt = _gt_tus(data_root, genome)
    out = []
    for e in edges:
        if e.type != "tf_regulon" or not e.source.startswith("tf:"):
            continue
        tf = e.source[3:]
        op_id = e.target.split("operon:", 1)[-1]
        genes = {x.strip() for x in (op_by_id.get(op_id, {}).get("genes") or "").split(",") if x}
        found = None
        for r in gt:
            tfs = {x.strip() for x in (r.get("tfs") or "").split(",") if x.strip()}
            if tf not in tfs:
                continue
            gt_genes = {x.strip() for x in (r.get("genes") or "").split(",") if x}
            if genes & gt_genes:
                found = r
                break
        label = op_by_id.get(op_id, {}).get("label", "")
        if found:
            reason = ""
        elif tf == "IHF":
            reason = "IHF_architectural_no_tu_regulator"
        elif not label:
            reason = "operon_label_or_genes_missing"
        elif e.status == "motif":
            reason = "motif_not_in_gt_tu"
        else:
            reason = "tf_not_in_gt_tu"
        out.append({
            "tf": tf, "operon_id": op_id, "operon_label": label,
            "gt_supported": "yes" if found else "no",
            "gt_tu": found.get("tu_id", "") if found else "",
            "gt_tu_name": found.get("tu_name", "") if found else "",
            "gt_missing_reason": reason,
            "sign": e.sign, "status": e.status,
        })
    return out


def build(data_root: Path, genome: str) -> dict:
    genes = _read(data_root / "regulation" / genome / "genes.tsv")
    ops = _read(data_root / "regulation" / genome / "operons.tsv")
    op_genes = _read(data_root / "regulation" / genome / "operon_genes.tsv")
    sigma_rows = _read(data_root / "sigma" / genome / "sigma_promoters.tsv")
    reg = _regulon(data_root / "regulation" / genome / "regulon.json")
    gt_eff = _gt_tfs(data_root, genome)
    curated_prom = _curated_promoters(data_root, genome)
    by_label = {r.get("label", ""): r for r in ops}
    op_by_gene = {}
    for o in ops:
        for gid in (o.get("genes") or "").split(","):
            if gid.strip():
                op_by_gene.setdefault(gid.strip(), o)
    sigma = {r.get("operon_id", ""): r for r in sigma_rows}
    gene_by_name = {(g.get("gene_name") or "").lower(): g for g in genes}
    edges: list[Edge] = []
    nodes: dict[str, Node] = {}

    def node(nid: str, typ: str, label: str = "") -> None:
        nodes.setdefault(nid, Node(nid, typ, label or nid, "control_loops"))

    # Grafo global: TF→operón y sigma→operón.
    for e in reg:
        op = e.get("target_operon", "")
        tf = e.get("tf", "")
        if not op or not tf:
            continue
        node(f"tf:{tf}", "tf", tf)
        node(f"operon:{op}", "operon", e.get("target_label", op))
        _add_edge(edges, f"tf:{tf}", f"operon:{op}", "tf_regulon",
                  _sign(e.get("sign", "")), condition=e.get("condition", ""),
                  status=_status_from_regulon(e),
                  confidence=e.get("confidence", "low"),
                  evidence=(e.get("source", "") or "regulon",
                            "operon" if op else ""),
                  source_ref="regulon.json",
                  citation=e.get("evidence", ""),
                  mechanism="binding")
    for op, r in sigma.items():
        sig = r.get("sigma", "")
        if not op or not sig:
            continue
        node(f"sigma:{sig}", "sigma", sig)
        node(f"operon:{op}", "operon", r.get("operon_label", op))
        st = "motif" if r.get("status") == "assigned" else "candidate"
        _add_edge(edges, f"sigma:{sig}", f"operon:{op}", "sigma_promoter", "+",
                  condition="", status=st,
                  confidence=r.get("confidence", "low"),
                  evidence=("sigma", "operon"), source_ref="sigma_promoters.tsv",
                  citation=r.get("evidence", ""), mechanism="promoter")

    # PWM externo: solo si no existe ya una arista TF→operón.
    seen_tf_op = {(e.source, e.target) for e in edges
                  if e.type == "tf_regulon"}
    for r in _pwm_edges(data_root, genome):
        tf = r.get("tf", "")
        op = r.get("operon_id", "")
        if not tf or not op:
            continue
        key = (f"tf:{tf}", f"operon:{op}")
        if key in seen_tf_op:
            continue
        node(f"tf:{tf}", "tf", tf)
        node(f"operon:{op}", "operon", r.get("operon_label", op))
        _add_edge(edges, key[0], key[1], "tf_regulon",
                  _sign(r.get("sign", "")), condition="",
                  status="motif", confidence="medium",
                  evidence=("pwm", "operon"),
                  source_ref="sigma/" + genome + "/pwm_edges.tsv",
                  citation="RegulonDB PWM; " + r.get("threshold", ""),
                  mechanism="binding")
        seen_tf_op.add(key)

    # Fase 2: evidencia externa candidata (Abasy, Operon-mapper, etc.).
    for r in _external_edges(data_root, genome):
        if r.get("kind") != "tf_operon":
            continue
        tf = r.get("tf", "")
        op = r.get("operon_id", "")
        if not tf or not op:
            continue
        key = (f"tf:{tf}", f"operon:{op}")
        if key in seen_tf_op:
            continue
        node(f"tf:{tf}", "tf", tf)
        node(f"operon:{op}", "operon", r.get("target_label", op))
        _add_edge(edges, key[0], key[1], "tf_regulon",
                  _sign(r.get("sign", "")), condition="",
                  status="external_candidate",
                  confidence=r.get("confidence", "low"),
                  evidence=(r.get("source", "external"), "operon"),
                  source_ref="external_edges.tsv",
                  citation=r.get("evidence", ""), mechanism="binding")
        seen_tf_op.add(key)

    statements: list[dict] = []
    loops: list[Loop] = []
    for case in CASES:
        if genome != "ecoli_k12":
            break
        if case.get("all_targets"):
            tf = case["tfs"][0]
            node(f"tf:{tf}", "tf", tf)
            gt = _gt_tus(data_root, genome)
            targets = []
            for r in gt:
                if tf not in {x.strip() for x in (r.get("tfs") or "").split(",")}:
                    continue
                for gid in (r.get("genes") or "").split(","):
                    op = op_by_gene.get(gid.strip())
                    if not op:
                        continue
                    oid = op.get("operon_id", "")
                    if not oid or oid in {t[0] for t in targets}:
                        continue
                    node(f"operon:{oid}", "operon", op.get("label", ""))
                    _add_edge(edges, f"tf:{tf}", f"operon:{oid}", "tf_regulon",
                              "unknown", condition=case["condition"],
                              status="documented", confidence="medium",
                              evidence=("RegulonDB_GT", "operon"),
                              source_ref="regulondb/gt/gt_tus.tsv",
                              citation=case["citation"], mechanism="binding")
                    targets.append((oid, op.get("label", "")))
            if tf in case.get("effectors", {}):
                eff = case["effectors"][tf]
                node(f"metabolite:{eff}", "metabolite", eff)
                _add_edge(edges, f"metabolite:{eff}", f"tf:{tf}",
                          "metabolite_modulates", "unknown",
                          condition=case["condition"], status="curated_case",
                          confidence="medium", evidence=("metabolite", "tf"),
                          source_ref="control_loops/case", citation=case["citation"],
                          mechanism="allostery")
            labels = ", ".join(x[1] for x in targets[:12])
            more = "" if len(targets) <= 12 else f" (+{len(targets)-12})"
            statements.append({
                "case": case["id"], "status": "incomplete",
                "statement": (f"**Fur** tiene **{len(targets)}** operones diana "
                              f"en RegulonDB GT: {labels}{more}. La dirección "
                              f"individual no se infiere; el signo queda "
                              f"`unknown`. Condición: {case['condition']}."),
            })
            loops.append(Loop(case["id"], tuple(t[0] for t in targets),
                              "incomplete", condition=case["condition"],
                              suspicion="weak_suspicion",
                              missing=("dirección individual", "enzima/efector de ruta")))
            continue
        op = by_label.get(case["operon"])
        if not op:
            statements.append({"case": case["id"], "status": "missing_operon",
                               "statement": f"No se encontró el operón {case['operon']}."})
            continue
        op_id = op.get("operon_id", "")
        nodes.setdefault(f"operon:{op_id}", Node(f"operon:{op_id}", "operon",
                                                 case["operon"], "operons.tsv"))
        s = sigma.get(op_id, {})
        cp = curated_prom.get(case["operon"], {})
        if cp:
            sig_txt = cp["sigma"]
            sig_status = cp["status"]
            sig_conf = "high" if cp["status"] == "documented" else "medium"
            sig_source = f"RegulonDB GT {cp.get('promoter','')}".strip()
            for sig0 in cp["sigmas"]:
                node(f"sigma:{sig0}", "sigma", sig0)
                _add_edge(edges, f"sigma:{sig0}", f"operon:{op_id}",
                          "sigma_promoter", "+", condition="",
                          status="documented" if cp["status"] == "documented" else "candidate",
                          confidence=sig_conf,
                          evidence=("RegulonDB_GT", "operon"),
                          source_ref="regulondb/gt/gt_operon_tu_detail.tsv",
                          citation=case["citation"], mechanism="promoter")
        else:
            sig_txt, sig_status, sig_conf = _sigma_choice(s)
            sig_source = "sigma_promoters.tsv"
        parts = [f"El operón **{case['operon']}** ({op.get('gene_names','')}) "
                 f"tiene promotor **{sig_txt}** ({sig_status}, "
                 f"confianza {sig_conf}; {sig_source})."]
        case_edges = []
        case_statuses = [sig_status]
        missing = []
        for tf in case["tfs"]:
            node(f"tf:{tf}", "tf", tf)
            edge = next((e for e in reg if e.get("tf") == tf
                         and e.get("target_operon") == op_id), None)
            if edge:
                st = _status_from_regulon(edge)
                edge_status = st
                sign = _sign(edge.get("sign", "")) or case["signs"].get(tf, "unknown")
                _add_edge(edges, f"tf:{tf}", f"operon:{op_id}", "tf_regulon",
                          sign, condition=case["condition"], status=st,
                          confidence=edge.get("confidence", "low"),
                          evidence=(edge.get("source", "") or "regulon", "operon"),
                          source_ref="regulon.json",
                          citation=edge.get("evidence", ""), mechanism="binding")
                case_edges.append(f"tf:{tf}→operon:{op_id}")
                case_statuses.append(edge_status)
            else:
                gt = _find_gt_edge(genome, op, tf, data_root) if genome == "ecoli_k12" else None
                if gt:
                    sign = case["signs"].get(tf, "unknown")
                    edge_status = "documented"
                    _add_edge(edges, f"tf:{tf}", f"operon:{op_id}", "tf_regulon",
                              sign, condition=case["condition"], status=edge_status,
                              confidence="medium",
                              evidence=("RegulonDB_GT", "operon"),
                              source_ref="regulondb/gt/gt_tus.tsv",
                              citation="RegulonDB TU", mechanism="binding")
                    case_edges.append(f"tf:{tf}→operon:{op_id}")
                    case_statuses.append(edge_status)
                else:
                    missing.append(f"TF {tf} sin arista")
                    continue
            verb = {"-": "reprime", "+": "activa"}.get(sign, "se asocia sin signo")
            parts.append(f"**{tf}** {verb} el operón ({edge_status}, "
                         f"confianza {edge.get('confidence','medium') if edge else 'medium'}).")
            eff = case.get("effectors", {}).get(tf) or gt_eff.get(tf, "")
            if eff:
                typ = "condition" if case.get("effector_types", {}).get(tf) == "condition" else "metabolite"
                nid = f"{typ}:{eff}"
                node(nid, typ, eff)
                _add_edge(edges, nid, f"tf:{tf}",
                          "metabolite_modulates" if typ == "metabolite" else "condition_enables",
                          "unknown", condition=case["condition"], status="curated_case",
                          confidence="medium", evidence=(typ, "tf"),
                          source_ref="control_loops/case", citation=case["citation"],
                          mechanism="allostery" if typ == "metabolite" else "condition")
                case_edges.append(f"{nid}→tf:{tf}")
                parts.append(f"**{tf}** es modulado por **{eff}** "
                             f"({case['citation']}).")
            else:
                missing.append(f"efector de {tf}")
            if case.get("aux") and tf == case["tfs"][0]:
                aux = case["aux"]
                node(f"protein:{aux}", "protein", aux)
                _add_edge(edges, f"protein:{aux}", f"tf:{tf}",
                          "protein_modulates", "-", condition=case["condition"],
                          status="curated_case", confidence="medium",
                          evidence=("curated_case", "tf"),
                          source_ref="control_loops/case", citation=case["citation"],
                          mechanism="modification")
                case_edges.append(f"protein:{aux}→tf:{tf}")
                parts.append(f"La proteína auxiliar **{aux}** modula a **{tf}** "
                             f"({case['citation']}).")
        # enzima del operón y metabolito
        if case.get("enzyme"):
            g = gene_by_name.get(case["enzyme"].lower())
            if g:
                node(f"gene:{g.get('gene_id','')}", "gene", case["enzyme"])
                _add_edge(edges, f"operon:{op_id}", f"gene:{g.get('gene_id','')}",
                          "operon_encodes", "unknown", status="curated_case",
                          confidence="high", evidence=("operon", "gene"),
                          source_ref="operon_genes.tsv", citation=case["citation"],
                          mechanism="membership")
                case_edges.append(f"operon:{op_id}→gene:{case['enzyme']}")
                eff = case.get("effectors", {}).get(case["tfs"][0], "")
                if eff:
                    _add_edge(edges, f"gene:{g.get('gene_id','')}", f"metabolite:{eff}",
                              "enzyme_produces", "unknown", condition=case["condition"],
                              status="curated_case", confidence="medium",
                              evidence=("gene", "metabolite"),
                              source_ref="control_loops/case", citation=case["citation"],
                              mechanism="catalysis")
                    case_edges.append(f"gene:{case['enzyme']}→metabolite:{eff}")
                    parts.append(f"La enzima **{case['enzyme']}** del operón produce "
                                 f"**{eff}**.")
        doc_edges = [e for e in edges
                     if e.source.startswith(("tf:", "metabolite:", "protein:",
                                             "condition:"))
                     and e.target.startswith("operon:")]
        loop_status = ("documented_loop_candidate"
                       if doc_edges and all(e.status == "documented"
                                            for e in doc_edges)
                       else "signed_loop_candidate")
        # Casos sin enzima/efector de ruta no cierran un lazo metabólico.
        if not case.get("enzyme") or not any("enzyme_produces" == e.type for e in edges):
            loop_status = "incomplete"
        if loop_status == "incomplete" or missing:
            suspicion = "incomplete_components"
        elif all(s in {"documented", "curated_case"} for s in case_statuses):
            suspicion = "strong_suspicion"
        else:
            suspicion = "weak_suspicion"
        loop = Loop(
            loop_id=case["id"],
            nodes=tuple(case_edges),
            status=loop_status,
            condition=case["condition"],
            suspicion=suspicion,
            missing=tuple(missing),
        )
        loops.append(loop)
        missing_txt = (" Faltantes: " + "; ".join(missing) + ".") if missing else ""
        parts.append(f"**Lazo:** {' → '.join(case_edges) if case_edges else 'sin aristas'}.")
        parts.append(f"Estado: `{loop_status}`; sospecha: `{suspicion}`; "
                     f"condición: {case['condition']}.{missing_txt}")
        statements.append({"case": case["id"], "status": loop_status,
                           "statement": " ".join(parts)})

    if not statements:
        # Genomas sin hechos curados: solo aristas con evidencia, sin lazos.
        for e in reg:
            tf = e.get("tf", "")
            op_id = e.get("target_operon", "")
            if not tf or not op_id:
                continue
            sign = _sign(e.get("sign", ""))
            st = _status_from_regulon(e)
            if sign == "unknown" or st not in {"documented", "motif"}:
                continue
            verb = "reprime" if sign == "-" else "activa"
            label = e.get("target_label", op_id)
            statements.append({
                "case": f"edge:{tf}->{label}",
                "status": st,
                "statement": (f"**{tf}** {verb} el operón **{label}** "
                              f"({st}, confianza {e.get('confidence','low')}).")
            })
        if not statements:
            statements.append({"case": "none", "status": "no_evidence",
                               "statement": "Sin aristas TF→operón con signo y evidencia; no se afirma ningún lazo."})

    # deduplicar nodos/aristas de casos
    uniq = {}
    for e in edges:
        uniq[(e.source, e.target, e.type, e.sign)] = e
    edges = list(uniq.values())
    validation = validate_k12(data_root, genome, edges, ops)
    warnings = []
    if not reg:
        warnings.append("Sin regulon.json: no hay aristas TF→operón; "
                        "ejecuta el módulo regulon.")
    if not sigma_rows:
        warnings.append("Sin sigma_promoters.tsv: no hay aristas sigma→operón; "
                        "ejecuta el módulo sigma.")
    if not ops:
        warnings.append("Sin operons.tsv: no hay soporte para el grafo.")
    return {"genome": genome, "nodes": list(nodes.values()), "edges": edges,
            "loops": loops, "statements": statements, "validation": validation,
            "warnings": warnings}


def _write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _run(ctx: RunContext, genome: str) -> ModuleResult:
    if not genome:
        return ModuleResult("control_loops", False, error="Selecciona un genoma.")
    if not (ctx.data_root / "regulation" / genome / "operons.tsv").exists():
        return ModuleResult("control_loops", False,
                            error=f"Sin operones para {genome}.")
    res = build(ctx.data_root, genome)
    outdir = ctx.out_root / "control_loops" / genome
    outdir.mkdir(parents=True, exist_ok=True)
    nodes = [{"id": n.id, "type": n.type, "label": n.label, "source": n.source}
             for n in res["nodes"]]
    edges = [{"source": e.source, "target": e.target, "type": e.type,
              "sign": e.sign, "condition": e.condition, "status": e.status,
              "confidence": e.confidence, "evidence": ";".join(e.evidence),
              "source_ref": e.source_ref, "citation": e.citation,
              "mechanism": e.mechanism} for e in res["edges"]]
    _write_tsv(outdir / "control_nodes.tsv", nodes,
               ["id", "type", "label", "source"])
    _write_tsv(outdir / "control_edges.tsv", edges,
               ["source", "target", "type", "sign", "condition", "status",
                "confidence", "evidence", "source_ref", "citation", "mechanism"])
    loops = [{"loop_id": l.loop_id, "status": l.status, "sign": l.sign,
              "condition": l.condition, "suspicion": l.suspicion,
              "nodes": " → ".join(l.nodes),
              "missing": ";".join(l.missing)} for l in res["loops"]]
    _write_tsv(outdir / "control_loops.tsv", loops,
               ["loop_id", "status", "sign", "condition", "suspicion", "nodes", "missing"])
    stmts = res["statements"]
    _write_tsv(outdir / "control_statements.tsv", stmts,
               ["case", "status", "statement"])
    validation = res.get("validation", [])
    _write_tsv(outdir / "control_validation.tsv", validation,
               ["tf", "operon_id", "operon_label", "gt_supported", "gt_tu",
                "gt_tu_name", "gt_missing_reason", "sign", "status"])
    lines = [f"# Lazos de control — {genome}", "",
             "> Frases generadas desde aristas; no son confirmaciones.", ""]
    for s in stmts:
        lines += [f"## {s['case']} · `{s['status']}`", "", s["statement"], ""]
    lines += ["## Límites", "",
              "Una arista documentada no demuestra el lazo en este organismo.",
              "Sin sitio/efector no se afirma regulación.",
              "El operón es una hipótesis de transcripción.", ""]
    (outdir / "control_statements.md").write_text("\n".join(lines),
                                                  encoding="utf-8")
    summary = {"genome": genome, "nodes": len(nodes), "edges": len(edges),
               "loops": len(loops), "statements": len(stmts),
               "gt_supported": sum(1 for r in validation if r["gt_supported"] == "yes"),
               "gt_missing": sum(1 for r in validation if r["gt_supported"] == "no"),
               "gt_missing_reasons": {},

               "loop_status": {l.loop_id: l.status for l in res["loops"]}}
    from collections import Counter
    summary["gt_missing_reasons"] = dict(Counter(
        r["gt_missing_reason"] for r in validation
        if r["gt_supported"] == "no"))
    (outdir / "control_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results["control_loops"] = [outdir]
    return ModuleResult("control_loops", True, outputs={"dir": outdir},
                        metrics={"nodes": len(nodes), "edges": len(edges),
                                 "loops": len(loops),
                                 "statements": len(stmts)},
                        warnings=(list(res.get("warnings", [])) +
                                  ["Frases con evidencia; no son lazos confirmados."]))


#: Mapeo de los tipos del grafo de control al vocabulario canónico del IR
#: (``modules/genome_ir/contract.py``). Se documenta aquí porque es la fuente
#: la que conoce su propio vocabulario; ``genome_ir`` no lo reinterpreta.
IR_EDGE_TYPE_BY_TYPE = {
    "tf_regulon": "tf_operon",
    "sigma_promoter": "sigma_operon",
    "metabolite_modulates": "metabolite_tf",
    "condition_enables": "condition_tf",
    "operon_encodes": "operon_gene",
    "enzyme_produces": "gene_metabolite",
    "protein_modulates": "protein_tf",
}

#: Claim del IR según el estado publicado (mismo criterio que el grafo):
#: ``curated_case`` es referencia curada; ``external_candidate`` es candidato.
IR_CLAIM_BY_STATUS = {
    "documented": "documented",
    "motif": "motif",
    "curated_case": "curated_reference",
    "candidate": "candidate",
    "external_candidate": "candidate",
}


def _clean(value: Any) -> str:
    return str(value or "").strip()


def _evidence(row: dict[str, str]) -> str:
    """Evidencia compacta de una arista de control para el IR."""
    parts = [
        _clean(row.get("evidence")),
        (f"source_ref={_clean(row.get('source_ref'))}"
         if _clean(row.get("source_ref")) else ""),
        (f"condition={_clean(row.get('condition'))}"
         if _clean(row.get("condition")) else ""),
        (f"citation={_clean(row.get('citation'))}"
         if _clean(row.get("citation")) else ""),
        (f"mechanism={_clean(row.get('mechanism'))}"
         if _clean(row.get("mechanism")) else ""),
    ]
    return ";".join(part for part in parts if part)


def export_ir_edges(data_root: Path, out_root: Path, genome: str) -> dict:
    """Adaptador público del módulo al GenomeIR.

    Contrato del adaptador (ver ``modules/genome_ir/adapters.py``): lee las
    tablas ya publicadas en ``out/control_loops/<genoma>/`` y las normaliza al
    esquema del IR sin recalcular el grafo ni cambiar estados. Devuelve
    ``{module, present, source, rows, edges, warnings, counts}``:

    - ``rows``: filas crudas de ``control_loops.tsv`` (los circuitos).
    - ``edges``: aristas normalizadas con ``artifact="control_loops"``.

    El mapeo de tipos es :data:`IR_EDGE_TYPE_BY_TYPE`; un tipo desconocido se
    conserva tal cual y se avisa. Este módulo no escribe nada aquí.
    """
    g = _clean(genome)
    base = Path(out_root) / "control_loops" / g
    edges_path = base / "control_edges.tsv"
    loops_path = base / "control_loops.tsv"
    edge_rows = _read(edges_path)
    loop_rows = _read(loops_path)
    warnings: list[str] = []
    out_edges: list[dict[str, str]] = []
    unknown: set[str] = set()
    for row in edge_rows:
        source_type = _clean(row.get("type"))
        edge_type = IR_EDGE_TYPE_BY_TYPE.get(source_type, source_type)
        if source_type and source_type not in IR_EDGE_TYPE_BY_TYPE:
            unknown.add(source_type)
        status = _clean(row.get("status"))
        out_edges.append({
            "source": _clean(row.get("source")),
            "target": _clean(row.get("target")),
            "edge_type": edge_type,
            "sign": _clean(row.get("sign")),
            "artifact": "control_loops",
            "claim_level": IR_CLAIM_BY_STATUS.get(status,
                                                  status or "candidate"),
            "status": status,
            "evidence": _evidence(row),
        })
    if unknown:
        warnings.append(
            f"control_loops: tipos de arista sin mapeo al IR: "
            f"{', '.join(sorted(unknown))} (se conservan tal cual)")
    if edge_rows and not loops_path.exists():
        warnings.append(
            f"control_loops: falta {loops_path.name}; se exportan aristas "
            "pero no circuitos")
    return {
        "module": "control_loops",
        "present": edges_path.exists() or loops_path.exists(),
        "source": str(base),
        "rows": loop_rows,
        "edges": out_edges,
        "warnings": warnings,
        "counts": {"edges": len(out_edges), "loops": len(loop_rows)},
    }


def _status(data_root: Path) -> ModuleStatus:
    reg = data_root / "regulation"
    if not reg.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    return ModuleStatus(True, detail={
        "hint": "requiere operones/sigma/regulón por genoma",
        "producer_regulon": (reg / "ecoli_k12" / "regulon.json").exists(),
        "producer_sigma": (data_root / "sigma" / "ecoli_k12" /
                           "sigma_promoters.tsv").exists(),
    })


def _selftest() -> str:
    # Los 7 casos curados: lac, trp, SOS, Fur, CRP/glucosa, FNR/anaerobiosis y
    # el regulón Fur. Si se añade o retira uno, actualizar este conteo.
    assert len(CASES) == 7
    return "casos lac/trp/SOS/Fur/CRP/FNR/regulón declarados OK"


MODULE = Module(
    id="control_loops",
    name="Ciclos regulatorios (no loops de ADN)",
    summary="Grafo tipado TF/sigma/operón/efector y frases con evidencia.",
    order=48,
    category="regulación",
    scope="species",
    modes=('species',),
    consumes=("genes", "operons", "operon_genes", "regulon",
              "sigma_promoters", "external_edges", "regulondb_gt"),
    produces=("control_loops", "control_edges"),
    deliverable="control_loops",
    options=(
        Option("case_set", "Casos a narrar", "select", "k12",
               choices=("k12", "todos"),
               help="K-12 tiene hechos curados; 'todos' no inventa casos."),
    ),
    docs="modules/control_loops/README.md",
    input_kind="genome",
    run_label="Construir lazos",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=lambda cfg: "~1 s por genoma (solo lee tablas)",
)
