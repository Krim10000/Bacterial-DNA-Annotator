#!/usr/bin/env python3
"""Catálogo de hipótesis de lazos con evidencia parcial.

No exige cierre. Para cada circuito publicado produce:

- topología completa/parcial
- TF identificado o ausente
- rol sospechado (represor/activador/desconocido)
- evidencia superpuesta por canal
- conflicto
- piezas faltantes

Un lazo con "represor no encontrado" o "posible activador" es un resultado.

Fuente de los circuitos (``--source``)
--------------------------------------
``auto`` (por defecto)
    Prefiere el GenomeIR (``out/genome_ir/<genoma>/ir_circuits.tsv``) si
    existe; si no, cae a las tablas legacy de ``regulatory_cycles``.
``ir``
    Fuerza el GenomeIR; falla con aviso claro si no está generado.
``legacy``
    Fuerza ``out/regulatory_cycles/<genoma>/cycles.tsv`` + ``cycle_edges.tsv``
    (comportamiento histórico, se mantiene para comparar).

Mapeo de estados del IR (``ir_circuits.tsv``) al catálogo
---------------------------------------------------------
El catálogo mantiene las mismas columnas y estados que antes para no romper
``compare_hypotheses_to_benchmark.py``. La equivalencia es:

======================  ==========================================
IR (status/suspicion)   catálogo
======================  ==========================================
``strong_suspicion``    ``strong_suspicion`` (no es cierre)
sin TF identificado     ``regulator_missing``
rol de prior/ortólogo   ``role_suspected`` (si falta signo)
sin ``missing`` y ≥3 canales  ``multi_evidence``
con ``missing``         ``topology_partial``
resto                   ``candidate``
======================  ==========================================

``signed_loop_candidate``/``candidate``/``incomplete`` del IR no se copian
literalmente: se derivan del camino y de las aristas resueltas, igual que
hacía el catálogo con ``cycle_edges.tsv``.
"""
from __future__ import annotations
import argparse, csv, json, re, sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

COLS = ("genome","loop_id","tf","cycle_type","topology_status","regulator_status",
        "role","role_status","sign_product","support_channels","conflict",
        "missing","status","dna_loop_status","dna_loop_tier",
        "dna_loop_evidence","annotation_role","annotation_effector",
        "annotation_source","control_loop_id","control_status",
        "control_suspicion","control_condition","evidence")
ROLE_MAP = {"repressor":"repressor","represor":"repressor",
            "activator":"activator","activador":"activator",
            "dual":"dual","unknown":"unknown","":"unknown"}
#: Estados de arista que el catálogo trata como conflicto (igual que el legado).
CONFLICT_STATUSES = {"conflict", "unknown", "anomalous"}
#: Estados que alimentan "canales" de evidencia.
SOURCE_CHOICES = ("auto", "ir", "legacy")
#: Tipos de arista exigidos por tipo de ciclo (igual que el legado).
REQUIRED_BY_CYCLE = ("tf_operon", "operon_gene", "gene_reaction",
                     "reaction_metabolite", "metabolite_tf", "condition_tf",
                     "gene_tf")


def read(p):
    p = Path(p)
    if not p.exists():
        return []
    with p.open(encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def first(row, *keys):
    for k in keys:
        v = str(row.get(k) or "").strip()
        if v:
            return v
    return ""


def _contract():
    """Importa el contrato del GenomeIR (helpers de parseo, sin acoplarse)."""
    from modules.genome_ir import contract
    return contract


def _ir_base(out_root, genome):
    return Path(out_root) / "genome_ir" / genome


def ir_available(out_root, genome) -> bool:
    """¿Hay ir_circuits.tsv para este genoma?"""
    return (_ir_base(out_root, genome) / "ir_circuits.tsv").exists()


# ---------------------------------------------------------------------------
# Contexto de evidencia (independiente de la fuente de circuitos)
# ---------------------------------------------------------------------------
def load_context(data_root, out_root, genome) -> dict:
    """Tablas de apoyo que enriquecen la hipótesis (no son los circuitos)."""
    data_root = Path(data_root)
    out_root = Path(out_root)
    prior = {r["tf"].lower(): r for r in
             read(out_root / "functional_prior" / genome / "functional_prior.tsv")
             if first(r, "tf")}
    cond = defaultdict(list)
    for r in read(out_root / "condition_edges" / genome / "condition_edges.tsv"):
        cond[first(r, "tf").lower()].append(r)
    # Evidencia de loop físico; solo si existe. No se inventa.
    loop_by_op = {}
    for r in read(out_root / "dna_loop_abinitio" / genome /
                  "loop_candidates_by_operon.tsv"):
        op = first(r, "operon_id")
        if op:
            loop_by_op[op] = r
    dna_loop_evidence = {}
    for r in read(out_root / "dna_loop" / genome / "loop_evidence.tsv"):
        key = first(r, "region_id", "operon_id")
        if key:
            dna_loop_evidence[key] = r
    # El ciclo publica la etiqueta del operón, no siempre el ID completo.
    op_label = {}
    for r in read(data_root / "regulation" / genome / "operons.tsv"):
        oid = first(r, "operon_id")
        lab = first(r, "label", "gene_names")
        if oid and lab:
            op_label[lab] = oid
    ann = {}
    for r in read(out_root / "ortholog_annotation" / genome /
                  "tf_annotation.tsv"):
        tf_name = first(r, "tf").lower()
        if tf_name and (tf_name not in ann or first(r, "mode") == "ortholog"):
            ann[tf_name] = r
    return {"prior": prior, "cond": cond, "loop_by_op": loop_by_op,
            "dna_loop_evidence": dna_loop_evidence, "op_label": op_label,
            "ann": ann}


def _annotation_fields(ctx, tf):
    """Campos de anotación con la misma prioridad que el catálogo legado."""
    pr = ctx["prior"].get(tf.lower(), {})
    ar = ctx["ann"].get(tf.lower(), {})
    pr_role = first(pr, "role")
    if pr_role.lower() in {"", "unknown", "no_data", "not_checked"}:
        ann_role = first(ar, "role") or pr_role
        ann_eff = first(ar, "effector") or first(pr, "effector")
        ann_src = first(ar, "claim_level", "source") or (
            "ortholog_annotation" if ar else "")
    else:
        ann_role = pr_role
        ann_eff = first(pr, "effector")
        ann_src = first(pr, "claim_level", "source") or "functional_prior"
    return ann_role, ann_eff, ann_src


def _role_fields(ctx, tf, sign):
    """Rol y su estado de soporte (topología, prior o anotación)."""
    role = "unknown"
    role_status = "unknown"
    if sign == "+":
        role, role_status = "activator", "supported_by_topology"
    elif sign == "-":
        role, role_status = "repressor", "supported_by_topology"
    else:
        pr = ctx["prior"].get(tf.lower(), {})
        role = ROLE_MAP.get(first(pr, "role").lower(), "unknown")
        if role != "unknown":
            role_status = "suspected_from_prior"
        else:
            ar = ctx["ann"].get(tf.lower(), {})
            role = ROLE_MAP.get(first(ar, "role").lower(), "unknown")
            if role != "unknown":
                role_status = "transferred_from_annotation"
    return role, role_status


def _dna_loop_fields(ctx, op, op_full):
    """Evidencia de loop físico para la tabla (sin inventar ausencias)."""
    lp_row = ctx["loop_by_op"].get(op) or ctx["loop_by_op"].get(op_full)
    le_row = (ctx["dna_loop_evidence"].get(op)
              or ctx["dna_loop_evidence"].get(op_full))
    dna_status = first(lp_row or {}, "status") or first(le_row or {}, "status")
    dna_tier = first(lp_row or {}, "tier") or first(le_row or {}, "status")
    dna_ev = ("dna_loop_abinitio:candidate" if lp_row else
              "dna_loop:geometry_candidate" if le_row and dna_status == "candidate"
              else "dna_loop:no_evidence" if le_row else "")
    return dna_status, dna_tier, dna_ev


def _missing_fields(ctx, tf, sign, n_missing, edge_types, cycle_type):
    """Lista de piezas faltantes con las reglas históricas del catálogo."""
    missing = []
    if not tf:
        missing.append("regulator")
    if not sign or sign == "unknown":
        missing.append("sign")
    if n_missing:
        missing.append("edges")
    if tf and tf.lower() not in ctx["prior"] and not ctx["cond"].get(tf.lower()):
        missing.append("effector/condition")
    for req in REQUIRED_BY_CYCLE:
        if req not in edge_types and (
                req in {"tf_operon", "operon_gene"}
                or cycle_type == "feedback_metabolic"):
            if req not in {"gene_tf"} or cycle_type in {"autoregulation",
                                                        "feedback_regulatory"}:
                missing.append(req)
    return missing


# ---------------------------------------------------------------------------
# Fuente IR (GenomeIR)
# ---------------------------------------------------------------------------
def _circuit_tf(circuit: dict, contract=None) -> str:
    """TF del circuito: primera referencia ``tf:`` de su camino de nodos."""
    contract = contract or _contract()
    for node in contract.split_circuit_nodes(str(circuit.get("nodes") or "")):
        if node.startswith("tf:"):
            return node.split(":", 1)[1]
    return ""


def _circuit_operon(circuit: dict, contract=None) -> str:
    """ID completo del primer operón del camino (``""`` si no hay)."""
    contract = contract or _contract()
    for node in contract.split_circuit_nodes(str(circuit.get("nodes") or "")):
        if node.startswith("operon:"):
            return node.split(":", 1)[1]
    return ""


def _circuit_edges(circuit: dict, edge_index: dict, contract=None) -> list[dict]:
    """Aristas del circuito resueltas contra ``ir_edges`` (con claim/estado)."""
    contract = contract or _contract()
    out = []
    for edge in contract.parse_circuit_edges(str(circuit.get("edges") or "")):
        key = (edge["source"], edge["target"], edge["edge_type"])
        row = edge_index.get(key)
        if row is not None:
            out.append(row)
    return out


def _ir_status(circuit: dict, tf: str, matched: list[dict],
               missing: list[str]) -> str:
    """Mapeo IR → estado del catálogo (documentado en el docstring)."""
    if str(circuit.get("suspicion") or "").strip() == "strong_suspicion":
        return "strong_suspicion"
    if not tf:
        return "regulator_missing"
    channels = {str(row.get("claim_level") or "") for row in matched}
    channels.discard("")
    if "sign" not in missing and len(channels) >= 3 and not missing:
        return "multi_evidence"
    if missing:
        return "topology_partial"
    return "candidate"


def _control_lookup(circuits: list[dict], contract) -> dict:
    """Mapa ``(tf, operon) -> circuito control_loop`` desde el IR."""
    out = {}
    for circuit in circuits:
        if circuit.get("circuit_type") != "control_loop":
            continue
        tf = _circuit_tf(circuit, contract).lower()
        nodes = contract.split_circuit_nodes(str(circuit.get("nodes") or ""))
        operons = [node.split("operon:", 1)[-1] for node in nodes
                   if node.startswith("operon:")]
        for operon in operons or [""]:
            out.setdefault((tf, operon), circuit)
    return out


def _control_fields(control: dict | None, contract) -> dict:
    if not control:
        return {"control_loop_id": "", "control_status": "",
                "control_suspicion": "", "control_condition": ""}
    loop_id = str(control.get("circuit_id") or "").replace("control:", "")
    return {"control_loop_id": loop_id,
            "control_status": str(control.get("status") or ""),
            "control_suspicion": str(control.get("suspicion") or ""),
            "control_condition": str(control.get("condition") or "")}


def ir_catalog_rows(data_root, out_root, genome: str) -> list[dict]:
    """Hipótesis del catálogo construidas desde ``ir_circuits.tsv``.

    Es la función que usan tanto este catálogo como
    ``compare_hypotheses_to_benchmark.py`` en modo ``ir``/``auto``, para que
    ambos apliquen exactamente el mismo mapeo de estados.
    """
    contract = _contract()
    base = _ir_base(out_root, genome)
    circuits = read(base / "ir_circuits.tsv")
    edges = read(base / "ir_edges.tsv")
    if not circuits:
        return []
    edge_index = {(r.get("source", ""), r.get("target", ""),
                   r.get("edge_type", "")): r for r in edges}
    ctx = load_context(data_root, out_root, genome)
    control_map = _control_lookup(circuits, contract)
    rows = []
    for circuit in circuits:
        circuit_id = str(circuit.get("circuit_id") or "")
        cycle_type = str(circuit.get("circuit_type") or "")
        tf = _circuit_tf(circuit, contract)
        operon = _circuit_operon(circuit, contract)
        sign = str(circuit.get("sign") or "unknown")
        matched = _circuit_edges(circuit, edge_index, contract)
        edge_types = {str(row.get("edge_type") or "") for row in matched}
        n_missing = 1 if str(circuit.get("missing") or "").strip() else 0
        topology = "complete" if n_missing == 0 else "partial"
        regulator = "identified" if tf else "missing"
        support_channels = sorted(
            {str(row.get("claim_level") or "") for row in matched} - {""})
        conflicts = [row for row in matched
                     if str(row.get("status") or "") in CONFLICT_STATUSES]
        missing = _missing_fields(ctx, tf, sign, n_missing, edge_types,
                                  cycle_type)
        role, role_status = _role_fields(ctx, tf, sign)
        status = _ir_status(circuit, tf, matched, missing)
        # El propio circuito control_loop se enlaza a sí mismo; los ciclos se
        # enlazan con el control_loop que comparte TF y operón, si existe.
        control = (circuit if cycle_type == "control_loop"
                   else control_map.get((tf.lower(), operon)))
        control_info = _control_fields(control, contract)
        dna_status, dna_tier, dna_ev = _dna_loop_fields(ctx, operon, operon)
        ann_role, ann_eff, ann_src = _annotation_fields(ctx, tf)
        evidence = (f"source=ir; edges={len(matched)}; "
                    f"channels={','.join(support_channels)}; "
                    f"conflict={len(conflicts)}; "
                    f"missing={','.join(missing) or 'none'}")
        if control_info["control_loop_id"]:
            evidence += (f"; control_loop={control_info['control_loop_id']}:"
                         f"{control_info['control_suspicion']}")
        if dna_ev:
            evidence += f"; {dna_ev}"
        rows.append({
            "genome": str(circuit.get("genome") or genome),
            "loop_id": circuit_id, "tf": tf, "cycle_type": cycle_type,
            "topology_status": topology, "regulator_status": regulator,
            "role": role, "role_status": role_status, "sign_product": sign,
            "support_channels": ";".join(support_channels),
            "conflict": "yes" if conflicts else "no",
            "missing": ";".join(sorted(set(missing))),
            "status": status, "dna_loop_status": dna_status,
            "dna_loop_tier": dna_tier, "dna_loop_evidence": dna_ev,
            "annotation_role": ann_role, "annotation_effector": ann_eff,
            "annotation_source": ann_src,
            **control_info, "evidence": evidence,
        })
    return rows


# ---------------------------------------------------------------------------
# Fuente legacy (regulatory_cycles)
# ---------------------------------------------------------------------------
def legacy_catalog_rows(data_root, out_root, genome: str) -> list[dict]:
    """Hipótesis desde ``cycles.tsv`` + ``cycle_edges.tsv`` (comportamiento
    histórico del catálogo; se conserva para comparar y para la reserva)."""
    base = Path(out_root) / "regulatory_cycles" / genome
    cycles = read(base / "cycles.tsv")
    edges = read(base / "cycle_edges.tsv")
    ctx = load_context(data_root, out_root, genome)
    control_by_tf = {}
    for r in read(Path(out_root) / "control_loops" / genome /
                  "control_loops.tsv"):
        nodes = first(r, "nodes")
        m = re.search(r"tf:([^→ ]+)", nodes)
        if not m:
            continue
        tf_key = m.group(1).strip().lower()
        control_by_tf.setdefault(tf_key, []).append(r)
    by = defaultdict(list)
    for e in edges:
        by[e.get("cycle_id", "")].append(e)
    rows = []
    for c in cycles:
        cid = first(c, "cycle_id")
        es = by.get(cid, [])
        tf = first(c, "tf")
        n_missing = int(first(c, "n_missing") or 0)
        topology = "complete" if n_missing == 0 else "partial"
        regulator = "identified" if tf else "missing"
        sign = first(c, "sign_product", "sign")
        role, role_status = _role_fields(ctx, tf, sign)
        channels = sorted({first(e, "claim_level") for e in es
                           if first(e, "claim_level")})
        conflicts = [e for e in es
                     if first(e, "status") in CONFLICT_STATUSES]
        present = {first(e, "edge_type") for e in es}
        missing = _missing_fields(ctx, tf, sign, n_missing, present,
                                  first(c, "cycle_type"))
        op = first(c, "operon")
        op_full = (ctx["op_label"].get(op)
                   or ctx["op_label"].get(op.split("(")[0].strip()) or op)
        ctl = next((x for x in control_by_tf.get(tf.lower(), [])
                    if f"operon:{op_full}" in first(x, "nodes")), None)
        ctl_id = first(ctl or {}, "loop_id")
        ctl_status = first(ctl or {}, "status")
        ctl_susp = first(ctl or {}, "suspicion")
        ctl_cond = first(ctl or {}, "condition")
        if not tf:
            status = "regulator_missing"
        elif role_status in {"suspected_from_prior",
                             "transferred_from_annotation"} and "sign" in missing:
            status = "role_suspected"
        elif len(channels) >= 3 and topology == "complete":
            status = "multi_evidence"
        elif topology == "partial":
            status = "topology_partial"
        else:
            status = "candidate"
        if ctl_susp == "strong_suspicion":
            status = "strong_suspicion"
        evidence = (f"edges={len(es)}; channels={','.join(channels)}; "
                    f"conflict={len(conflicts)}; missing={','.join(missing) or 'none'}")
        if ctl_id:
            evidence += f"; control_loop={ctl_id}:{ctl_susp}"
        dna_status, dna_tier, dna_ev = _dna_loop_fields(ctx, op, op_full)
        if dna_ev:
            evidence += f"; {dna_ev}"
        ann_role, ann_eff, ann_src = _annotation_fields(ctx, tf)
        rows.append({
            "genome": genome, "loop_id": cid, "tf": tf,
            "cycle_type": first(c, "cycle_type"),
            "topology_status": topology, "regulator_status": regulator,
            "role": role, "role_status": role_status, "sign_product": sign,
            "support_channels": ";".join(channels),
            "conflict": "yes" if conflicts else "no",
            "missing": ";".join(sorted(set(missing))),
            "status": status, "dna_loop_status": dna_status,
            "dna_loop_tier": dna_tier, "dna_loop_evidence": dna_ev,
            "annotation_role": ann_role, "annotation_effector": ann_eff,
            "annotation_source": ann_src, "control_loop_id": ctl_id,
            "control_status": ctl_status, "control_suspicion": ctl_susp,
            "control_condition": ctl_cond, "evidence": evidence,
        })
    return rows


def motif_gap_rows(data_root, out_root, genome: str) -> list[dict]:
    """Clases de motivo sin TF asignado (solo con ``--include-motif-gaps``)."""
    rows = []
    for m in read(Path(out_root) / "motif_tf_assignment" / genome /
                  "motif_tf_assignment.tsv"):
        if first(m, "status") != "not_checked":
            continue
        cls = first(m, "motif_class")
        rows.append({"genome": genome, "loop_id": f"motif:{cls}", "tf": "",
                     "cycle_type": "motif_class",
                     "topology_status": "unknown",
                     "regulator_status": "missing", "role": "unknown",
                     "role_status": "unknown", "sign_product": "unknown",
                     "support_channels": "motif", "conflict": "no",
                     "missing": "regulator;motif_assignment",
                     "status": "regulator_missing", "dna_loop_status": "",
                     "dna_loop_tier": "", "dna_loop_evidence": "",
                     "annotation_role": "", "annotation_effector": "",
                     "annotation_source": "", "control_loop_id": "",
                     "control_status": "", "control_suspicion": "",
                     "control_condition": "",
                     "evidence": first(m, "evidence")[:300]})
    return rows


def resolve_source(requested: str, out_root, genome: str) -> str:
    """Resuelve ``auto|ir|legacy`` a la fuente efectiva (``ir`` o ``legacy``)."""
    requested = (requested or "auto").strip().lower()
    if requested not in SOURCE_CHOICES:
        raise ValueError(f"--source inválido: {requested!r}; usa {SOURCE_CHOICES}")
    if requested == "auto":
        return "ir" if ir_available(out_root, genome) else "legacy"
    if requested == "ir" and not ir_available(out_root, genome):
        raise FileNotFoundError(
            f"No hay GenomeIR en {_ir_base(out_root, genome)}; ejecuta el "
            "módulo genome_ir o usa --source legacy.")
    return requested


def build_rows(data_root, out_root, genome: str, *, source: str = "auto",
               include_motif_gaps: bool = False) -> list[dict]:
    """Construye todas las filas del catálogo para un genoma y fuente."""
    effective = resolve_source(source, out_root, genome)
    if effective == "ir":
        rows = ir_catalog_rows(data_root, out_root, genome)
    else:
        rows = legacy_catalog_rows(data_root, out_root, genome)
    if include_motif_gaps:
        rows.extend(motif_gap_rows(data_root, out_root, genome))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="ecoli_k12")
    ap.add_argument("--data-root", type=Path, default=ROOT/"data")
    ap.add_argument("--out-root", type=Path, default=ROOT/"out")
    ap.add_argument("--source", choices=SOURCE_CHOICES, default="auto",
                    help="Origen de los circuitos: auto (prefiere IR), ir o "
                         "legacy (regulatory_cycles).")
    ap.add_argument("--include-motif-gaps", action="store_true",
                    help="Añade clases de motivo sin TF asignado como regulator_missing.")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    g = args.genome
    try:
        effective = resolve_source(args.source, args.out_root, g)
        rows = build_rows(args.data_root, args.out_root, g,
                          source=args.source,
                          include_motif_gaps=args.include_motif_gaps)
    except (FileNotFoundError, ValueError) as exc:
        raise SystemExit(str(exc))
    if args.write:
        out = Path(args.out_root) / "loop_hypothesis_catalog" / g
        out.mkdir(parents=True, exist_ok=True)
        with (out / "hypotheses.tsv").open("w", newline="",
                                           encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t",
                               lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
        summary = {"genome": g, "n": len(rows), "source": effective,
                   "by_status": {},
                   "note": "Resultados parciales válidos; no exige cierre."}
        for r in rows:
            summary["by_status"][r["status"]] = (
                summary["by_status"].get(r["status"], 0) + 1)
        (out / "summary.json").write_text(
            json.dumps(summary, ensure_ascii=False, indent=2),
            encoding="utf-8")
        print(f"escrito {out} (fuente={effective})")
    print(json.dumps(rows, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
