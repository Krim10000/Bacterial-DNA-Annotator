"""Visualizaciones de control: sigma, rutas, espacio y lazos."""
from __future__ import annotations

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import altair as alt
import pandas as pd
import streamlit as st

WEBAPP = Path(__file__).resolve().parent
if str(WEBAPP) not in sys.path:
    sys.path.insert(0, str(WEBAPP))
from i18n import tr

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

PATHWAY_FALLBACK = (
    ("abc transporter", "transporte"), ("permease", "transporte"),
    ("transport", "transporte"), ("porin", "transporte"),
    ("regulator", "regulación"), ("sigma", "regulación"),
    ("transcription", "transcripción"), ("polymerase", "transcripción"),
    ("ribosom", "traducción"), ("trna", "traducción"),
    ("aminoacyl", "traducción"), ("replicat", "replicación"),
    ("repair", "reparación"), ("recombin", "reparación"),
    ("dehydrogen", "metabolismo"), ("synthase", "metabolismo"),
    ("synthetase", "metabolismo"), ("reductase", "metabolismo"),
    ("oxidase", "metabolismo"), ("hydrolase", "metabolismo"),
    ("transferase", "metabolismo"), ("isomerase", "metabolismo"),
    ("kinase", "señal"), ("phosphatase", "señal"),
    ("chaperon", "plegamiento"), ("protease", "proteólisis"),
    ("stress", "estrés"), ("flagell", "movilidad"), ("pili", "adhesión"),
    ("toxin", "toxina"), ("phage", "móvil"), ("transpos", "móvil"),
    ("membrane", "membrana"), ("lipid", "membrana"),
    ("cell wall", "pared"), ("peptidoglycan", "pared"),
)


def _edict(e) -> dict:
    return e.__dict__ if hasattr(e, "__dict__") else dict(e)


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _ec_pathways(data_root: Path) -> dict[str, str]:
    """EC → nombre de ruta KEGG (mejor esfuerzo)."""
    r2e = defaultdict(set)
    for r in _read(data_root / "metabolism/rhea2ec.tsv"):
        ec = (r.get("ID") or "").strip()
        rid = (r.get("RHEA_ID") or "").strip()
        if ec and rid:
            r2e[ec].add(rid)
    e2p = {}
    for r in _read(data_root / "kegg/pathway_reactions.tsv"):
        name = (r.get("pathway_name") or "").strip()
        rid = (r.get("rhea") or "").replace("RHEA:", "").strip()
        if name and rid:
            e2p.setdefault(rid, name)
    out = {}
    for ec, rids in r2e.items():
        for rid in rids:
            if rid in e2p:
                out[ec] = e2p[rid]
                break
    return out


def _product_category(product: str) -> str:
    p = (product or "").lower()
    for needle, label in PATHWAY_FALLBACK:
        if needle in p:
            return label
    return "otra/sin ruta"


def _gene_ec(data_root: Path, genome: str) -> dict[str, str]:
    out = {}
    for r in _read(data_root / "regulation" / genome / "genes.tsv"):
        ec = (r.get("ec") or "").strip()
        if ec:
            out[r.get("gene_id", "")] = ec
    # fallback: protein_paths de genomas nuevos
    for r in _read(data_root / "annotations_ab_initio" / genome / "protein_paths.tsv"):
        pid = r.get("protein_id", "")
        ec = (r.get("ec") or "").strip()
        if pid and ec:
            out.setdefault(pid, ec)
    return out


def _operon_pathway(data_root: Path, genome: str) -> dict[str, str]:
    ecs = _gene_ec(data_root, genome)
    ec2p = _ec_pathways(data_root)
    genes = {r.get("gene_id", ""): r for r in
             _read(data_root / "regulation" / genome / "genes.tsv")}
    by_op = defaultdict(list)
    for r in _read(data_root / "regulation" / genome / "operon_genes.tsv"):
        by_op[r.get("operon_id", "")].append(r)
    out = {}
    for op, rows in by_op.items():
        counts = Counter()
        for r in rows:
            gid = r.get("gene_id", "")
            ec = ecs.get(gid, "")
            if ec and ec in ec2p:
                counts[ec2p[ec]] += 1
            else:
                counts[_product_category((genes.get(gid) or {}).get("product", ""))] += 1
        out[op] = counts.most_common(1)[0][0] if counts else "sin ruta"
    return out


def _sigma_classes(data_root: Path, genome: str) -> dict[str, str]:
    out = {}
    for r in _read(data_root / "sigma" / genome / "sigma_factors.tsv"):
        sig = r.get("sigma") or r.get("sigma_type") or ""
        if sig:
            out[sig] = r.get("sigma_class", "") or r.get("class", "")
    return out


def _sigma_map(data_root: Path, genome: str, res: dict) -> dict[str, dict]:
    classes = _sigma_classes(data_root, genome)
    out = {}
    for r in _read(data_root / "sigma" / genome / "sigma_promoters.tsv"):
        op = r.get("operon_id", "")
        if op:
            sig = r.get("sigma", "")
            out[op] = {"sigma": sig,
                       "sigma_class": classes.get(sig, "sin clase"),
                       "status": r.get("status", ""),
                       "confidence": r.get("confidence", "low")}
    # promueve aristas sigma curadas/documentadas de control_loops
    for e0 in res.get("edges", []):
        e = _edict(e0)
        if e.get("type") == "sigma_promoter" and e.get("status") == "documented":
            op = e.get("target", "").split("operon:", 1)[-1]
            sig = e.get("source", "").split("sigma:", 1)[-1]
            out[op] = {"sigma": sig, "sigma_class": classes.get(sig, "sin clase"),
                       "status": "documented", "confidence": "high"}
    return out


def _data(data_root: Path, genome: str) -> tuple[pd.DataFrame, dict]:
    from modules.control_loops.module import build
    res = build(data_root, genome)
    sig = _sigma_map(data_root, genome, res)
    path = _operon_pathway(data_root, genome)
    loops = {l.loop_id: l for l in res.get("loops", [])}
    loop_ops = set()
    for l in loops.values():
        for node in l.nodes:
            if "operon:" in node:
                loop_ops.add(node.split("operon:", 1)[-1].split("→")[0].strip())
    rows = []
    for r in _read(data_root / "regulation" / genome / "operons.tsv"):
        op = r.get("operon_id", "")
        s = sig.get(op, {})
        rows.append({
            "operon_id": op, "label": r.get("label", ""),
            "contig": r.get("contig", ""), "start": int(r.get("start", 0) or 0),
            "end": int(r.get("end", 0) or 0),
            "strand": 1 if str(r.get("strand")) in {"1", "+"} else -1,
            "n_genes": int(r.get("n_genes", 0) or 0),
            "sigma": s.get("sigma", "") or "sin sigma",
            "sigma_class": s.get("sigma_class", "sin clase"),
            "sigma_status": s.get("status", "no disponible"),
            "sigma_confidence": s.get("confidence", "low"),
            "pathway": path.get(op, "sin ruta"),
            "loop": "sí" if op in loop_ops else "no",
        })
    return pd.DataFrame(rows), res


def _infographic(data_root: Path, genome: str, res: dict, df: pd.DataFrame) -> None:
    """Delega en el componente interactivo (SVG + búsqueda + detalle).

    La carga de ``(df, res)`` ya la hizo ``render``; se pasa para no repetirla.
    La integración es deliberadamente mínima: si el componente falla, la
    pestaña lo informa en vez de romper el resto de la vista.
    """
    try:
        from control_infographic import render as _render_infographic
        _render_infographic(data_root, genome, res=res, df=df)
    except Exception as exc:  # noqa: BLE001
        st.warning(tr(
            "No se pudo dibujar la infografía interactiva: {error}").format(
                error=f"{type(exc).__name__}: {exc}"))
        st.caption(
            "La vista de lazos, aristas y mapa espacial sigue disponible en "
            "las otras pestañas."
        )


def _spatial(df: pd.DataFrame) -> None:
    sub = df.copy()
    sub["pos_mb"] = sub["start"] / 1_000_000
    chart = (
        alt.Chart(sub)
        .mark_circle(size=80, opacity=0.75)
        .encode(
            x=alt.X("pos_mb:Q", title=tr("posición (Mb)")),
            y=alt.Y("strand:O", title=tr("hebra"),
                    scale=alt.Scale(domain=[-1, 1])),
            color=alt.Color("sigma:N", title="sigma"),
            size=alt.condition(alt.datum.loop == "sí", alt.value(160),
                               alt.value(60)),
            tooltip=["label", "pathway", "sigma", "sigma_class",
                     "sigma_status", "loop", "n_genes"],
        )
        .properties(height=220)
    )
    st.altair_chart(chart, width="stretch")


def _heatmap(df: pd.DataFrame) -> None:
    sub = (df.groupby(["sigma", "sigma_class", "pathway"], dropna=False)
             .size().reset_index(name="n"))
    chart = (
        alt.Chart(sub)
        .mark_rect()
        .encode(
            x=alt.X("sigma:N", title="sigma"),
            y=alt.Y("pathway:N", title=tr("ruta/función")),
            color=alt.Color("n:Q", title=tr("operones")),
            tooltip=["sigma", "sigma_class", "pathway", "n"],
        )
        .properties(height=320)
    )
    st.altair_chart(chart, width="stretch")


def _proximity(df: pd.DataFrame) -> None:
    """Distancia al operón más cercano del mismo sigma vs otro sigma."""
    rows = []
    for contig, sub in df.groupby("contig"):
        sub = sub.sort_values("start")
        for _, r in sub.iterrows():
            same = sub[(sub["sigma"] == r["sigma"]) &
                       (sub["operon_id"] != r["operon_id"])]
            other = sub[sub["sigma"] != r["sigma"]]
            if same.empty or other.empty:
                continue
            d_same = (same["start"] - r["start"]).abs().min()
            d_other = (other["start"] - r["start"]).abs().min()
            rows.append({"sigma": r["sigma"], "d_same_kb": d_same / 1000,
                         "d_other_kb": d_other / 1000})
    if not rows:
        return
    prox = pd.DataFrame(rows).groupby("sigma").median(numeric_only=True).reset_index()
    st.caption(tr("Distancia mediana (kb) al operón más cercano: mismo sigma vs otro."))
    st.dataframe(prox, width="stretch", hide_index=True)


#: Tipos de arista del IR que la vista de control considera relaciones.
IR_CONTROL_EDGE_TYPES = frozenset({
    "tf_operon", "sigma_operon", "metabolite_tf", "condition_tf",
    "protein_tf", "gene_metabolite",
})


def _out_root(data_root: Path) -> Path:
    """Raíz de salidas derivadas (``out/``) junto a ``data_root``."""
    return Path(data_root).parent / "out"


def _ir_dir(data_root: Path, genome: str) -> Path:
    """Carpeta del GenomeIR para un genoma: ``out/genome_ir/<genoma>``."""
    return _out_root(data_root) / "genome_ir" / genome


def _ir_circuits(data_root: Path, genome: str):
    """Circuitos y aristas del GenomeIR, o ``None`` si todavía no existe.

    Regla del refactor: la GUI consume ``ir_circuits.tsv`` + ``ir_edges.tsv``.
    Si el IR no está generado se devuelve ``None`` y la vista cae, con aviso
    explícito, a las tablas legacy de ``control_loops``/``regulatory_cycles``.
    """
    base = _ir_dir(data_root, genome)
    circuits_path = base / "ir_circuits.tsv"
    if not circuits_path.exists():
        return None
    try:
        from modules.genome_ir import contract
        circuits = contract.read_tsv(circuits_path)
        edges = contract.read_tsv(base / "ir_edges.tsv")
    except Exception as exc:  # noqa: BLE001 - el IR no debe tumbar la vista
        st.warning(tr("No se pudo leer el GenomeIR ({error}); se usa el "
                      "legado.").format(error=exc))
        return None
    if not circuits:
        return None
    return circuits, edges, base


def _circuit_edge_rows(circuits: list[dict]) -> list[dict]:
    """Aplana ``ir_circuits.edges`` en filas legibles para tablas."""
    from modules.genome_ir import contract
    rows = []
    for circuit in circuits:
        for edge in contract.parse_circuit_edges(circuit.get("edges", "")):
            rows.append({"circuit_id": circuit.get("circuit_id", ""),
                         **edge})
    return rows


def _circuit_operon_ids(circuit: dict) -> list[str]:
    """Ids de operón que aparecen en los nodos de un circuito del IR."""
    from modules.genome_ir import contract
    out = []
    for node in contract.split_circuit_nodes(circuit.get("nodes", "")):
        if "operon:" in node:
            out.append(node.split("operon:", 1)[-1])
    return out


def _ir_loops(circuits: list[dict]) -> None:
    """Pestaña CASES con los circuitos del IR y sus aristas resueltas."""
    controls = [c for c in circuits
                if c.get("circuit_type") == "control_loop"]
    others = [c for c in circuits
              if c.get("circuit_type") != "control_loop"]
    st.caption(tr(
        "GenomeIR: {n} circuitos ({controls} control_loop, {others} "
        "topológicos); las aristas vienen de ir_circuits.edges/ir_edges. "
        "Un circuito `strong_suspicion` no es cierre.").format(
            n=len(circuits), controls=len(controls), others=len(others)))
    if not controls:
        st.info(tr(
            "El GenomeIR no tiene circuitos control_loop para este genoma "
            "({controls} control_loop). Los ciclos topológicos están en la "
            "pestaña Ciclos detectados.").format(controls=len(controls)))
        return
    from modules.genome_ir import contract
    for circuit in controls:
        title = (f"{circuit.get('circuit_id', '')} · "
                 f"{circuit.get('status', '')} · "
                 f"{circuit.get('suspicion', '')}")
        with st.expander(title):
            st.write("**Condición:**", circuit.get("condition", "") or "—")
            edges = contract.parse_circuit_edges(circuit.get("edges", ""))
            if edges:
                st.write(tr("**Aristas ({n}):**").format(n=len(edges)))
                st.dataframe(pd.DataFrame(edges), width="stretch",
                             hide_index=True)
            else:
                st.caption(tr(
                    "Sin aristas resueltas en el IR para este circuito "
                    "({n} nodos). Es un dato válido: el camino publicado no "
                    "tenía aristas en las tablas consolidadas.").format(
                        n=len(contract.split_circuit_nodes(
                            circuit.get('nodes', '')))))
            missing = circuit.get("missing", "")
            if missing:
                st.warning(tr("Faltan: {items}").format(items=missing))
            nodes = contract.split_circuit_nodes(circuit.get("nodes", ""))
            if nodes:
                st.write(tr("**Nodos del camino ({n}):**").format(
                    n=len(nodes)))
                for node in nodes:
                    st.code(node, language="text")
            st.caption("Un lazo candidato no es una confirmación.")


def _ir_loop_positions(df: pd.DataFrame, circuits: list[dict]) -> None:
    """Posición genómica de los operones que participan en circuitos del IR."""
    ids = set()
    for circuit in circuits:
        ids.update(_circuit_operon_ids(circuit))
    sub = df[df["operon_id"].isin(ids)]
    if sub.empty:
        return
    st.caption(tr(
        "Posición de los operones que participan en circuitos del IR "
        "({n} operones).").format(n=len(ids)))
    st.dataframe(sub[["label", "contig", "start", "end", "strand",
                      "sigma", "pathway", "loop"]],
                 width="stretch", hide_index=True)


def _ir_edge_table(edges: list[dict]) -> None:
    """Pestaña Aristas con las relaciones de control del IR."""
    rows = []
    for edge in edges:
        if edge.get("edge_type") not in IR_CONTROL_EDGE_TYPES:
            continue
        rows.append({"source": edge.get("source", ""),
                     "target": edge.get("target", ""),
                     "type": edge.get("edge_type", ""),
                     "sign": edge.get("sign", ""),
                     "artifact": edge.get("source_artifact", ""),
                     "claim_level": edge.get("claim_level", ""),
                     "status": edge.get("status", ""),
                     "evidence": edge.get("evidence", "")})
    sub = pd.DataFrame(rows)
    if sub.empty:
        st.info(tr(
            "El IR no tiene aristas de control para mostrar "
            "({n} aristas en total).").format(n=len(edges)))
        return
    st.caption(tr(
        "Aristas de control del GenomeIR ({n}). "
        "La procedencia y el claim se conservan tal cual.").format(
            n=len(sub)))
    st.dataframe(sub, width="stretch", hide_index=True)


def _ir_cycles(circuits: list[dict]) -> None:
    """Pestaña de ciclos topológicos leída del IR (no de regulatory_cycles)."""
    cycles = [c for c in circuits
              if c.get("circuit_type") != "control_loop"]
    if not cycles:
        st.info(tr(
            "El GenomeIR no tiene ciclos topológicos para esta especie "
            "({n} circuitos en total).").format(n=len(circuits)))
        return
    rows = []
    for circuit in cycles:
        parsed = _circuit_edge_rows([circuit])
        rows.append({
            "circuit_id": circuit.get("circuit_id", ""),
            "cycle_type": circuit.get("circuit_type", ""),
            "status": circuit.get("status", ""),
            "suspicion": circuit.get("suspicion", ""),
            "sign_product": circuit.get("sign", ""),
            "n_edges": len(parsed),
            "missing": circuit.get("missing", ""),
            "edges": circuit.get("edges", ""),
        })
    df = pd.DataFrame(rows)
    st.caption(tr(
        "Ciclos topológicos del GenomeIR ({n}). "
        "`topological_candidate` ≠ lazo demostrado; `incomplete` ≠ cero. "
        "{resolved} ciclos tienen aristas resueltas.").format(
            n=len(df), resolved=int((df['n_edges'] > 0).sum())))
    st.dataframe(df, width="stretch", hide_index=True)
    st.download_button(
        tr("⬇️ Descargar {n} ciclos del IR (TSV)").format(n=len(df)),
        df.to_csv(sep="\t", index=False),
        file_name=f"{cycles[0].get('genome', 'genoma')}_ir_circuits.tsv",
        mime="text/tab-separated-values")



def _loops(loops: list) -> None:
    if not loops:
        st.info(tr("Este genoma no tiene lazos curados; solo aristas."))
        return
    for l in loops:
        with st.expander(f"{l.loop_id} · {l.status} · {l.suspicion}"):
            st.write("**Condición:**", l.condition)
            st.write("**Nodos:**")
            for n in l.nodes:
                st.code(n, language="text")
            if l.missing:
                st.warning(tr("Faltan: {items}").format(
                    items="; ".join(l.missing)))
            st.caption(tr("Un lazo candidato no es una confirmación."))


def _loop_positions(df: pd.DataFrame, loops: list) -> None:
    ids = set()
    for l in loops:
        for node in l.nodes:
            if "operon:" in node:
                ids.add(node.split("operon:", 1)[-1].split("→")[0].strip())
    sub = df[df["operon_id"].isin(ids)]
    if sub.empty:
        return
    st.caption(tr("Posición de los operones que participan en lazos."))
    st.dataframe(sub[["label", "contig", "start", "end", "strand",
                      "sigma", "pathway", "loop"]],
                 width="stretch", hide_index=True)


def _edge_table(res: dict) -> None:
    rows = []
    for e0 in res.get("edges", []):
        e = _edict(e0)
        if e.get("type") not in {"tf_regulon", "sigma_promoter",
                                 "metabolite_modulates", "protein_modulates",
                                 "condition_enables"}:
            continue
        rows.append({"source": e.get("source", ""), "target": e.get("target", ""),
                     "type": e.get("type", ""), "sign": e.get("sign", ""),
                     "status": e.get("status", ""),
                     "confidence": e.get("confidence", ""),
                     "evidence": ";".join(e.get("evidence", ()))})
    df = pd.DataFrame(rows)
    if df.empty:
        st.info(tr("Sin aristas para mostrar."))
        return
    st.dataframe(df, width="stretch", hide_index=True)



def _detected_cycles(data_root: Path, genome: str) -> None:
    """Muestra regulatory_cycles.tsv (topológico), no confundir con CASES."""
    candidates = [
        data_root.parent / "out" / "regulatory_cycles" / genome / "cycles.tsv",
        data_root.parent / "results" / "five_species" / "regulatory_cycles" /
        genome / "cycles.tsv",
    ]
    path = next((p for p in candidates if p.exists()), candidates[0])
    if not path.exists():
        st.info("No hay regulatory_cycles.tsv para esta especie. "
                "Ejecuta regulatory_cycles; no se muestran CASES aquí.")
        return
    try:
        df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    except Exception as exc:  # noqa: BLE001
        st.warning(tr("No se pudo leer {path}: {error}").format(
            path=path, error=exc))
        return
    if df.empty:
        st.info("regulatory_cycles no detectó ciclos en esta especie.")
        return
    st.caption(
        "Ciclos topológicos de regulatory_cycles. "
        "topological_candidate ≠ lazo demostrado; incomplete ≠ cero."
    )
    cols = [c for c in ("tf", "cycle_type", "status", "sign_product",
                        "n_missing", "missing", "nodes") if c in df.columns]
    st.dataframe(df[cols], width="stretch", hide_index=True)
    st.download_button(
        "⬇️ Descargar ciclos (TSV)", df.to_csv(sep="\t", index=False),
        file_name=f"{genome}_regulatory_cycles.tsv",
        mime="text/tab-separated-values")



def _vector_support(data_root: Path, genome: str) -> None:
    """Muestra el consenso vectorial; supported no es closed."""
    path = data_root.parent / "out" / "evidence_vector_consensus" / genome / "evidence_vectors.tsv"
    if not path.exists():
        st.info("No hay evidence_vectors.tsv. Ejecuta evidence_vector_consensus.")
        return
    try:
        df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    except Exception as exc:  # noqa: BLE001
        st.warning(tr("No se pudo leer {path}: {error}").format(
            path=path, error=exc))
        return
    if df.empty:
        st.info("Sin ciclos para puntuar en esta especie.")
        return
    st.caption("Soporte vectorial: support_mass - conflict_mass. "
               "supported ≠ closed; contradicted ≠ falso.")
    cols = [c for c in ("tf", "cycle_type", "status", "net_support",
                        "support_mass", "conflict_mass", "n_channels",
                        "lower_ci", "upper_ci") if c in df.columns]
    st.dataframe(df[cols], width="stretch", hide_index=True)
    st.download_button("⬇️ Descargar soporte (TSV)",
                       df.to_csv(sep="\t", index=False),
                       file_name=f"{genome}_vector_support.tsv",
                       mime="text/tab-separated-values")


def render(data_root: Path, genome: str | None = None) -> None:
    st.subheader("🕸️ Ciclos regulatorios")
    if not genome:
        st.info(tr("Selecciona una especie activa."))
        return
    ir = _ir_circuits(data_root, genome)
    try:
        df, res = _data(data_root, genome)
        loops = res.get("loops", [])
    except Exception as exc:  # noqa: BLE001
        st.warning(tr("No se pudieron construir los lazos: {error}").format(
            error=exc))
        if ir:
            st.caption(tr(
                "La pestaña CASES puede leerse igualmente del GenomeIR "
                "({n} circuitos).").format(n=len(ir[0])))
            _ir_loops(ir[0])
        return
    if df.empty:
        st.info(tr("No hay operones para este genoma."))
        return
    sigmas = sorted(x for x in df["sigma"].unique() if x)
    pathways = sorted(x for x in df["pathway"].unique() if x)
    c1, c2, c3 = st.columns(3)
    with c1:
        pick_sig = st.multiselect(tr("Sigma"), sigmas, default=sigmas)
    with c2:
        pick_path = st.multiselect(tr("Ruta/función"), pathways, default=pathways)
    with c3:
        only_loops = st.checkbox(tr("Solo operones en lazos"), value=False)
    sub = df[df["sigma"].isin(pick_sig) & df["pathway"].isin(pick_path)]
    if only_loops:
        sub = sub[sub["loop"] == "sí"]
    st.caption(tr("Agrupa por sigma y ruta; un sigma sin estado se ve por su contexto."))
    tab_inf, tab1, tab2, tab3, tab4, tab5, tab6 = st.tabs([
        tr("Infografía"), tr("Mapa espacial"), tr("Sigma × ruta"),
        tr("Ciclos CASES"), tr("Aristas"), tr("Ciclos detectados"),
        tr("Soporte vectorial")])
    with tab_inf:
        _infographic(data_root, genome, res, df)
    with tab1:
        _spatial(sub)
        _proximity(sub)
    with tab2:
        _heatmap(sub)
    with tab3:
        if ir:
            _ir_loops(ir[0])
            _ir_loop_positions(df, [c for c in ir[0]
                                    if c.get("circuit_type") == "control_loop"])
        else:
            st.warning(tr(
                "No hay GenomeIR en {path}; se usan las tablas legacy de "
                "control_loops. Ejecuta el módulo genome_ir para migrar la "
                "vista.").format(path=_ir_dir(data_root, genome)))
            _loops(loops)
            _loop_positions(df, loops)
    with tab4:
        if ir:
            _ir_edge_table(ir[1])
        else:
            st.warning(tr(
                "No hay GenomeIR en {path}; se usan las aristas de "
                "control_loops (tabla legacy).").format(
                    path=_ir_dir(data_root, genome)))
            _edge_table(res)
    with tab5:
        if ir:
            _ir_cycles(ir[0])
        else:
            st.warning(tr(
                "No hay GenomeIR en {path}; se usa regulatory_cycles (tabla "
                "legacy).").format(path=_ir_dir(data_root, genome)))
            _detected_cycles(data_root, genome)
    with tab6:
        _vector_support(data_root, genome)
