"""Vista **Coste de aminoácidos**: mapa de calor de la distribución tamaño × coste.

El mapa se construye **directamente desde el proteoma deducido** de la especie
(`data/annotations_ab_initio/<genoma>/proteins.faa`, ORFs de pyrodigal; para
`ecoli_k12`, `data/regulation/ecoli_k12/proteins.faa`):

- eje X: longitud de la proteína, en escala logarítmica (los proteomas van de
  20 a 10.000 aa);
- eje Y: coste biosintético medio (~P por residuo, Akashi & Gojobori 2002);
- color: número de proteínas en cada celda de la rejilla (densidad).

Al pulsar una celda se listan las proteínas de esa celda y, al elegir una, se
reutiliza la ficha de gen `webapp/gene_card.py`.

No hay tablas intermedias: se leen los FASTA y se calcula el coste en memoria
(cacheado por especie). El coste por residuo sale de la misma tabla que
`scripts/genome/123_protein_cost_stats.py`, cargada desde allí para que exista
una sola fuente de verdad.

Límite: el coste es un descriptor de secuencia, no una anotación. La densidad
dice cómo se reparte el proteoma, no qué hace cada proteína.
"""
from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

import gene_card

ROOT = Path(__file__).resolve().parents[1]


def _load_cost_module():
    """Carga 123 para reutilizar su tabla de costes y su cálculo por proteína."""
    path = ROOT / "scripts" / "genome" / "123_protein_cost_stats.py"
    spec = importlib.util.spec_from_file_location("_protein_cost_stats", path)
    if spec is None or spec.loader is None:
        raise ImportError(f"no se pudo cargar {path}")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


_STATS = _load_cost_module()
COST_AG: dict[str, float] = _STATS.COST_AG
MIN_LEN_STATS: int = _STATS.MIN_LEN_STATS

#: Rejilla del mapa: celdas en X (longitud, log) e Y (coste ~P).
X_BINS = 26
Y_BINS = 18
#: Rango de coste que cubre el mapa (casi todo queda dentro; lo que se sale se
#: acumula en la celda del borde para no perder proteínas).
COST_MIN, COST_MAX = 16.0, 34.0


def proteome_path(data_root: Path | str, genome: str) -> Path | None:
    """FASTA del proteoma deducido de una especie, si existe."""
    root = Path(data_root)
    for cand in (root / "annotations_ab_initio" / genome / "proteins.faa",
                 root / "regulation" / genome / "proteins.faa"):
        if cand.is_file():
            return cand
    return None


def available(data_root: Path | str) -> bool:
    return (Path(data_root) / "annotations_ab_initio").is_dir() or (
        Path(data_root) / "regulation").is_dir()


@st.cache_data(show_spinner=False)
def load_proteome(fasta: str) -> pd.DataFrame:
    """Longitud y coste por proteína, calculados desde el FASTA del proteoma."""
    rows = []
    for pid, seq in _STATS.parse_fasta(Path(fasta)):
        m = _STATS.protein_metrics(pid, seq)
        rows.append((m["protein_id"], m["length"], m["cost_mean"],
                     m["expensive_frac"], m["n_per_res"], m["n_ambig"]))
    df = pd.DataFrame(rows, columns=["protein_id", "length", "cost_mean",
                                     "expensive_frac", "n_per_res", "n_ambig"])
    return df


@st.cache_data(show_spinner=False)
def load_annotation(data_root: str, genome: str) -> pd.DataFrame:
    """Producto / nombre de gen / locus por proteína, si el genoma los tiene."""
    root = Path(data_root)
    frame = pd.DataFrame(columns=["protein_id", "product", "gene_name", "locus_tag"])
    parts = []
    paths = root / "annotations_ab_initio" / genome / "protein_paths.tsv"
    if paths.is_file():
        p = pd.read_csv(paths, sep="\t", dtype=str, usecols=lambda c: c in {
            "protein_id", "product", "gene"})
        if not p.empty:
            p = p.rename(columns={"gene": "gene_name"})
            p["locus_tag"] = ""
            parts.append(p[["protein_id", "product", "gene_name", "locus_tag"]])
    genes = root / "regulation" / genome / "genes.tsv"
    if not genes.is_file() and genome == "ecoli_k12":
        genes = root / "regulation" / "ecoli_k12" / "genes.tsv"
    if genes.is_file():
        g = pd.read_csv(genes, sep="\t", dtype=str,
                        usecols=lambda c: c in {"gene_id", "product",
                                                "gene_name", "locus_tag"})
        if not g.empty:
            g = g.rename(columns={"gene_id": "protein_id"})
            for col in ("product", "gene_name", "locus_tag"):
                if col not in g:
                    g[col] = ""
            parts.append(g[["protein_id", "product", "gene_name", "locus_tag"]])
    if parts:
        frame = pd.concat(parts, ignore_index=True)
        frame = frame.drop_duplicates("protein_id", keep="last")
        for col in ("product", "gene_name", "locus_tag"):
            frame[col] = frame[col].fillna("")
    return frame


def with_relative_cost(df: pd.DataFrame) -> pd.DataFrame:
    """Añade ``cost_index`` y ``cost_z`` relativos a la propia especie."""
    out = df.copy()
    base = out.loc[out["length"] >= MIN_LEN_STATS, "cost_mean"]
    mean = float(base.mean()) if len(base) else 0.0
    sd = float(base.std(ddof=0)) if len(base) > 1 else 0.0
    out["cost_index"] = out["cost_mean"] / mean if mean else 1.0
    out["cost_z"] = (out["cost_mean"] - mean) / sd if sd else 0.0
    return out


def make_edges(lengths: pd.Series, costs: pd.Series) -> tuple[np.ndarray, np.ndarray]:
    """Bordes de la rejilla: X logarítmica, Y de 1 ~P.

    Los ejes se ajustan al **grueso** de la distribución (percentil 99,5) para
    no perder resolución por una sola proteína extrema; las que quedan fuera se
    acumulan en la celda del borde, cuya etiqueta es abierta (``≥``/``≤``).
    """
    l_lo = max(1.0, float(lengths.min()) if len(lengths) else 1.0)
    l_hi = float(lengths.quantile(0.995)) if len(lengths) else 10.0
    l_hi = max(l_hi, l_lo * 2)
    x_edges = np.unique(np.round(np.geomspace(l_lo, l_hi, X_BINS + 1), 2))
    c_lo = math.floor(max(8.0, float(costs.quantile(0.005)) if len(costs) else COST_MIN))
    c_hi = math.ceil(min(80.0, float(costs.quantile(0.995)) if len(costs) else COST_MAX))
    c_hi = max(c_hi, c_lo + 3)
    # Paso de 1 ~P si cabe; si el rango es amplio, se engorda para no pasar de
    # ~Y_BINS filas (un solo valor extremo no debe dejar 60 franjas).
    step = max(1.0, math.ceil((c_hi - c_lo) / Y_BINS))
    y_edges = np.arange(c_lo, c_hi + step, step)
    if len(y_edges) < 3:
        y_edges = np.linspace(c_lo, c_hi, 4)
    return x_edges, y_edges


def assign_bins(df: pd.DataFrame, x_edges: np.ndarray,
                y_edges: np.ndarray) -> pd.DataFrame:
    """Índice de celda ``(li, ci)`` por proteína; los extremos se acumulan."""
    out = df.copy()
    out["li"] = np.clip(np.digitize(out["length"].to_numpy(), x_edges) - 1,
                        0, len(x_edges) - 2)
    out["ci"] = np.clip(np.digitize(out["cost_mean"].to_numpy(), y_edges) - 1,
                        0, len(y_edges) - 2)
    return out


def density_long(df: pd.DataFrame, x_edges: np.ndarray,
                 y_edges: np.ndarray) -> pd.DataFrame:
    """Rejilla completa (celdas vacías incluidas) en formato largo con etiquetas."""
    nx, ny = len(x_edges) - 1, len(y_edges) - 1
    counts = np.zeros((ny, nx), dtype=int)
    np.add.at(counts, (df["ci"].to_numpy(), df["li"].to_numpy()), 1)
    rows = []
    for li in range(nx):
        for ci in range(ny):
            rows.append({
                "li": li, "ci": ci, "n": int(counts[ci, li]),
                "len_from": float(x_edges[li]), "len_to": float(x_edges[li + 1]),
                "cost_from": float(y_edges[ci]), "cost_to": float(y_edges[ci + 1]),
            })
    out = pd.DataFrame(rows)
    labels_len, labels_cost = [], []
    for li, ci in zip(out["li"], out["ci"]):
        if li == 0:
            labels_len.append(f"≤{_fmt_len(x_edges[1])}")
        elif li == nx - 1:
            labels_len.append(f"≥{_fmt_len(x_edges[-2])}")
        else:
            labels_len.append(f"{_fmt_len(x_edges[li])}–{_fmt_len(x_edges[li + 1])}")
        if ci == 0:
            labels_cost.append(f"≤{y_edges[1]:.0f}")
        elif ci == ny - 1:
            labels_cost.append(f"≥{y_edges[-2]:.0f}")
        else:
            labels_cost.append(f"{y_edges[ci]:.0f}–{y_edges[ci + 1]:.0f}")
    out["len_label"] = labels_len
    out["cost_label"] = labels_cost
    return out


def _fmt_len(value: float) -> str:
    return f"{int(round(value)):,}".replace(",", ".") if value >= 10 else f"{value:.1f}"


def cell_proteins(df: pd.DataFrame, li: int, ci: int) -> pd.DataFrame:
    """Proteínas de una celda, las más caras para su especie primero."""
    sel = df[(df["li"] == li) & (df["ci"] == ci)]
    if sel.empty:
        return sel
    return sel.sort_values("cost_z", ascending=False).reset_index(drop=True)


def density_chart(data: pd.DataFrame, genome: str) -> alt.Chart:
    """Mapa de calor de densidad con selección de celda."""
    pick = alt.selection_point(name="cell", fields=["li", "ci"],
                               on="click", clear="dblclick")
    shown = data[data["n"] > 0]
    base = alt.Chart(shown)
    rect = base.mark_rect().encode(
        x=alt.X("len_from:Q", title="longitud (aa, escala log)",
                scale=alt.Scale(type="log", nice=False),
                axis=alt.Axis(format="~s")),
        x2="len_to:Q",
        y=alt.Y("cost_from:Q", title="coste medio (~P/residuo)",
                scale=alt.Scale(zero=False)),
        y2="cost_to:Q",
        color=alt.Color("n:Q", title="proteínas",
                        scale=alt.Scale(type="log", scheme="viridis")),
        tooltip=[alt.Tooltip("len_label:N", title="longitud"),
                 alt.Tooltip("cost_label:N", title="coste ~P"),
                 alt.Tooltip("n:Q", title="proteínas")],
    ).add_params(pick)
    return rect.properties(width=520, height=360,
                           title=f"{genome}: distribución tamaño × coste")


def _selected_cell(event) -> tuple[int, int] | None:
    """Extrae ``(li, ci)`` del estado de selección de Streamlit."""
    if not event:
        return None
    try:
        payload = event.get("selection") if hasattr(event, "get") else None
        if payload is None and hasattr(event, "selection"):
            payload = event.selection
        sel = (payload or {}).get("cell") if isinstance(payload, dict) else None
        if not sel:
            return None
        first = sel[0] if isinstance(sel, (list, tuple)) else sel
        li, ci = int(first.get("li")), int(first.get("ci"))
        return li, ci
    except Exception:  # noqa: BLE001 - una selección rara no rompe la vista
        return None


def gene_from_row(row) -> dict:
    """Dict compatible con ``gene_card.render_gene_card``."""
    get = row.get if hasattr(row, "get") else (lambda k, d=None: None)
    length = get("length")
    return {
        "gene_id": get("protein_id") or "",
        "locus_tag": get("locus_tag") or "",
        "gene_name": get("gene_name") or "",
        "product": get("product") or "",
        "gene_type": "CDS",
        "length": int(length) if length is not None and pd.notna(length) else None,
    }


def genomes(data_root: Path | str) -> list[str]:
    """Especies con proteoma deducido disponible."""
    root = Path(data_root)
    found = []
    ab = root / "annotations_ab_initio"
    if ab.is_dir():
        found += [d.name for d in sorted(ab.iterdir())
                  if (d / "proteins.faa").is_file()]
    reg = root / "regulation"
    if reg.is_dir():
        found += [d.name for d in sorted(reg.iterdir())
                  if (d / "proteins.faa").is_file() and d.name not in found]
    return found


def render(data_root: Path | str, genome: str | None = None) -> None:
    """Pinta el mapa de calor del proteoma deducido y la ficha de la proteína."""
    root = Path(data_root)
    options = genomes(root)
    if not options:
        st.info("No hay proteomas deducidos en `data/annotations_ab_initio/`.")
        return
    default = genome if genome in options else (
        "ecoli_k12" if "ecoli_k12" in options else options[0])
    chosen = st.selectbox("Especie (proteoma deducido)", options,
                          index=options.index(default), key="pc_genome",
                          help="Se cuenta cada ORF del proteoma deducido; no hay "
                               "tablas intermedias.")
    fasta = proteome_path(root, chosen)
    if fasta is None:
        st.warning("No encuentro el proteoma de esa especie.")
        return
    with st.spinner("Calculando longitud y coste del proteoma…"):
        raw = load_proteome(str(fasta))
        ann = load_annotation(str(root), chosen)
    if raw.empty:
        st.warning("El proteoma está vacío.")
        return
    df = with_relative_cost(raw)
    if not ann.empty:
        df = df.merge(ann, on="protein_id", how="left")
        for col in ("product", "gene_name", "locus_tag"):
            df[col] = df[col].fillna("")

    x_edges, y_edges = make_edges(df["length"], df["cost_mean"])
    df = assign_bins(df, x_edges, y_edges)
    data = density_long(df, x_edges, y_edges)

    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Proteínas", f"{len(df):,}".replace(",", "."))
    c2.metric("Longitud mediana", f"{int(df['length'].median()):,}".replace(",", "."))
    c3.metric("Coste mediano", f"{df['cost_mean'].median():.2f} ~P")
    c4.metric("Coste p99", f"{df['cost_mean'].quantile(0.99):.2f} ~P")
    st.caption(
        f"Proteoma: `{fasta.name}` en `{fasta.parent.name}` · "
        f"coste medio {df['cost_mean'].mean():.2f} ~P/residuo · "
        f"celdas con al menos una proteína: {int((data['n'] > 0).sum())} de {len(data)}"
    )

    st.markdown("### Mapa de calor: tamaño × coste")
    st.caption(
        "Cada celda es un rango de longitud (eje X, logarítmico) y de coste "
        "(eje Y, ~P por residuo). El color es cuántas proteínas caen ahí. "
        "**Pulsa una celda** para ver sus proteínas; `Esc` o `✖ Quitar` suelta "
        "la selección."
    )
    event = st.altair_chart(density_chart(data, chosen), on_select="rerun",
                            key=f"pc_chart_{chosen}")
    clicked = _selected_cell(event)
    if clicked:
        st.session_state["pc_cell"] = (chosen, clicked[0], clicked[1])
    stored = st.session_state.get("pc_cell")
    cell = (stored[1], stored[2]) if stored and stored[0] == chosen else None

    if cell is None:
        st.info("Sin celda elegida: pulsa un cuadro del mapa para listar sus proteínas.")
        return
    li, ci = cell
    row = data[(data["li"] == li) & (data["ci"] == ci)].iloc[0]
    top = st.columns([3, 1])
    top[0].success(f"**{row['len_label']} aa · {row['cost_label']} ~P** — "
                   f"{int(row['n'])} proteínas")
    if top[1].button("✖ Quitar", key=f"pc_clear_{chosen}"):
        st.session_state.pop("pc_cell", None)
        st.session_state.pop(f"pc_chart_{chosen}", None)
        st.rerun()

    sel = cell_proteins(df, li, ci)
    if sel.empty:
        return
    view = sel[["protein_id", "length", "cost_mean", "cost_index", "cost_z",
                "expensive_frac", "product", "gene_name"]].head(500)
    st.caption("Ordenadas por `cost_z` (las más caras para su especie, arriba); "
               "máximo 500 filas en la tabla.")
    picked = st.dataframe(
        view, hide_index=True, height=260, on_select="rerun",
        selection_mode="single-row",
        key=f"pc_table_{chosen}_{li}_{ci}",
        column_config={
            "cost_mean": st.column_config.NumberColumn("coste ~P", format="%.2f"),
            "cost_index": st.column_config.NumberColumn("índice", format="%.3f"),
            "cost_z": st.column_config.NumberColumn("z", format="%.2f"),
            "expensive_frac": st.column_config.NumberColumn("% caros", format="%.1f"),
        },
    )
    rows = list(getattr(getattr(picked, "selection", None), "rows", []) or [])
    if not rows or int(rows[0]) >= len(view):
        return
    chosen_row = sel.iloc[int(rows[0])]
    st.divider()
    st.markdown(f"#### Proteína `{chosen_row['protein_id']}`")
    seq = _sequence_for(chosen, str(root), str(chosen_row["protein_id"]))
    m1, m2, m3, m4 = st.columns(4)
    m1.metric("Longitud", int(chosen_row["length"]))
    m2.metric("Coste", f"{float(chosen_row['cost_mean']):.2f} ~P")
    m3.metric("Índice", f"{float(chosen_row['cost_index']):.2f}x")
    m4.metric("z", f"{float(chosen_row['cost_z']):+.2f}")
    if seq:
        st.caption(f"Secuencia ({len(seq)} aa)")
        st.code(seq, language=None)
    st.markdown("---")
    gene_card.render_gene_card(gene_from_row(chosen_row), chosen, root,
                               key_prefix=f"pc_{chosen}_{li}_{ci}")


@st.cache_data(show_spinner=False)
def _sequence_for(genome: str, data_root: str, protein_id: str) -> str:
    path = proteome_path(Path(data_root), genome)
    if path is None:
        return ""
    for pid, seq in _STATS.parse_fasta(path):
        if pid == protein_id:
            return seq
    return ""
