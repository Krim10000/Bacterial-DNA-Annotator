"""GUI de pockets de sigma: tabla, 3D, HMMER y validación de literatura.

No asigna función. Un pocket de sigma no es promotor ni complejo sigma-ADN.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd
import streamlit as st

BASE = Path("data/sigma/structures")
POCKETS = BASE / "sigma_pockets_enriched.tsv"
HMMER = BASE / "sigma_hmmer_domains.tsv"
LITERATURE = Path("data/allostery/literature_validation.tsv")
LITERATURE_UNIPROT = Path("data/allostery/literature_validation_uniprot.tsv")


def _read(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_pockets(data_root: Path | str) -> pd.DataFrame:
    root = Path(data_root)
    rows = _read(root / "sigma/structures/sigma_pockets_enriched.tsv")
    domains: dict[str, list[str]] = {}
    for d in _read(root / "sigma/structures/sigma_hmmer_domains.tsv"):
        if d.get("domain") and d["domain"] != "no_hit":
            domains.setdefault(d["accession"], []).append(d["domain"])
    for r in rows:
        r["domains"] = ", ".join(sorted(set(domains.get(r["accession"], [])))) or "no_hit"
    return pd.DataFrame(rows)


def load_literature(data_root: Path | str) -> pd.DataFrame:
    root = Path(data_root) / "allostery"
    rows = _read(root / "literature_validation.tsv")
    rows += _read(root / "literature_validation_uniprot.tsv")
    return pd.DataFrame(rows)


def resumen(df: pd.DataFrame) -> dict[str, int]:
    return {
        "pockets": len(df),
        "accessions": df["accession"].nunique() if len(df) else 0,
        "high": int((df["local_class"] == "high").sum()) if len(df) else 0,
        "medium": int((df["local_class"] == "medium").sum()) if len(df) else 0,
        "low": int((df["local_class"] == "low").sum()) if len(df) else 0,
    }


def _viewer(pdb: Path, residues: str) -> None:
    try:
        import py3Dmol
        from stmol import showmol
    except Exception:
        st.caption("py3Dmol/stmol no disponibles.")
        return
    text = pdb.read_text(errors="replace")
    view = py3Dmol.view(width=760, height=480)
    view.addModel(text, "pdb")
    view.setStyle({"cartoon": {"color": "spectrum", "opacity": 0.9}})
    ids = []
    for tok in str(residues or "").split():
        chain, _, resi = tok.rpartition("_")
        try:
            ids.append(int(resi))
        except ValueError:
            continue
    if ids:
        view.addStyle({"resi": ids}, {"stick": {"radius": 0.18,
                                                "colorscheme": "orangeCarbon"}})
    view.zoomTo()
    showmol(view, height=480, width=760)


def render(data_root: Path | str, genome: str | None = None) -> None:
    st.markdown("### 🧫 Sigma pockets (P2Rank)")
    st.caption(
        "Pocket del **monómero sigma**, no del promotor ni del complejo "
        "sigma–ADN. El naranja son los residuos del pocket."
    )
    df = load_pockets(data_root)
    if genome:
        df = df[df["genome"] == genome]
        if df.empty:
            st.info(
                f"No hay pockets de sigma para `{genome}`. "
                "El genoma puede no tener estructuras P2Rank de factores sigma."
            )
            return
    if df.empty:
        st.warning("No hay `sigma_pockets_enriched.tsv`.")
        return
    s = resumen(df)
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Pockets", s["pockets"])
    c2.metric("Accesiones", s["accessions"])
    c3.metric("pLDDT high", s["high"])
    c4.metric("pLDDT low", s["low"])

    f1, f2, f3 = st.columns(3)
    genomes = sorted(df["genome"].unique())
    if not genome:
        genome = f1.selectbox("Genoma", ["todos"] + genomes, key="sigp_genome")
    else:
        f1.caption(f"Genoma activo: `{genome}`")
    types = sorted(df["sigma_type"].unique())
    stype = f2.multiselect("Tipo sigma", types, default=types, key="sigp_types")
    classes = ["high", "medium", "low", "not_available"]
    lclass = f3.multiselect("pLDDT local", classes, default=classes,
                            key="sigp_class")
    query = st.text_input("Buscar gen, accesión o residuo", key="sigp_query")
    view = df[df["sigma_type"].isin(stype) & df["local_class"].isin(lclass)]
    if genome != "todos":
        view = view[view["genome"] == genome]
    if query:
        mask = view.apply(lambda c: c.astype(str).str.contains(
            query, case=False, na=False)).any(axis=1)
        view = view[mask]
    st.caption(f"{len(view):,} pockets")
    cols = ["genome", "gene_name", "sigma_type", "countable", "accession",
            "pocket_rank", "score", "probability", "local_class",
            "local_plddt_mean", "domains"]
    st.dataframe(view[cols].head(500), width="stretch", hide_index=True)
    if len(view) > 500:
        st.caption("Tabla limitada a 500 filas; usá filtros para acotar.")

    st.divider()
    st.markdown("#### 3D del sigma y pocket")
    accs = sorted(view["accession"].unique())
    if not accs:
        st.info("Sin accesiones para los filtros.")
        return
    acc = st.selectbox("Accesión", accs, key="sigp_acc")
    sub = view[view["accession"] == acc]
    ranks = sorted({int(x) for x in sub["pocket_rank"] if str(x).isdigit()})
    options = ["todos"] + [str(r) for r in ranks]
    rank = st.selectbox("Pocket", options, key="sigp_rank") if ranks else "todos"
    if rank == "todos":
        row = sub.iloc[0]
        residues = " ".join(str(x) for x in sub["residues"] if str(x).strip())
        st.caption(
            f"{row.get('gene_name','') or '—'} · {row['sigma_type']} · "
            f"{len(sub)} pockets del monómero · dominios: {row['domains']}"
        )
    else:
        row = sub[sub["pocket_rank"].astype(str) == str(rank)].iloc[0]
        residues = row["residues"]
        st.caption(
            f"{row.get('gene_name','') or '—'} · {row['sigma_type']} · "
            f"pocket {rank} · {row['local_class']} · pLDDT local "
            f"{row['local_plddt_mean']} · dominios: {row['domains']}"
        )
    pdb = Path(data_root) / "sigma" / "structures" / "sigma_afdb" / f"{acc}.pdb"
    if pdb.exists():
        _viewer(pdb, residues)
    else:
        st.warning(f"No hay PDB para {acc}.")
    st.caption(
        "Límite: el visor muestra un monómero AFDB; no hay ADN, promotor ni "
        "complejo sigma–anti-sigma."
    )

    with st.expander("📚 Validación de literatura (pocket recovery)", expanded=False):
        lit = load_literature(data_root)
        if lit.empty:
            st.info("No hay `literature_validation.tsv`.")
        else:
            st.dataframe(lit, width="stretch", hide_index=True)
            st.caption(
                "PurR top-1 8/11; LacI top-4 17/19. No valida el filtro completo "
                "de carga/tamaño; solo recuperación geométrica."
            )
