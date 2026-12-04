"""Pruebas de la vista de coste de aminoácidos (``webapp/protein_cost_view.py``).

El mapa se calcula **desde el proteoma deducido**. Estas pruebas montan FASTA
sintéticos en ``tmp_path`` y comprueban: cálculo de coste por proteína, rejilla
logarítmica en longitud, acumulación de extremos, densidad, selección de celda y
que ``render`` funciona dentro de un ``Streamlit AppTest`` real.

No leen los datos del pipeline.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

import protein_cost_view as view

WEBAPP = Path(__file__).resolve().parents[1] / "webapp"

#: 6 proteínas: dos idénticas (misma celda), una carísima, una larga y barata,
#: una corta y una con ambiguos.
PROTEINS = {
    "p_a": "A" * 100,                    # 100 aa, 11.7 ~P
    "p_b": "A" * 100,                    # idéntica a p_a
    "p_caro": "W" * 200,                 # 200 aa, 74.3 ~P
    "p_largo": "A" * 2000,               # 2000 aa, barata
    "p_corto": "G" * 40,                 # 40 aa
    "p_amb": "AAXX*B" + "L" * 60,        # 62 aa canónicos
}


def _root(tmp: Path) -> Path:
    root = tmp / "data"
    gdir = root / "annotations_ab_initio" / "g1"
    gdir.mkdir(parents=True)
    text = "".join(f">{pid}\n{seq}\n" for pid, seq in PROTEINS.items())
    (gdir / "proteins.faa").write_text(text, encoding="utf-8")
    (gdir / "protein_paths.tsv").write_text(
        "protein_id\tproduct\tgene\n"
        "p_a\tproteína A\tgenA\n"
        "p_caro\tproteína carísima\tgenC\n",
        encoding="utf-8")
    return root


@pytest.fixture()
def root(tmp_path: Path) -> Path:
    return _root(tmp_path)


def test_genomes_descubre_proteomas(root: Path):
    assert view.genomes(root) == ["g1"]
    assert view.proteome_path(root, "g1") is not None
    assert view.proteome_path(root, "no_existe") is None


def test_coste_calculado_desde_el_fasta(root: Path):
    df = view.load_proteome(str(view.proteome_path(root, "g1")))
    assert len(df) == len(PROTEINS)
    by = df.set_index("protein_id")
    assert by.loc["p_a", "length"] == 100
    assert by.loc["p_a", "cost_mean"] == pytest.approx(11.7)
    assert by.loc["p_caro", "cost_mean"] == pytest.approx(74.3)
    assert by.loc["p_largo", "length"] == 2000
    # ambigüedad: 62 canónicos y 4 no canónicos
    assert by.loc["p_amb", "length"] == 62
    assert by.loc["p_amb", "n_ambig"] == 4


def test_anotacion_une_producto(root: Path):
    ann = view.load_annotation(str(root), "g1")
    assert set(ann["protein_id"]) >= {"p_a", "p_caro"}
    prod = dict(zip(ann["protein_id"], ann["product"]))
    assert prod["p_a"] == "proteína A"
    # p_corto no tiene fila en protein_paths.tsv y no debe inventarse
    assert "p_corto" not in prod


def test_costes_relativos_dentro_de_la_especie(root: Path):
    df = view.with_relative_cost(view.load_proteome(str(view.proteome_path(root, "g1"))))
    assert {"cost_index", "cost_z"} <= set(df.columns)
    assert df["cost_index"].mean() == pytest.approx(1.0, abs=0.35)
    caro = df.set_index("protein_id").loc["p_caro"]
    barato = df.set_index("protein_id").loc["p_a"]
    assert caro["cost_z"] > 0 > barato["cost_z"]


def test_rejilla_log_y_bordes(root: Path):
    df = view.load_proteome(str(view.proteome_path(root, "g1")))
    x, y = view.make_edges(df["length"], df["cost_mean"])
    assert len(x) > 3 and np.all(np.diff(x) > 0), "X debe ser creciente"
    assert x[0] <= df["length"].min()
    assert x[-1] >= float(df["length"].quantile(0.5)), "el eje llega a la mediana"
    assert np.allclose(np.diff(y), np.diff(y)[0]), "Y en pasos constantes"
    # El eje se ajusta al grueso; el extremo se acumula en el borde abierto.
    binned = view.assign_bins(df, x, y).set_index("protein_id")
    assert int(binned.loc["p_caro", "ci"]) == len(y) - 2, "coste extremo al borde"
    assert int(binned.loc["p_largo", "li"]) == len(x) - 2, "longitud extrema al borde"


def test_densidad_conserva_todas_las_proteinas(root: Path):
    df = view.with_relative_cost(view.load_proteome(str(view.proteome_path(root, "g1"))))
    x, y = view.make_edges(df["length"], df["cost_mean"])
    binned = view.assign_bins(df, x, y)
    assert binned["li"].min() >= 0 and binned["li"].max() <= len(x) - 2
    assert binned["ci"].min() >= 0 and binned["ci"].max() <= len(y) - 2
    long = view.density_long(binned, x, y)
    assert len(long) == (len(x) - 1) * (len(y) - 1)
    assert int(long["n"].sum()) == len(df)   # nada se pierde en los bordes
    assert (long["n"] > 0).sum() >= 4
    assert long["len_label"].str.len().min() > 0
    assert long["cost_label"].str.len().min() > 0
    interior = long[(long["li"] > 0) & (long["li"] < long["li"].max())]
    assert interior["len_label"].str.contains("–").all()
    assert len(long) <= view.X_BINS * (view.Y_BINS + 4)


def test_celda_y_ficha(root: Path):
    df = view.with_relative_cost(view.load_proteome(str(view.proteome_path(root, "g1"))))
    x, y = view.make_edges(df["length"], df["cost_mean"])
    binned = view.assign_bins(df, x, y)
    long = view.density_long(binned, x, y)
    cell = long[long["n"] == 2]
    assert len(cell) == 1, "las dos proteínas idénticas deben compartir celda"
    li, ci = int(cell.iloc[0]["li"]), int(cell.iloc[0]["ci"])
    sel = view.cell_proteins(binned, li, ci)
    assert set(sel["protein_id"]) == {"p_a", "p_b"}
    gene = view.gene_from_row(sel.iloc[0])
    assert gene["gene_id"] in {"p_a", "p_b"}
    assert gene["gene_type"] == "CDS"
    assert gene["length"] == 100


@pytest.mark.parametrize("event,esperado", [
    ({"selection": {"cell": [{"li": 3, "ci": 7}]}}, (3, 7)),
    ({"selection": {"cell": []}}, None),
    ({}, None),
    (None, None),
    ({"selection": {"cell": [{"li": "x", "ci": 7}]}}, None),
])
def test_selected_cell(event, esperado):
    assert view._selected_cell(event) == esperado


def test_render_dibuja_mapa(root: Path):
    script = (
        "import sys\n"
        f"sys.path.insert(0, {str(WEBAPP)!r})\n"
        "import protein_cost_view\n"
        f"protein_cost_view.render({str(root)!r}, 'g1')\n"
    )
    at = AppTest.from_string(script, default_timeout=120).run()
    assert not at.exception, [e.value for e in at.exception]
    assert len(at.get("vega_lite_chart")) == 1, "falta el mapa de calor"
    assert len(at.metric) >= 4
    assert any("Sin celda elegida" in str(i.value) for i in at.info)


def test_render_lista_proteinas_de_una_celda_sembrada(root: Path):
    """Con la celda ya elegida (clic simulado) aparece la tabla de proteínas."""
    df = view.with_relative_cost(view.load_proteome(str(view.proteome_path(root, "g1"))))
    x, y = view.make_edges(df["length"], df["cost_mean"])
    long = view.density_long(view.assign_bins(df, x, y), x, y)
    cell = long[long["n"] == 2].iloc[0]
    script = (
        "import sys\n"
        f"sys.path.insert(0, {str(WEBAPP)!r})\n"
        "import streamlit as st\n"
        "import protein_cost_view\n"
        f"st.session_state['pc_cell'] = ('g1', {int(cell['li'])}, {int(cell['ci'])})\n"
        f"protein_cost_view.render({str(root)!r}, 'g1')\n"
    )
    at = AppTest.from_string(script, default_timeout=120).run()
    assert not at.exception, [e.value for e in at.exception]
    assert at.dataframe, "falta la tabla de la celda"
    tabla = at.dataframe[0].value
    assert len(tabla) == 2
    assert set(tabla["protein_id"]) == {"p_a", "p_b"}
