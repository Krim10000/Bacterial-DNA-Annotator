"""Pruebas del catálogo de genomas y su vista (Fase 3 del rediseño GUI).

Cubren, sin red y con ``tmp_path``:

- ``webapp/catalog.py``: métricas tolerantes, conteos de filas, filtros,
  búsqueda, comparación (dedup/tope/desconocidos) y resumen de disponibilidad.
- ``webapp/catalog_view.py``: contrato de subvistas, lista de comparación y
  TSV; que importar la vista no arranca Streamlit; y (si Streamlit está
  instalado) un AppTest del flujo explorar → comparar → referencia.
"""
from __future__ import annotations

import doctest
import json
import subprocess
import sys
from pathlib import Path

import pytest

import catalog
import catalog_view

ROOT = Path(__file__).resolve().parents[1]
WEBAPP = ROOT / "webapp"


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------
@pytest.fixture(autouse=True)
def _clear_cache():
    """La caché es de proceso: cada test arranca y termina sin conteos viejos."""
    catalog.clear_cache()
    yield
    catalog.clear_cache()


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


@pytest.fixture
def data_root(tmp_path: Path) -> Path:
    """Catálogo mínimo: g1 completo y g2 solo con genes."""
    root = tmp_path / "data"
    _write(root / "regulation" / "g1" / "genes.tsv",
           "genome\tgene_id\n"
           "g1\tg1_1\n"
           "g1\tg1_2\n")
    _write(root / "regulation" / "g1" / "operons.tsv",
           "operon_id\tlabel\n"
           "g1:1\top_1\n")
    _write(root / "regulation" / "g1" / "operon_genes.tsv",
           "operon_id\tgene_id\n"
           "g1:1\tg1_1\n"
           "g1:1\tg1_2\n")
    _write(root / "sigma" / "g1" / "sigma_summary.json",
           json.dumps({"n_factors": 4, "n_factors_validated": 2}))
    _write(root / "labels" / "gene_evidence" / "g1.tsv",
           "genome\tgene_id\n"
           "g1\tg1_1\n")
    _write(root / "regulation" / "g2" / "genes.tsv",
           "genome\tgene_id\n"
           "g2\tg2_1\n")
    return root


# ---------------------------------------------------------------------------
# catalog_genomes
# ---------------------------------------------------------------------------
def test_catalog_genomes_requires_genes_and_sorts(data_root: Path):
    # Directorio sin genes.tsv, fichero suelto y directorio oculto: se ignoran.
    _write(data_root / "regulation" / "g0" / "operons.tsv", "operon_id\n")
    _write(data_root / "regulation" / "notas.md", "no es un genoma")
    _write(data_root / "regulation" / ".tmp" / "genes.tsv",
           "genome\tgene_id\n.tmp\tx\n")
    assert catalog.catalog_genomes(data_root) == ["g1", "g2"]
    assert catalog.catalog_genomes(data_root / "no-existe") == []


def test_catalog_genomes_accepts_none(monkeypatch, tmp_path: Path):
    _write(tmp_path / "regulation" / "g1" / "genes.tsv", "genome\n")
    monkeypatch.setenv("DNA_DATA_ROOT", str(tmp_path))
    assert catalog.catalog_genomes(None) == ["g1"]


# ---------------------------------------------------------------------------
# genome_metrics
# ---------------------------------------------------------------------------
def test_genome_metrics_complete(data_root: Path):
    metrics = catalog.genome_metrics(data_root, "g1")
    assert metrics["genome"] == "g1"
    assert metrics["genes"] == 2
    assert metrics["operons"] == 1
    assert metrics["operon_genes"] == 2
    assert metrics["sigma_factors"] == 4
    assert metrics["sigma_validated"] == 2
    assert metrics["has_operons"] is True
    assert metrics["has_sigma"] is True
    assert metrics["has_labels"] is True
    assert metrics["errors"] == []


def test_genome_metrics_tolerates_missing_optional_files(data_root: Path):
    # g2 solo tiene genes.tsv: el resto es ausencia normal, no un error.
    metrics = catalog.genome_metrics(data_root, "g2")
    assert metrics["genes"] == 1
    assert metrics["operons"] == 0
    assert metrics["operon_genes"] == 0
    assert metrics["has_operons"] is False
    assert metrics["has_sigma"] is False
    assert metrics["has_labels"] is False
    assert metrics["errors"] == []


def test_genome_metrics_unknown_genome_is_zeroed_not_raised(data_root: Path):
    metrics = catalog.genome_metrics(data_root, "fantasma")
    assert metrics["genome"] == "fantasma"
    assert (metrics["genes"], metrics["operons"], metrics["operon_genes"]) == (
        0, 0, 0)
    assert (metrics["sigma_factors"], metrics["sigma_validated"]) == (0, 0)
    assert metrics["has_operons"] is metrics["has_sigma"] is False
    assert metrics["errors"] == ["sin genes.tsv"]
    empty = catalog.genome_metrics(data_root, "   ")
    assert empty["genome"] == "" and empty["errors"]


def test_genome_metrics_tolerates_bad_sigma_json(data_root: Path):
    sigma = data_root / "sigma" / "g1" / "sigma_summary.json"
    sigma.write_text("{no es json", encoding="utf-8")
    corrupt = catalog.genome_metrics(data_root, "g1")
    assert corrupt["has_sigma"] is False
    assert corrupt["sigma_factors"] == 0
    assert any("sigma_summary.json" in error for error in corrupt["errors"])

    sigma.write_text("[1, 2, 3]", encoding="utf-8")
    not_object = catalog.genome_metrics(data_root, "g1")
    assert not_object["has_sigma"] is False
    assert any("objeto JSON" in error for error in not_object["errors"])

    sigma.write_text(json.dumps({"n_factors": "muchos"}), encoding="utf-8")
    bad_value = catalog.genome_metrics(data_root, "g1")
    assert bad_value["has_sigma"] is True
    assert bad_value["sigma_factors"] == 0
    assert any("n_factors" in error for error in bad_value["errors"])


def test_count_rows_without_header(data_root: Path):
    _write(data_root / "regulation" / "g2" / "genes.tsv",
           "g2\tg2_1\n"
           "g2\tg2_2\n")
    assert catalog.genome_metrics(data_root, "g2")["genes"] == 2


def test_count_cache_is_invalidated_when_file_changes(data_root: Path):
    genes = data_root / "regulation" / "g1" / "genes.tsv"
    assert catalog.genome_metrics(data_root, "g1")["genes"] == 2
    with genes.open("a", encoding="utf-8") as handle:
        handle.write("g1\tg1_3\n")
    assert catalog.genome_metrics(data_root, "g1")["genes"] == 3
    catalog.clear_cache()
    assert catalog.genome_metrics(data_root, "g1")["genes"] == 3


# ---------------------------------------------------------------------------
# catalog_table
# ---------------------------------------------------------------------------
def test_catalog_table_is_alphabetical(data_root: Path):
    assert [row["genome"] for row in catalog.catalog_table(data_root)] == [
        "g1", "g2"]


def test_catalog_table_search_is_case_insensitive(data_root: Path):
    assert [row["genome"] for row in catalog.catalog_table(
        data_root, search="G1")] == ["g1"]
    assert catalog.catalog_table(data_root, search="  ") == \
        catalog.catalog_table(data_root)
    assert catalog.catalog_table(data_root, search="zzz") == []


def test_catalog_table_filters(data_root: Path):
    assert [row["genome"] for row in catalog.catalog_table(
        data_root, min_genes=2)] == ["g1"]
    assert [row["genome"] for row in catalog.catalog_table(
        data_root, min_operons=1)] == ["g1"]
    assert [row["genome"] for row in catalog.catalog_table(
        data_root, min_genes=1)] == ["g1", "g2"]
    assert catalog.catalog_table(data_root, min_genes="no-numero") == \
        catalog.catalog_table(data_root)


def test_catalog_table_only_complete(data_root: Path):
    # only_complete exige genes > 0 y operones > 0: g2 queda fuera.
    complete = catalog.catalog_table(data_root, only_complete=True)
    assert [row["genome"] for row in complete] == ["g1"]
    combined = catalog.catalog_table(data_root, search="g",
                                     min_genes=2, only_complete=True)
    assert [row["genome"] for row in combined] == ["g1"]


# ---------------------------------------------------------------------------
# compare
# ---------------------------------------------------------------------------
def test_compare_dedup_and_unknown(data_root: Path):
    rows = catalog.compare(data_root, ["g2", "g1", "g1", "fantasma"])
    assert [row["genome"] for row in rows] == ["g2", "g1"]
    assert rows[0]["genes"] == 1 and not rows[0]["has_operons"]
    assert catalog.compare(data_root, []) == []
    assert catalog.compare(data_root, None) == []
    assert catalog.compare(data_root, "g1") == [
        catalog.genome_metrics(data_root, "g1")]


def test_compare_caps_at_max(data_root: Path):
    extra = [f"x{index:02d}" for index in range(10)]
    for name in extra:
        _write(data_root / "regulation" / name / "genes.tsv",
               f"genome\tgene_id\n{name}\tgene\n")
    rows = catalog.compare(data_root, extra)
    assert len(rows) == catalog.MAX_COMPARE == 8
    assert [row["genome"] for row in rows] == extra[:catalog.MAX_COMPARE]


# ---------------------------------------------------------------------------
# availability_summary
# ---------------------------------------------------------------------------
def test_availability_summary(data_root: Path):
    summary = catalog.availability_summary(data_root)
    assert summary == {
        "n_genomes": 2,
        "with_genes": 2,
        "with_operons": 1,
        "with_sigma": 1,
        "with_labels": 1,
    }


def test_availability_summary_empty_root(tmp_path: Path):
    assert catalog.availability_summary(tmp_path / "vacio") == {
        "n_genomes": 0, "with_genes": 0, "with_operons": 0,
        "with_sigma": 0, "with_labels": 0}


# ---------------------------------------------------------------------------
# Doctests e importación limpia
# ---------------------------------------------------------------------------
def test_doctests_pass():
    for module in (catalog, catalog_view):
        failures, tests = doctest.testmod(module)
        assert failures == 0, f"{module.__name__}: {failures} doctests fallan"
        assert tests > 0, f"{module.__name__} no tiene doctests"


def test_modules_import_without_streamlit_or_pandas():
    """Importar los módulos no debe arrancar Streamlit ni cargar pandas."""
    code = (
        "import sys\n"
        f"sys.path.insert(0, {str(WEBAPP)!r})\n"
        "import catalog\n"
        "assert 'streamlit' not in sys.modules, 'catalog importa streamlit'\n"
        "assert 'pandas' not in sys.modules, 'catalog importa pandas'\n"
        "import catalog_view\n"
        "assert 'streamlit' not in sys.modules, 'vista importa streamlit'\n"
        "print('ok')\n")
    result = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True,
        timeout=120, cwd=ROOT)
    assert result.returncode == 0, result.stderr
    assert "ok" in result.stdout


# ---------------------------------------------------------------------------
# catalog_view: helpers puros
# ---------------------------------------------------------------------------
def test_subview_contract():
    keys = [key for key, _ in catalog_view.SUBVIEWS]
    assert keys == ["explorar", "comparar", "referencia"]
    assert catalog_view.DEFAULT_SUBVIEW == "explorar"
    assert len(keys) <= 4  # regla del rediseño: máximo 4 subvistas
    assert catalog_view.normalize_subview("comparar") == "comparar"
    assert catalog_view.normalize_subview("referencia") == "referencia"
    assert catalog_view.normalize_subview("otra") == "explorar"
    assert catalog_view.normalize_subview(None) == "explorar"
    labels = catalog_view.subview_labels()
    assert len(labels) == len(keys) and all(label.strip() for label in labels)


def test_add_to_compare_is_unique_and_capped():
    assert catalog_view.add_to_compare([], "g1") == ["g1"]
    assert catalog_view.add_to_compare(["g1"], "g1") == ["g1"]
    assert catalog_view.add_to_compare(["g1", "g2"], "g2") == ["g1", "g2"]
    full = [f"g{index}" for index in range(catalog_view.MAX_COMPARE_SESSION)]
    assert catalog_view.add_to_compare(full, "nuevo") == full
    assert catalog_view.add_to_compare([], "") == []
    three = catalog_view.add_to_compare(["g1", "g2"], "g3", max_items=3)
    assert three == ["g1", "g2", "g3"]


def test_download_tsv_has_stable_headers(data_root: Path):
    rows = catalog.compare(data_root, ["g1", "g2"])
    lines = catalog_view.compare_download_tsv(rows).splitlines()
    headers = lines[0].split("\t")
    assert headers == [label for _, label in catalog_view.COLUMNS]
    assert len(lines) == 1 + len(rows)
    assert [line.split("\t")[0] for line in lines[1:]] == ["g1", "g2"]
    # Los booleanos se exportan como 1/0 (dato estable, no presentación).
    labels_column = headers.index("Etiquetas")
    assert lines[1].split("\t")[labels_column] == "1"
    assert lines[2].split("\t")[labels_column] == "0"


# ---------------------------------------------------------------------------
# catalog_view: AppTest (opcional si Streamlit no está instalado)
# ---------------------------------------------------------------------------
@pytest.fixture
def nav_log(tmp_path: Path, monkeypatch) -> Path:
    log = tmp_path / "navegacion.log"
    monkeypatch.setenv("CATALOG_NAV_LOG", str(log))
    return log


def test_catalog_view_renders_and_navigates(data_root: Path, tmp_path: Path,
                                            nav_log: Path):
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    import i18n

    i18n.set_language("es")  # etiquetas predecibles en el AppTest
    out_root = tmp_path / "out"
    script = tmp_path / "catalog_app.py"
    script.write_text(
        "import os, sys\n"
        f"sys.path.insert(0, {str(WEBAPP)!r})\n"
        "import catalog_view\n"
        "def navigate(page):\n"
        "    with open(os.environ['CATALOG_NAV_LOG'], 'a', encoding='utf-8') "
        "as handle:\n"
        "        handle.write(page + '\\n')\n"
        f"catalog_view.render({str(data_root)!r}, {str(out_root)!r}, "
        "navigate=navigate)\n", encoding="utf-8")

    def nav_calls() -> list[str]:
        return nav_log.read_text(encoding="utf-8").splitlines() \
            if nav_log.exists() else []

    app = AppTest.from_file(str(script), default_timeout=120)
    app.run()
    assert not list(app.exception)
    assert [str(header.value) for header in app.subheader] == [
        "🔎 Catálogo de genomas"]
    assert [option for radio in app.radio for option in radio.options] == [
        "Explorar el catálogo", "Comparar genomas", "Genomas de referencia"]
    metrics = {metric.label: metric.value for metric in app.metric}
    assert metrics["Genomas"] == "2"
    assert metrics["Con sigma"] == "1"
    assert "Mostrando 2 de 2 genomas." in [
        str(caption.value) for caption in app.caption]
    assert [option for select in app.selectbox for option in select.options] \
        == ["g1", "g2"]
    labels = [button.label for button in app.button]
    assert "🧬 Abrir como mi genoma" in labels
    assert "➕ Añadir a comparación" in labels
    assert "🌳 Ver árbol de vida" in labels
    assert "→ Ir a comparar" in labels

    # Añadir a comparación: lista única en la sesión.
    add_index = labels.index("➕ Añadir a comparación")
    app.button[add_index].click().run()
    assert not list(app.exception)
    assert list(app.session_state["catalog_compare"]) == ["g1"]

    # Abrir el genoma elegido como «Mi genoma» y navegar a Resumen.
    open_index = [index for index, button in enumerate(app.button)
                  if button.label == "🧬 Abrir como mi genoma"][0]
    app.button[open_index].click().run()
    assert not list(app.exception)
    context_value = app.session_state["gui_context"]
    assert context_value["genome"] == "g1"
    assert context_value["origin"] == "catalogo"
    assert nav_calls() == ["resumen"]

    # Ir a comparar cambia de subvista y el multiselect hereda la lista.
    go_index = [index for index, button in enumerate(app.button)
                if button.label == "→ Ir a comparar"][0]
    app.button[go_index].click().run()
    assert not list(app.exception)
    assert app.radio[0].value == "comparar"  # AppTest devuelve la clave
    assert app.session_state["subview_catalogo"] == "comparar"
    assert [list(select.value) for select in app.multiselect] == [["g1"]]

    # Con dos genomas aparecen el gráfico de barras y la descarga TSV.
    app.multiselect[0].set_value(["g1", "g2"]).run()
    assert not list(app.exception)
    assert len(app.get("vega_lite_chart")) == 1  # st.bar_chart
    download = app.get("download_button")
    assert len(download) == 1
    assert "TSV" in str(download[0].label)

    # El árbol de vida navega a la página tree (con caption honesto).
    tree_index = [index for index, button in enumerate(app.button)
                  if button.label == "🌳 Ver árbol de vida"]
    assert tree_index == []  # en «Comparar» no está: solo en «Explorar»
    app.radio[0].set_value("explorar").run()
    tree_index = [index for index, button in enumerate(app.button)
                  if button.label == "🌳 Ver árbol de vida"][0]
    app.button[tree_index].click().run()
    assert not list(app.exception)
    assert nav_calls()[-1] == "tree"

    # Redirección: la sesión pide «comparar» aunque el widget diga «explorar».
    app.session_state["subview_catalogo"] = "comparar"
    app.run()
    assert not list(app.exception)
    assert app.radio[0].value == "comparar"

    # Subvista de referencia: delega en reference_genomes (título propio).
    app.radio[0].set_value("referencia").run()
    assert not list(app.exception)
    assert any("Genomas de referencia" in str(header.value)
               for header in app.subheader)
