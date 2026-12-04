"""Pruebas de ``webapp/status_i18n.py``: estados técnicos → etiqueta visible.

Regla de negocio: el valor técnico (``assigned``, ``ambiguous``…) no cambia en
datos, TSV ni JSON; solo la etiqueta que se pinta se traduce. Los estados
desconocidos se muestran tal cual: la interfaz nunca inventa una traducción.
"""
from __future__ import annotations

import math

import pandas as pd
import pytest

import i18n
import status_i18n

#: Estados que el contrato exige como mínimo.
REQUIRED = {
    "assigned", "ambiguous", "unresolved", "candidate", "incomplete",
    "validated", "consensus", "novel", "anomalous", "documented", "curated",
    "legacy", "strong_suspicion", "weak_suspicion", "topology_only",
    "role_suspected", "regulator_missing", "no_gold", "partial", "unknown",
    "yes", "no", "present", "absent", "template_complete", "template_partial",
    "signed_loop_candidate", "theoretical_candidate", "known_ligand_match",
    "theoretical_dbd",
}


@pytest.fixture(autouse=True)
def _reset_language():
    i18n.set_language("es")
    yield
    i18n.set_language("es")


def test_required_statuses_have_three_natural_labels():
    assert REQUIRED <= set(status_i18n.STATUS_LABELS)
    for status in REQUIRED:
        labels = status_i18n.STATUS_LABELS[status]
        assert set(labels) >= {"es", "en", "zh"}, status
        for lang in ("es", "en", "zh"):
            assert str(labels[lang]).strip(), f"{status}/{lang} vacío"


def test_spanish_label_is_not_the_raw_english_status():
    """En la UI en español no deben verse estados ingleses como ``assigned``."""
    # ``no`` es idéntico en español e inglés: no es un texto inglés crudo.
    identicos = {"no"}
    i18n.set_language("es")
    for status in REQUIRED - identicos:
        label = status_i18n.status_label(status)
        assert label != status, f"{status} se muestra crudo en español"


def test_status_label_translates_by_active_language():
    i18n.set_language("es")
    assert status_i18n.status_label("assigned") == "asignado"
    assert status_i18n.status_label("ambiguous") == "ambiguo"
    assert status_i18n.status_label("unresolved") == "sin resolver"
    assert status_i18n.status_label("strong_suspicion") == "sospecha fuerte"
    i18n.set_language("en")
    assert status_i18n.status_label("assigned") == "assigned"
    assert status_i18n.status_label("strong_suspicion") == "strong suspicion"
    i18n.set_language("zh")
    assert status_i18n.status_label("assigned") == "已分配"
    assert status_i18n.status_label("unresolved") == "未解析"


def test_status_label_accepts_aliases_and_keeps_unknown_values():
    i18n.set_language("en")
    assert status_i18n.status_label("strong suspicion") == "strong suspicion"
    assert status_i18n.status_label("Strong-Suspicion") == "strong suspicion"
    assert status_i18n.status_label("estado_inventado") == "estado_inventado"
    assert status_i18n.status_label("") == ""
    assert status_i18n.status_label(None) is None
    assert math.isnan(status_i18n.status_label(float("nan")))
    assert status_i18n.status_label(3) == 3


def test_translate_status_columns_returns_copy_and_keeps_other_columns():
    df = pd.DataFrame({
        "locus_tag": ["A", "B", "C"],
        "estado": ["assigned", "ambiguous", "unresolved"],
        "otra": ["x", "y", "z"],
    })
    i18n.set_language("es")
    view = status_i18n.translate_status_columns(df, ["estado"])
    assert view is not df
    assert list(view["estado"]) == ["asignado", "ambiguo", "sin resolver"]
    # La copia mostrada cambia, el DataFrame original no (descarga intacta).
    assert list(df["estado"]) == ["assigned", "ambiguous", "unresolved"]
    assert list(view["otra"]) == ["x", "y", "z"]
    assert list(df["otra"]) == ["x", "y", "z"]


def test_translate_status_columns_missing_and_unlisted_columns_survive():
    df = pd.DataFrame({"a": ["assigned"], "b": ["ambiguous"]})
    view = status_i18n.translate_status_columns(df, ["estado", "a"])
    assert list(view.columns) == ["a", "b"]
    assert view["a"].iloc[0] == "asignado"
    assert view["b"].iloc[0] == "ambiguous"
    assert status_i18n.translate_status_columns(None, ["estado"]) is None


def test_translate_status_columns_keeps_unknown_values_and_nan():
    df = pd.DataFrame({"estado": ["raro", None]})
    view = status_i18n.translate_status_columns(df, ["estado"])
    assert view["estado"].iloc[0] == "raro"
    assert pd.isna(view["estado"].iloc[1])


def test_translate_status_columns_number_column_is_untouched():
    df = pd.DataFrame({"n": [1, 2]})
    view = status_i18n.translate_status_columns(df, ["n"])
    assert list(view["n"]) == [1, 2]


def test_chinese_labels_are_actually_chinese():
    import re

    values = [labels["zh"] for labels in status_i18n.STATUS_LABELS.values()]
    with_cjk = sum(1 for v in values if re.search(r"[\u4e00-\u9fff]", v))
    assert with_cjk / len(values) > 0.8


def test_status_labels_helper_translates_filters():
    i18n.set_language("zh")
    labels = status_i18n.status_labels(["assigned", "ambiguous"])
    assert labels == {"assigned": "已分配", "ambiguous": "含糊"}
