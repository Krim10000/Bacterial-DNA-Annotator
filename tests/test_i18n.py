"""Comprueban que las traducciones estén completas y no rompan el formato.

Si añades una cadena nueva a la interfaz, ejecuta
``python tools/extract_ui_strings.py`` y traduce las claves que falten.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

import i18n

ROOT = Path(__file__).resolve().parents[1]
LOCALES = ROOT / "webapp" / "locales"


def _json(name: str) -> dict:
    return json.loads((LOCALES / name).read_text(encoding="utf-8"))


@pytest.fixture(autouse=True)
def _reset_language():
    i18n.set_language("es")
    yield
    i18n.set_language("es")


def test_catalogs_cover_every_source_string():
    source = set(_json("_source.json"))
    for lang in ("en", "zh"):
        catalog = _json(f"{lang}.json")
        missing = source - set(catalog)
        assert not missing, f"{lang} sin traducir: {sorted(missing)[:10]}"
        assert not [k for k, v in catalog.items() if not str(v).strip()]


def test_translations_keep_placeholders_and_markup():
    source = _json("_source.json")
    for lang in ("en", "zh"):
        catalog = _json(f"{lang}.json")
        for key in source:
            value = catalog[key]
            # mismos placeholders {x}
            assert sorted(re.findall(r"\{\w+\}", key)) == sorted(
                re.findall(r"\{\w+\}", value)), f"{lang}: placeholders en {key!r}"
            # mismo número de backticks y de negritas
            assert key.count("`") == value.count("`"), f"{lang}: backticks en {key!r}"
            assert key.count("**") == value.count("**"), f"{lang}: negritas en {key!r}"


def test_chinese_is_actually_chinese():
    catalog = _json("zh.json")
    with_cjk = sum(1 for v in catalog.values() if re.search(r"[\u4e00-\u9fff]", v))
    assert with_cjk / len(catalog) > 0.35, "demasiadas entradas sin caracteres chinos"


def test_english_differs_from_spanish():
    catalog = _json("en.json")
    changed = sum(1 for k, v in catalog.items() if k != v)
    assert changed / len(catalog) > 0.9


def test_tr_and_textos_resolve_language():
    i18n.set_language("en")
    assert i18n.tr("Idioma") == "Language"
    assert i18n.tr("🗺️ Metabolismo") == "🗺️ Metabolism"
    assert i18n.tr("⚖️ Composición") == "⚖️ Composition"
    i18n.set_language("zh")
    assert i18n.tr("🗺️ Metabolismo") == "🗺️ 代谢"
    assert i18n.tr("cadena que no existe") == "cadena que no existe"
    from textos import T

    assert T["mode_annotate"].startswith("🧬")
    i18n.set_language("es")
    assert i18n.tr("Idioma") == "Idioma"


def test_unknown_language_falls_back_to_spanish():
    i18n.set_language("xx")
    assert i18n.get_language() == "es"

# ------------------------------------------------ chrome de Streamlit
def test_selectbox_empty_gets_translated_placeholder():
    from i18n import _inject_placeholder

    kwargs: dict = {"index": None}
    _inject_placeholder("selectbox", kwargs)
    assert kwargs["placeholder"] == "Elige una opción"

    i18n.set_language("en")
    kwargs = {"index": None}
    _inject_placeholder("selectbox", kwargs)
    assert kwargs["placeholder"] == "Choose an option"

    i18n.set_language("zh")
    kwargs = {"index": None}
    _inject_placeholder("selectbox", kwargs)
    assert kwargs["placeholder"] == "请选择一个选项"


def test_selectbox_with_default_or_explicit_placeholder_is_untouched():
    from i18n import _inject_placeholder

    # Con selección por defecto (index=0 por omisión) no se inyecta nada.
    kwargs: dict = {}
    _inject_placeholder("selectbox", kwargs)
    assert "placeholder" not in kwargs

    # El placeholder explícito del llamador manda y se traduce con tr().
    kwargs = {"index": None, "placeholder": "Mi marcador"}
    _inject_placeholder("selectbox", kwargs)
    assert kwargs["placeholder"] == "Mi marcador"


def test_multiselect_empty_gets_translated_placeholder():
    from i18n import _inject_placeholder

    i18n.set_language("es")
    kwargs: dict = {}
    _inject_placeholder("multiselect", kwargs)
    assert kwargs["placeholder"] == "Elige una o más opciones"

    # Con una selección por defecto el marcador no se ve: no se inyecta.
    kwargs = {"default": ["a"]}
    _inject_placeholder("multiselect", kwargs)
    assert "placeholder" not in kwargs

    i18n.set_language("en")
    kwargs = {}
    _inject_placeholder("multiselect", kwargs)
    assert kwargs["placeholder"] == "Choose one or more options"


def test_placeholder_keys_are_in_catalogs():
    source = set(_json("_source.json"))
    for key in ("Elige una opción", "Elige una o más opciones"):
        assert key in source, key
        for lang in ("en", "zh"):
            assert _json(f"{lang}.json")[key].strip(), f"{lang}: {key}"
