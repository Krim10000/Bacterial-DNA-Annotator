"""Extrae las cadenas visibles de la interfaz para el catálogo de traducción.

Uso:
    python tools/extract_ui_strings.py            # escribe y fusiona _source.json
    python tools/extract_ui_strings.py --write    # igual que sin argumentos
    python tools/extract_ui_strings.py --report   # solo cuenta, no escribe
    python tools/extract_ui_strings.py --check    # falla si falta traducir

El catálogo resultante se usa como clave: el texto en español es la clave y
cada idioma aporta su traducción en webapp/locales/<lang>.json.

Descubrimiento
--------------
No hay lista fija de archivos: se recorren todos los ``webapp/*.py`` y se
consideran de interfaz los que llaman a Streamlit (``st.*``/``streamlit.*``),
a ``tr()``/``_t()`` o leen ``T[...]``. Los archivos con error de sintaxis se
avisan y se saltan: la extracción nunca tumba al resto.

Criterio
--------
Se extraen solo cadenas que llegan a la interfaz (argumentos de funciones de
Streamlit, diccionarios de etiquetas, ``tr()`` y el catálogo de ``textos.py``),
no nombres de columnas ni valores de datos. Las f-strings se omiten: sus partes
se traducen en el código con ``tr()`` cuando hace falta.

Además se extrae el **contrato de los módulos** (``modules.discover()`` con
tolerancia a errores transitorios): ``MODULE.name/summary/run_label/category``,
``Option.label``/``Option.help`` y las etiquetas de ``modules/base.py``
(``SCOPES``, ``MODES``, ``scope_label()`` y ``mode_label()``).
"""
from __future__ import annotations

import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LOCALES = ROOT / "webapp" / "locales"
SOURCE = LOCALES / "_source.json"
TEXTOS = "webapp/textos.py"
CREDITS = "webapp/credits.py"
PAGES = "webapp/pages.py"
BRANCHES = "modules/branches.py"

#: Marca de que un archivo pinta interfaz. ``st.``/``streamlit.`` cubren los
#: widgets; ``tr(``/``_t(``/``T[`` cubren los textos ya internacionalizados.
UI_MARK = re.compile(
    r"\b(?:st|streamlit)\.\w+\s*\(|\btr\s*\(|\b_t\s*\(|\bT\s*\["
)

#: Nombres cuyo valor es una etiqueta de interfaz (aunque se pase por variable).
LABEL_VARS = {"LAYOUTS", "LAYOUT_INTRO", "TOOL_LABEL", "TOOL_DESC",
              "RULE_LABEL", "PIECES", "GROUPS", "LICENSES_NOTE",
              "STEPS", "SYSTEM", "GLOSSARY", "STATUS_GLOSSARY",
              "AUTHOR", "AI_HELP", "HAIRPIN_MEANING", "CAPTION_COMPARE",
              "LIMITS", "HELP", "HELP_TEXTS", "TABLE_COLUMNS", "COLUMNS",
              "DISPLAY", "FIELD_LABELS", "COLUMN_LABELS", "LABELS",
              "LEGEND", "NOTES", "MESSAGES", "WARNINGS", "EXPLANATIONS",
              "STATUS_LABELS", "STATUS_ES", "CONFIDENCE_ES",
              "PLACEHOLDER_SELECT", "PLACEHOLDER_MULTISELECT"}

#: Sufijos que delatan un diccionario/lista de etiquetas visibles.
LABEL_SUFFIX = re.compile(
    r"(?:LABELS?|_ES|_EN|_ZH|TEXTS?|HELP|TITLES?|CAPTIONS?|LEGEND|NOTES?|"
    r"INTRO|DESCS?|DESCRIPTIONS?|MESSAGES?|EXPLANATIONS?|GLOSSARY|STEPS|"
    r"LIMITS|COLUMNS?|DISPLAY|FIELDS?)$"
)

TEXT_METHODS = {
    "title", "header", "subheader", "caption", "markdown", "info", "warning",
    "error", "success", "button", "checkbox", "radio", "selectbox",
    "multiselect", "text_input", "number_input", "text_area", "download_button",
    "expander", "tabs", "metric", "spinner", "status", "progress", "write",
    "popover", "file_uploader", "toast", "link_button", "form_submit_button",
    "toggle", "slider", "tr", "dataframe", "table", "data_editor",
}

SKIP_PREFIXES = ("<", "#", "http://", "https://", "python ", "streamlit ",
                 "pip ", "bash ", "git ", "--", "RHEA:", "GCF_", "data/",
                 "scripts/", "webapp/", "docs/", "SELECT ", "curl ", "sudo ",
                 "·", ")", ",", ":", "=", "+", "→", "/", "`", "*")
SKIP_CONTAINS = ("</", "/>", "background:", "font-family", "display:",
                 "margin", "padding", "localhost", "-->", "<!--", "\\n",
                 "printf ", "chmod ", "set -a")
#: Nombres de modelos/familias: son datos técnicos, no texto de interfaz.
TECHNICAL = {"Cro", "Crp", "Fnr", "Fur", "HTH", "Xre", "AbrB", "AraC",
             "AsnC", "CopY", "CsoR", "DeoR", "DtxR", "GntR", "HxlR",
             "IclR", "LacI", "LexA", "LuxR", "LysR", "MarR", "MerR",
             "MetJ", "NarL", "NikR", "NrdR", "OmpR", "PadR", "RpiR",
             "Rrf2", "SorC", "UTRA", "HTH_1", "TetR_N", "DDE_Tnp",
             "DDE_Tnp_1", "Integrase", "Resolvase", "Recombinase",
             "Trp_repressor", "Phage_integrase",
             "FWY", "KRH", "AVILMFWY", "ACDEFGHIKLMNPQRSTVWY",
             "Bacillota", "Pseudomonadota", "p__([^;]+)",
             "(response regulator|two-component)",
             "(RNA polymerase sigma|sigma[- ]?[A-Z0-9]* factor|sigma factor)",
             "(regulator of sigma|anti-?sigma|sigma regulator)",
             "(H-NS|histone-like|Fis\\b|IHF|HU\\b|StpA)",
             "(transcription|DNA-binding|sigma|response regulator|regulator|"
             "repressor|activator|HTH|helix-turn-helix)",
             "(ribosomal|flagellin|flagellar|sporulation|chaperone|septation|"
             "transmembrane|transporter|permease|kinase|synthase|dehydrogenase|"
             "reductase|hydrolase|protease|(?<!anti)toxin|nuclease|phosphatase|"
             "isomerase|ligase|lyase|oxidoreductase)",
             "(toxin|antitoxin)",
             "(sporulation|\\bSpo[0-9A-Z])",
             "(septation|EzrA|Fts[AZ]|MinD)",
             "(flagell|Fli[A-Z]|Flg[A-Z]|Hag\\b)",
             "(chaperone|GrpE|DnaK|GroEL|Hsp|Clp)",
             "(transposase|integrase|recombinase|IS[0-9]|phage)",
             "(ribosomal|\\bRps[0-9]+\\b|\\bRpl[0-9]+\\b|\\buS[0-9]+\\b)",
             "(transporter|permease|channel|MFS|ABC|symporter|antiporter)",
             "(kinase|synthase|dehydrogenase|reductase|hydrolase|protease|phosphatase|isomerase|ligase|lyase|oxidoreductase|transferase)",
             "(sensor histidine kinase|histidine kinase|sensor kinase|two-component sensor)",
             "(regulator of sigma|anti-?sigma|sigma regulator|sigma factor (?:negative )?regulator|sigma factor .*regulatory protein|negative regulatory protein)"}

#: Módulos que no aportan cadenas visibles: su ``MODULE`` no existe o falla.
BROKEN_PREFIX = "broken:"


def is_candidate(s: str) -> bool:
    s = s.strip()
    if len(s) < 3 or len(s) > 1400:
        return False
    if s in TECHNICAL:
        return False
    if not re.search(r"[A-Za-zÁÉÍÓÚáéíóúÑñÜü]", s):
        return False
    if s.lower().endswith((".tsv", ".json", ".csv", ".py", ".md", ".sh",
                           ".png", ".txt")):
        return False
    if s.startswith(SKIP_PREFIXES):
        return False
    if any(k in s for k in SKIP_CONTAINS):
        return False
    if re.fullmatch(r"[\w./:-]+", s):
        # identificadores y valores de datos van en minúscula; las etiquetas
        # de una sola palabra ("Idioma", "Contigs", "Tamaño") empiezan mayúscula
        return s[:1].isupper()
    if s.count("`") % 2:
        return False
    return True


def _read(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        print(f"aviso: no se pudo leer {path}: {exc}", file=sys.stderr)
        return None


def is_explicit_candidate(s: str) -> bool:
    """Candidata a texto de interfaz por estar envuelta explícitamente en tr().

    El heurístico general descarta identificadores de una sola palabra en
    minúscula (``assigned``, ``locus_tag``) porque suelen ser datos; pero si el
    código lo envuelve en ``tr(...)``/``_t(...)`` es una etiqueta visible
    (``tr("disponible")``) y debe entrar al catálogo.
    """
    s = s.strip()
    if len(s) < 2 or len(s) > 1400:
        return False
    if s in TECHNICAL:
        return False
    if not re.search(r"[A-Za-zÁÉÍÓÚáéíóúÑñÜü]", s):
        return False
    if s.lower().endswith((".tsv", ".json", ".csv", ".py", ".md", ".sh",
                           ".png", ".txt")):
        return False
    if s.startswith(SKIP_PREFIXES):
        return False
    if any(k in s for k in SKIP_CONTAINS):
        return False
    if s.count("`") % 2:
        return False
    return True


class _Collector(ast.NodeVisitor):
    """Constantes de cadena que no forman parte de una f-string.

    Los docstrings no son texto de interfaz: se omiten para no llenar el
    catálogo de traducciones con párrafos internos. Con ``explicit=True`` se
    relaja el filtro: lo que el código pasa a ``tr()``/``_t()`` es texto de
    interfaz aunque sea una sola palabra en minúscula.
    """

    def __init__(self, explicit: bool = False) -> None:
        self.out: set[str] = set()
        self.explicit = explicit

    def _visit_body(self, body: list[ast.stmt]) -> None:
        for i, stmt in enumerate(body):
            if (i == 0 and isinstance(stmt, ast.Expr)
                    and isinstance(stmt.value, ast.Constant)
                    and isinstance(stmt.value.value, str)):
                continue
            self.visit(stmt)

    def visit_Module(self, node: ast.Module) -> None:  # noqa: N802
        self._visit_body(node.body)

    def visit_FunctionDef(self, node: ast.FunctionDef) -> None:  # noqa: N802
        self._visit_body(node.body)

    def visit_AsyncFunctionDef(self, node: ast.AsyncFunctionDef) -> None:  # noqa: N802
        self._visit_body(node.body)

    def visit_ClassDef(self, node: ast.ClassDef) -> None:  # noqa: N802
        self._visit_body(node.body)

    def visit_JoinedStr(self, node: ast.JoinedStr) -> None:  # noqa: N802
        return

    def visit_Dict(self, node: ast.Dict) -> None:  # noqa: N802
        """Omite los bloques ``"en"``/``"zh"`` de los diccionarios bilingües.

        Bloques como ``HELP[tema] = {"es": ..., "en": ..., "zh": ...}`` ya
        contienen traducciones: el catálogo solo necesita la versión española
        (que es la clave) y no debe llenarse con los textos EN/ZH.
        """
        for key, value in zip(node.keys, node.values):
            if (isinstance(key, ast.Constant) and isinstance(key.value, str)
                    and key.value.lower() in {"en", "zh"}):
                continue
            self.visit(key)
            self.visit(value)

    def visit_Call(self, node: ast.Call) -> None:  # noqa: N802
        """En ``_t(texto_es, texto_en)`` solo interesa la versión española."""
        f = node.func
        name = f.attr if isinstance(f, ast.Attribute) else (
            f.id if isinstance(f, ast.Name) else None)
        if name == "_t" and node.args:
            self.visit(node.args[0])
            return
        self.generic_visit(node)

    def visit_Constant(self, node: ast.Constant) -> None:  # noqa: N802
        if not isinstance(node.value, str):
            return
        check = is_explicit_candidate if self.explicit else is_candidate
        if check(node.value):
            self.out.add(node.value.strip())


def _tree(path: Path) -> ast.Module | None:
    text = _read(path)
    if text is None:
        return None
    try:
        return ast.parse(text)
    except SyntaxError as exc:
        print(f"aviso: {path} no parsea ({exc.msg}); se omite", file=sys.stderr)
        return None


# --------------------------------------------------------------- interfaz
def ui_files() -> list[Path]:
    """Todos los ``webapp/*.py`` que pintan interfaz, sin lista fija."""
    files: list[Path] = []
    for path in sorted((ROOT / "webapp").glob("*.py")):
        text = _read(path)
        if text is None:
            continue
        if UI_MARK.search(text):
            files.append(path)
    # Los catálogos viven aquí aunque hoy no llamen a Streamlit directamente.
    for rel in (TEXTOS, CREDITS):
        path = ROOT / rel
        if path.exists() and path not in files:
            files.append(path)
    return files


def call_strings(path: Path, tree: ast.Module | None = None) -> set[str]:
    tree = tree if tree is not None else _tree(path)
    if tree is None:
        return set()
    out: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            f = node.func
            name = f.attr if isinstance(f, ast.Attribute) else (
                f.id if isinstance(f, ast.Name) else None)
            if name not in TEXT_METHODS:
                continue
            explicit = name in {"tr", "_t"}
            for arg in node.args:
                # En tr()/_t() solo cuenta el literal directo: recorrer
                # subexpresiones (p. ej. ``tr(group["title"])``) añadiría las
                # claves del diccionario ("title", "caption") como si fueran
                # texto visible.
                if (explicit and isinstance(arg, ast.Constant)
                        and isinstance(arg.value, str)):
                    if is_explicit_candidate(arg.value):
                        out.add(arg.value.strip())
                    continue
                c = _Collector()
                c.visit(arg)
                out |= c.out
            for kw in node.keywords:
                if kw.arg in ("help", "label", "text", "placeholder",
                              "title", "caption"):
                    c = _Collector()
                    c.visit(kw.value)
                    out |= c.out
    return out


def label_dicts(path: Path, tree: ast.Module | None = None) -> set[str]:
    tree = tree if tree is not None else _tree(path)
    if tree is None:
        return set()
    out: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            for t in targets:
                if not isinstance(t, ast.Name):
                    continue
                if t.id in LABEL_VARS or (
                        t.id.isupper() and len(t.id) > 2
                        and LABEL_SUFFIX.search(t.id)):
                    c = _Collector()
                    c.visit(node.value)
                    out |= c.out
    return out


# ---------------------------------------------------------------- catálogos
def credits_strings(path: Path) -> set[str]:
    """Solo los campos de CREDITS que se traducen (qué hace, uso y licencia).

    Autor, cita, URL y nombre de la herramienta se dejan tal cual: son datos
    bibliográficos y no deben traducirse.
    """
    tree = _tree(path)
    if tree is None:
        return set()
    out: set[str] = set()
    for node in ast.walk(tree):
        if not isinstance(node, (ast.Assign, ast.AnnAssign)):
            continue
        targets = node.targets if isinstance(node, ast.Assign) else [node.target]
        if not any(isinstance(t, ast.Name) and t.id == "CREDITS" for t in targets):
            continue
        for item in ast.walk(node.value):
            if not isinstance(item, ast.Call):
                continue
            for kw in item.keywords:
                if kw.arg in ("what", "use", "license"):
                    c = _Collector()
                    c.visit(kw.value)
                    out |= c.out
    return out


def textos_values(path: Path) -> set[str]:
    tree = _tree(path)
    if tree is None:
        return set()
    out: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant):
            if isinstance(node.value.value, str) and len(node.value.value) > 2:
                out.add(node.value.value.strip())
    return out


# ------------------------------------------------------- contrato de módulos
def _string_kwargs(node: ast.Call, names: tuple[str, ...]) -> set[str]:
    out: set[str] = set()
    for kw in node.keywords:
        if kw.arg in names:
            c = _Collector()
            c.visit(kw.value)
            out |= c.out
    return out


def _module_ast_fallback() -> set[str]:
    """Contrato leído del AST cuando ``import modules`` no es posible."""
    out: set[str] = set()
    for path in sorted((ROOT / "modules").glob("*/module.py")):
        tree = _tree(path)
        if tree is None:
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            f = node.func
            name = f.attr if isinstance(f, ast.Attribute) else (
                f.id if isinstance(f, ast.Name) else None)
            if name == "Module":
                out |= _string_kwargs(node, ("name", "summary", "run_label",
                                             "category"))
            elif name == "Option":
                out |= _string_kwargs(node, ("label", "help"))
            elif name in ("add_option", "add_choice"):
                out |= _string_kwargs(node, ("label", "help"))
    return out


def module_contract_strings() -> set[str]:
    """Cadenas visibles del contrato de los módulos autodescubiertos.

    Se importa ``modules.discover()`` porque la verdad está en el objeto
    ``Module`` (opciones posicionales, defaults, etc.). Si la importación falla
    (un ``module.py`` en edición puede romper el paquete) se cae al AST, que
    siempre está disponible. Los módulos rotos no aportan cadenas: su texto es
    transitorio y no debe entrar al catálogo.
    """
    out: set[str] = set()
    try:
        sys.path.insert(0, str(ROOT))
        import modules  # noqa: PLC0415 - import diferido y tolerante

        for module in modules.discover():
            if module.id.startswith(BROKEN_PREFIX):
                continue
            for text in (module.name, module.summary, module.run_label,
                         module.category):
                if isinstance(text, str) and is_candidate(text):
                    out.add(text.strip())
            for option in module.options:
                for text in (option.label, option.help):
                    if isinstance(text, str) and is_candidate(text):
                        out.add(text.strip())
    except Exception as exc:  # noqa: BLE001 - tolerante a errores transitorios
        print(f"aviso: no se pudo importar modules.discover() ({exc}); "
              "se usa el AST", file=sys.stderr)
        out |= _module_ast_fallback()
    return out


def base_label_strings() -> set[str]:
    """Etiquetas de alcance/modo de ``modules/base.py`` (SCOPES/MODES)."""
    out: set[str] = set()
    try:
        sys.path.insert(0, str(ROOT))
        from modules import base as mod_base  # noqa: PLC0415

        out |= set(mod_base.SCOPES.values()) | set(mod_base.MODES.values())
        for scope in mod_base.SCOPE_ORDER:
            out.add(mod_base.scope_label(scope))
        for mode in mod_base.MODE_ORDER:
            out.add(mod_base.mode_label(mode))
    except Exception as exc:  # noqa: BLE001 - tolerante a errores transitorios
        print(f"aviso: no se pudo importar modules.base ({exc}); "
              "se usa el AST", file=sys.stderr)
        tree = _tree(ROOT / "modules" / "base.py")
        if tree is not None:
            for node in ast.walk(tree):
                if not isinstance(node, (ast.Assign, ast.AnnAssign)):
                    continue
                targets = (node.targets if isinstance(node, ast.Assign)
                           else [node.target])
                names = {t.id for t in targets if isinstance(t, ast.Name)}
                if names & {"SCOPES", "MODES"}:
                    c = _Collector()
                    c.visit(node.value)
                    out |= c.out
                if isinstance(node, ast.FunctionDef) and node.name in (
                        "scope_label", "mode_label"):
                    c = _Collector()
                    c.visit(node)
                    out |= c.out
    return {s.strip() for s in out if isinstance(s, str) and is_candidate(s)}


# ------------------------------------------------- datos declarativos nuevos
def _assign_fields_fallback(path: Path, name: str,
                            fields: tuple[str, ...]) -> set[str]:
    """Extrae campos ``fields`` de los dicts asignados a ``name`` (fallback AST)."""
    tree = _tree(path)
    if tree is None:
        return set()
    out: set[str] = set()
    for node in ast.walk(tree):
        if not isinstance(node, (ast.Assign, ast.AnnAssign)):
            continue
        targets = node.targets if isinstance(node, ast.Assign) else [node.target]
        if not any(isinstance(t, ast.Name) and t.id == name for t in targets):
            continue
        for item in ast.walk(node.value):
            if not isinstance(item, ast.Dict):
                continue
            for key, value in zip(item.keys, item.values):
                if isinstance(key, ast.Constant) and key.value in fields:
                    c = _Collector()
                    c.visit(value)
                    out |= c.out
    return out


def menu_group_strings() -> set[str]:
    """Títulos y captions de ``MENU_GROUPS`` (``webapp/pages.py``).

    ``app.py`` los pinta con ``tr()``. Se importa el registro declarativo; si
    falla (módulo en edición o ruta distinta) se lee el AST.
    """
    fields = ("title", "caption", "nav_label")
    out: set[str] = set()
    try:
        sys.path.insert(0, str(ROOT))
        from webapp import pages as pages_mod  # noqa: PLC0415

        for group in pages_mod.MENU_GROUPS:
            for field in fields:
                value = group.get(field) if isinstance(group, dict) else None
                if isinstance(value, str) and is_candidate(value):
                    out.add(value.strip())
    except Exception as exc:  # noqa: BLE001 - tolerante a errores transitorios
        print(f"aviso: no se pudo importar webapp.pages ({exc}); "
              "se usa el AST", file=sys.stderr)
        out = _assign_fields_fallback(ROOT / PAGES, "MENU_GROUPS", fields)
    return out


def branch_strings() -> set[str]:
    """Nombre, resumen y ayuda GUI de ``BRANCHES`` (``modules/branches.py``).

    La pantalla Módulos los pinta con ``tr()``. Importación tolerante con
    fallback al AST de los ``Branch(...)`` declarados.
    """
    fields = ("name", "summary", "gui_hint")
    out: set[str] = set()
    try:
        sys.path.insert(0, str(ROOT))
        from modules.branches import BRANCHES  # noqa: PLC0415

        for branch in BRANCHES:
            for field in fields:
                value = getattr(branch, field, None)
                if isinstance(value, str) and is_candidate(value):
                    out.add(value.strip())
    except Exception as exc:  # noqa: BLE001 - tolerante a errores transitorios
        print(f"aviso: no se pudo importar modules.branches ({exc}); "
              "se usa el AST", file=sys.stderr)
        for path in (ROOT / BRANCHES,):
            tree = _tree(path)
            if tree is None:
                continue
            for node in ast.walk(tree):
                if isinstance(node, ast.Call):
                    f = node.func
                    name = f.attr if isinstance(f, ast.Attribute) else (
                        f.id if isinstance(f, ast.Name) else None)
                    if name == "Branch":
                        out |= _string_kwargs(node, fields)
    return out


# ------------------------------------------------------------------ fusión
def previous_source() -> list[str]:
    if not SOURCE.exists():
        return []
    try:
        data = json.loads(SOURCE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    return [str(s) for s in data] if isinstance(data, list) else []


def _corpus() -> str:
    """Texto del código para saber si una clave antigua sigue apareciendo."""
    parts: list[str] = []
    for pattern in ("webapp/*.py", "modules/**/*.py", "tools/*.py",
                    "tests/*.py"):
        for path in ROOT.glob(pattern):
            text = _read(path)
            if text:
                parts.append(text)
    return "\n".join(parts)


def merge_with_previous(extracted: set[str]) -> set[str]:
    """Une lo extraído con las claves antiguas que siguen en el código.

    Regla del proyecto: una clave no se borra del catálogo mientras su texto
    siga apareciendo en el código, aunque el extractor mejore y ya no la
    detecte (por ejemplo, textos movidos a variables). Así una traducción hecha
    nunca se pierde por un cambio del extractor.
    """
    old = set(previous_source())
    if not old:
        return extracted
    corpus = _corpus()
    kept = {key for key in old
            if key in corpus or key.replace("\n", "\\n") in corpus}
    return extracted | kept


def collect() -> set[str]:
    strings: set[str] = set()
    for path in ui_files():
        tree = _tree(path)
        if tree is None:
            continue
        strings |= call_strings(path, tree) | label_dicts(path, tree)
    strings |= textos_values(ROOT / TEXTOS)
    strings |= credits_strings(ROOT / CREDITS)
    strings |= module_contract_strings()
    strings |= base_label_strings()
    strings |= menu_group_strings()
    strings |= branch_strings()
    return merge_with_previous(strings)


def write_source(strings: set[str]) -> None:
    ordered = sorted(strings, key=lambda s: (len(s), s))
    SOURCE.parent.mkdir(parents=True, exist_ok=True)
    SOURCE.write_text(json.dumps(ordered, ensure_ascii=False, indent=1),
                      encoding="utf-8")
    print(f"escrito {SOURCE.relative_to(ROOT)} ({len(ordered)} cadenas)")


def report(strings: set[str]) -> int:
    """Cobertura actual; con ``--check`` devuelve 1 si falta traducir algo."""
    langs = ("en", "zh")
    missing_total = 0
    for lang in langs:
        path = LOCALES / f"{lang}.json"
        try:
            catalog = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            catalog = {}
        missing = [s for s in strings if not str(catalog.get(s, "")).strip()]
        missing_total += len(missing)
        print(f"{lang}: {len(strings) - len(missing)}/{len(strings)} "
              f"({100 * (len(strings) - len(missing)) / max(len(strings), 1):.1f}%)")
        if missing:
            print(f"  faltan {len(missing)}; p. ej.: "
                  f"{[m[:60] for m in missing[:5]]}")
    return 1 if missing_total else 0


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    strings = collect()
    ordered = sorted(strings, key=lambda s: (len(s), s))
    if "--report" in argv or "--check" in argv:
        print(f"{len(ordered)} cadenas únicas")
        code = report(strings)
        return code if "--check" in argv else 0
    # ``--write`` es explícito; sin argumentos se mantiene el comportamiento
    # histórico de escribir el catálogo.
    write_source(strings)
    if "--check" in argv:
        return report(strings)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
