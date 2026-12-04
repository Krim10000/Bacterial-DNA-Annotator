#!/usr/bin/env python3
"""doctor.py — «¿qué me falta para usar la app y cómo lo arreglo?».

Diagnóstico de instalación pensado para terceros: no instala nada, no usa red
ni *subprocess*, y **solo depende de la biblioteca estándar**, de modo que se
puede ejecutar antes o después de crear el entorno virtual:

    python3 -m webapp.doctor
    python3 -m webapp.doctor --brief
    python3 -m webapp.doctor --json
    python3 -m webapp.doctor --strict   # código 1 si falta algo obligatorio

Cada comprobación devuelve un :class:`Check` con el comando exacto que la
arregla. ``install.sh --check`` y la GUI reutilizan :func:`run_checks` y
:func:`summary`; no dupliques en otro sitio la lista de requisitos.

Categorías (en orden de la tabla):
    Entorno, Paquetes Python, Anotación, Estructura, Benchmark, Datos,
    Paneles, Scripts, Directorios.

Estado de cada comprobación:
    ``ok``        presente y utilizable
    ``missing``   falta (obligatorio o recomendado)
    ``warn``      presente pero incompleto/desaconsejado
    ``optional``  mejora opcional no instalada
    ``error``     fallo interno del propio doctor (nunca por un requisito)
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import platform
import shutil
import sys
import unicodedata
from dataclasses import asdict, dataclass
from pathlib import Path

# --------------------------------------------------------------------------
# Constantes de entorno
# --------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_DATA_ROOT = PROJECT_ROOT / "data"
DEFAULT_OUT_ROOT = PROJECT_ROOT / "out"
PANELS_MANIFEST = Path(__file__).resolve().parent / "panels" / "manifest.json"

MIN_PYTHON = (3, 10)
MIN_FREE_BYTES = 2 * 1024 ** 3

STATUSES = ("ok", "missing", "warn", "optional", "error")
ICONS = {
    "ok": "✅",
    "warn": "⚠️",
    "optional": "⚠️",
    "missing": "❌",
    "error": "❌",
}
CATEGORY_ORDER = (
    "Entorno",
    "Paquetes Python",
    "Anotación",
    "Estructura",
    "Benchmark",
    "Auditorías",
    "Datos",
    "Paneles",
    "Scripts",
    "Directorios",
    "Sistema",
)

REPO_URL = "https://github.com/Krim10000/Bacterial-DNA-Annotator"
INSTALL_FIX = "bash install.sh"
PANELS_FIX = "python -m webapp.setup_data --data-root data --panels"
CLONE_FIX = f"git clone {REPO_URL}"

__all__ = [
    "Check",
    "STATUSES",
    "run_checks",
    "summary",
    "render_report",
    "main",
]


# --------------------------------------------------------------------------
# Modelo de datos
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class Check:
    """Resultado de una comprobación del doctor."""

    id: str
    category: str
    label: str
    status: str
    required: bool
    detail: str = ""
    fix: str = ""


# --------------------------------------------------------------------------
# Utilidades internas (todas defensivas: el doctor nunca aborta)
# --------------------------------------------------------------------------
def _resolve_root(value: str | Path | None, default: Path) -> Path:
    """Normaliza una raíz de datos/salidas; una ruta relativa se resuelve en cwd."""
    if value is None:
        return default
    path = Path(value).expanduser()
    try:
        return path.resolve()
    except OSError:
        return path.absolute()


def _display(path: Path | str) -> str:
    """Ruta legible: relativa al proyecto si se puede, absoluta si no."""
    path = Path(path)
    try:
        return str(path.relative_to(PROJECT_ROOT))
    except ValueError:
        return str(path)


def _fmt_bytes(num: int) -> str:
    value = float(max(num, 0))
    for unit in ("B", "KB", "MB"):
        if value < 1024:
            return f"{value:.0f} {unit}"
        value /= 1024.0
    return f"{value:.1f} GB"


def _module_available(name: str) -> bool:
    """Comprueba un import sin importarlo (importlib.util.find_spec)."""
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, AttributeError, ValueError, TypeError):
        return False


def _dist_version(dist_name: str) -> str:
    """Versión instalada de una distribución; cadena vacía si no se puede saber."""
    try:
        from importlib import metadata

        return metadata.version(dist_name)
    except Exception:  # noqa: BLE001 - solo es un detalle cosmético
        return ""


def _visible_width(text: str) -> int:
    width = 0
    for char in text:
        if unicodedata.combining(char) or char in ("\ufe0f", "\ufe0e", "\u200b"):
            continue
        width += 2 if unicodedata.east_asian_width(char) in ("W", "F") else 1
    return width


def _clip(text: str, width: int) -> str:
    if width <= 0 or _visible_width(text) <= width:
        return text
    out: list[str] = []
    used = 0
    for char in text:
        char_width = (
            0
            if unicodedata.combining(char) or char in ("\ufe0f", "\ufe0e", "\u200b")
            else (2 if unicodedata.east_asian_width(char) in ("W", "F") else 1)
        )
        if used + char_width > width - 1:
            break
        out.append(char)
        used += char_width
    return "".join(out) + "…"


def _pad(text: str, width: int) -> str:
    return text + " " * max(0, width - _visible_width(text))


def _emit(text: str, stream=None) -> None:
    """Escribe tolerando terminales sin UTF-8 (iconos incluidos)."""
    target = stream if stream is not None else sys.stdout
    try:
        target.write(text)
    except UnicodeEncodeError:
        target.write(text.encode("ascii", "replace").decode("ascii"))
    try:
        target.flush()
    except Exception:  # noqa: BLE001 - consola ya cerrada
        pass


# --------------------------------------------------------------------------
# Entorno
# --------------------------------------------------------------------------
def _check_environment() -> list[Check]:
    checks: list[Check] = []

    py_ok = sys.version_info >= MIN_PYTHON
    checks.append(
        Check(
            id="env.python",
            category="Entorno",
            label=f"Python ≥ {MIN_PYTHON[0]}.{MIN_PYTHON[1]}",
            status="ok" if py_ok else "missing",
            required=True,
            detail=f"{platform.python_version()} · {sys.executable}",
            fix="sudo apt update && sudo apt install python3 python3-venv python3-pip",
        )
    )

    venv = PROJECT_ROOT / ".venv"
    expected_python = venv / "bin" / "python"
    try:
        in_project_venv = Path(sys.prefix).resolve() == venv.resolve()
    except OSError:
        in_project_venv = False
    if in_project_venv:
        checks.append(
            Check(
                id="env.interpreter",
                category="Entorno",
                label="Intérprete del proyecto (.venv)",
                status="ok",
                required=False,
                detail=f"{sys.executable}",
                fix=INSTALL_FIX,
            )
        )
    else:
        detail = f"ejecutando {sys.executable}; esperado {expected_python}"
        if not expected_python.exists():
            detail += " (aún no existe)"
        checks.append(
            Check(
                id="env.interpreter",
                category="Entorno",
                label="Intérprete del proyecto (.venv)",
                status="warn",
                required=False,
                detail=detail,
                fix=INSTALL_FIX,
            )
        )

    markers = ("install.sh", "requirements-annotator.txt", "pyproject.toml", "webapp/app.py")
    missing_markers = [rel for rel in markers if not (PROJECT_ROOT / rel).is_file()]
    if missing_markers:
        checks.append(
            Check(
                id="env.project_root",
                category="Entorno",
                label="Raíz del proyecto",
                status="missing",
                required=True,
                detail=f"faltan archivos del proyecto: {', '.join(missing_markers)}",
                fix=CLONE_FIX,
            )
        )
    else:
        checks.append(
            Check(
                id="env.project_root",
                category="Entorno",
                label="Raíz del proyecto",
                status="ok",
                required=True,
                detail=str(PROJECT_ROOT),
                fix=CLONE_FIX,
            )
        )

    try:
        cwd: Path | None = Path.cwd().resolve()
    except OSError:
        cwd = None
    if cwd is not None and cwd != PROJECT_ROOT.resolve():
        checks.append(
            Check(
                id="env.cwd",
                category="Entorno",
                label="Directorio de trabajo",
                status="warn",
                required=False,
                detail=f"ejecutado desde {cwd}; los comandos de arreglo asumen la raíz del proyecto",
                fix=f"cd {PROJECT_ROOT}",
            )
        )
    else:
        checks.append(
            Check(
                id="env.cwd",
                category="Entorno",
                label="Directorio de trabajo",
                status="ok",
                required=False,
                detail=str(cwd or PROJECT_ROOT),
                fix=f"cd {PROJECT_ROOT}",
            )
        )
    return checks


# --------------------------------------------------------------------------
# Paquetes Python
# --------------------------------------------------------------------------
# (módulo importable, distribución pip)
REQUIRED_PACKAGES: tuple[tuple[str, str], ...] = (
    ("streamlit", "streamlit"),
    ("pandas", "pandas"),
    ("numpy", "numpy"),
    ("yaml", "pyyaml"),
    ("pyrodigal", "pyrodigal"),
    ("Bio", "biopython"),
    ("orcapy", "orcapy"),
    ("sklearn", "scikit-learn"),
    ("joblib", "joblib"),
    ("requests", "requests"),
)


def _required_package_check(module: str, pip_name: str) -> Check:
    available = _module_available(module)
    if available:
        version = _dist_version(pip_name)
        detail = f"{pip_name} {version}".strip()
        return Check(
            id=f"pkg.{module.lower()}",
            category="Paquetes Python",
            label=f"{module} ({pip_name})",
            status="ok",
            required=True,
            detail=detail,
            fix=INSTALL_FIX,
        )
    return Check(
        id=f"pkg.{module.lower()}",
        category="Paquetes Python",
        label=f"{module} ({pip_name})",
        status="missing",
        required=True,
        detail=f"no importable {module}; pip: {pip_name}",
        fix=INSTALL_FIX,
    )


def _optional_package_check(
    check_id: str,
    label: str,
    module: str,
    pip_name: str,
    purpose: str,
) -> Check:
    available = _module_available(module)
    fix = f".venv/bin/python -m pip install {pip_name}"
    if available:
        version = _dist_version(pip_name)
        return Check(
            id=check_id,
            category="Paquetes Python",
            label=label,
            status="ok",
            required=False,
            detail=f"{pip_name} {version}".strip() if version else f"{module} disponible",
            fix=fix,
        )
    return Check(
        id=check_id,
        category="Paquetes Python",
        label=label,
        status="optional",
        required=False,
        detail=f"no instalado (opcional: {purpose})",
        fix=fix,
    )


def _esm2_check() -> Check:
    """ESM-2 necesita dos paquetes a la vez: torch y esm."""
    modules = ("torch", "esm")
    present = [name for name in modules if _module_available(name)]
    missing = [name for name in modules if name not in present]
    fix = ".venv/bin/python -m pip install torch esm"
    label = "ESM-2 (torch + esm)"
    if not present:
        return Check(
            id="pkg.esm2",
            category="Paquetes Python",
            label=label,
            status="optional",
            required=False,
            detail="no instalado (opcional: plegado ESMFold/ESM-2)",
            fix=fix,
        )
    if not missing:
        return Check(
            id="pkg.esm2",
            category="Paquetes Python",
            label=label,
            status="ok",
            required=False,
            detail="torch + esm disponibles",
            fix=fix,
        )
    return Check(
        id="pkg.esm2",
        category="Paquetes Python",
        label=label,
        status="warn",
        required=False,
        detail=f"incompleto: presentes {', '.join(present)}; faltan {', '.join(missing)}",
        fix=fix,
    )


def _check_packages() -> list[Check]:
    checks = [_required_package_check(module, pip_name) for module, pip_name in REQUIRED_PACKAGES]
    checks.append(
        _optional_package_check(
            "pkg.viennarna",
            "ViennaRNA (estructura de ARN)",
            "RNA",
            "ViennaRNA",
            "ΔG de terminadores y horquillas",
        )
    )
    checks.append(
        _optional_package_check(
            "pkg.enzymm",
            "enzymm (anotación estructural M-CSA)",
            "enzymm",
            "enzymm",
            "sitios catalíticos",
        )
    )
    checks.append(
        _optional_package_check(
            "pkg.pyjess",
            "pyjess (geometría de sitios catalíticos)",
            "pyjess",
            "pyjess",
            "comparación de sitios activos",
        )
    )
    checks.append(_esm2_check())
    checks.append(
        _optional_package_check(
            "pkg.stmol",
            "stmol (visor 3D molecular)",
            "stmol",
            "stmol",
            "modelo 3D interactivo del mecanismo",
        )
    )
    checks.append(
        _optional_package_check(
            "pkg.ipython_genutils",
            "ipython_genutils (dependencia de stmol/ipywidgets)",
            "ipython_genutils",
            "ipython-genutils",
            "visor 3D con widgets",
        )
    )
    return checks


# --------------------------------------------------------------------------
# Modelos opcionales
# --------------------------------------------------------------------------
LMETALSITE_VENDOR = PROJECT_ROOT / ".scratch" / "vendor" / "lmetalsite"
LMETALSITE_WEIGHTS = PROJECT_ROOT / ".scratch" / "models" / "Prot-T5-XL-U50"
LMETALSITE_VENV = PROJECT_ROOT / ".scratch" / "venvs" / "lmetalsite" / "bin" / "python"
LMETALSITE_MODEL_URL = "https://huggingface.co/Rostlab/prot_t5_xl_uniref50"
LMETALSITE_REPO_URL = "https://github.com/biomed-AI/LMetalSite"
FOLDING_EVERYWHERE_DIR = PROJECT_ROOT / ".scratch" / "folding-everywhere"
FOLDING_EVERYWHERE_BIN = FOLDING_EVERYWHERE_DIR / "fold"
FOLDING_EVERYWHERE_WEIGHTS = (FOLDING_EVERYWHERE_DIR / "weights" /
                              "pytorch_model.bin")
FOLDING_EVERYWHERE_SIZE = 8442062570
PROSITE_DIR = PROJECT_ROOT / ".scratch" / "prosite"
PROSITE_SCRIPT = PROSITE_DIR / "ps_scan" / "ps_scan.pl"
PROSITE_DATA = PROSITE_DIR / "data" / "prosite.dat"


def _lmetalsite_check() -> Check:
    """Modelo LMetalSite + ProtT5-XL (opcional; CC BY-NC-ND, no se redistribuye)."""
    missing: list[str] = []
    if not LMETALSITE_VENDOR.is_dir():
        missing.append("código LMetalSite")
    if not LMETALSITE_VENV.is_file():
        missing.append("entorno Python 3.8")
    if not (LMETALSITE_WEIGHTS / "config.json").is_file():
        missing.append("pesos ProtT5-XL")
    fix = ("Descarga del modelo (~11,3 GB): " + LMETALSITE_MODEL_URL
           + " · código: " + LMETALSITE_REPO_URL
           + " · guía: docs/LMETALSITE.md")
    if not missing:
        return Check(
            id="model.lmetalsite",
            category="Modelos opcionales",
            label="LMetalSite + ProtT5-XL (metales de novo)",
            status="ok", required=False,
            detail="modelo, entorno y pesos disponibles",
            fix=fix,
        )
    return Check(
        id="model.lmetalsite",
        category="Modelos opcionales",
        label="LMetalSite + ProtT5-XL (metales de novo)",
        status="optional", required=False,
        detail="no instalado (opcional: metales de novo); falta "
               + ", ".join(missing),
        fix=fix,
    )


def _folding_everywhere_check() -> Check:
    """ESMFold1 local en CPU (opcional; binario MIT + pesos Meta)."""
    binary_ok = FOLDING_EVERYWHERE_BIN.is_file()
    weights_ok = False
    try:
        weights_ok = (FOLDING_EVERYWHERE_WEIGHTS.is_file()
                      and FOLDING_EVERYWHERE_WEIGHTS.stat().st_size
                      >= FOLDING_EVERYWHERE_SIZE * 0.95)
    except OSError:
        weights_ok = False
    fix = "bash scripts/install_folding_everywhere.sh --yes"
    if binary_ok and weights_ok:
        return Check(
            id="tool.folding_everywhere",
            category="Modelos opcionales",
            label="ESMFold1 CPU (Folding Everywhere)",
            status="ok", required=False,
            detail=(f"binario + pesos en {FOLDING_EVERYWHERE_DIR}; "
                    "guía docs/FOLDING_EVERYWHERE.md"),
            fix=fix,
        )
    missing = []
    if not binary_ok:
        missing.append("binario fold")
    if not weights_ok:
        missing.append("pesos ESMFold1 (~8,4 GB)")
    return Check(
        id="tool.folding_everywhere",
        category="Modelos opcionales",
        label="ESMFold1 CPU (Folding Everywhere)",
        status="optional", required=False,
        detail=("no instalado (opcional: plegado local en CPU); falta "
                + ", ".join(missing)
                + "; guía docs/FOLDING_EVERYWHERE.md"),
        fix=fix,
    )


def _prosite_check() -> Check:
    """PROSITE local opcional (ps_scan + prosite.dat)."""
    missing = []
    if not PROSITE_SCRIPT.is_file():
        missing.append("ps_scan")
    if not PROSITE_DATA.is_file():
        missing.append("prosite.dat")
    fix = "bash scripts/install_prosite.sh --yes"
    if not missing:
        return Check(
            id="tool.prosite", category="Modelos opcionales",
            label="PROSITE local (motivos/sitios)",
            status="ok", required=False,
            detail=f"ps_scan + datos en {PROSITE_DIR}", fix=fix)
    return Check(
        id="tool.prosite", category="Modelos opcionales",
        label="PROSITE local (motivos/sitios)",
        status="optional", required=False,
        detail="no instalado (opcional: motivos/sitios); falta "
               + ", ".join(missing), fix=fix)


def _check_models() -> list[Check]:
    return [_lmetalsite_check(), _folding_everywhere_check(),
            _prosite_check()]


# --------------------------------------------------------------------------
# Binarios del sistema
# --------------------------------------------------------------------------
# (id, ejecutable, categoría, para qué, comando de arreglo)
BINARIES: tuple[tuple[str, str, str, str, str], ...] = (
    ("tool.trnascan", "tRNAscan-SE", "Anotación", "detección de tRNA", "sudo apt install trnascan-se"),
    ("tool.barrnap", "barrnap", "Anotación", "detección rápida de rRNA", "sudo apt install barrnap"),
    ("tool.cmsearch", "cmsearch", "Anotación", "rRNA/ncRNA con Infernal", "sudo apt install infernal"),
    ("tool.hmmscan", "hmmscan", "Anotación", "dominios Pfam", "sudo apt install hmmer"),
    ("tool.hmmsearch", "hmmsearch", "Anotación", "búsquedas HMM", "sudo apt install hmmer"),
    ("tool.hmmpress", "hmmpress", "Anotación", "indexar paneles HMMER", "sudo apt install hmmer"),
    ("tool.diamond", "diamond", "Anotación", "homología Swiss-Prot", "sudo apt install diamond-aligner"),
    ("tool.blastp", "blastp", "Anotación", "BLAST+ (blastp)", "sudo apt install ncbi-blast+"),
    ("tool.foldseek", "foldseek", "Estructura", "búsqueda estructural", "Descarga manual: https://github.com/steineggerlab/foldseek"),
    ("tool.p2rank", "p2rank", "Estructura", "predicción de bolsillos", "Descarga manual: https://github.com/rdk/p2rank"),
    ("tool.fpocket", "fpocket", "Estructura", "detección de cavidades", "sudo apt install fpocket"),
    ("tool.fastani", "fastANI", "Benchmark", "ANI entre genomas", "sudo apt install fastani"),
)


def _check_binaries() -> list[Check]:
    checks: list[Check] = []
    for check_id, executable, category, purpose, fix in BINARIES:
        try:
            found = shutil.which(executable)
        except OSError:
            found = None
        if found:
            checks.append(
                Check(
                    id=check_id,
                    category=category,
                    label=f"{executable} ({purpose})",
                    status="ok",
                    required=False,
                    detail=found,
                    fix=fix,
                )
            )
        else:
            checks.append(
                Check(
                    id=check_id,
                    category=category,
                    label=f"{executable} ({purpose})",
                    status="missing",
                    required=False,
                    detail="no encontrado en PATH (la app desactivará esa capa)",
                    fix=fix,
                )
            )
    return checks


# --------------------------------------------------------------------------
# Datos del proyecto
# --------------------------------------------------------------------------
# (id, etiqueta, rutas relativas a data_root, arreglo)
DATA_FILES: tuple[tuple[str, str, tuple[str, ...], str], ...] = (
    (
        "data.swissprot",
        "Base DIAMOND Swiss-Prot",
        ("db/swissprot.dmnd",),
        "python -m webapp.setup_data --data-root data --only swissprot",
    ),
    (
        "data.rhea",
        "Rhea (reacciones y mapeo UniProt)",
        ("metabolism/rhea2uniprot_sprot.tsv", "reactions/tsv/rhea2ec.tsv"),
        "python -m webapp.setup_data --data-root data --only rhea",
    ),
    (
        "data.orca_model",
        "Modelo ORCA (predicción de oriC)",
        ("models/ORCA_RFC_model_1_4_0.pkl.gz",),
        "python -m webapp.setup_data --data-root data --only orca",
    ),
    (
        "data.go",
        "Ontología GO (go.obo)",
        ("labels/external/go/go.obo",),
        "mkdir -p data/labels/external/go && "
        "curl -L https://purl.obolibrary.org/obo/go.obo "
        "-o data/labels/external/go/go.obo",
    ),
    (
        "data.promoter_pwms",
        "PWMs de promotores (RegulonDB)",
        ("regulondb/gt/promoter_pwms.tsv",),
        "bash run_pipeline.sh pwms",
    ),
    (
        "data.complexes_model",
        "Modelo de complejos de K-12",
        ("complexes/model_k12.json",),
        "python scripts/complexes/build_candidates.py --fit --apply",
    ),
    (
        "data.kegg",
        "Catálogo de rutas KEGG",
        ("kegg/pathway_reactions.tsv",),
        "python -m webapp.fetch_kegg --data-root data",
    ),
    (
        "data.annotations",
        "Anotación ab initio del catálogo (batch)",
        ("annotations_ab_initio/batch_summary.json",),
        "python scripts/annotation/01_annotate_batch.py",
    ),
    (
        "data.pfam",
        "Pfam-A completo (opcional, ~600 MB)",
        ("db/pfam/Pfam-A.hmm",),
        "python -m webapp.setup_data --data-root data --only panels --pfam",
    ),
)

# (id, etiqueta, directorio relativo a data_root, patrones, unidad, arreglo, solo_subdirs)
DATA_DIRS: tuple[tuple[str, str, str, tuple[str, ...], str, str, bool], ...] = (
    (
        "data.catalog",
        "Genomas FASTA del catálogo NCBI (400)",
        "raw",
        ("*.fna.gz",),
        "genomas FASTA",
        "bash scripts/download_catalog.sh",
        False,
    ),
    (
        "data.taxonomy",
        "Taxonomía de los genomas del catálogo",
        "taxonomy/full",
        ("*.json",),
        "genomas",
        "bash scripts/taxonomy/run_full.sh",
        False,
    ),
    (
        "data.regulation",
        "Regulones por genoma",
        "regulation",
        ("*",),
        "genomas",
        "python scripts/regulation/13_build_regulon.py --all",
        True,
    ),
    (
        "data.afdb25k",
        "Estructuras AlphaFold DB de referencia",
        "metabolism/targets/afdb25k",
        ("*.pdb", "*.pdb.gz"),
        "estructuras PDB",
        "python scripts/structure/fetch_afdb_cache.py",
        False,
    ),
)


def _data_file_check(
    check_id: str, label: str, paths: list[Path], fix: str, data_root: Path
) -> Check:
    missing: list[Path] = []
    empty: list[Path] = []
    for path in paths:
        try:
            if not path.is_file():
                missing.append(path)
            elif path.stat().st_size == 0:
                empty.append(path)
        except OSError:
            missing.append(path)
    if missing:
        return Check(
            id=check_id,
            category="Datos",
            label=label,
            status="missing",
            required=False,
            detail="falta " + ", ".join(_display(path) for path in missing),
            fix=fix,
        )
    if empty:
        return Check(
            id=check_id,
            category="Datos",
            label=label,
            status="missing",
            required=False,
            detail="archivo vacío " + ", ".join(_display(path) for path in empty),
            fix=fix,
        )
    if len(paths) == 1:
        try:
            detail = f"{_fmt_bytes(paths[0].stat().st_size)}"
        except OSError:
            detail = "presente"
    else:
        detail = f"{len(paths)} archivos presentes"
    return Check(
        id=check_id,
        category="Datos",
        label=label,
        status="ok",
        required=False,
        detail=detail,
        fix=fix,
    )


def _data_dir_check(
    check_id: str,
    label: str,
    directory: Path,
    patterns: tuple[str, ...],
    unit: str,
    fix: str,
    only_dirs: bool,
) -> Check:
    try:
        if not directory.is_dir():
            return Check(
                id=check_id,
                category="Datos",
                label=label,
                status="missing",
                required=False,
                detail=f"falta la carpeta {_display(directory)}",
                fix=fix,
            )
        if only_dirs:
            count = sum(1 for entry in directory.iterdir() if entry.is_dir())
        else:
            count = sum(len(list(directory.glob(pattern))) for pattern in patterns)
    except OSError as exc:
        return Check(
            id=check_id,
            category="Datos",
            label=label,
            status="missing",
            required=False,
            detail=f"no se pudo leer {_display(directory)}: {exc}",
            fix=fix,
        )
    if count == 0:
        return Check(
            id=check_id,
            category="Datos",
            label=label,
            status="missing",
            required=False,
            detail=f"carpeta vacía: {_display(directory)}",
            fix=fix,
        )
    return Check(
        id=check_id,
        category="Datos",
        label=label,
        status="ok",
        required=False,
        detail=f"{count} {unit}",
        fix=fix,
    )


def _check_data(data_root: Path) -> list[Check]:
    checks = [
        _data_file_check(
            check_id,
            label,
            [data_root / rel for rel in rel_paths],
            fix,
            data_root,
        )
        for check_id, label, rel_paths, fix in DATA_FILES
    ]
    for check_id, label, rel_dir, patterns, unit, fix, only_dirs in DATA_DIRS:
        checks.append(
            _data_dir_check(
                check_id,
                label,
                data_root / rel_dir,
                patterns,
                unit,
                fix,
                only_dirs,
            )
        )
    return checks


# --------------------------------------------------------------------------
# Paneles HMM/CM versionados con el repositorio
# --------------------------------------------------------------------------
PRESS_INDEXES = (".h3f", ".h3m")


def _panels_manifest_check(reason: str) -> Check:
    return Check(
        id="panels.manifest",
        category="Paneles",
        label="Manifiesto de paneles",
        status="warn",
        required=False,
        detail=reason,
        fix=CLONE_FIX,
    )


def _check_panels(data_root: Path) -> list[Check]:
    try:
        manifest = json.loads(PANELS_MANIFEST.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return [_panels_manifest_check(f"no existe {_display(PANELS_MANIFEST)}")]
    except OSError as exc:
        return [_panels_manifest_check(f"no se pudo leer {_display(PANELS_MANIFEST)}: {exc}")]
    except ValueError as exc:
        return [_panels_manifest_check(f"JSON inválido en {_display(PANELS_MANIFEST)}: {exc}")]

    panels = manifest.get("panels") if isinstance(manifest, dict) else None
    if not isinstance(panels, list) or not panels:
        return [_panels_manifest_check("el manifiesto no declara paneles")]

    checks: list[Check] = []
    for index, entry in enumerate(panels):
        if not isinstance(entry, dict) or not entry.get("target"):
            checks.append(
                Check(
                    id=f"panel.entrada_{index}",
                    category="Paneles",
                    label=f"Panel #{index + 1}",
                    status="warn",
                    required=False,
                    detail="entrada inválida en el manifiesto",
                    fix=CLONE_FIX,
                )
            )
            continue
        panel_id = str(entry.get("id") or entry["target"])
        check_id = f"panel.{panel_id}"
        label = panel_id
        press = bool(entry.get("press"))
        fmt = str(entry.get("format") or "")
        target = data_root / str(entry["target"])
        try:
            exists = target.is_file() and target.stat().st_size > 0
        except OSError:
            exists = False
        if not exists:
            checks.append(
                Check(
                    id=check_id,
                    category="Paneles",
                    label=label,
                    status="missing",
                    required=False,
                    detail=f"falta {_display(target)}",
                    fix=PANELS_FIX,
                )
            )
            continue
        if press:
            indexes = [target.with_name(target.name + ext) for ext in PRESS_INDEXES]
            missing = [path for path in indexes if not path.is_file()]
            if missing:
                checks.append(
                    Check(
                        id=check_id,
                        category="Paneles",
                        label=label,
                        status="warn",
                        required=False,
                        detail="sin presionar: falta "
                        + ", ".join(path.name for path in missing),
                        fix=f"hmmpress -f {_display(target)}",
                    )
                )
            else:
                checks.append(
                    Check(
                        id=check_id,
                        category="Paneles",
                        label=label,
                        status="ok",
                        required=False,
                        detail="presionado (hmmpress)",
                        fix=f"hmmpress -f {_display(target)}",
                    )
                )
        else:
            checks.append(
                Check(
                    id=check_id,
                    category="Paneles",
                    label=label,
                    status="ok",
                    required=False,
                    detail=f"instalado ({fmt})" if fmt else "instalado",
                    fix=PANELS_FIX,
                )
            )
    return checks


# --------------------------------------------------------------------------
# Scripts de las capas (el proyecto se usa clonado, no como wheel)
# --------------------------------------------------------------------------
LAYER_SCRIPTS: tuple[tuple[str, str, str], ...] = (
    ("script.membrane", "scripts/membrane/03_annotate_membrane.py", "capa de membrana"),
    ("script.complexes", "scripts/complexes/build_candidates.py", "capa de complejos"),
    ("script.regulation", "scripts/regulation/13_build_regulon.py", "capa de regulación"),
)

#: Comprobaciones de auditorías: no bloquean; si faltan, dicen cómo generarlas.
AUDIT_FIX = (
    "python -m tools.metabolism.precompute_channel_evidence "
    "--genomes ecoli_k12 subtilis"
)
AUDIT_MODULE_FIX = (
    "ejecuta metabolic_completeness_audit/autopoiesis_audit desde Módulos"
)


def _check_scripts() -> list[Check]:
    checks: list[Check] = []
    for check_id, rel_path, purpose in LAYER_SCRIPTS:
        path = PROJECT_ROOT / rel_path
        if path.is_file():
            checks.append(
                Check(
                    id=check_id,
                    category="Scripts",
                    label=rel_path,
                    status="ok",
                    required=True,
                    detail=purpose,
                    fix=CLONE_FIX,
                )
            )
        else:
            checks.append(
                Check(
                    id=check_id,
                    category="Scripts",
                    label=rel_path,
                    status="missing",
                    required=True,
                    detail=f"falta ({purpose}); instalación incompleta",
                    fix=CLONE_FIX,
                )
            )
    return checks


# --------------------------------------------------------------------------
# Auditorías metabólicas/autopoiesis (2026-12-02)
# --------------------------------------------------------------------------
def _check_audits(out_root: Path) -> list[Check]:
    """Evidencia precalculada, salidas y herramientas de las auditorías (no bloquea)."""
    checks: list[Check] = []
    for check_id, relative, purpose in (
        ("audit.tool_channel_evidence",
         "tools/metabolism/precompute_channel_evidence.py",
         "productor de dominios/DIAMOND/P2Rank"),
        ("audit.tool_candidate_benchmark",
         "tools/metabolism/benchmark_candidate_recovery.py",
         "benchmark leave-one-out de candidatas"),
    ):
        path = PROJECT_ROOT / relative
        checks.append(Check(
            id=check_id, category="Auditorías",
            label=relative,
            status="ok" if path.is_file() else "warn",
            required=False,
            detail=purpose if path.is_file() else "falta en el checkout",
            fix=CLONE_FIX,
        ))
    channel_root = out_root / "channel_evidence"
    expected = channel_root / "expected_domains.tsv"
    if expected.is_file():
        try:
            lines = max(0, sum(1 for _ in expected.open(
                encoding="utf-8", errors="replace")) - 1)
        except OSError:
            lines = 0
        checks.append(Check(
            id="audit.channel_evidence",
            category="Auditorías",
            label="Mapa global de dominios esperados",
            status="ok",
            required=False,
            detail=f"{lines} filas en {_display(expected)}",
            fix=AUDIT_FIX,
        ))
    else:
        checks.append(Check(
            id="audit.channel_evidence",
            category="Auditorías",
            label="Mapa global de dominios esperados",
            status="warn",
            required=False,
            detail="no generado: los canales domains/homology/pockets no están disponibles",
            fix=AUDIT_FIX,
        ))
    genomes = sorted(path.name for path in channel_root.iterdir()
                     if path.is_dir()) if channel_root.is_dir() else []
    if genomes:
        checks.append(Check(
            id="audit.channel_genomes",
            category="Auditorías",
            label="Evidencia de canales por genoma",
            status="ok",
            required=False,
            detail=", ".join(genomes),
            fix=AUDIT_FIX,
        ))
    else:
        checks.append(Check(
            id="audit.channel_genomes",
            category="Auditorías",
            label="Evidencia de canales por genoma",
            status="warn",
            required=False,
            detail="no hay canal_evidence/<genoma>/; ejecuta el productor",
            fix=AUDIT_FIX,
        ))
    for check_id, label, folder in (
        ("audit.metabolic_outputs", "Salidas de completitud metabólica",
         out_root / "metabolic_completeness_audit"),
        ("audit.autopoiesis_outputs", "Salidas de auditoría de autopoiesis",
         out_root / "autopoiesis_audit"),
    ):
        files = [path for path in folder.rglob("*")
                 if path.is_file()] if folder.is_dir() else []
        if files:
            checks.append(Check(
                id=check_id, category="Auditorías", label=label,
                status="ok", required=False,
                detail=f"{len(files)} ficheros en {_display(folder)}",
                fix=AUDIT_MODULE_FIX,
            ))
        else:
            checks.append(Check(
                id=check_id, category="Auditorías", label=label,
                status="warn", required=False,
                detail="sin salidas; se crean al ejecutar el módulo",
                fix=AUDIT_MODULE_FIX,
            ))
    return checks


# --------------------------------------------------------------------------
# Directorios de trabajo y disco
# --------------------------------------------------------------------------
def _dir_check(check_id: str, label: str, path: Path) -> Check:
    try:
        if not path.is_dir():
            # Un clon recién descargado no tiene out/ ni logs/ (están en
            # .gitignore) pero se crean al primer uso. Si el padre es
            # escribible, no es un requisito ausente.
            parent = path.parent
            if parent.is_dir() and os.access(parent, os.W_OK) and not path.exists():
                return Check(
                    id=check_id,
                    category="Directorios",
                    label=label,
                    status="ok",
                    required=True,
                    detail=f"{_display(path)} (se creará al primer uso)",
                    fix=f"mkdir -p {_display(path)}",
                )
            return Check(
                id=check_id,
                category="Directorios",
                label=label,
                status="missing",
                required=True,
                detail=f"falta {_display(path)}",
                fix=f"mkdir -p {_display(path)}",
            )
        if not os.access(path, os.W_OK):
            return Check(
                id=check_id,
                category="Directorios",
                label=label,
                status="missing",
                required=True,
                detail=f"{_display(path)} existe pero no es escribible",
                fix=f"chmod u+w {_display(path)}",
            )
    except OSError as exc:
        return Check(
            id=check_id,
            category="Directorios",
            label=label,
            status="missing",
            required=True,
            detail=f"no accesible: {exc}",
            fix=f"mkdir -p {_display(path)}",
        )
    return Check(
        id=check_id,
        category="Directorios",
        label=label,
        status="ok",
        required=True,
        detail=f"{_display(path)} (escribible)",
        fix=f"mkdir -p {_display(path)}",
    )


def _check_directories(data_root: Path, out_root: Path) -> list[Check]:
    checks = [
        _dir_check("dirs.data", "Carpeta de datos (data)", data_root),
        _dir_check("dirs.out", "Carpeta de salidas (out)", out_root),
        _dir_check("dirs.logs", "Carpeta de registros (logs)", PROJECT_ROOT / "logs"),
    ]
    probe = out_root if out_root.is_dir() else PROJECT_ROOT
    try:
        free = shutil.disk_usage(probe).free
    except OSError as exc:
        checks.append(
            Check(
                id="dirs.disk",
                category="Directorios",
                label="Espacio libre en disco",
                status="warn",
                required=False,
                detail=f"no se pudo medir en {_display(probe)}: {exc}",
                fix="comprueba que el disco esté disponible",
            )
        )
        return checks
    if free < MIN_FREE_BYTES:
        checks.append(
            Check(
                id="dirs.disk",
                category="Directorios",
                label="Espacio libre en disco",
                status="warn",
                required=False,
                detail=f"{free / 1e9:.1f} GB libres (se recomiendan ≥ 2 GB)",
                fix="libera espacio en disco",
            )
        )
    else:
        checks.append(
            Check(
                id="dirs.disk",
                category="Directorios",
                label="Espacio libre en disco",
                status="ok",
                required=False,
                detail=f"{free / 1e9:.1f} GB libres",
                fix="libera espacio en disco",
            )
        )
    return checks


# --------------------------------------------------------------------------
# API pública
# --------------------------------------------------------------------------
def run_checks(
    data_root: str | Path | None = None,
    out_root: str | Path | None = None,
) -> list[Check]:
    """Ejecuta todas las comprobaciones y devuelve sus resultados.

    ``data_root`` y ``out_root`` son opcionales; por defecto ``<proyecto>/data``
    y ``<proyecto>/out``. No lanza excepciones por un requisito ausente: si una
    comprobación interna falla, se registra un ``Check`` con estado ``error``.
    """
    data_root = _resolve_root(data_root, DEFAULT_DATA_ROOT)
    out_root = _resolve_root(out_root, DEFAULT_OUT_ROOT)

    builders: tuple[tuple[str, object], ...] = (
        ("entorno", _check_environment),
        ("paquetes", _check_packages),
        ("binarios", _check_binaries),
        ("datos", lambda: _check_data(data_root)),
        ("paneles", lambda: _check_panels(data_root)),
        ("modelos", _check_models),
        ("scripts", _check_scripts),
        ("directorios", lambda: _check_directories(data_root, out_root)),
        ("auditorias", lambda: _check_audits(out_root)),
    )
    checks: list[Check] = []
    for name, builder in builders:
        try:
            checks.extend(builder())  # type: ignore[operator]
        except Exception as exc:  # noqa: BLE001 - el doctor nunca debe caerse
            checks.append(
                Check(
                    id=f"internal.{name}",
                    category="Sistema",
                    label=f"Comprobación interna «{name}»",
                    status="error",
                    required=False,
                    detail=f"{type(exc).__name__}: {exc}",
                    fix="abre un issue en GitHub con este mensaje",
                )
            )
    return checks


def summary(checks: list[Check]) -> dict:
    """Resumen por estado y ``required_missing`` (requisitos obligatorios ausentes)."""
    counts = {status: 0 for status in STATUSES}
    for check in checks:
        if check.status in counts:
            counts[check.status] += 1
        else:
            counts["error"] += 1
    return {
        "ok": counts["ok"],
        "missing": counts["missing"],
        "optional": counts["optional"],
        "warn": counts["warn"],
        "error": counts["error"],
        "total": len(checks),
        "required_missing": sum(
            1 for check in checks if check.required and check.status == "missing"
        ),
    }


def _environment(data_root: Path, out_root: Path) -> dict:
    try:
        cwd = str(Path.cwd())
    except OSError:
        cwd = ""
    return {
        "python_version": platform.python_version(),
        "python_executable": sys.executable,
        "python_prefix": sys.prefix,
        "expected_python": str(PROJECT_ROOT / ".venv" / "bin" / "python"),
        "platform": platform.platform(),
        "project_root": str(PROJECT_ROOT),
        "cwd": cwd,
        "data_root": str(data_root),
        "out_root": str(out_root),
        "panels_manifest": str(PANELS_MANIFEST),
    }


def _group_by_category(checks: list[Check]) -> list[tuple[str, list[Check]]]:
    pending = {category: [] for category in CATEGORY_ORDER}
    extra: dict[str, list[Check]] = {}
    for check in checks:
        bucket = pending.get(check.category)
        if bucket is None:
            extra.setdefault(check.category, []).append(check)
        else:
            bucket.append(check)
    groups = [(category, pending[category]) for category in CATEGORY_ORDER if pending[category]]
    groups.extend((category, extra[category]) for category in sorted(extra))
    return groups


def _format_check(check: Check, label_width: int, detail_width: int) -> list[str]:
    icon = ICONS.get(check.status, "❌")
    label_cell = _pad(_clip(check.label, label_width), label_width)
    detail_cell = (
        _pad(_clip(check.detail, detail_width), detail_width) if detail_width else ""
    )
    base = "  " + icon + " " + label_cell
    body = base + (("  " + detail_cell) if detail_cell else "")
    show_fix = bool(check.fix) and check.status != "ok"
    if not show_fix:
        return [body.rstrip()]
    candidate = body.rstrip() + "  → " + check.fix
    if _visible_width(candidate) <= 120:
        return [candidate]
    return [body.rstrip(), "      → " + check.fix]


def render_report(
    checks: list[Check],
    environment: dict | None = None,
    result: dict | None = None,
    *,
    brief: bool = False,
) -> str:
    """Tabla de texto agrupada por categoría, lista para imprimir en consola."""
    env = environment if environment is not None else _environment(DEFAULT_DATA_ROOT, DEFAULT_OUT_ROOT)
    res = result if result is not None else summary(checks)

    lines = [
        "🩺 Diagnóstico del Anotador de ADN bacteriano",
        f"   proyecto: {env.get('project_root', '')}",
        f"   datos:    {env.get('data_root', '')}",
        f"   salidas:  {env.get('out_root', '')}",
        f"   python:   {env.get('python_version', '')} ({env.get('python_executable', '')})",
    ]
    cwd = env.get("cwd") or ""
    if cwd and cwd != env.get("project_root"):
        lines.append(f"   cwd:      {cwd}")
    lines.append("")

    problems = [check for check in checks if check.status != "ok"]
    shown = problems if brief else list(checks)
    if not shown:
        lines.append("✅ Nada pendiente: el entorno está completo.")
    else:
        label_width = min(max(_visible_width(check.label) for check in shown), 46)
        detail_width = min(max(_visible_width(check.detail) for check in shown), 46)
        for category, items in _group_by_category(shown):
            lines.append("")
            lines.append(f"── {category} " + "─" * max(3, 30 - _visible_width(category)))
            for check in items:
                lines.extend(_format_check(check, label_width, detail_width))

    lines.append("")
    parts = [f"{res['ok']} ok"]
    if res["missing"]:
        parts.append(f"{res['missing']} falta" if res["missing"] == 1 else f"{res['missing']} faltan")
    if res["warn"]:
        parts.append(f"{res['warn']} aviso" if res["warn"] == 1 else f"{res['warn']} avisos")
    if res["optional"]:
        parts.append(
            f"{res['optional']} opcional sin instalar"
            if res["optional"] == 1
            else f"{res['optional']} opcionales sin instalar"
        )
    if res["error"]:
        parts.append(f"{res['error']} error" if res["error"] == 1 else f"{res['error']} errores")
    lines.append("Resumen: " + " · ".join(parts) + f" · {res['total']} comprobaciones")

    if res["required_missing"]:
        lines.append(
            f"❌ Falta {res['required_missing']} requisito obligatorio "
            f"→ arreglo: {INSTALL_FIX}"
            if res["required_missing"] == 1
            else f"❌ Faltan {res['required_missing']} requisitos obligatorios "
            f"→ arreglo: {INSTALL_FIX}"
        )
    else:
        lines.append("✅ Requisitos obligatorios completos.")
    if not brief and any(check.status == "missing" and not check.required for check in checks):
        lines.append("")
        lines.append(
            "ℹ️  Hay recursos recomendados sin instalar: la app funciona, "
            "pero algunas capas quedan desactivadas."
        )
        lines.append("    Instalación completa: bash install.sh --full")
    return "\n".join(lines).rstrip() + "\n"


def main(argv: list[str] | None = None) -> int:
    """CLI. Código 0 salvo error interno; con ``--strict``, 1 si falta algo obligatorio."""
    parser = argparse.ArgumentParser(
        prog="python -m webapp.doctor",
        description=(
            "Diagnóstico de instalación del Anotador de ADN bacteriano: "
            "qué falta para usar la app y con qué comando se arregla."
        ),
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=None,
        help="raíz de datos (por defecto: <proyecto>/data)",
    )
    parser.add_argument(
        "--out-root",
        type=Path,
        default=None,
        help="raíz de salidas (por defecto: <proyecto>/out)",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="imprime el informe JSON (checks + resumen + entorno)",
    )
    parser.add_argument(
        "--brief",
        action="store_true",
        help="muestra solo los problemas, sin las filas ok",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="código de salida 1 si falta algún requisito obligatorio",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="no imprime nada (tampoco con --json); solo el código de salida",
    )
    args = parser.parse_args(argv)

    data_root = _resolve_root(args.data_root, DEFAULT_DATA_ROOT)
    out_root = _resolve_root(args.out_root, DEFAULT_OUT_ROOT)
    try:
        checks = run_checks(data_root=data_root, out_root=out_root)
        result = summary(checks)
        environment = _environment(data_root, out_root)
    except Exception as exc:  # noqa: BLE001 - último cortafuegos del CLI
        _emit(
            f"error interno de webapp.doctor: {type(exc).__name__}: {exc}\n",
            stream=sys.stderr,
        )
        return 1

    if not args.quiet:
        if args.json:
            payload = {
                "tool": "webapp.doctor",
                "schema": 1,
                "environment": environment,
                "entorno": environment,
                "summary": result,
                "checks": [asdict(check) for check in checks],
            }
            _emit(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")
        else:
            _emit(render_report(checks, environment, result, brief=args.brief))

    if result["error"] > 0:
        return 1
    if args.strict and result["required_missing"] > 0:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
