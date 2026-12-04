"""Productor base de bolsillos: ejecuta la cadena real de scripts sigma.

Este módulo **no inventa datos**: orquesta con ``subprocess`` los scripts que ya
existen y falla de forma explícita cuando falta un paso, una herramienta o una
tabla de entrada. No reemplaza a los módulos de lectura
(``pockets``, ``pocket_metals``, ``pocket_allostery``, ``pocket_evidence``):
los alimenta.

Cadena (orden real de los scripts, ``scope=project``)::

    102 P2Rank -> 105 pocket_candidates -> 108 pLDDT local -> 109 enriched
    -> 117 catálisis (EnzyMM/M-CSA) -> 118 PASSer -> 119 AlloPred -> 120 consenso
    -> 125 identidad estructura/UniProt -> 126 multievidencia -> 134 metal v3

Los scripts no aceptan un genoma: operan sobre el panel completo del proyecto.
El argumento ``genome`` de ``run_fn`` se acepta por contrato de la GUI, pero se
ignora y queda registrado como ``scope=project``.

Universos separados (no mezclar con TF555)::

    base general     2.187 estructuras / 343 pockets metal `moderate` / 12.371 pockets
    metal BioMetAll  72 accesiones / 423 pockets
    alostería        275 estructuras / 1.767 pockets
    TF (fuera)       555 estructuras / 999 pockets  -> NO entra en esta cadena

Prerrequisitos no ejecutados por este módulo (se verifican antes de correr):
EnzyMM/M-CSA, metal curado, BioMetAll por pocket y LMetalSite. Si faltan, el
módulo devuelve error; no continúa con tablas vacías.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_SUBDIR = Path("sigma") / "structures"
OUT_NAME = "pocket_pipeline"

#: Universos que el productor declara y contra los que avisa. ``tf`` queda
#: explícitamente fuera de la cadena.
UNIVERSES: dict[str, dict[str, Any]] = {
    "base": {
        "structures": 2187,
        "moderate_metal_pockets": 343,
        "pockets": 12371,
        "in_chain": True,
    },
    "metal_biometall": {
        "accessions": 72,
        "pockets": 423,
        "in_chain": True,
    },
    "allostery": {
        "structures": 275,
        "pockets": 1767,
        "in_chain": True,
    },
    "tf_555": {
        "structures": 555,
        "pockets": 999,
        "in_chain": False,
        "note": "universo TF separado; este módulo no lo lee ni lo mezcla",
    },
}


@dataclass(frozen=True)
class Step:
    """Un paso ejecutable de la cadena y sus salidas verificables."""

    key: str
    script: Path
    args: tuple[str, ...] = ()
    outputs: tuple[str, ...] = ()
    scope: str = "project"
    requires: tuple[str, ...] = ()
    timeout_key: str = "timeout"
    note: str = ""


@dataclass(frozen=True)
class Prerequisite:
    """Tabla o herramienta que debe existir antes de arrancar la cadena."""

    key: str
    label: str
    path: str
    producer: str
    note: str = ""


#: Pasos confirmados por el agente de pockets. El orden es el real de los
#: scripts, no el de la prosa del contrato: 105 se ejecuta antes que 108 y 109
#: une ambas tablas.
PIPELINE_STEPS: tuple[Step, ...] = (
    Step(
        "p2rank",
        Path("scripts/sigma/102_p2rank_batch.py"),
        ("--tier", "{tier}", "--jobs", "{jobs}"),
        ("p2rank_tier_{tier}/pockets.tsv",),
        timeout_key="p2rank_timeout",
        note="P2Rank por tier; la tabla consolidada que leen 105/108 es "
             "p2rank_tier_all y se reutiliza.",
    ),
    Step(
        "dictionary",
        Path("scripts/sigma/105_build_pocket_dictionary.py"),
        ("--pockets", "data/sigma/structures/p2rank_tier_all/pockets.tsv"),
        ("pocket_candidates.tsv",),
        note="Genera pocket_candidates.tsv desde P2Rank + ligando + UniProt.",
    ),
    Step(
        "local_plddt",
        Path("scripts/sigma/108_local_plddt.py"),
        ("--pockets", "data/sigma/structures/p2rank_tier_all/pockets.tsv"),
        ("pocket_local_plddt.tsv",),
        note="pLDDT local de los residuos de cada pocket.",
    ),
    Step(
        "enriched",
        Path("scripts/sigma/109_join_local_plddt.py"),
        (),
        ("pocket_candidates_enriched.tsv",),
        note="Une catálogo (105) + pLDDT (108) sin tocar el original.",
    ),
    Step(
        "catalytic_cross",
        Path("scripts/sigma/117_pocket_catalytic_cross.py"),
        (),
        ("pocket_catalytic_cross.tsv",),
        note="Cruza pockets con residuos catalíticos EnzyMM/M-CSA.",
    ),
    Step(
        "passer",
        Path("scripts/sigma/118_pocket_allosteric_passer.py"),
        (),
        ("pocket_allosteric_prior.tsv", "passer"),
        note="Prior PASSer por pocket; requiere red y cachea JSON.",
    ),
    Step(
        "allopred",
        Path("scripts/sigma/119_pocket_allosteric_allopred.py"),
        (),
        ("pocket_allosteric_allopred.tsv", "allopred"),
        note="Prior AlloPred local (fpocket 4 + ANM + SVM RBF).",
    ),
    Step(
        "consensus",
        Path("scripts/sigma/120_allosteric_consensus.py"),
        (),
        ("allosteric_consensus.tsv",),
        note="Consenso PASSer x AlloPred por estructura.",
    ),
    Step(
        "identity",
        Path("scripts/sigma/125_structure_identity.py"),
        (),
        ("structure_identity.tsv",),
        note="Identidad estructura/UniProt; puerta de joins posicionales.",
    ),
    Step(
        "multievidence",
        Path("scripts/sigma/126_pocket_multievidence.py"),
        (),
        ("pocket_multievidence.tsv",),
        note="Integra catálisis, metal, alostería, ligando e identidad.",
    ),
    Step(
        "metal_v3",
        Path("scripts/sigma/134_pocket_metal_v3.py"),
        ("--docs", "{out_root}/docs"),
        ("pocket_multievidence_v3.tsv", "metal_candidates_v3.tsv",
         "{out_root}/docs/POCKET_CANDIDATES_V3.md"),
        note="Tiers metálicos v3. El informe se redirige a out_root para no "
             "reescribir docs/POCKET_CANDIDATES_V3.md versionado.",
    ),
)

#: Insumos que no produce esta cadena. Si faltan, se devuelve error claro en
#: vez de generar tablas vacías.
PREREQUISITES: tuple[Prerequisite, ...] = (
    Prerequisite(
        "enzymm",
        "residuos catalíticos EnzyMM/M-CSA",
        "sigma/structures/pocket_enzymm/enzymm.tsv",
        "scripts/structure/11_enzymm_scan.py --pdb ...",
        "117 y 119 lo consumen. Es un paso aparte, project-wide.",
    ),
    Prerequisite(
        "metal_curated",
        "metal curado (MetalPDB/BioLiP/UniProt)",
        "sigma/structures/pocket_metal_curated.tsv",
        "curaduría externa (no hay script estable en el repo)",
        "Sin esta tabla 126/134 no pueden declarar metal confirmado.",
    ),
    Prerequisite(
        "biometall",
        "BioMetAll por pocket",
        "sigma/structures/pocket_metal_predictions_by_pocket.tsv",
        ".scratch/metal/run_biometall.py + build_predictions.py (scratch)",
        "BioMetAll es apoyo geométrico débil; no sube el score.",
    ),
    Prerequisite(
        "lmetalsite",
        "LMetalSite por pocket",
        "sigma/structures/pocket_lmetalsite.tsv",
        "scripts/structure/29_lmetalsite_predict.py (flujo LMetalSite)",
        "Capa metálica genome-wide que consume 126.",
    ),
)

#: Tablas base que deben existir antes de ejecutar (relativas a data_root).
REQUIRED_TABLES: tuple[tuple[str, Path], ...] = (
    ("catálogo Kaggler", Path("sigma/structures/kaggler_catalog.tsv")),
    ("features estructurales", Path("sigma/structures/structure_features.tsv")),
    ("panel de estructuras (pdb_panel)",
     Path("metabolism/targets/afdb_catalog.tsv")),
    ("filtros estructurales",
     Path("metabolism/targets/FIVE_FILTERS_1000_REVIEW.tsv")),
    ("AlphaFill", Path("metabolism/targets/ALPHAFILL_HITS.tsv")),
    ("sitios UniProt", Path("allostery/work/uniprot_sites.json")),
    ("tabla P2Rank consolidada",
     Path("sigma/structures/p2rank_tier_all/pockets.tsv")),
    ("mapa local UniProt", Path("sigma/literature/local_uniprot_map.tsv")),
)

#: Dependencias Python que los scripts importan en tiempo de ejecución.
REQUIRED_MODULES: tuple[tuple[str, str], ...] = (
    ("numpy", "NumPy (119)"),
    ("prody", "ProDy (AlloPred, 119)"),
    ("requests", "requests (PASSer, 118)"),
)


def _has_module(name: str) -> bool:
    """``True`` si el módulo se puede importar; no lo importa."""
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


def _find_binary(name: str) -> str | None:
    """Busca un binario en PATH y en las rutas locales habituales."""
    found = shutil.which(name)
    if found:
        return found
    for candidate in (Path.home() / ".local" / "bin" / name,
                      Path("/usr/local/bin") / name,
                      Path("/usr/bin") / name):
        if candidate.exists():
            return str(candidate)
    return None


def _nonempty(path: Path) -> bool:
    """``True`` si existe y no está vacío; nunca lanza por permisos."""
    try:
        return path.exists() and path.stat().st_size > 0
    except OSError:
        return False


def _as_int(value: Any, default: int = 0) -> int:
    """Conversión tolerante para resúmenes JSON que podrían venir corruptos."""
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _rows(path: Path) -> int:
    """Cuenta filas de datos de un TSV (sin cabecera). No falla si no existe."""
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            next(reader, None)
            return sum(1 for _ in reader)
    except OSError:
        return 0


def _rows_and_accessions(path: Path) -> tuple[int, int]:
    """``(filas, accesiones únicas)`` para una tabla con columna ``accession``."""
    accs: set[str] = set()
    rows = 0
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            header = next(reader, None)
            if not header:
                return 0, 0
            try:
                index = header.index("accession")
            except ValueError:
                index = 0
            for row in reader:
                rows += 1
                if index < len(row) and row[index]:
                    accs.add(row[index])
    except OSError:
        return 0, 0
    return rows, len(accs)


def _read_json(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def _tail(text: str | bytes | None, limit: int = 1200) -> str:
    if text is None:
        return ""
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    text = str(text).strip()
    return text[-limit:] if len(text) > limit else text


def _data_dir(data_root: Path | str) -> Path:
    """Acepta tanto ``<proyecto>/data`` como ``<proyecto>`` como data_root."""
    base = Path(data_root)
    if not base.is_absolute():
        base = PROJECT_ROOT / base
    if (base / DATA_SUBDIR).is_dir():
        return base
    nested = base / "data"
    if (nested / DATA_SUBDIR).is_dir():
        return nested
    return base


def _check_ready(data_root: Path, cfg: dict[str, Any]) -> tuple[list[str],
                                                                dict[str, Any]]:
    """Comprueba scripts, herramientas y tablas base sin ejecutar nada."""
    data_root = _data_dir(data_root)
    missing_tools: list[str] = []
    missing_scripts: list[str] = []
    missing_tables: list[str] = []
    missing_dirs: list[str] = []
    missing_project: list[str] = []

    scripts = list(PIPELINE_STEPS) + [
        Step("enzymm_scan", Path("scripts/structure/11_enzymm_scan.py"))]
    for step in scripts:
        if not (PROJECT_ROOT / step.script).exists():
            missing_scripts.append(str(step.script))

    p2rank = _find_binary("p2rank")
    fpocket = _find_binary("fpocket")
    enzymm = _find_binary("enzymm")
    if bool(cfg.get("run_p2rank", True)) and not p2rank:
        missing_tools.append("P2Rank (p2rank)")
    if not fpocket:
        missing_tools.append("fpocket")
    if not (PROJECT_ROOT / "tools" / "allopred_py3"
            / "run_allopred.py").exists() or not (
                PROJECT_ROOT / "tools" / "allopred_py3"
                / "svm_model.txt").exists():
        missing_tools.append("AlloPred local (tools/allopred_py3)")
    for module, label in REQUIRED_MODULES:
        if not _has_module(module):
            missing_tools.append(label)

    for label, relative in REQUIRED_TABLES:
        if not _nonempty(data_root / relative):
            missing_tables.append(f"{label} ({relative})")
    for prerequisite in PREREQUISITES:
        if not _nonempty(data_root / prerequisite.path):
            missing_tables.append(
                f"{prerequisite.label} ({prerequisite.path})")

    structures_ok = ((data_root / "Kaggler").is_dir()
                     or (data_root / "sigma" / "structures" / "pdb").is_dir())
    if not structures_ok:
        missing_dirs.append("estructuras (data/Kaggler o sigma/structures/pdb)")
    if not (data_root / "sigma" / "structures").is_dir():
        missing_dirs.append("data/sigma/structures")
    sets_dir = PROJECT_ROOT / "AUTO_20MIN_SETS" / "AUTO_20MIN"
    if not sets_dir.is_dir() or next(sets_dir.glob("set_*.tsv"), None) is None:
        missing_project.append("AUTO_20MIN_SETS/AUTO_20MIN/set_*.tsv (125)")

    reasons: list[str] = []
    if missing_tools:
        reasons.append("Faltan herramientas: " + ", ".join(missing_tools) + ".")
    if missing_scripts:
        reasons.append("Faltan scripts: " + ", ".join(missing_scripts) + ".")
    if missing_tables:
        reasons.append("Faltan tablas base: " + ", ".join(missing_tables) + ".")
    if missing_dirs:
        reasons.append("Faltan directorios: " + ", ".join(missing_dirs) + ".")
    if missing_project:
        reasons.append("Faltan insumos del proyecto: "
                       + ", ".join(missing_project) + ".")

    detail: dict[str, Any] = {
        "scope": "project",
        "project_root": str(PROJECT_ROOT),
        "data_root": str(data_root),
        "n_steps": len(PIPELINE_STEPS),
        "tools": {
            "p2rank": p2rank or "missing",
            "fpocket": fpocket or "missing",
            "enzymm": enzymm or "missing (la tabla EnzyMM sí se exige)",
            "allopred_py3": (
                PROJECT_ROOT / "tools" / "allopred_py3").exists(),
        },
        "missing": {
            "tools": missing_tools,
            "scripts": missing_scripts,
            "tables": missing_tables,
            "dirs": missing_dirs,
            "project": missing_project,
        },
    }
    return reasons, detail


def _status(data_root: Path) -> ModuleStatus:
    reasons, detail = _check_ready(data_root, MODULE.defaults())
    return ModuleStatus(not reasons, tuple(reasons), detail)


def _fmt(data_root: Path, out_root: Path,
         cfg: dict[str, Any]) -> dict[str, str]:
    return {
        "tier": str(cfg.get("tier", "A")),
        "jobs": str(cfg.get("jobs", 4)),
        "data": str(Path(data_root).resolve()),
        "project": str(PROJECT_ROOT),
        "out_root": str((Path(out_root) / OUT_NAME).resolve()),
    }


def build_commands(data_root: Path, out_root: Path,
                   cfg: dict[str, Any]) -> list[tuple[Step, list[str]]]:
    """Comandos declarados, sin ejecutarlos. Útil para tests y auditoría."""
    fmt = _fmt(data_root, out_root, cfg)
    commands: list[tuple[Step, list[str]]] = []
    for step in PIPELINE_STEPS:
        if step.key == "p2rank" and not bool(cfg.get("run_p2rank", True)):
            continue
        args = [arg.format(**fmt) for arg in step.args]
        commands.append((step, [sys.executable,
                                str(PROJECT_ROOT / step.script), *args]))
    return commands


def _output_paths(step: Step, fmt: dict[str, str],
                  data_root: Path) -> list[Path]:
    base = Path(data_root) / DATA_SUBDIR
    out: list[Path] = []
    for template in step.outputs:
        text = template.format(**fmt)
        path = Path(text)
        out.append(path if path.is_absolute() else base / path)
    return out


def _verify_outputs(step: Step, fmt: dict[str, str],
                    data_root: Path) -> list[str]:
    """Devuelve las salidas ausentes o vacías de un paso."""
    missing: list[str] = []
    for path in _output_paths(step, fmt, data_root):
        if not path.exists():
            missing.append(f"{path} (no existe)")
            continue
        if path.is_dir():
            try:
                if not any(path.iterdir()):
                    missing.append(f"{path} (directorio vacío)")
            except OSError as exc:
                missing.append(f"{path} ({exc})")
            continue
        try:
            size = path.stat().st_size
        except OSError as exc:
            missing.append(f"{path} ({exc})")
            continue
        if size == 0:
            missing.append(f"{path} (vacío)")
            continue
        if path.suffix.lower() in {".tsv", ".csv"} and _rows(path) < 1:
            missing.append(f"{path} (sin filas de datos)")
    return missing


def _collect_outputs(data_root: Path, out_root: Path,
                     cfg: dict[str, Any]) -> dict[str, Path]:
    base = Path(data_root) / DATA_SUBDIR
    candidates: dict[str, Path] = {
        "pockets": base / "p2rank_tier_all" / "pockets.tsv",
        "p2rank_tier": base / f"p2rank_tier_{str(cfg.get('tier', 'A')).lower()}"
                              / "pockets.tsv",
        "pocket_candidates": base / "pocket_candidates.tsv",
        "pocket_local_plddt": base / "pocket_local_plddt.tsv",
        "pocket_candidates_enriched": base / "pocket_candidates_enriched.tsv",
        "pocket_catalytic_cross": base / "pocket_catalytic_cross.tsv",
        "pocket_allosteric_prior": base / "pocket_allosteric_prior.tsv",
        "pocket_allosteric_allopred": base
        / "pocket_allosteric_allopred.tsv",
        "allosteric_consensus": base / "allosteric_consensus.tsv",
        "structure_identity": base / "structure_identity.tsv",
        "pocket_multievidence": base / "pocket_multievidence.tsv",
        "pocket_metal_v3": base / "pocket_multievidence_v3.tsv",
        "metal_candidates_v3": base / "metal_candidates_v3.tsv",
        "report_v3": Path(out_root) / OUT_NAME / "docs"
        / "POCKET_CANDIDATES_V3.md",
    }
    return {key: path for key, path in candidates.items() if path.exists()}


def _universe_metrics(data_root: Path) -> dict[str, dict[str, int]]:
    base = Path(data_root) / DATA_SUBDIR
    checks = {
        "base": base / "pocket_multievidence.tsv",
        "allostery": base / "pocket_allosteric_prior.tsv",
        "metal_biometall":
            base / "pocket_metal_predictions_by_pocket.tsv",
    }
    out: dict[str, dict[str, int]] = {}
    for key, path in checks.items():
        if path.exists():
            rows, accessions = _rows_and_accessions(path)
            out[key] = {"rows": rows, "accessions": accessions}
    return out


def _summary_warnings(data_root: Path) -> list[str]:
    """Convierte fallos parciales registrados en resúmenes en advertencias."""
    base = Path(data_root) / DATA_SUBDIR
    warnings: list[str] = []

    passer = _read_json(base / "passer_summary.json")
    if passer:
        errors = _as_int(passer.get("n_structures_error"))
        if errors:
            warnings.append(
                f"118 PASSer: {errors} estructuras con error; revisar "
                f"passer_summary.json (no se oculta el fallo).")

    allopred = _read_json(base / "allopred_summary.json")
    if allopred:
        errors = _as_int(allopred.get("n_structures_error"))
        if errors:
            warnings.append(
                f"119 AlloPred: {errors} estructuras con error; revisar "
                f"allopred_summary.json (no se oculta el fallo).")

    catalytic = _read_json(base / "pocket_catalytic_cross_summary.json")
    skipped = _as_int(catalytic.get("pockets_skipped_malformed"))
    if skipped:
        warnings.append(
            f"117: {skipped} fila(s) malformada(s) omitida(s) en el cruce "
            f"catalítico.")

    identity = _read_json(base / "structure_identity_summary.json")
    mismatch = _as_int(identity.get("n_mismatch"))
    if mismatch:
        warnings.append(
            f"125: {mismatch} estructura(s) con mismatch PDB/secuencia; "
            f"no se permiten joins posicionales en esos casos.")

    consensus = _read_json(base / "allosteric_consensus_summary.json")
    if consensus:
        n = _as_int(consensus.get("n_structures"))
        if 0 < n < UNIVERSES["allostery"]["structures"]:
            warnings.append(
                f"120: consenso en {n}/"
                f"{UNIVERSES['allostery']['structures']} estructuras; "
                f"faltan caches PASSer/AlloPred o JSON corruptos.")

    universes = _universe_metrics(data_root)
    expected = {
        "base": UNIVERSES["base"]["pockets"],
        "allostery": UNIVERSES["allostery"]["pockets"],
        "metal_biometall": UNIVERSES["metal_biometall"]["pockets"],
    }
    for key, expected_rows in expected.items():
        rows = universes.get(key, {}).get("rows", 0)
        if rows and rows != expected_rows:
            warnings.append(
                f"Universo {key}: {rows} filas (esperado {expected_rows}). "
                f"No mezclar con TF 555/999.")
    return warnings


@credit("SRC:p2rank", "SRC:fpocket", role="bolsillos")
@credit("SRC:enzymm", "SRC:m-csa", role="catálisis")
@credit("SRC:passer", "SRC:allopred", role="alostería")
@credit("SRC:metalpdb", "SRC:biolip3", "SRC:uniprot", "SRC:biometall", "SRC:lmetalsite", role="metal y ligandos")
@credit("SRC:alphafill", role="trasplante de ligandos")
def _run(ctx: RunContext, genome: str) -> ModuleResult:
    cfg = dict(MODULE.defaults())
    cfg.update(ctx.config or {})
    if genome:
        ctx.log(f"[pocket_pipeline] scope=project; se ignora genome={genome!r}")

    data_root = _data_dir(ctx.data_root)
    reasons, detail = _check_ready(data_root, cfg)
    if reasons:
        return ModuleResult(
            "pocket_pipeline", False,
            error="No se puede ejecutar la cadena de bolsillos: "
                  + " ".join(reasons),
            metrics={"preflight": detail},
        )

    expected_root = (PROJECT_ROOT / "data").resolve()
    received_root = data_root.resolve()
    if received_root != expected_root:
        return ModuleResult(
            "pocket_pipeline", False,
            error="Este productor es scope=project: los scripts resuelven "
                  f"{expected_root}, pero data_root={received_root}. "
                  "Ejecutalo con DNA_DATA_ROOT=<proyecto>/data.")

    out_root = Path(ctx.out_root)
    # 134 escribe el informe con ``Path.write_text`` y no crea el directorio;
    # se prepara aquí para que --docs apunte a out_root y no a docs/.
    (out_root / OUT_NAME / "docs").mkdir(parents=True, exist_ok=True)
    commands = build_commands(data_root, out_root, cfg)
    metrics: dict[str, Any] = {"steps_total": len(commands), "steps_ok": 0,
                               "durations": {}}
    executed: list[str] = []
    log = ctx.log or (lambda _message: None)

    for step, command in commands:
        raw_timeout = cfg.get(step.timeout_key, cfg.get("timeout", 7200))
        timeout = _as_int(raw_timeout, 0)
        if timeout <= 0:
            return ModuleResult(
                "pocket_pipeline", False,
                error=f"Timeout inválido para el paso '{step.key}': "
                      f"{raw_timeout!r}.", metrics=metrics,
            )
        log(f"[pocket_pipeline] {step.key}: {' '.join(command)}")
        started = time.perf_counter()
        try:
            proc = subprocess.run(
                command, cwd=str(PROJECT_ROOT), capture_output=True,
                text=True, timeout=timeout if timeout > 0 else None,
            )
        except subprocess.TimeoutExpired as exc:
            tail = _tail(exc.stderr) or _tail(exc.stdout)
            return ModuleResult(
                "pocket_pipeline", False,
                error=f"Paso '{step.key}' excedió {timeout} s. "
                      f"Comando: {' '.join(command)}. {tail}",
                metrics=metrics,
            )
        except OSError as exc:
            return ModuleResult(
                "pocket_pipeline", False,
                error=f"No se pudo lanzar el paso '{step.key}': {exc}. "
                      f"Comando: {' '.join(command)}",
                metrics=metrics,
            )

        if proc.returncode != 0:
            tail = _tail(proc.stderr) or _tail(proc.stdout)
            return ModuleResult(
                "pocket_pipeline", False,
                error=f"Paso '{step.key}' falló (returncode="
                      f"{proc.returncode}). Comando: {' '.join(command)}. "
                      f"{tail}",
                metrics=metrics,
            )

        fmt = _fmt(data_root, out_root, cfg)
        missing = _verify_outputs(step, fmt, data_root)
        if missing:
            return ModuleResult(
                "pocket_pipeline", False,
                error=f"Paso '{step.key}' terminó pero no produjo sus salidas: "
                      + "; ".join(missing) + ". No se continúa.",
                metrics=metrics,
            )
        executed.append(step.key)
        metrics["steps_ok"] = len(executed)
        metrics["durations"][step.key] = round(
            time.perf_counter() - started, 2)

    outputs = _collect_outputs(data_root, out_root, cfg)
    row_counts: dict[str, int] = {}
    for key, path in outputs.items():
        if path.suffix.lower() in {".tsv", ".csv"}:
            row_counts[key] = _rows(path)
    metrics["row_counts"] = row_counts
    metrics["universes"] = _universe_metrics(data_root)
    metrics["executed"] = executed

    warnings = [
        "scope=project: los 11 scripts no aceptan genoma; la corrida cubre "
        "el panel completo y no un genoma aislado.",
        f"102 actualiza p2rank_tier_{str(cfg.get('tier', 'A')).lower()}; "
        "105/108 leen la tabla consolidada p2rank_tier_all. Si la "
        "consolidada está desactualizada, el aviso no cambia los datos: "
        "hay que reconstruirla con el flujo de tiers.",
        "Universos separados: base 2.187/12.371; metal BioMetAll 72/423; "
        "alostería 275/1.767. TF 555/999 NO entra en esta cadena.",
        "PASSer (118) envía estructuras a un servicio externo; revisar "
        "licencia, privacidad y disponibilidad antes de correrlo en lote.",
        "Un tier, un prior alostérico o un solapamiento catalítico son "
        "hipótesis: no demuestran función, metal ni alostería.",
        "No se versionan estructuras crudas ni tablas de bases con licencia "
        "restrictiva; solo se escriben tablas derivadas del proyecto.",
    ]
    warnings.extend(_summary_warnings(data_root))

    ctx.results["pocket_pipeline"] = list(outputs.values())
    return ModuleResult(
        "pocket_pipeline", True, outputs=outputs, metrics=metrics,
        warnings=warnings,
    )


def _selftest() -> str:
    missing = [str(step.script) for step in PIPELINE_STEPS
               if not (PROJECT_ROOT / step.script).exists()]
    assert not missing, f"faltan scripts: {missing}"
    names = [step.script.name for step in PIPELINE_STEPS]
    assert len(names) == len(set(names)) == 11, names
    assert names[0].startswith("102_") and names[-1].startswith("134_"), names
    commands = build_commands(PROJECT_ROOT / "data", PROJECT_ROOT / ".scratch",
                              MODULE.defaults())
    assert len(commands) == len(PIPELINE_STEPS)
    return "cadena declarada OK: 11 scripts, 102 -> 134"


def _estimate(cfg: dict[str, Any]) -> str:
    if bool(cfg.get("run_p2rank", True)):
        return "30 min-varias h; 102 (P2Rank) domina; 118/119 dependen de red/CPU"
    return "5-30 min; reutiliza P2Rank y las cachés PASSer/AlloPred"


MODULE = Module(
    id="pocket_pipeline",
    name="Pipeline de bolsillos (productor base)",
    summary="Ejecuta la cadena real P2Rank -> pLDDT -> catálisis -> alostería "
            "-> metal -> 126/134 con subprocess, timeouts y error explícito si "
            "falta un paso. No inventa datos ni mezcla el universo TF 555/999.",
    order=42,
    category="estructura",
    scope="catalog",
    modes=('catalog',),
    version="1.0.0",
    requires=("p2rank", "fpocket"),
    consumes=("structures", "pdb_panel"),
    produces=("pockets", "pocket_catalysis", "allostery_prior",
             "pocket_allosteric_allopred", "allosteric_consensus",
             "pocket_multievidence", "pocket_metal_v3",),
    options=(
        Option("run_p2rank", "Ejecutar P2Rank (102)", "bool", True,
               help="Si se desactiva, se reutiliza p2rank_tier_all y solo "
                    "corren los pasos posteriores."),
        Option("tier", "Tier de P2Rank", "select", "A",
               choices=("A", "B", "C"),
               help="Tier que actualiza 102; 105/108 leen la consolidada "
                    "p2rank_tier_all."),
        Option("jobs", "Paralelismo P2Rank", "int", 4, min=1, max=32, step=1,
               help="Se pasa a 102 --jobs."),
        Option("timeout", "Timeout por paso (s)", "int", 7200,
               min=60, max=86400, step=60, advanced=True,
               help="Aplica a 105..134; 0 no se admite."),
        Option("p2rank_timeout", "Timeout P2Rank (s)", "int", 21600,
               min=300, max=172800, step=300, advanced=True,
               help="102 puede tardar horas con 2.187 estructuras."),
    ),
    docs="modules/pocket_pipeline/README.md",
    input_kind=None,
    run_label="Ejecutar cadena de bolsillos",
    deliverable="pockets",
    run_fn=_run,
    selftest_fn=_selftest,
    status_fn=_status,
    estimate_fn=_estimate,
)
