"""Ejecutor del DAG de módulos sobre un genoma.

Convierte el plan de :mod:`modules.dag` en ejecución real:

1. orden topológico de ``build_dag()``;
2. resolución por artefactos con :meth:`DAG.resolve` antes de cada módulo;
3. ``Module.run`` con un :class:`RunContext` y la entrada que declara
   ``Module.input_kind`` (``genome``, ``fasta``, ``proteins`` o ``structure``);
4. staging de los artefactos producidos a ``data_root``/``out_root`` **sin
   sobrescribir** tablas existentes;
5. degradación explícita: ``skipped`` con motivo si falta un recurso externo,
   gold, FASTA o estructura; ``blocked`` si un productor falló.

``dry_run=True`` solo planifica: no crea directorios, no llama a ``Module.run``
y no lanza subprocess. El ejecutor no intenta resolver binarios ni descargar
datos: si un módulo no está disponible, se omite con el motivo de su
``status()``.

Uso como API::

    from modules.executor import execute

    report = execute("ecoli_k12", "data", "results/executor",
                     dry_run=True)
    report = execute("ecoli_k12", "data", "results/executor")

Uso como CLI::

    python -m modules.executor --genome ecoli_k12 --data-root data \\
        --out results/executor --dry-run
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import sys as _sys
import time
import types as _types
from collections import Counter
from dataclasses import asdict, dataclass, field, is_dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

# Mismo motivo que en ``modules.artifacts`` y ``modules.dag``: ``discover()``
# recorre ``pkgutil.iter_modules`` e intenta importar ``modules.<nombre>.module``.
# ``executor`` es un helper, no un módulo de la GUI; este submódulo vacío hace
# que ``discover()`` lo ignore en vez de registrarlo como ``broken:executor``.
__path__ = []
_sys.modules.setdefault(
    __name__ + ".module", _types.ModuleType(__name__ + ".module"))

from .artifacts import _safe_genome
from .base import Module, ModuleResult, ModuleStatus, RunContext
from .dag import (
    DAG,
    STATUS_BLOCKED_CYCLE,
    STATUS_BLOCKED_MISSING_PRODUCER,
    STATUS_BLOCKED_UNKNOWN,
    STATUS_READY,
    STATUS_SKIPPED_EXTERNAL,
    STATUS_SKIPPED_GOLD,
    STATUS_WAITING,
    Plan,
    Resolution,
    build_dag,
)

#: Estados de ejecución de un módulo.
DONE = "done"
SKIPPED = "skipped"
BLOCKED = "blocked"
ERROR = "error"
PLANNED = "planned"

_TERMINAL_FAILURE = frozenset({ERROR, BLOCKED, SKIPPED})

#: Módulos que reciben un FASTA como ``[(nombre, bytes)]`` aunque su
#: ``input_kind`` no lo declare (es el caso de ``annotation``).
FASTA_MODULE_IDS = frozenset({"annotation", "rrna", "oric", "ghost"})
#: Módulos que reciben proteínas ya traducidas como ``[{"id", "aa"}]``.
PROTEINS_MODULE_IDS = frozenset({"metabolism"})

SUFFIXES = (".pdb", ".ent", ".cif", ".mmcif")
FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fas", ".fna.gz", ".fa.gz",
                  ".fasta.gz", ".fas.gz")
MAX_STRUCTURES = 200

#: Salidas de un módulo que corresponden a un artefacto con otro nombre de
#: clave o de archivo. ``artefacto -> clave de ModuleResult.outputs``.
ARTIFACT_OUTPUT_KEYS: dict[str, dict[str, str]] = {
    "annotation": {"genome_annotation": "gff", "proteins": "proteins",
                   "functional_annotation": "functional"},
    "sigma": {"sigma_promoters": "promoters"},
    "tf_candidates": {"tf_candidates": "candidates"},
    "labels": {"labels": "operon_labels"},
    "go_mf_cc": {"go_mf_cc": "gene_go"},
    "go_bp": {"go_bp": "gene_bp"},
    "ncrna_go": {"ncrna_go": "ncrna_go"},
    "protein_class": {"protein_class_table": "classes"},
    "pockets": {"pockets": "pockets"},
    "pocket_evidence": {"pocket_multievidence": "multievidence",
                        "pocket_metal_v3": "v3"},
    "regulon": {"regulon": "regulon"},
    "mobile_typing": {"mobile_typing": "source"},
    "taxonomy_assign": {"taxonomy": "source"},
    "structure_fetch": {"structures": "source"},
    "gap_evidence": {"gap_evidence": "source"},
    "gap_target": {"gap_target": "source"},
    "target_map": {"target_map": "source"},
}


# ---------------------------------------------------------------------------
# Utilidades internas
# ---------------------------------------------------------------------------
def _null_log(_message: str) -> None:
    """Logger por defecto: el ejecutor no imprime si no se le pide."""


def _jsonable(value: Any) -> Any:
    """Convierte un valor a algo serializable con ``json.dumps``."""
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, frozenset)):
        return [_jsonable(v) for v in value]
    if is_dataclass(value) and not isinstance(value, type):
        return _jsonable(asdict(value))
    return str(value)


def _as_path(value: Any) -> Path | None:
    if isinstance(value, Path):
        return value
    if isinstance(value, str) and value:
        return Path(value)
    return None


def _read_bytes(path: Path) -> bytes:
    data = path.read_bytes()
    return gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data


def _parse_fasta(data: bytes) -> list[dict[str, str]]:
    """FASTA → ``[{"id": ..., "aa": ...}]`` (sin dependencias externas)."""
    records: list[dict[str, str]] = []
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        if header is None:
            return
        seq = "".join(chunks).replace(" ", "")
        records.append({"id": header, "aa": seq})

    for raw in data.decode("utf-8", errors="replace").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            header = line[1:].split()[0] if line[1:].strip() else ""
            chunks = []
        elif header is not None:
            chunks.append(line)
    flush()
    return records


def _fasta_candidates(genome: str, data_root: Path,
                      genome_path: Path | str | None = None) -> list[Path]:
    candidates: list[Path] = []
    if genome_path:
        candidates.append(Path(genome_path))
    stems = (genome, f"{genome}_genomic")
    directories = ("genomes", "raw", "raw_excluded", "")
    for directory in directories:
        base = data_root / directory if directory else data_root
        for stem in stems:
            for suffix in FASTA_SUFFIXES:
                candidates.append(base / f"{stem}{suffix}")
    # Genomas de referencia: data/reference_genomes/<id>/<id>_genomic.fna.gz
    for base in (data_root / "reference_genomes" / genome,
                 data_root / "reference_genomes"):
        for stem in stems:
            for suffix in FASTA_SUFFIXES:
                candidates.append(base / f"{stem}{suffix}")
    return candidates


def find_fasta(genome: str, data_root: Path | str,
               genome_path: Path | str | None = None) -> Path | None:
    """Busca el FASTA del genoma sin descargar nada."""
    root = Path(data_root)
    for path in _fasta_candidates(genome, root, genome_path):
        try:
            if path.is_file() and path.stat().st_size > 0:
                return path
        except OSError:
            continue
    return None


def _structure_candidates(genome: str, data_root: Path,
                          registry: Any | None) -> list[Path]:
    roots: list[Path] = []
    if registry is not None:
        try:
            spec = registry.get("structures")
        except Exception:  # noqa: BLE001 - registro sintético
            spec = None
        if spec is not None:
            try:
                roots.append(spec.path(genome, data_root))
            except (ValueError, KeyError):
                pass
    roots.extend((
        data_root / "metabolism" / "targets" / "structures",
        data_root / "structures" / genome,
        data_root / "sigma" / "structures" / genome,
    ))
    found: list[Path] = []
    seen: set[Path] = set()
    for root in roots:
        try:
            if root.is_file() and root.suffix.lower() in SUFFIXES:
                paths = [root]
            elif root.is_dir():
                paths = sorted(p for p in root.rglob("*")
                               if p.is_file() and p.suffix.lower() in SUFFIXES)
            else:
                continue
        except OSError:
            continue
        for path in paths:
            try:
                key = path.resolve()
            except OSError:
                key = path
            if key not in seen:
                seen.add(key)
                found.append(path)
    return found


def _module_config(module: Module, config: Mapping[str, Any] | None,
                   module_id: str) -> dict[str, Any]:
    raw: Mapping[str, Any] | None = None
    if isinstance(config, Mapping):
        value = config.get(module_id)
        if isinstance(value, Mapping):
            raw = value
        else:
            option_keys = {o.key for o in module.options}
            if option_keys and set(config) <= option_keys:
                raw = config
    return module.config(dict(raw or {}))


def _safe_status(module: Module, data_root: Path) -> ModuleStatus:
    try:
        status = module.status(data_root)
        if isinstance(status, ModuleStatus):
            return status
        return ModuleStatus(bool(getattr(status, "available", False)),
                            tuple(getattr(status, "reasons", ())))
    except Exception as exc:  # noqa: BLE001 - el estado no debe tumbar el DAG
        return ModuleStatus(False, (f"status() falló: {type(exc).__name__}: {exc}",))


def _safe_genome_status(module: Module, data_root: Path,
                        genome: str) -> ModuleStatus | None:
    """Disponibilidad del módulo para un genoma concreto, si la declara."""
    fn = getattr(module, "genome_status_fn", None)
    if not callable(fn):
        return None
    try:
        status = fn(data_root, genome)
        if isinstance(status, ModuleStatus):
            return status
        return ModuleStatus(bool(getattr(status, "available", False)),
                            tuple(getattr(status, "reasons", ())))
    except Exception as exc:  # noqa: BLE001 - no tumbar el DAG
        return ModuleStatus(False, (f"status(genoma) falló: "
                                    f"{type(exc).__name__}: {exc}",))


def _estimate(module: Module, config: Mapping[str, Any]) -> str:
    try:
        return str(module.estimate(config))
    except Exception:  # noqa: BLE001 - una estimación no es crítica
        return "no disponible"


def _input_from_fasta(genome: str, data_root: Path, out_root: Path,
                      genome_path: Path | str | None) -> tuple[Any, str | None,
                                                                dict[str, Any]]:
    path = find_fasta(genome, data_root, genome_path)
    if path is None:
        tried = [str(p) for p in _fasta_candidates(genome, data_root, genome_path)]
        return None, (f"sin FASTA para {genome}: no existe "
                      f"{genome}.fna ni raw/{genome}_genomic.fna.gz"), {
            "tried": tried[:8], "kind": "fasta"}
    try:
        data = _read_bytes(path)
    except OSError as exc:
        return None, f"FASTA ilegible ({path}): {exc}", {"path": str(path)}
    return [(f"{genome}.fna", data)], None, {"path": str(path), "kind": "fasta"}


def _input_from_proteins(genome: str, data_root: Path,
                         shared_results: Mapping[str, Any]) \
        -> tuple[Any, str | None, dict[str, Any]]:
    path = data_root / "annotations_ab_initio" / genome / "proteins.faa"
    if path.is_file() and path.stat().st_size > 0:
        try:
            records = _parse_fasta(path.read_bytes())
        except OSError as exc:
            return None, f"proteoma ilegible ({path}): {exc}", {"path": str(path)}
        if records:
            return records, None, {"path": str(path), "proteins": len(records)}
    # El módulo de anotación deja las proteínas en memoria; se reutilizan si
    # ya corrió en esta misma ejecución.
    results = shared_results.get("annotation") or []
    for result in reversed(list(results)):
        proteins = result.get("proteins") if isinstance(result, dict) else None
        if proteins:
            return proteins, None, {"source": "annotation(shared)",
                                    "proteins": len(proteins)}
    return None, (f"sin proteínas para {genome}: falta "
                  f"annotations_ab_initio/{genome}/proteins.faa"), {
        "path": str(path), "kind": "proteins"}


def _input_from_structures(genome: str, data_root: Path, registry: Any) \
        -> tuple[Any, str | None, dict[str, Any]]:
    paths = _structure_candidates(genome, data_root, registry)
    if not paths:
        return None, (f"sin estructura para {genome}: no hay PDB/mmCIF en "
                      f"metabolism/targets/structures"), {
            "kind": "structure", "files": 0}
    limited = paths[:MAX_STRUCTURES]
    inputs: list[tuple[str, bytes]] = []
    warnings: list[str] = []
    for path in limited:
        try:
            inputs.append((path.name, path.read_bytes()))
        except OSError as exc:
            warnings.append(f"{path}: {exc}")
    if not inputs:
        return None, (f"sin estructura legible para {genome} en "
                      f"metabolism/targets/structures"), {
            "kind": "structure", "files": len(paths)}
    return inputs, None, {"kind": "structure", "files": len(inputs),
                          "truncated": len(paths) > len(limited),
                          "warnings": warnings}


def resolve_inputs(module: Module, genome: str, data_root: Path | str,
                   out_root: Path | str, *,
                   genome_path: Path | str | None = None,
                   registry: Any | None = None,
                   shared_results: Mapping[str, Any] | None = None,
                   dag: DAG | None = None) -> tuple[Any, str | None, dict[str, Any]]:
    """Devuelve ``(input, skip_reason, detalle)`` según ``Module.input_kind``.

    Es una función pública para probar la resolución de entradas sin ejecutar
    ningún módulo. No lanza procesos ni escribe archivos.
    """
    data_root = Path(data_root)
    out_root = Path(out_root)
    kind = (module.input_kind or "").strip().lower()
    shared = shared_results or {}
    if kind == "fasta" or (not kind and module.id in FASTA_MODULE_IDS):
        return _input_from_fasta(genome, data_root, out_root, genome_path)
    if kind == "proteins" or (not kind and module.id in PROTEINS_MODULE_IDS):
        return _input_from_proteins(genome, data_root, shared)
    if kind == "structure":
        return _input_from_structures(genome, data_root, registry)
    if kind == "genome":
        return genome, None, {"kind": "genome"}
    if kind not in {"", None}:
        return None, f"input_kind no soportado: {module.input_kind!r}", {
            "kind": kind}
    # Módulos de solo lectura: reciben None (no inventan archivos).
    return None, None, {"kind": "none"}


# ---------------------------------------------------------------------------
# Informe
# ---------------------------------------------------------------------------
@dataclass
class ModuleExecution:
    """Resultado de un módulo dentro de :func:`execute`."""

    module: str
    status: str
    dag_status: str = ""
    elapsed: float = 0.0
    outputs: dict[str, str] = field(default_factory=dict)
    skip_reason: str | None = None
    error: str | None = None
    metrics: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    benchmark: dict[str, Any] = field(default_factory=dict)
    staged: dict[str, Any] = field(default_factory=dict)
    inputs: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return _jsonable({
            "module": self.module,
            "status": self.status,
            "dag_status": self.dag_status,
            "elapsed": self.elapsed,
            "outputs": self.outputs,
            "skip_reason": self.skip_reason,
            "error": self.error,
            "metrics": self.metrics,
            "warnings": self.warnings,
            "benchmark": self.benchmark,
            "staged": self.staged,
            "inputs": self.inputs,
        })


@dataclass
class ExecutionReport:
    """Informe serializable de una ejecución (o de un plan en seco)."""

    genome: str
    data_root: str
    out_root: str
    dry_run: bool
    status: str
    elapsed: float
    modules: list[ModuleExecution] = field(default_factory=list)
    outputs: dict[str, dict[str, str]] = field(default_factory=dict)
    skip_reason: dict[str, str] = field(default_factory=dict)
    benchmark: dict[str, Any] = field(default_factory=dict)
    counts: dict[str, int] = field(default_factory=dict)
    plan: dict[str, Any] | None = None
    staging: dict[str, Any] | None = None

    def as_dict(self) -> dict[str, Any]:
        return _jsonable({
            "genome": self.genome,
            "data_root": self.data_root,
            "out_root": self.out_root,
            "dry_run": self.dry_run,
            "status": self.status,
            "elapsed": self.elapsed,
            "counts": self.counts,
            "modules": [m.as_dict() for m in self.modules],
            "outputs": self.outputs,
            "skip_reason": self.skip_reason,
            "skip_reasons": self.skip_reason,
            "benchmark": self.benchmark,
            "plan": self.plan,
            "staging": self.staging,
        })

    def to_json(self, *, indent: int | None = 2) -> str:
        return json.dumps(self.as_dict(), ensure_ascii=False, indent=indent)

    def __getitem__(self, key: str) -> Any:
        return self.as_dict()[key]

    def __iter__(self):
        return iter(self.modules)


def _dry_report(plan: Plan, dag: DAG, *, config: Mapping[str, Any] | None,
                genome: str, data_root: Path, out_root: Path,
                elapsed: float) -> ExecutionReport:
    modules: list[ModuleExecution] = []
    reasons: dict[str, str] = {}
    counts: Counter[str] = Counter()
    for resolution in plan.modules:
        module = dag.modules.get(resolution.module_id)
        if resolution.status == STATUS_READY:
            status = PLANNED
            reason = None
        elif resolution.status == STATUS_WAITING:
            status = PLANNED
            reason = None
        elif resolution.status in {STATUS_SKIPPED_EXTERNAL,
                                   STATUS_SKIPPED_GOLD}:
            status = SKIPPED
            reason = resolution.skip_reason
        else:
            status = BLOCKED
            reason = resolution.skip_reason
        if reason:
            reasons[resolution.module_id] = reason
        counts[status] += 1
        benchmark: dict[str, Any] = {}
        if module is not None:
            try:
                cfg = _module_config(module, config, resolution.module_id)
            except ValueError:
                cfg = module.defaults()
            benchmark = {"estimate": _estimate(module, cfg),
                         "elapsed": 0.0, "dry_run": True}
        modules.append(ModuleExecution(
            module=resolution.module_id, status=status,
            dag_status=resolution.status, skip_reason=reason,
            benchmark=benchmark,
            inputs={"artifacts_present": list(resolution.present_artifacts),
                    "artifacts_missing": list(resolution.missing_artifacts)},
        ))
    report = ExecutionReport(
        genome=genome, data_root=str(data_root), out_root=str(out_root),
        dry_run=True, status=PLANNED, elapsed=round(elapsed, 3),
        modules=modules, outputs={}, skip_reason=reasons,
        counts={k: counts.get(k, 0) for k in (PLANNED, DONE, SKIPPED,
                                              BLOCKED, ERROR)},
        benchmark={"modules": len(modules), "executed": 0,
                   "throughput_modules_per_s": 0.0, "dry_run": True},
        plan=plan.as_dict(),
    )
    return report


# ---------------------------------------------------------------------------
# Staging
# ---------------------------------------------------------------------------
def _match_output(module_id: str, artifact_id: str, result: ModuleResult,
                  out_root: Path, genome: str, target_name: str) -> Path | None:
    outputs = {str(k): _as_path(v) for k, v in (result.outputs or {}).items()}
    alias = ARTIFACT_OUTPUT_KEYS.get(module_id, {}).get(artifact_id)
    if alias and outputs.get(alias) is not None:
        path = outputs[alias]
        if path is not None and path.exists():
            return path
    direct = outputs.get(artifact_id)
    if direct is not None and direct.exists():
        return direct
    for path in outputs.values():
        if path is not None and path.name == target_name and path.exists():
            return path
    candidates = (
        out_root / module_id / genome / target_name,
        out_root / module_id / target_name,
        out_root / genome / target_name,
        out_root / target_name,
    )
    for path in candidates:
        if path.exists():
            return path
    return None


def _annotation_outputs(artifact_id: str, out_root: Path,
                        genome: str) -> Path | None:
    base = out_root / "annotation"
    names = {
        "genome_annotation": f"{genome}.gff3",
        "proteins": f"{genome}.proteins.faa",
        "functional_annotation": f"{genome}.functional.tsv",
    }
    name = names.get(artifact_id)
    path = base / name if name else None
    return path if path is not None and path.exists() else None


def _same_path(left: Path, right: Path) -> bool:
    try:
        return left.resolve() == right.resolve()
    except OSError:
        return left == right


def _stage_module(module_id: str, result: ModuleResult, dag: DAG, genome: str,
                  out_root: Path, run_data_root: Path, real_data_root: Path,
                  workspace: Any | None, staging_info: dict[str, Any]) -> dict[str, Any]:
    """Publica los artefactos del módulo sin pisar tablas existentes."""
    try:
        from webapp import staging as staging_mod
    except Exception:  # noqa: BLE001 - sin webapp se ejecuta sin publicar
        staging_mod = None
    staged: dict[str, Any] = {}
    try:
        specs = dag.registry.produced_by(module_id)
    except Exception:  # noqa: BLE001 - registro sintético incompleto
        specs = ()
    for spec in specs:
        target_name = Path(spec.path_template.format(genome=genome)).name
        source = _match_output(module_id, spec.id, result, out_root, genome,
                               target_name)
        if source is None and module_id == "annotation":
            source = _annotation_outputs(spec.id, out_root, genome)
        real_target = spec.path(genome, real_data_root)
        run_target = spec.path(genome, run_data_root)
        row: dict[str, Any] = {"target": str(real_target)}
        if source is None:
            # El módulo puede haber escrito directo en el data_root de trabajo.
            if run_target.exists():
                source = run_target
            else:
                row["status"] = "not_produced"
                staged[spec.id] = row
                continue
        row["source"] = str(source)
        if staging_mod is None:
            row["status"] = "unavailable"
            staged[spec.id] = row
            continue
        if _same_path(source, real_target):
            row["status"] = "present"
            # Si un script escribió directo en el proyecto, el espacio de
            # trabajo debe verlo para que los consumidores sigan la cadena.
            if workspace is not None and staging_mod is not None \
                    and not run_target.exists():
                staging_mod.publish(real_target, run_target)
            staged[spec.id] = row
            continue
        if workspace is not None:
            # El espacio de trabajo refleja lo recién producido para que los
            # consumidores de esta ejecución lo vean; ``data_root`` conserva lo
            # existente porque la publicación canónica nunca sobrescribe.
            ws_status = "present" if _same_path(source, run_target) else \
                staging_mod.publish(source, run_target, overwrite=True)
            if real_target.exists():
                row["status"] = "kept_existing"
            else:
                row["status"] = staging_mod.publish(source, real_target,
                                                    overwrite=False)
            row["workspace"] = ws_status
        else:
            row["status"] = staging_mod.publish(source, real_target,
                                                overwrite=False)
        staged[spec.id] = row
        if row["status"] in {"published", "kept_existing", "present"}:
            staging_info.setdefault("artifacts", []).append(
                {"artifact": spec.id, "path": str(real_target),
                 "status": row["status"]})
    return staged


# ---------------------------------------------------------------------------
# API principal
# ---------------------------------------------------------------------------
def execute(genome: str, data_root: Path | str, out_root: Path | str,
            module_ids: Iterable[str] | None = None, dry_run: bool = False,
            max_modules: int = 0, *, dag: DAG | None = None,
            config: Mapping[str, Any] | None = None, sandbox: bool = True,
            genome_path: Path | str | None = None,
            log: Any | None = None, cleanup: bool = True) -> ExecutionReport:
    """Ejecuta (o planifica) el DAG de módulos para ``genome``.

    Parámetros
    ----------
    genome:
        Id del genoma; valida contra ``ArtifactSpec`` (sin ``/`` ni ``..``).
    data_root:
        Raíz de datos del proyecto. Nunca se sobrescribe una tabla existente.
    out_root:
        Raíz de salidas y del espacio de trabajo temporal.
    module_ids:
        Subconjunto de módulos a considerar. ``None`` = todos los del DAG.
    dry_run:
        Si es ``True`` solo devuelve el plan; no crea directorios ni ejecuta.
    max_modules:
        Número máximo de módulos a ejecutar (``0`` = sin límite).
    dag:
        DAG ya construido (útil para pruebas con módulos sintéticos).
    config:
        Opciones por módulo: ``{"modulo": {"opcion": valor}}``.
    sandbox:
        Si es ``True`` (por defecto) los módulos trabajan sobre una copia
        temporal de ``data_root`` y lo producido se publica sin sobrescribir.
    genome_path:
        FASTA explícito; si se omite se busca en ``genomes/`` y ``raw/``.
    log:
        Callable de una línea para el progreso. Por defecto no imprime.
    cleanup:
        Borra el espacio de trabajo al terminar (los artefactos publicados
        permanecen en ``data_root``).
    """
    if max_modules < 0:
        raise ValueError("max_modules no puede ser negativo")
    gid = _safe_genome(genome)
    data_root = Path(data_root)
    out_root = Path(out_root)
    logger = log if callable(log) else _null_log
    dag = dag or build_dag()
    started = time.perf_counter()

    plan = dag.plan(gid, data_root, module_ids=module_ids)
    if dry_run:
        return _dry_report(plan, dag, config=config, genome=gid,
                           data_root=data_root, out_root=out_root,
                           elapsed=time.perf_counter() - started)

    report = ExecutionReport(
        genome=gid, data_root=str(data_root), out_root=str(out_root),
        dry_run=False, status="error", elapsed=0.0,
        plan=plan.as_dict(),
    )
    shared_results: dict[str, Any] = {}
    states: dict[str, str] = {}
    executions: dict[str, ModuleExecution] = {}
    executed = 0
    workspace = None
    run_data_root = data_root
    staging_info: dict[str, Any] = {"workspace": None, "published": []}
    work_error: str | None = None

    def ensure_workspace() -> None:
        nonlocal workspace, run_data_root, work_error
        if workspace is not None or not sandbox:
            return
        try:
            from webapp import staging as staging_mod
        except Exception as exc:  # noqa: BLE001 - degradar sin sandbox
            work_error = f"staging no disponible: {type(exc).__name__}: {exc}"
            return
        try:
            ws = staging_mod.create_workspace(gid, data_root, out_root)
        except OSError as exc:
            work_error = f"no se pudo crear el espacio de trabajo: {exc}"
            return
        try:
            seed = staging_mod.seed_workspace(ws, data_root, gid,
                                              registry=dag.registry)
        except Exception as exc:  # noqa: BLE001 - un fallo de staging no debe
            seed = {"error": f"{type(exc).__name__}: {exc}"}
        workspace = ws
        run_data_root = ws.data_root
        staging_info["workspace"] = str(ws.root)
        staging_info["seed"] = seed

    def record(execution: ModuleExecution) -> None:
        executions[execution.module] = execution
        states[execution.module] = execution.status

    for module_id in plan.order:
        module = dag.modules.get(module_id)
        if module is None:
            record(ModuleExecution(
                module=module_id, status=BLOCKED,
                skip_reason="módulo no encontrado en el DAG"))
            continue

        dependencies = list(dag.dependency_order(module_id))
        failed = [dep for dep in dependencies
                  if states.get(dep) in _TERMINAL_FAILURE]
        if failed:
            reason = ("dependencia fallida u omitida: " + ", ".join(failed))
            record(ModuleExecution(module=module_id, status=BLOCKED,
                                   skip_reason=reason,
                                   inputs={"dependencies": dependencies}))
            continue

        resolution: Resolution = dag.resolve(module_id, gid, run_data_root)
        if resolution.status in {STATUS_SKIPPED_EXTERNAL, STATUS_SKIPPED_GOLD}:
            record(ModuleExecution(
                module=module_id, status=SKIPPED,
                dag_status=resolution.status,
                skip_reason=resolution.skip_reason,
                inputs={"missing": list(resolution.required_missing)}))
            continue
        if resolution.status in {STATUS_BLOCKED_UNKNOWN,
                                 STATUS_BLOCKED_MISSING_PRODUCER,
                                 STATUS_BLOCKED_CYCLE}:
            record(ModuleExecution(
                module=module_id, status=BLOCKED,
                dag_status=resolution.status,
                skip_reason=resolution.skip_reason,
                inputs={"missing": list(resolution.required_missing)}))
            continue
        if resolution.status == STATUS_WAITING:
            producers = list(resolution.producers_to_execute)
            reason = ("faltan productores que no llegaron a ejecutarse: " +
                      ", ".join(producers)) if producers else \
                (resolution.skip_reason or "artefactos derivados ausentes")
            record(ModuleExecution(
                module=module_id, status=BLOCKED, dag_status=resolution.status,
                skip_reason=reason,
                inputs={"producers": producers,
                        "missing": list(resolution.required_missing)}))
            continue

        inputs, skip_reason, input_detail = resolve_inputs(
            module, gid, run_data_root, out_root, genome_path=genome_path,
            registry=dag.registry, shared_results=shared_results, dag=dag)
        # Los módulos que consumen ``structures`` no corren sin estructura,
        # aunque el artefacto esté declarado listo.
        if skip_reason is None and "structures" in dag.consumes(module_id) \
                and module.input_kind != "structure":
            structures = _structure_candidates(gid, run_data_root, dag.registry)
            if not structures:
                skip_reason = (f"sin estructura para {gid}: no hay PDB/mmCIF "
                               f"en metabolism/targets/structures")
                input_detail = {**input_detail, "kind": "structure"}
        if skip_reason:
            record(ModuleExecution(
                module=module_id, status=SKIPPED,
                dag_status=resolution.status, skip_reason=skip_reason,
                inputs=input_detail))
            continue

        if max_modules and executed >= max_modules:
            record(ModuleExecution(
                module=module_id, status=SKIPPED,
                dag_status=resolution.status,
                skip_reason=f"límite max_modules={max_modules} alcanzado",
                inputs=input_detail))
            continue

        ensure_workspace()
        status = _safe_status(module, run_data_root)
        if not status.available:
            reason = "; ".join(str(r) for r in status.reasons) or \
                "módulo no disponible"
            record(ModuleExecution(
                module=module_id, status=SKIPPED,
                dag_status=resolution.status, skip_reason=reason,
                inputs={**input_detail, "status_detail": status.detail}))
            continue
        genome_status = _safe_genome_status(module, run_data_root, gid)
        if genome_status is not None and not genome_status.available:
            reason = "; ".join(str(r) for r in genome_status.reasons) or \
                f"sin datos para {gid}"
            record(ModuleExecution(
                module=module_id, status=SKIPPED,
                dag_status=resolution.status, skip_reason=reason,
                inputs={**input_detail,
                        "genome_status_detail": genome_status.detail}))
            continue

        try:
            cfg = _module_config(module, config, module_id)
        except ValueError as exc:
            record(ModuleExecution(
                module=module_id, status=ERROR, dag_status=resolution.status,
                error=f"config inválida: {exc}", inputs=input_detail))
            continue

        ctx = RunContext(data_root=run_data_root, out_root=out_root,
                         config=cfg, log=logger, results=shared_results)
        logger(f"[executor] {module_id}…")
        t0 = time.perf_counter()
        try:
            result = module.run(ctx, inputs)
        except Exception as exc:  # noqa: BLE001 - se reporta, no se propaga
            result = ModuleResult(module=module_id, ok=False,
                                  error=f"{type(exc).__name__}: {exc}")
        if not isinstance(result, ModuleResult):
            result = ModuleResult(
                module=module_id, ok=False,
                error=f"Module.run devolvió {type(result).__name__}, no ModuleResult")
        measured = round(time.perf_counter() - t0, 3)
        elapsed = round(float(result.elapsed or measured), 3)
        executed += 1
        outputs = {str(k): str(v) for k, v in (result.outputs or {}).items()}
        benchmark = {"estimate": _estimate(module, cfg), "elapsed": elapsed}
        if result.ok:
            staged = _stage_module(
                module_id, result, dag, gid, out_root, run_data_root,
                data_root, workspace, staging_info)
            staged_ok = {k: v for k, v in staged.items()
                         if v.get("status") in {"published", "kept_existing",
                                                "present"}}
            execution = ModuleExecution(
                module=module_id, status=DONE,
                dag_status=resolution.status, elapsed=elapsed,
                outputs=outputs, metrics=_jsonable(result.metrics or {}),
                warnings=[str(w) for w in (result.warnings or [])],
                benchmark=benchmark, staged=staged, inputs=input_detail)
            record(execution)
            if staged_ok:
                staging_info["published"].extend(staged_ok.values())
        else:
            record(ModuleExecution(
                module=module_id, status=ERROR,
                dag_status=resolution.status, elapsed=elapsed,
                outputs=outputs, error=result.error or "módulo sin detalle",
                metrics=_jsonable(result.metrics or {}),
                warnings=[str(w) for w in (result.warnings or [])],
                benchmark=benchmark, inputs=input_detail))

    # -- informe -----------------------------------------------------------
    report.modules = list(executions.values())
    report.outputs = {m.module: dict(m.outputs) for m in report.modules
                      if m.outputs}
    report.skip_reason = {m.module: str(m.skip_reason) for m in report.modules
                          if m.skip_reason}
    counts = Counter(m.status for m in report.modules)
    report.counts = {k: counts.get(k, 0)
                     for k in (PLANNED, DONE, SKIPPED, BLOCKED, ERROR)}
    report.elapsed = round(time.perf_counter() - started, 3)
    if not report.modules:
        report.status = "empty"
    elif counts.get(ERROR) and counts.get(DONE):
        report.status = "partial"
    elif counts.get(ERROR):
        report.status = "error"
    elif counts.get(DONE):
        report.status = "ok"
    elif counts.get(BLOCKED):
        report.status = "blocked"
    else:
        report.status = "skipped"
    total = report.elapsed or 0.0
    report.benchmark = {
        "modules": len(report.modules),
        "executed": executed,
        "done": counts.get(DONE, 0),
        "skipped": counts.get(SKIPPED, 0),
        "blocked": counts.get(BLOCKED, 0),
        "errors": counts.get(ERROR, 0),
        "elapsed": report.elapsed,
        "throughput_modules_per_s": (round(executed / total, 3)
                                     if total and executed else 0.0),
    }
    staging_info["sandbox"] = sandbox
    if work_error:
        staging_info["warning"] = work_error
    report.staging = staging_info
    if workspace is not None and cleanup:
        try:
            workspace.cleanup()
        except OSError:
            pass
    return report


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m modules.executor",
        description="Ejecuta el DAG de módulos sobre un genoma.")
    parser.add_argument("--genome", required=True,
                        help="Id del genoma (p. ej. ecoli_k12).")
    parser.add_argument("--data-root", type=Path, default=Path("data"),
                        help="Raíz de datos del proyecto (default: data).")
    parser.add_argument("--out", "--out-root", dest="out_root", type=Path,
                        default=Path("results/executor"),
                        help="Raíz de salidas y del espacio de trabajo.")
    parser.add_argument("--module", dest="modules", action="append",
                        metavar="ID", help="Limita la ejecución a este módulo "
                                           "(repetible).")
    parser.add_argument("--dry-run", action="store_true",
                        help="Solo planifica; no ejecuta ni escribe.")
    parser.add_argument("--plan", action="store_true",
                        help="Alias de --dry-run.")
    parser.add_argument("--max-modules", type=int, default=0,
                        help="Máximo de módulos a ejecutar (0 = sin límite).")
    parser.add_argument("--no-sandbox", action="store_true",
                        help="Trabaja directo sobre data_root (menos seguro).")
    parser.add_argument("--genome-path", type=Path, default=None,
                        help="FASTA explícito del genoma.")
    parser.add_argument("--quiet", action="store_true",
                        help="No imprime progreso en stderr.")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Entrada de ``python -m modules.executor``."""
    args = _build_parser().parse_args(argv)
    dry_run = bool(args.dry_run or args.plan)
    log = (lambda _m: None) if args.quiet else (lambda m: print(m, file=sys.stderr))
    try:
        report = execute(
            args.genome, args.data_root, args.out_root,
            module_ids=args.modules, dry_run=dry_run,
            max_modules=int(args.max_modules or 0),
            sandbox=not args.no_sandbox, genome_path=args.genome_path,
            log=log)
    except Exception as exc:  # noqa: BLE001 - CLI: error legible
        print(json.dumps({"status": "error", "error": str(exc),
                          "type": type(exc).__name__},
                         ensure_ascii=False, indent=2), file=sys.stderr)
        return 2
    payload = report.to_json()
    print(payload)
    if not dry_run:
        try:
            args.out_root.mkdir(parents=True, exist_ok=True)
            path = args.out_root / f"{report.genome}_execution.json"
            path.write_text(payload, encoding="utf-8")
        except OSError as exc:
            print(f"[executor] no se pudo escribir el informe: {exc}",
                  file=sys.stderr)
    return 0 if report.status in {"ok", "planned", "empty", "skipped"} else 1


if __name__ == "__main__":
    raise SystemExit(main())


__all__ = [
    "BLOCKED", "DONE", "ERROR", "ExecutionReport", "FASTA_MODULE_IDS",
    "ModuleExecution", "PLANNED", "PROTEINS_MODULE_IDS", "SKIPPED",
    "execute", "find_fasta", "main", "resolve_inputs",
]
