"""Contrato de los módulos del anotador.

Un módulo declara **qué sabe hacer, qué opciones ofrece, qué necesita y cómo
se prueba**. La GUI descubre los módulos y construye sus controles sin que haya
que editar `app.py`.

Reglas de diseño
----------------
- El módulo no importa Streamlit: la interfaz se genera desde sus datos.
- Las opciones tienen tipo, valor por defecto, rango y dependencias.
- ``status()`` dice si se puede usar y por qué no.
- ``selftest()`` es rápido y no descarga datos: sirve para CI y para el botón
  «Probar módulo».
- ``run()`` recibe un contexto y devuelve un resultado con rutas y métricas.
"""
from __future__ import annotations

import shutil
import time
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Sequence

#: Taxonomía de alcance de un módulo. No es una categoría biológica: dice qué
#: artefactos necesita para tener sentido.
SCOPES = {
    "species": "Solo especie activa (genoma/FASTA/proteínas).",
    "catalog": "Solo catálogo precalculado; no usa especie activa.",
    "catalog_species": "Especie activa + catálogo del proyecto.",
    "reference_species": "Especie activa + referencia/modelo externo.",
    "benchmark": "Evaluación sobre referencia; no usa especie activa.",
}
SCOPE_ORDER = ("species", "catalog", "catalog_species",
               "reference_species", "benchmark")

#: Backends/modos de ejecución. No son lo mismo que ``scope``: un módulo
#: ``catalog_species`` puede tener solo backend de catálogo (incompleto) o
#: ambos. ``comparative`` es el modo árbol-de-la-vida/ortología.
MODES = {
    "catalog": "Lee tablas precalculadas del catálogo.",
    "species": "Calcula sobre la especie activa.",
    "comparative": "Cruza la especie con árbol/ortología/referencia filogenética.",
    "benchmark": "Evalúa un modelo; no usa especie activa.",
}
MODE_ORDER = ("catalog", "species", "comparative", "benchmark")


def mode_label(mode: str) -> str:
    return {
        "catalog": "Catálogo",
        "species": "Especie",
        "comparative": "Comparativo",
        "benchmark": "Benchmark",
    }.get(mode, mode)


def scope_label(scope: str) -> str:
    labels = {
        "species": "Especie",
        "catalog": "Catálogo",
        "catalog_species": "Catálogo × especie",
        "reference_species": "Referencia × especie",
        "benchmark": "Benchmark",
    }
    return labels.get(scope, scope)


@dataclass(frozen=True)
class Option:
    """Una opción de configuración que la GUI dibuja sola."""

    key: str
    label: str                     # texto en español; la GUI lo traduce
    kind: str                      # bool | int | float | text | select | multiselect
    default: Any
    help: str = ""
    choices: tuple[Any, ...] = ()
    min: float | None = None
    max: float | None = None
    step: float | None = None
    advanced: bool = False
    depends_on: str | None = None  # otra opción que debe ser verdadera
    unit: str = ""

    def __post_init__(self) -> None:
        if self.kind not in {"bool", "int", "float", "text", "select",
                             "multiselect"}:
            raise ValueError(f"tipo de opción no soportado: {self.kind}")
        if self.kind in {"select", "multiselect"} and not self.choices:
            raise ValueError(f"{self.key}: falta choices")
        if self.kind == "select" and self.default not in self.choices:
            raise ValueError(f"{self.key}: default fuera de choices")

    def clean(self, value: Any) -> Any:
        """Convierte y valida un valor; lanza ValueError si no sirve."""
        if self.kind == "bool":
            return bool(value)
        if self.kind in {"int", "float"}:
            num = int(value) if self.kind == "int" else float(value)
            if self.min is not None and num < self.min:
                raise ValueError(f"{self.key}: mínimo {self.min}")
            if self.max is not None and num > self.max:
                raise ValueError(f"{self.key}: máximo {self.max}")
            return num
        if self.kind == "select":
            if value not in self.choices:
                raise ValueError(f"{self.key}: opción inválida")
            return value
        if self.kind == "multiselect":
            vals = list(value)
            bad = [v for v in vals if v not in self.choices]
            if bad:
                raise ValueError(f"{self.key}: opciones inválidas {bad}")
            return vals
        return str(value)


@dataclass
class ModuleStatus:
    """Disponibilidad del módulo en esta máquina."""

    available: bool
    reasons: tuple[str, ...] = ()
    detail: dict[str, Any] = field(default_factory=dict)

    def badge(self) -> str:
        return "✅" if self.available else "⚠️"


@dataclass
class RunContext:
    """Todo lo que un módulo necesita para ejecutarse."""

    data_root: Path
    out_root: Path
    config: dict[str, Any]
    log: Callable[[str], None] = print
    results: dict[str, Any] = field(default_factory=dict)


@dataclass
class ModuleResult:
    """Salida uniforme de cualquier módulo."""

    module: str
    ok: bool
    elapsed: float = 0.0
    outputs: dict[str, Path] = field(default_factory=dict)
    metrics: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    error: str | None = None


RunFn = Callable[[RunContext, Any], ModuleResult]
SelfTestFn = Callable[[], str]
EstimateFn = Callable[[dict[str, Any]], str]
StatusFn = Callable[[Path], ModuleStatus]
ModeStatusFn = Callable[[Path, str], ModuleStatus]


@dataclass
class Module:
    """Especificación completa de un módulo."""

    id: str
    name: str
    summary: str
    order: int = 100
    category: str = "general"
    #: Alcance arquitectónico; ver ``SCOPES`` y ``docs/MODULE_SCOPES.md``.
    scope: str = "species"
    #: Backends implementados; ver ``MODES`` y ``docs/MODULE_MODES.md``.
    modes: tuple[str, ...] = ("species",)
    version: str = "1.0"
    requires: tuple[str, ...] = ()       # binarios o módulos Python
    #: Artefactos lógicos que consume/produce; permiten construir el DAG.
    consumes: tuple[str, ...] = ()
    produces: tuple[str, ...] = ()
    #: Artefacto que el módulo entrega como resultado principal (uno por
    #: módulo). Debe ser uno de ``produces`` cuando ``produces`` no está vacío;
    #: los módulos catalog-only lo usan para declarar su tabla de salida aunque
    #: el artefacto no viva en ``data_root``.
    deliverable: str = ""
    gpu: bool = False
    experimental: bool = False
    options: Sequence[Option] = ()
    docs: str = ""
    #: Qué entrada consume la GUI: fasta | structure | proteins | genome | None.
    input_kind: str | None = None
    #: Texto del botón de ejecución (los módulos de solo lectura «resumen»).
    run_label: str = "Ejecutar módulo"
    run_fn: RunFn | None = None
    selftest_fn: SelfTestFn | None = None
    estimate_fn: EstimateFn | None = None
    status_fn: StatusFn | None = None
    #: Estado específico por modo. Si no existe, se usa ``status_fn``.
    mode_status_fn: ModeStatusFn | None = None
    #: Disponibilidad para un genoma concreto (tabla precalculada por genoma).
    genome_status_fn: Callable[[Path, str], ModuleStatus] | None = None

    def __post_init__(self) -> None:
        if self.scope not in SCOPES:
            raise ValueError(f"{self.id}: scope inválido {self.scope!r}; "
                             f"usa {sorted(SCOPES)}")
        if not self.modes:
            raise ValueError(f"{self.id}: modes no puede estar vacío")
        bad = [m for m in self.modes if m not in MODES]
        if bad:
            raise ValueError(f"{self.id}: modes inválidos {bad}; "
                             f"usa {sorted(MODES)}")
        if len(set(self.modes)) != len(self.modes):
            raise ValueError(f"{self.id}: modes duplicados {self.modes}")
        if (self.deliverable and self.produces
                and self.deliverable not in self.produces):
            raise ValueError(
                f"{self.id}: deliverable {self.deliverable!r} no está en "
                f"produces {self.produces}")

    def contract(self) -> dict[str, Any]:
        """Resumen serializable del contrato, para GUI, docs y manifiestos."""
        return {
            "id": self.id,
            "version": self.version,
            "summary": self.summary,
            "scope": self.scope,
            "modes": list(self.modes),
            "input_kind": self.input_kind,
            "consumes": list(self.consumes),
            "produces": list(self.produces),
            "deliverable": self.deliverable,
            "docs": self.docs,
            "experimental": bool(self.experimental),
            "gpu": bool(self.gpu),
            "options": [o.key for o in self.options],
        }

    @property
    def needs_active_species(self) -> bool:
        return (self.scope in {"species", "catalog_species",
                               "reference_species"}
                or "species" in self.modes or "comparative" in self.modes)

    @property
    def needs_catalog(self) -> bool:
        return self.scope in {"catalog", "catalog_species"} or "catalog" in self.modes

    @property
    def needs_reference(self) -> bool:
        return (self.scope in {"reference_species", "benchmark"}
                or "comparative" in self.modes)

    def defaults(self) -> dict[str, Any]:
        return {o.key: o.default for o in self.options}

    def config(self, values: dict[str, Any] | None = None) -> dict[str, Any]:
        """Mezcla valores con defaults y valida cada opción."""
        raw = dict(self.defaults())
        if values:
            unknown = set(values) - set(raw)
            if unknown:
                raise ValueError(f"{self.id}: opciones desconocidas {sorted(unknown)}")
            raw.update(values)
        out = {}
        for opt in self.options:
            out[opt.key] = opt.clean(raw[opt.key])
        return out

    def status(self, data_root: Path,
               mode: str | None = None) -> ModuleStatus:
        if mode and self.mode_status_fn is not None:
            return self.mode_status_fn(data_root, mode)
        if self.status_fn is not None:
            return self.status_fn(data_root)
        missing = [r for r in self.requires if shutil.which(r) is None]
        if missing:
            return ModuleStatus(False, (f"Falta: {', '.join(missing)}",))
        return ModuleStatus(True)

    def estimate(self, config: dict[str, Any] | None = None) -> str:
        if self.estimate_fn is not None:
            return self.estimate_fn(config or self.defaults())
        return "depende del tamaño del genoma"

    def selftest(self) -> str:
        if self.selftest_fn is None:
            return "módulo registrado (sin autoprueba específica)"
        return self.selftest_fn()

    def run(self, ctx: RunContext, inputs: Any = None) -> ModuleResult:
        if self.run_fn is None:
            return ModuleResult(
                module=self.id, ok=False,
                error="Este módulo todavía no tiene ejecución desde la GUI; "
                      "consulta su pestaña de exploración.",
            )
        started_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
        start = time.time()
        try:
            res = self.run_fn(ctx, inputs)
            res.elapsed = round(time.time() - start, 2)
        except Exception as exc:  # noqa: BLE001 - se reporta al usuario
            res = ModuleResult(module=self.id, ok=False,
                               elapsed=round(time.time() - start, 2),
                               error=str(exc))
        # El manifiesto registra ejecuciones con resultado: un fallo temprano
        # sin salidas no crea carpetas en ``out/`` (el error se devuelve al
        # llamador y queda en el informe del ejecutor/GUI).
        if res.ok or res.outputs:
            self._write_manifest(ctx, res, inputs, started_at)
        return res

    # ------------------------------------------------------------ manifiesto
    def _write_manifest(self, ctx: RunContext, res: ModuleResult,
                        inputs: Any, started_at: str) -> Path | None:
        """Deja ``run_manifest.json`` junto a las salidas; nunca falla.

        El manifiesto es la trazabilidad mínima de una ejecución: módulo,
        versión, opciones, entradas, salidas, métricas y contrato. Si el
        proyecto no puede escribir (permisos, ``out_root`` ausente), se ignora.
        """
        try:
            from . import store
        except Exception:  # pragma: no cover - import defensivo
            return None
        try:
            credits: list[Any] = []
            try:
                from .credits import credits_for
                credits = list(credits_for(self.id) or [])
            except Exception:  # el registro de créditos es opcional
                pass
            return store.write_manifest(
                out_root=ctx.out_root, module_id=self.id, version=self.version,
                ok=res.ok, elapsed=res.elapsed, started_at=started_at,
                config=ctx.config, inputs=_input_summary(inputs),
                outputs=res.outputs, metrics=res.metrics,
                warnings=res.warnings, error=res.error,
                genome=_genome_from_inputs(inputs),
                contract=self.contract(), credits=credits,
            )
        except Exception:  # noqa: BLE001 - la trazabilidad no rompe el módulo
            return None


def _genome_from_inputs(inputs: Any) -> str | None:
    """Id de genoma cuando la entrada es un id y no una ruta o un lote."""
    if not isinstance(inputs, str):
        return None
    text = inputs.strip()
    if (not text or len(text) > 128 or "/" in text or "\\" in text
            or text in {".", ".."}):
        return None
    if Path(text).suffix:
        return None
    return text


def _input_summary(inputs: Any) -> Any:
    """Resumen serializable de la entrada; nunca incluye bytes de archivos."""
    if inputs is None:
        return None
    if isinstance(inputs, str):
        return {"kind": "genome" if _genome_from_inputs(inputs) else "path",
                "value": inputs}
    if isinstance(inputs, (list, tuple)):
        items: list[str] = []
        for item in inputs:
            if isinstance(item, (list, tuple)) and item:
                items.append(str(item[0]))
            elif isinstance(item, dict):
                items.append(str(item.get("id") or item.get("name") or "?"))
            else:
                items.append(type(item).__name__)
        return {"kind": "batch", "n": len(items), "items": items[:50]}
    if isinstance(inputs, dict):
        return {"kind": "mapping", "keys": list(inputs)[:50]}
    return {"kind": type(inputs).__name__}
