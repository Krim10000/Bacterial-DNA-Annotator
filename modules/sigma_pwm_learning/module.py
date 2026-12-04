"""Aprende PWMs de novo por especie desde los sitios candidatos de sigma_general.

Qué hace
--------
1. Lee ``out/sigma_general/<genoma>/promoter_candidates.tsv`` y agrupa los
   promotores por ``treemm_motif`` (clase TREEMM) o, si no hay clase, por el
   ``site_seq``/k-mer enriquecido.
2. Para las clases TREEMM usa ``treemm/promoters.seq`` y, si se puede parsear,
   ``treemm/oalloc.txt``: extrae una ventana centrada en la posición asignada
   por TREEMM. Para las clases k-mer usa las propias secuencias ``site_seq``.
3. Construye una PWM de 4 columnas (A, C, G, T) con pseudoconteo y calcula
   ``width``, ``consensus``, ``info_bits`` y ``n_sites``.
4. Si una clase tiene menos de ``min_sites`` sitios (5 por defecto), o no hay
   sitios alineados, emite la fila con ``status=not_checked`` y **sin** PWM.
5. ``data/sigma/<genoma>/sigma_factors.tsv`` se registra como contexto del
   inventario de la especie y ``data/regulondb/gt/promoter_pwms.tsv`` se usa
   solo para comparar similitud. Ninguna de las dos asigna nombre de sigma.

Lo que **no** hace
------------------
- No usa regulón curado ni casos de estudio.
- No asigna nombre de sigma, TF ni motivo: una clase TREEMM no es un sigma.
- No demuestra unión TF-ADN ni función.
- No usa las PWMs de referencia como verdad: solo como comparación contextual.
- No inventa sitios cuando faltan secuencias, posiciones o sitios suficientes.

API pública
-----------
``run_pipeline(data_root, genome, out_dir, **params)``,
``learn_pwms(data_root, out_root, genome, **params)``,
``pwm_from_sequences``, ``load_candidates``, ``load_treemm_sequences``,
``load_treemm_alloc``, ``status_fn``, ``run_fn`` y ``selftest_fn``.
"""
from __future__ import annotations

import csv
import json
import math
import re
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "sigma_pwm_learning"
VERSION = "0.1.0"

#: Orden de las bases en cada columna de la PWM y del consenso.
BASES = ("A", "C", "G", "T")
#: Columnas exactas de ``learned_pwms.tsv``.
COLUMNS = (
    "genome", "motif_class", "width", "consensus", "pwm", "n_sites",
    "info_bits", "source", "evidence", "claim_level", "status",
)

DEFAULT_MIN_SITES = 5
DEFAULT_PSEUDOCOUNT = 0.5
DEFAULT_SITE_WIDTH = 15
BACKGROUND = 0.25
MIN_WIDTH = 4
MAX_WIDTH = 50
MIN_SITES_MIN = 1

#: Valores que no representan un sigma_type asignable en el inventario.
_SIGMA_UNRESOLVED = {
    "", "unresolved", "sigmaunresolved", "unknown", "sigmaunknown",
    "none", "na", "nan", "sigma",
}

#: Palabras que declaran el nivel de evidencia de una fila.
CLAIM_LEVEL = "de_novo_pwm"
STATUS_LEARNED = "learned"
STATUS_NOT_CHECKED = "not_checked"


# ---------------------------------------------------------------------------
# E/S y utilidades
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; un archivo ausente devuelve lista vacía (el llamador avisa)."""
    path = Path(path)
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _safe_cell(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    return str(value).replace("\t", " ").replace("\n", " ").replace("\r", " ")


def _write_tsv(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    """Escribe las columnas exactas de ``COLUMNS`` y sanea tabs/saltos."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(COLUMNS), delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({col: _safe_cell(row.get(col, ""))
                             for col in COLUMNS})


def _to_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _to_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def _clean_seq(text: Any) -> str:
    """Devuelve la secuencia en mayúsculas solo si es ACGT; si no, ``""``."""
    seq = re.sub(r"\s+", "", str(text or "")).upper()
    return seq if seq and set(seq) <= set(BASES) else ""


def _index_from_name(name: Any) -> int | None:
    """Convierte ``p0``/``sp0``/``>p0`` en el índice 0."""
    raw = str(name or "").strip().lstrip(">").strip()
    match = re.fullmatch(r"(?:p|sp)(\d+)", raw)
    return int(match.group(1)) if match else None


def _norm_sigma(text: Any) -> str:
    raw = str(text or "").strip()
    raw = raw.replace("σ", "sigma").replace("Σ", "sigma")
    raw = re.sub(r"[\s_\-]+", "", raw).casefold()
    return "" if raw in _SIGMA_UNRESOLVED else raw


# ---------------------------------------------------------------------------
# Lectura de entradas
# ---------------------------------------------------------------------------
def load_candidates(out_root: Path, genome: str) -> list[dict[str, str]]:
    """Carga ``out/sigma_general/<genoma>/promoter_candidates.tsv``."""
    path = Path(out_root) / "sigma_general" / str(genome) / "promoter_candidates.tsv"
    return _read_tsv(path)


def load_treemm_sequences(path: Path) -> dict[int, str]:
    """Lee ``promoters.seq`` (TREEMM) y devuelve ``{índice: secuencia}``.

    Acepta el formato nativo de TREEMM (``p0\\tSEQ`` por línea, con cabecera
    ``N L``) y, por robustez, FASTA con cabeceras ``>p0``/``>sp0``. Solo se
    conservan secuencias ACGT; una secuencia con ``N`` u otro símbolo se
    descarta para no inventar bases.
    """
    path = Path(path)
    if not path.exists():
        return {}
    seqs: dict[int, str] = {}
    pending_idx: int | None = None
    pending_chunks: list[str] = []

    def flush() -> None:
        nonlocal pending_idx, pending_chunks
        if pending_idx is not None and pending_chunks:
            seq = _clean_seq("".join(pending_chunks))
            if seq:
                seqs[pending_idx] = seq
        pending_idx, pending_chunks = None, []

    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            idx = _index_from_name(line[1:].split()[0])
            pending_idx = idx
            continue
        parts = line.split()
        if len(parts) >= 2:
            idx = _index_from_name(parts[0])
            if idx is not None:
                flush()
                seq = _clean_seq("".join(parts[1:]))
                if seq:
                    seqs[idx] = seq
                continue
        if pending_idx is not None:
            pending_chunks.append(line)
    flush()
    return seqs


def load_treemm_alloc(path: Path) -> dict[int, dict[str, Any]]:
    """Parsea la última línea ``alloc`` de ``oalloc.txt`` si tiene el formato
    de TREEMM (grupos de 6 campos: ``nombre clase posición ...``).

    Devuelve ``{índice: {"class", "position", "field3", "score1", "score2"}}``.
    Una posición ``-1`` significa que TREEMM no asignó sitio. Si el archivo no
    existe, está vacío o no se puede parsear, devuelve ``{}``: el llamador
    marca las clases como ``not_checked`` y no inventa posiciones.
    """
    path = Path(path)
    if not path.exists():
        return {}
    lines = [ln.strip() for ln in
             path.read_text(encoding="utf-8", errors="replace").splitlines()
             if ln.strip().startswith("alloc")]
    if not lines:
        return {}
    tokens = lines[-1].split()[1:]
    alloc: dict[int, dict[str, Any]] = {}
    for start in range(0, len(tokens), 6):
        chunk = tokens[start:start + 6]
        if len(chunk) < 3:
            break
        idx = _index_from_name(chunk[0])
        if idx is None:
            continue
        try:
            motif_class = int(float(chunk[1]))
            position = int(float(chunk[2]))
        except (TypeError, ValueError):
            continue
        alloc[idx] = {
            "class": motif_class,
            "position": position,
            "field3": _to_int(chunk[3], -1) if len(chunk) > 3 else None,
            "score1": _to_float(chunk[4], 0.0) if len(chunk) > 4 else 0.0,
            "score2": _to_float(chunk[5], 0.0) if len(chunk) > 5 else 0.0,
        }
    return alloc


def load_sigma_inventory_context(data_root: Path, genome: str) -> dict[str, Any]:
    """Carga el inventario de sigmas solo como contexto, nunca para nombrar."""
    path = Path(data_root) / "sigma" / str(genome) / "sigma_factors.tsv"
    rows = _read_tsv(path)
    types: set[str] = set()
    classes: dict[str, str] = {}
    for row in rows:
        raw = str(row.get("sigma_type") or "").strip()
        norm = _norm_sigma(raw)
        if not norm:
            continue
        types.add(raw)
        cls = str(row.get("sigma_class") or "").strip()
        if cls:
            classes.setdefault(norm, cls)
    return {
        "available": path.exists(),
        "source": str(path),
        "n_rows": len(rows),
        "n_types": len(types),
        "types": sorted(types),
        "classes": dict(sorted(classes.items())),
        "used_for_naming": False,
    }


def load_reference_pwms(data_root: Path) -> dict[str, Any]:
    """Carga ``promoter_pwms.tsv`` solo para comparar similitud.

    No se usa como verdad ni para asignar nombres. Una fila con PWM inválida
    se descarta y se cuenta en ``n_bad``.
    """
    path = Path(data_root) / "regulondb" / "gt" / "promoter_pwms.tsv"
    rows = _read_tsv(path)
    pwms: list[dict[str, Any]] = []
    n_bad = 0
    for row in rows:
        try:
            raw = json.loads(row.get("pwm") or "[]")
            if not isinstance(raw, list) or not raw:
                raise ValueError("pwm vacío")
            matrix: list[list[float]] = []
            for column in raw:
                if not isinstance(column, (list, tuple)) or len(column) != 4:
                    raise ValueError("columna PWM distinta de 4 bases")
                values = [float(value) for value in column]
                if not all(math.isfinite(value) for value in values):
                    raise ValueError("valor PWM no finito")
                matrix.append(values)
            if len(matrix) < MIN_WIDTH:
                raise ValueError("PWM demasiado corta")
            width = _to_int(row.get("width"), len(matrix))
            pwms.append({
                "sigma": str(row.get("sigma") or "").strip(),
                "box": str(row.get("box") or "").strip(),
                "width": len(matrix),
                "consensus": str(row.get("consensus") or "").strip(),
                "info_bits": _to_float(row.get("info_bits"), 0.0),
                "pwm": matrix,
                "n_sites": _to_int(row.get("n_sites"), 0),
                "declared_width": width,
            })
        except (TypeError, ValueError, json.JSONDecodeError):
            n_bad += 1
    return {
        "available": path.exists(),
        "source": str(path),
        "pwms": pwms,
        "n_pwms": len(pwms),
        "n_bad": n_bad,
    }


# ---------------------------------------------------------------------------
# PWM y comparación
# ---------------------------------------------------------------------------
def _pearson(left: Sequence[float], right: Sequence[float]) -> float:
    n = min(len(left), len(right))
    if n == 0:
        return 0.0
    mean_l = sum(left[:n]) / n
    mean_r = sum(right[:n]) / n
    var_l = sum((value - mean_l) ** 2 for value in left[:n])
    var_r = sum((value - mean_r) ** 2 for value in right[:n])
    if var_l <= 0.0 or var_r <= 0.0:
        return 0.0
    cov = sum((left[i] - mean_l) * (right[i] - mean_r) for i in range(n))
    return cov / math.sqrt(var_l * var_r)


def pwm_from_sequences(sequences: Iterable[str], *,
                       pseudocount: float = DEFAULT_PSEUDOCOUNT,
                       background: float = BACKGROUND) -> dict[str, Any]:
    """Construye una PWM log-odds ``width × 4`` con pseudoconteo.

    Cada columna se normaliza a probabilidad tras sumar ``pseudocount`` a las
    cuatro bases. El valor publicado es ``log2(p / background)`` con fondo
    uniforme (0.25), la misma convención que
    ``data/regulondb/gt/promoter_pwms.tsv``. ``info_bits`` es la información
    relativa esperada de la PWM contra ese fondo:
    ``sum_j sum_b p_jb * log2(p_jb / background)``. No es una probabilidad de
    unión ni un log-likelihood de sitio.
    """
    if not math.isfinite(float(pseudocount)) or float(pseudocount) < 0:
        raise ValueError("pseudocount debe ser un número >= 0")
    if not (0.0 < float(background) < 1.0):
        raise ValueError("background debe estar entre 0 y 1")
    seqs = [_clean_seq(seq) for seq in sequences]
    if not seqs:
        raise ValueError("no hay secuencias ACGT para construir la PWM")
    if any(not seq for seq in seqs):
        raise ValueError("hay una secuencia con bases distintas de A/C/G/T")
    width = len(seqs[0])
    if width < MIN_WIDTH:
        raise ValueError(f"ancho de sitio {width} < {MIN_WIDTH}")
    if any(len(seq) != width for seq in seqs):
        raise ValueError("las secuencias deben tener el mismo ancho")
    counts = {base: [0] * width for base in BASES}
    for seq in seqs:
        for index, base in enumerate(seq):
            counts[base][index] += 1

    log_odds: list[list[float]] = []
    probabilities: list[list[float]] = []
    consensus: list[str] = []
    info_bits = 0.0
    n = len(seqs)
    for index in range(width):
        values = [counts[base][index] + float(pseudocount) for base in BASES]
        total = sum(values)
        if total <= 0:
            raise ValueError("columna PWM sin cuentas y sin pseudoconteo")
        probs = [value / total for value in values]
        probabilities.append(probs)
        best = max(range(4), key=lambda k: (counts[BASES[k]][index], -k))
        consensus.append(BASES[best])
        column: list[float] = []
        for prob in probs:
            score = math.log2(prob / float(background)) if prob > 0 else -99.0
            score = round(score, 4)
            column.append(0.0 if abs(score) < 0.00005 else score)
            if prob > 0:
                info_bits += prob * math.log2(prob / float(background))
        log_odds.append(column)
    return {
        "pwm": log_odds,
        "probabilities": probabilities,
        "counts": counts,
        "width": width,
        "consensus": "".join(consensus),
        "info_bits": round(info_bits, 4),
        "n_sites": n,
        "pseudocount": float(pseudocount),
        "background": float(background),
    }


#: Alias explícito para quien busque el constructor por nombre corto.
def build_pwm(sequences: Iterable[str], *,
              pseudocount: float = DEFAULT_PSEUDOCOUNT,
              background: float = BACKGROUND) -> dict[str, Any]:
    """Alias de :func:`pwm_from_sequences`."""
    return pwm_from_sequences(sequences, pseudocount=pseudocount,
                              background=background)


def pwm_similarity(learned: Sequence[Sequence[float]],
                   reference: Sequence[Sequence[float]]) -> dict[str, Any] | None:
    """Mejor correlación de Pearson entre dos PWM log-odds deslizando offsets.

    Solo mide similitud numérica. No identifica un sigma ni convierte la PWM de
    referencia en verdad.
    """
    if not learned or not reference:
        return None
    if any(len(row) != 4 for row in learned) or any(
            len(row) != 4 for row in reference):
        return None
    len_l, len_r = len(learned), len(reference)
    best: dict[str, Any] | None = None
    for shift in range(-(len_l - 1), len_r):
        left: list[float] = []
        right: list[float] = []
        for index in range(len_l):
            other = index - shift
            if 0 <= other < len_r:
                left.extend(learned[index])
                right.extend(reference[other])
        if len(left) < 4 * MIN_WIDTH:
            continue
        r = _pearson(left, right)
        if best is None or r > best["r"]:
            best = {"r": r, "shift": shift,
                    "overlap": len(left) // 4}
    if best is None:
        return None
    best["r"] = round(best["r"], 4)
    return best


def best_reference_match(pwm: Sequence[Sequence[float]],
                         references: Sequence[dict[str, Any]]
                         ) -> dict[str, Any] | None:
    """Mejor PWM de referencia por similitud; nunca asigna su nombre."""
    best: dict[str, Any] | None = None
    for reference in references:
        similarity = pwm_similarity(pwm, reference.get("pwm") or [])
        if similarity is None:
            continue
        candidate = {
            **similarity,
            "sigma": reference.get("sigma", ""),
            "box": reference.get("box", ""),
            "reference_width": reference.get("width", 0),
            "assigned": False,
        }
        if best is None or candidate["r"] > best["r"]:
            best = candidate
    return best


def _reference_evidence(match: dict[str, Any] | None) -> str:
    if not match:
        return "sin PWMs de referencia comparables"
    return (f"mejor similitud con referencia {match.get('sigma', '')} "
            f"{match.get('box', '')} r={match.get('r', 0.0):.4f} "
            f"(solape={match.get('overlap', 0)} nt); similitud contextual, "
            "sin asignación")


# ---------------------------------------------------------------------------
# Agrupamiento y aprendizaje
# ---------------------------------------------------------------------------
def _group_candidates(rows: Sequence[dict[str, str]]
                      ) -> dict[tuple[str, str], list[int]]:
    """Agrupa índices de filas por ``treemm_motif`` o por ``site_seq``.

    Las filas con ``treemm_motif`` van al grupo TREEMM. Las que no lo tienen
    usan ``site_seq`` (o ``kmer``); una fila sin ninguno de los dos no entra en
    ningún grupo y se contabiliza como no agrupada.
    """
    groups: dict[tuple[str, str], list[int]] = defaultdict(list)
    for index, row in enumerate(rows):
        motif = str(row.get("treemm_motif") or "").strip()
        if motif:
            groups[("treemm", motif)].append(index)
            continue
        site = _clean_seq(row.get("site_seq") or row.get("kmer") or "")
        if len(site) >= MIN_WIDTH:
            groups[("kmer", site)].append(index)
    return dict(groups)


def _group_sort_key(key: tuple[str, str]) -> tuple[int, int, str]:
    kind, label = key
    if kind == "treemm":
        match = re.search(r"(\d+)$", label)
        return (0, int(match.group(1)) if match else 10 ** 9, label)
    return (1, 0, label)


def _row_to_p_index(rows: Sequence[dict[str, str]],
                    n_sequences: int) -> tuple[dict[int, int], bool]:
    """Mapea índice de fila de candidatos -> índice ``p`` de TREEMM.

    ``sigma_general`` escribe las filas en el mismo orden que las ventanas
    enviadas a TREEMM, pero solo las ventanas con secuencia generan un ``p``.
    Se usan las filas con ``window_len > 0``; si el TSV no trae esa columna se
    asume que todas las filas tienen ventana. Devuelve ``(mapa, fiable)``.
    """
    valid = [index for index, row in enumerate(rows)
             if _to_int(row.get("window_len"), 0) > 0]
    if not valid:
        valid = list(range(len(rows)))
    reliable = len(valid) == n_sequences
    return ({row_index: p for p, row_index in enumerate(valid)
             if p < n_sequences}, reliable)


def _centered_window(seq: str, position: int, width: int) -> str:
    """Extrae ``width`` nt centrados en ``position`` y recorta a los bordes."""
    if not seq or width < MIN_WIDTH or position < 0:
        return ""
    start = int(position) - width // 2
    if start < 0:
        start = 0
    if start + width > len(seq):
        start = max(0, len(seq) - width)
    window = seq[start:start + width]
    return window if len(window) == width and _clean_seq(window) else ""


def _resolve_out_dir(out_dir: Path, genome: str) -> Path:
    """Acepta el directorio final o una raíz de salidas y anida si hace falta."""
    out_dir = Path(out_dir)
    if out_dir.name == genome:
        return out_dir
    if out_dir.name == MODULE_ID:
        return out_dir / genome
    if (out_dir / "sigma_general" / genome).is_dir():
        return out_dir / MODULE_ID / genome
    return out_dir


def _validate_params(min_sites: int, pseudocount: float,
                     site_width: int) -> None:
    if int(min_sites) < MIN_SITES_MIN:
        raise ValueError(f"min_sites debe ser >= {MIN_SITES_MIN}")
    if not math.isfinite(float(pseudocount)) or float(pseudocount) < 0:
        raise ValueError("pseudocount debe ser un número >= 0")
    if int(site_width) < MIN_WIDTH or int(site_width) > MAX_WIDTH:
        raise ValueError(f"site_width debe estar entre {MIN_WIDTH} y {MAX_WIDTH}")


def run_pipeline(data_root: Path, genome: str, out_dir: Path, *,
                 sigma_general_root: Path | None = None,
                 min_sites: int = DEFAULT_MIN_SITES,
                 pseudocount: float = DEFAULT_PSEUDOCOUNT,
                 site_width: int = DEFAULT_SITE_WIDTH,
                 compare_reference: bool = True,
                 log: Callable[[str], None] = print) -> dict[str, Any]:
    """Aprende PWMs de novo para ``genome`` y escribe dos salidas.

    ``out_dir`` es el directorio final (por convención
    ``out/sigma_pwm_learning/<genoma>``). ``sigma_general_root`` es el
    directorio que contiene ``sigma_general/<genoma>``; si se omite, se deriva
    de ``out_dir`` cuando sigue la convención
    ``<root>/sigma_pwm_learning/<genoma>``. No se modifica la salida de
    ``sigma_general``.
    """
    start = time.time()
    data_root = Path(data_root)
    out_dir = Path(out_dir)
    genome = str(genome or "").strip()
    if not genome:
        raise ValueError("genoma vacío")
    _validate_params(int(min_sites), float(pseudocount), int(site_width))
    out_dir = _resolve_out_dir(out_dir, genome)

    if sigma_general_root is None:
        probes: list[Path] = []
        if out_dir.name == genome and out_dir.parent.name == MODULE_ID:
            probes.append(out_dir.parent.parent)
        probes.extend([out_dir.parent, out_dir,
                       Path(data_root).parent / "out"])
        for probe in probes:
            if (probe / "sigma_general" / genome
                    / "promoter_candidates.tsv").exists():
                sigma_general_root = probe
                break
        if sigma_general_root is None:
            sigma_general_root = probes[0] if probes else out_dir.parent
    sigma_general_root = Path(sigma_general_root)

    candidates_path = (sigma_general_root / "sigma_general" / genome
                       / "promoter_candidates.tsv")
    if not candidates_path.exists():
        raise FileNotFoundError(
            f"falta {candidates_path}; ejecuta sigma_general para {genome}")
    rows = _read_tsv(candidates_path)
    if not rows:
        raise ValueError(f"sin filas en {candidates_path}")

    treemm_dir = candidates_path.parent / "treemm"
    seq_path = treemm_dir / "promoters.seq"
    alloc_path = treemm_dir / "oalloc.txt"
    seqs = load_treemm_sequences(seq_path)
    alloc = load_treemm_alloc(alloc_path)

    warnings: list[str] = []
    if not seq_path.exists():
        warnings.append(
            "Sin treemm/promoters.seq: las clases TREEMM no tienen sitios "
            "alineados y quedan not_checked; no se inventan secuencias.")
    elif not seqs:
        warnings.append(
            "treemm/promoters.seq existe pero no se pudo parsear (ACGT); "
            "las clases TREEMM quedan not_checked.")
    if not alloc_path.exists():
        warnings.append(
            "Sin treemm/oalloc.txt: no hay posiciones TREEMM; las clases "
            "TREEMM quedan not_checked.")
    elif not alloc:
        warnings.append(
            "treemm/oalloc.txt existe pero no se pudo parsear como formato "
            "alloc (grupos de 6); las clases TREEMM quedan not_checked.")

    sigma_context = load_sigma_inventory_context(data_root, genome)
    if not sigma_context["available"]:
        warnings.append(
            "Sin data/sigma/<genoma>/sigma_factors.tsv: no hay contexto de "
            "inventario de sigmas; no se usa para nombrar.")
    reference_info = (load_reference_pwms(data_root) if compare_reference
                      else {"available": False, "source": "", "pwms": [],
                            "n_pwms": 0, "n_bad": 0})
    references = reference_info["pwms"]
    if compare_reference and not reference_info["available"]:
        warnings.append(
            "Sin data/regulondb/gt/promoter_pwms.tsv: se omite la comparación "
            "de similitud; no se usa como verdad.")
    elif compare_reference and reference_info["n_bad"]:
        warnings.append(
            f"{reference_info['n_bad']} PWM(s) de referencia con formato "
            "inválido se descartaron de la comparación.")

    groups = _group_candidates(rows)
    if not groups:
        raise ValueError(
            "sin clases agrupables: no hay treemm_motif ni site_seq/kmer "
            f"válido en {candidates_path}")

    row_to_p, mapping_reliable = _row_to_p_index(rows, len(seqs))
    if seqs and not mapping_reliable:
        warnings.append(
            f"El número de filas con window_len>0 ({len(row_to_p)}) no coincide "
            f"con las ventanas de promoters.seq ({len(seqs)}); el mapeo de "
            "posiciones TREEMM puede ser parcial.")

    n_grouped = sum(len(members) for members in groups.values())
    n_ungrouped = len(rows) - n_grouped
    if n_ungrouped:
        warnings.append(
            f"{n_ungrouped} fila(s) sin treemm_motif ni site_seq/kmer válido "
            "no entran en ninguna clase.")

    out_rows: list[dict[str, Any]] = []
    classes_summary: list[dict[str, Any]] = []
    n_learned = n_not_checked = 0
    n_sites_used = 0

    for key in sorted(groups, key=_group_sort_key):
        kind, label = key
        members = groups[key]
        n_group = len(members)
        motif_class = label if kind == "treemm" else f"kmer:{label}"
        sites: list[str] = []
        has_position = False

        if kind == "treemm":
            for row_index in members:
                p_index = row_to_p.get(row_index)
                if p_index is None:
                    continue
                record = alloc.get(p_index)
                if not record or int(record.get("position", -1)) < 0:
                    continue
                has_position = True
                site = _centered_window(seqs.get(p_index, ""),
                                        int(record["position"]),
                                        int(site_width))
                if site:
                    sites.append(site)
            if has_position and seqs:
                source = "treemm:oalloc"
            elif has_position and not seqs:
                source = "treemm:no_sequence"
            else:
                source = "treemm:no_position"
        else:
            # El grupo k-mer ya está definido por la secuencia; se repite una
            # vez por fila para que n_sites conserve el conteo del grupo.
            sites = [label for _ in members]
            source = "site_seq"

        used = len(sites)
        status = STATUS_NOT_CHECKED
        evidence = ""
        record = None
        match = None
        if n_group < int(min_sites):
            evidence = (f"n_sites={n_group} < min_sites={int(min_sites)}; "
                        "no se emite PWM (status=not_checked)")
        elif kind == "treemm" and not sites:
            if not has_position:
                reason = "TREEMM no asignó posición utilizable en oalloc"
            elif not seqs:
                reason = "sin secuencias TREEMM parseables"
            else:
                reason = "las posiciones TREEMM no produjeron ventanas ACGT"
            evidence = (f"{reason} para la clase {label}; n_sites={n_group}; "
                        "no se emite PWM")
        elif used < int(min_sites):
            evidence = (f"solo {used} sitio(s) alineados de {n_group}; "
                        f"min_sites={int(min_sites)}; no se emite PWM")
        else:
            try:
                record = pwm_from_sequences(
                    sites, pseudocount=float(pseudocount),
                    background=BACKGROUND)
            except ValueError as exc:
                evidence = (f"no se pudo construir la PWM: {exc}; "
                            f"n_sites={n_group}; no se emite PWM")
            else:
                status = STATUS_LEARNED
                match = (best_reference_match(record["pwm"], references)
                         if references else None)
                if kind == "treemm":
                    evidence = (
                        f"PWM de novo 4 columnas con pseudoconteo "
                        f"{float(pseudocount):g}; ventana de {int(site_width)} "
                        f"nt centrada en la posición TREEMM (oalloc); "
                        f"{used} sitios usados de {n_group}; TREEMM no nombra "
                        "sigma; sigma NO asignado; "
                        f"{_reference_evidence(match)}")
                else:
                    evidence = (
                        f"PWM de novo 4 columnas con pseudoconteo "
                        f"{float(pseudocount):g}; grupo por site_seq/k-mer "
                        f"enriquecido ({label}); n_sites={used}; un único "
                        "k-mer, sin alineamiento múltiple; sigma NO asignado; "
                        f"{_reference_evidence(match)}")
                n_sites_used += used

        if status == STATUS_LEARNED and record is not None:
            n_learned += 1
            width = record["width"]
            consensus = record["consensus"]
            info_bits = record["info_bits"]
            pwm_text = json.dumps(record["pwm"], ensure_ascii=False,
                                  separators=(",", ":"))
        else:
            n_not_checked += 1
            width = consensus = info_bits = pwm_text = ""
            evidence = f"{evidence}; sigma NO asignado"

        out_rows.append({
            "genome": genome,
            "motif_class": motif_class,
            "width": width,
            "consensus": consensus,
            "pwm": pwm_text,
            "n_sites": n_group,
            "info_bits": info_bits,
            "source": source,
            "evidence": evidence,
            "claim_level": CLAIM_LEVEL,
            "status": status,
        })
        classes_summary.append({
            "motif_class": motif_class,
            "n_sites": n_group,
            "n_sites_used": used,
            "status": status,
            "source": source,
            "width": width if status == STATUS_LEARNED else None,
            "consensus": consensus if status == STATUS_LEARNED else "",
            "info_bits": info_bits if status == STATUS_LEARNED else None,
            "reference_match": match,
        })

    out_dir.mkdir(parents=True, exist_ok=True)
    table_path = out_dir / "learned_pwms.tsv"
    summary_path = out_dir / "summary.json"
    _write_tsv(table_path, out_rows)

    counts = {
        "n_candidates": len(rows),
        "n_groups": len(groups),
        "n_treemm_classes": sum(1 for kind, _ in groups if kind == "treemm"),
        "n_kmer_classes": sum(1 for kind, _ in groups if kind == "kmer"),
        "n_learned": n_learned,
        "n_not_checked": n_not_checked,
        "n_sites_total": n_grouped,
        "n_sites_used": n_sites_used,
        "n_ungrouped": n_ungrouped,
        "n_treemm_windows": len(seqs),
        "n_treemm_alloc_rows": len(alloc),
        "n_treemm_alloc_sites": sum(
            1 for item in alloc.values()
            if int(item.get("position", -1)) >= 0),
        "n_reference_pwms": len(references),
        "n_reference_bad": reference_info.get("n_bad", 0),
    }

    high_threshold = 0.8
    high_matches = [item for item in classes_summary
                    if item.get("reference_match")
                    and item["reference_match"].get("r", 0.0) >= high_threshold]
    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "elapsed_s": round(time.time() - start, 3),
        "parameters": {
            "min_sites": int(min_sites),
            "pseudocount": float(pseudocount),
            "site_width": int(site_width),
            "compare_reference": bool(compare_reference),
            "background": BACKGROUND,
            "pwm_scale": "log2(p/0.25)",
        },
        "inputs": {
            "promoter_candidates": str(candidates_path),
            "promoters_seq": str(seq_path),
            "treemm_alloc": str(alloc_path),
            "treemm_alloc_parsed": bool(alloc),
            "treemm_sequences_parsed": bool(seqs),
            "sigma_factors": sigma_context["source"],
            "reference_pwms": reference_info.get("source", ""),
            "sigma_general_root": str(sigma_general_root),
        },
        "context": {
            "sigma_inventory": sigma_context,
            "reference_pwms_used_for": (
                "comparación de similitud; no verdad y sin asignación de sigma"),
        },
        "counts": counts,
        "classes": classes_summary,
        "reference_comparison": {
            "available": bool(compare_reference and reference_info["available"]),
            "n_reference_pwms": len(references),
            "assigned_sigma_names": False,
            "high_similarity_threshold": high_threshold,
            "n_high_similarity": len(high_matches),
            "note": (
                "La similitud con una PWM de referencia es contexto numérico; "
                "no asigna sigma ni convierte la referencia en verdad."),
            "best_by_class": {
                item["motif_class"]: item["reference_match"]
                for item in classes_summary if item.get("reference_match")
            },
        },
        "benchmark": {
            "status": "partial",
            "gold": "no_gold",
            "metric": "cobertura de clases con PWM aprendida",
            "note": ("No hay gold de PWMs de novo por especie; no se "
                     "reporta F1 contra una verdad inexistente."),
            "n_learned": n_learned,
            "n_not_checked": n_not_checked,
        },
        "warnings": list(dict.fromkeys(warnings)),
        "limitations": [
            "Una PWM de novo no demuestra unión TF-ADN ni función.",
            "Una clase TREEMM no es un sigma ni un TF nombrado.",
            "La comparación con promoter_pwms.tsv es similitud contextual; "
            "no asigna sigma.",
            "sigma_factors.tsv solo aporta contexto de tipos presentes; no se "
            "usa para nombrar.",
            "El ancho de sitio es fijo (site_width); TREEMM es bipartito y "
            "este PWM no modela el espaciador.",
            "n_sites es el tamaño del grupo; la evidencia declara cuántos "
            "sitios se usaron realmente.",
            "No se usa regulón curado ni un gold de sitios.",
        ],
        "outputs": {
            "learned_pwms": str(table_path),
            "summary": str(summary_path),
        },
    }
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    log(f"[{MODULE_ID}] {genome}: {n_learned} PWMs learned, "
        f"{n_not_checked} not_checked, {n_grouped} sitios en {len(groups)} clases")
    return {
        "genome": genome,
        "out_dir": out_dir,
        "outputs": {"learned_pwms": table_path, "summary": summary_path},
        "metrics": counts,
        "warnings": list(dict.fromkeys(warnings)),
        "summary": summary,
    }


def learn_pwms(data_root: Path, out_root: Path, genome: str, *,
               min_sites: int = DEFAULT_MIN_SITES,
               pseudocount: float = DEFAULT_PSEUDOCOUNT,
               site_width: int = DEFAULT_SITE_WIDTH,
               compare_reference: bool = True,
               log: Callable[[str], None] = print) -> dict[str, Any]:
    """Atajo: escribe en ``out_root/sigma_pwm_learning/<genoma>``."""
    out_root = Path(out_root)
    out_dir = out_root / MODULE_ID / str(genome)
    return run_pipeline(
        data_root, genome, out_dir, sigma_general_root=out_root,
        min_sites=min_sites, pseudocount=pseudocount,
        site_width=site_width, compare_reference=compare_reference, log=log)


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------
def _status(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.is_dir():
        return ModuleStatus(False, ("Falta el directorio de datos.",))
    pwm = root / "regulondb" / "gt" / "promoter_pwms.tsv"
    sigma_dir = root / "sigma"
    inventories = list(sigma_dir.glob("*/sigma_factors.tsv")) if sigma_dir.is_dir() else []
    return ModuleStatus(True, detail={
        "reference_pwms": str(pwm),
        "reference_pwms_available": pwm.exists(),
        "sigma_inventories": len(inventories),
        "required_run_inputs": (
            "out/sigma_general/<genoma>/promoter_candidates.tsv y "
            "treemm/{promoters.seq,oalloc.txt}"),
        "note": ("status_fn no recibe out_root; run_fn valida las salidas de "
                 "sigma_general al ejecutar."),
    })


@credit("SRC:treemm", role="motivos de promotor")
@credit("SRC:regulondb", role="PWMs curadas")
def _run(ctx: RunContext, genome: str = "") -> ModuleResult:
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    try:
        cfg = MODULE.config(dict(ctx.config or {}))
        payload = run_pipeline(
            Path(ctx.data_root), genome,
            Path(ctx.out_root) / MODULE_ID / genome,
            sigma_general_root=Path(ctx.out_root),
            min_sites=int(cfg["min_sites"]),
            pseudocount=float(cfg["pseudocount"]),
            site_width=int(cfg["site_width"]),
            compare_reference=bool(cfg["compare_reference"]),
            log=getattr(ctx, "log", print),
        )
    except Exception as exc:  # noqa: BLE001 - se reporta al usuario
        return ModuleResult(MODULE_ID, False, error=str(exc))
    warnings = list(payload["warnings"]) + [
        "Las filas son PWMs de novo: no demuestran unión TF-ADN ni función.",
        "Una clase TREEMM o un k-mer no es un sigma nombrado.",
        "Las PWMs de referencia solo se comparan; no son verdad ni asignan sigma.",
    ]
    return ModuleResult(
        MODULE_ID, True,
        outputs={
            "learned_pwms": payload["outputs"]["learned_pwms"],
            "summary": payload["outputs"]["summary"],
            "preview": payload["outputs"]["learned_pwms"],
        },
        metrics=payload["metrics"],
        warnings=list(dict.fromkeys(warnings)),
    )


def _selftest() -> str:
    import tempfile
    try:
        with tempfile.TemporaryDirectory(
                prefix="sigma_pwm_learning_selftest_") as tmp:
            root = Path(tmp)
            _write_demo_dataset(root)
            payload = run_pipeline(
                root / "data", "demogen",
                root / "out" / MODULE_ID / "demogen",
                min_sites=5, pseudocount=0.5, site_width=15,
                compare_reference=True, log=lambda _msg: None)
            rows = _read_tsv(payload["outputs"]["learned_pwms"])
            learned = [r for r in rows if r["status"] == STATUS_LEARNED]
            checked = [r for r in rows if r["status"] == STATUS_NOT_CHECKED]
            if not learned:
                return "sigma_pwm_learning FALLO: no se aprendió ninguna PWM"
            if not checked:
                return "sigma_pwm_learning FALLO: falta una clase not_checked"
            if any(r["claim_level"] != CLAIM_LEVEL for r in rows):
                return "sigma_pwm_learning FALLO: claim_level incorrecto"
            if any(not r["pwm"] for r in learned):
                return "sigma_pwm_learning FALLO: PWM learned vacía"
            summary = payload["summary"]
            if summary["reference_comparison"]["assigned_sigma_names"]:
                return "sigma_pwm_learning FALLO: asignó nombre de referencia"
            return (f"sigma_pwm_learning OK: {len(learned)} PWMs learned, "
                    f"{len(checked)} not_checked, "
                    f"{payload['metrics']['n_groups']} clases; sin asignar sigma")
    except Exception as exc:  # noqa: BLE001
        return f"sigma_pwm_learning FALLO: {exc}"


def _estimate(_cfg: dict[str, Any] | None = None) -> str:
    return "segundos por genoma (lectura de salidas; sin ejecutar TREEMM)"


# Alias públicos exigidos por el contrato del pipeline.
status_fn = _status
run_fn = _run
selftest_fn = _selftest


MODULE = Module(
    id=MODULE_ID,
    name="PWMs de novo por especie",
    summary="Aprende PWMs 4 columnas por clase TREEMM o k-mer enriquecido "
            "desde sigma_general, con pseudoconteo y sin usar las PWMs de "
            "referencia como verdad ni asignar nombre de sigma.",
    order=37,
    category="regulación",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("promoter_candidates", "sigma_factors", "regulondb_pwms"),
    produces=("learned_pwms",),
    options=(
        Option("min_sites", "Sitios mínimos por clase", "int",
               DEFAULT_MIN_SITES,
               help="Una clase con menos sitios no emite PWM (not_checked).",
               min=MIN_SITES_MIN, max=100000, step=1, unit="sitios"),
        Option("pseudocount", "Pseudoconteo por base", "float",
               DEFAULT_PSEUDOCOUNT,
               help="Se suma a A/C/G/T en cada columna antes de normalizar.",
               min=0.0, max=10.0, step=0.1, advanced=True),
        Option("site_width", "Ancho de sitio TREEMM (nt)", "int",
               DEFAULT_SITE_WIDTH,
               help="Ventana centrada en la posición de oalloc. TREEMM no "
                    "nombra sigma; este ancho es fijo.",
               min=MIN_WIDTH, max=MAX_WIDTH, step=1, unit="nt", advanced=True),
        Option("compare_reference", "Comparar con PWMs de referencia", "bool",
               True,
               help="Solo similitud contextual; nunca asigna nombre de sigma."),
    ),
    docs="modules/sigma_pwm_learning/README.md",
    input_kind="genome",
    run_label="Aprender PWMs de novo",
    deliverable="learned_pwms",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=_estimate,
)


# ---------------------------------------------------------------------------
# Conjunto sintético para autoprueba y tests (sin datos reales, sin red)
# ---------------------------------------------------------------------------
def _reference_pwm_demo(width: int = 7) -> list[list[float]]:
    """PWM log-odds sintética y determinista para la comparación."""
    alphabet = "ACGT"
    matrix: list[list[float]] = []
    for index in range(width):
        base = index % 4
        matrix.append([2.0 if position == base else -1.2
                       for position in range(4)])
    # Consenso determinista A, C, G, T, A, C, G; no representa un sigma real.
    return matrix


def _write_demo_dataset(root: Path) -> None:
    """Crea datos sintéticos mínimos para autoprueba y tests.

    Incluye dos clases TREEMM con sitios alineados (una con >=5 y otra con 2)
    y un grupo k-mer sin ``treemm_motif`` con 5 filas. También crea inventario
    de sigmas y una PWM de referencia para comprobar que la comparación no
    asigna nombres.
    """
    root = Path(root)
    data = root / "data"
    out = root / "out"
    candidate_dir = out / "sigma_general" / "demogen"
    treemm_dir = candidate_dir / "treemm"
    treemm_dir.mkdir(parents=True, exist_ok=True)
    (data / "sigma" / "demogen").mkdir(parents=True, exist_ok=True)
    (data / "regulondb" / "gt").mkdir(parents=True, exist_ok=True)

    base_treemm1 = "AATTGACATATAATGCAAAA"
    base_treemm2 = "CCGGGTTTAAACCCGGGTTT"
    filler = "ACGTACGTACGTACGTACGT"
    seqs = ([base_treemm1] * 6 + [base_treemm2] * 2 + [filler] * 5)

    candidates = []
    for index in range(6):
        candidates.append({
            "genome": "demogen",
            "operon_id": f"demogen:chr1:{100 + index}:+",
            "window_len": 20,
            "treemm_motif": "treemm:1",
            "site_seq": "TTGACA",
            "kmer": "TTGACA",
        })
    for index in range(2):
        candidates.append({
            "genome": "demogen",
            "operon_id": f"demogen:chr1:{200 + index}:+",
            "window_len": 20,
            "treemm_motif": "treemm:2",
            "site_seq": "GTTTAA",
            "kmer": "GTTTAA",
        })
    for index in range(5):
        candidates.append({
            "genome": "demogen",
            "operon_id": f"demogen:chr1:{300 + index}:+",
            "window_len": 20,
            "treemm_motif": "",
            "site_seq": "GGCATA",
            "kmer": "GGCATA",
        })
    with (candidate_dir / "promoter_candidates.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(candidates[0]),
            delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(candidates)

    with (treemm_dir / "promoters.seq").open("w", encoding="utf-8") as fh:
        fh.write(f"{len(seqs)} 20\n")
        for index, seq in enumerate(seqs):
            fh.write(f"p{index}\t{seq}\n")

    alloc_tokens = []
    for index in range(6):
        alloc_tokens.append(f"sp{index} 1 10 0 5.0 2.0")
    for index in range(6, 8):
        alloc_tokens.append(f"sp{index} 2 10 1 4.0 3.0")
    for index in range(8, 13):
        alloc_tokens.append(f"sp{index} 4 -1 -1 0 0")
    (treemm_dir / "oalloc.txt").write_text(
        "**** iter 0 ****\n"
        "alloc " + " ".join(alloc_tokens) + "\n"
        "**** iter 50 ****\n"
        "alloc " + " ".join(alloc_tokens) + "\n",
        encoding="utf-8")

    with (data / "sigma" / "demogen" / "sigma_factors.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("genome\tsigma_type\tsigma_class\tstatus\n")
        fh.write("demogen\tsigma70\tprimary\tvalidated\n")

    reference_pwm = json.dumps(_reference_pwm_demo(7),
                               ensure_ascii=False, separators=(",", ":"))
    with (data / "regulondb" / "gt" / "promoter_pwms.tsv").open(
            "w", encoding="utf-8", newline="") as fh:
        fh.write("sigma\tbox\tn_sites\twidth\tconsensus\tinfo_bits\tpwm\n")
        fh.write("sigma70\t-10\t6\t7\tTATAATG\t5.0\t"
                 f"{reference_pwm}\n")
