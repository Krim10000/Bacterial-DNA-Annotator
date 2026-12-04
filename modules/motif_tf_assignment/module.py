"""Asignación suave de clases de motivo de novo a factores de transcripción.

Este módulo no usa ``regulon.json`` ni ninguna asignación documentada como
entrada. Cruza tres evidencias independientes:

1. **PWM**: un TF cuya PWM predice sitios en los promotores de la clase, con
   enriquecimiento frente al resto de promotores (AUC) y cobertura por encima
   de un umbral nulo.
2. **Familia/DBD**: dominio de unión a ADN declarado por el inventario
   ``tf_candidates``. Es un prior, no una prueba.
3. **Contexto de operón**: el gen del TF pertenece al operón de un promotor de
   la clase, y co-ocurrencia con otros TF candidatos en ese mismo operón.

Para especies nuevas o mal documentadas, un TF puede no tener PWM propia. Si
su familia DBD (LysR, LacI, TetR, …) sí tiene PWM en la biblioteca de
referencia, se usa como **prior débil**: la fila queda
``assigned_candidate_family``, el score se penaliza y nunca alcanza el de una
PWM exacta. La evidencia declara ``pwm_transfer=family:<familia>`` y el PWM
donante. No se presenta la PWM familiar como específica del TF.

La salida es una tabla **clase de motivo → TF** con ``claim_level`` fijo
``soft_assignment`` y ``status`` ``assigned_candidate``,
``assigned_candidate_family`` o ``not_checked``. Una clase sin evidencia
suficiente no se rellena con un TF inventado.

Límite central: una PWM que predice sitios no demuestra unión in vivo, y una
clase TREEMM no es un operador. El módulo publica candidatos, no regulación
demostrada.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "motif_tf_assignment"
VERSION = "0.2.0"

#: Contrato exacto de ``motif_tf_assignment.tsv``.
COLUMNS: tuple[str, ...] = (
    "genome", "motif_class", "tf", "score", "evidence", "claim_level",
    "status",
)

CLAIM_LEVEL = "soft_assignment"
ASSIGNED = "assigned_candidate"
#: Asignación por PWM de familia: prior débil, nunca PWM específica.
ASSIGNED_FAMILY = "assigned_candidate_family"
NOT_CHECKED = "not_checked"

#: Pesos del score 0–1. La PWM domina; el resto solo matiza.
W_DBD = 0.10
W_OPERON = 0.07
W_COOCCURRENCE = 0.03
#: Score mínimo para elevar un candidato a ``assigned_candidate``.
MIN_SCORE = 0.30
#: Una asignación por familia nunca alcanza el umbral de una PWM exacta.
FAMILY_MAX_SCORE = MIN_SCORE - 0.01
#: Score mínimo (ya penalizado) para publicar una asignación por familia.
FAMILY_MIN_SCORE = 0.15
DEFAULT_FAMILY_PENALTY = 0.75

#: Muestras nulas para el umbral PWM (suficiente para el percentil 95).
NULL_MAX_SEQUENCES = 512
#: Percentil nulo que define "tiene sitio" para la cobertura.
NULL_PERCENTILE = 95.0
#: Tamaño de bloque del escaneo para no materializar toda la matriz.
CHUNK = 512

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_TABLE = np.full(256, 4, dtype=np.int8)
for _i, _base in enumerate(b"ACGT"):
    _TABLE[_base] = _i
    _TABLE[_base + 32] = _i  # minúsculas

_FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz",
                   ".fasta.gz")
_GBFF_SUFFIXES = (".gbff", ".gbk", ".gb", ".gbff.gz", ".gbk.gz", ".gb.gz")

DEFAULTS: dict[str, Any] = {
    "max_fdr": 0.05,
    "min_auc": 0.55,
    "min_coverage": 0.10,
    "min_margin": 0.02,
    "null_replicates": 2,
    "seed": 17,
    "window": 100,
    "min_class_size": 5,
    "use_family_pwm": True,
    "family_penalty": DEFAULT_FAMILY_PENALTY,
}

#: Familias sin señal DBD específica: no se transfieren como PWM familiar.
_GENERIC_FAMILIES = frozenset({
    "", "-", "none", "no", "na", "n/a", "unknown", "other", "antitoxin",
    "sensor_kinase", "architectural", "sigma", "sigma_regulator",
    "response_regulator", "hth", "winged_helix", "dbd_unresolved", "utra",
})

#: Normalización de ``tf_family``/``hmm_dbd`` a una familia DBD transferible.
#: Las etiquetas específicas (LysR, LacI, TetR…) comparten motivo; ``HTH_18`` o
#: ``UTRA`` son demasiado genéricas para transferir una PWM.
_FAMILY_LABELS = (
    (re.compile(r"^LysR", re.I), "LysR"),
    (re.compile(r"^LacI", re.I), "LacI"),
    (re.compile(r"^TetR", re.I), "TetR"),
    (re.compile(r"^GntR", re.I), "GntR"),
    (re.compile(r"^AraC", re.I), "AraC"),
    (re.compile(r"^MerR", re.I), "MerR"),
    (re.compile(r"^IclR", re.I), "IclR"),
    (re.compile(r"^DeoR", re.I), "DeoR"),
    (re.compile(r"^AsnC", re.I), "AsnC"),
    (re.compile(r"^MarR", re.I), "MarR"),
    (re.compile(r"^Fur", re.I), "Fur"),
    (re.compile(r"^HxlR", re.I), "HxlR"),
    (re.compile(r"^PadR", re.I), "PadR"),
    (re.compile(r"^Rrf2", re.I), "Rrf2"),
    (re.compile(r"^LuxR", re.I), "LuxR"),
    (re.compile(r"^CRP|^HTH_Crp", re.I), "CRP"),
    (re.compile(r"^FNR", re.I), "FNR"),
    (re.compile(r"^LexA", re.I), "LexA"),
    (re.compile(r"^AbrB", re.I), "AbrB"),
    (re.compile(r"^Trp_repressor", re.I), "Trp"),
    (re.compile(r"^NikR", re.I), "NikR"),
    (re.compile(r"^MetJ", re.I), "MetJ"),
    (re.compile(r"^XRE", re.I), "XRE"),
    (re.compile(r"^HTH", re.I), "HTH"),
    (re.compile(r"^UTRA", re.I), "UTRA"),
)


# ---------------------------------------------------------------------------
# E/S
# ---------------------------------------------------------------------------
def _read_tsv(path: Path) -> list[dict[str, str]]:
    if not path or not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write_tsv(path: Path, rows: Iterable[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _clean(value: Any) -> str:
    """Normaliza una celda: sin tabs, saltos de línea ni ``None``."""
    if value is None:
        return ""
    return re.sub(r"[\t\r\n]+", " ", str(value)).strip()


def _to_float(value: Any, default: float = 0.0) -> float:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError):
        return default


def _to_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _strand_value(value: Any) -> int:
    """Acepta ``-1``, ``-`` y ``reverse`` como hebra negativa."""
    text = str(value or "").strip().casefold()
    return -1 if text in {"-1", "-", "rev", "reverse"} else 1


def _clamp(value: float, low: float = 0.0, high: float = 1.0) -> float:
    return max(low, min(high, float(value)))


# ---------------------------------------------------------------------------
# Localización de artefactos
# ---------------------------------------------------------------------------
def _unique_paths(paths: Iterable[Path]) -> list[Path]:
    seen: set[str] = set()
    out: list[Path] = []
    for path in paths:
        key = str(path)
        if key not in seen:
            seen.add(key)
            out.append(path)
    return out


def _search_bases(data_root: Path, out_root: Path) -> list[Path]:
    """Bases donde pueden vivir ``out/`` y ``results/`` del proyecto."""
    bases = [out_root, out_root.parent, data_root.parent, data_root]
    return _unique_paths(bases)


def _find_first(bases: Sequence[Path], relatives: Sequence[Path]) -> Path:
    for base in bases:
        for rel in relatives:
            candidate = base / rel
            if candidate.exists():
                return candidate
    return bases[0] / relatives[0]


def _find_de_novo(data_root: Path, out_root: Path, genome: str) -> Path:
    rels = (
        Path("de_novo_tfbs") / genome / "de_novo_tfbs.tsv",
        Path("results") / "sigma_400" / "de_novo_tfbs" / genome /
        "de_novo_tfbs.tsv",
        Path("results") / "sigma_general_treemm9" / "de_novo_tfbs" / genome /
        "de_novo_tfbs.tsv",
        Path("out") / "de_novo_tfbs" / genome / "de_novo_tfbs.tsv",
    )
    return _find_first(_search_bases(data_root, out_root), rels)


def _find_promoter_candidates(data_root: Path, out_root: Path,
                              genome: str) -> Path:
    rels = (
        Path("sigma_general") / genome / "promoter_candidates.tsv",
        Path("results") / "sigma_400" / "sigma_general" / genome /
        "promoter_candidates.tsv",
        Path("results") / "sigma_general_treemm9" / "sigma_general" / genome /
        "promoter_candidates.tsv",
        Path("results") / "sigma_general" / genome /
        "promoter_candidates.tsv",
        Path("out") / "sigma_general" / genome / "promoter_candidates.tsv",
    )
    return _find_first(_search_bases(data_root, out_root), rels)


def _find_tf_inventory(data_root: Path, genome: str) -> Path:
    rels = (
        Path("tf_candidates") / genome / "tf_candidates.tsv",
        Path("data") / "tf_candidates" / genome / "tf_candidates.tsv",
    )
    bases = [data_root, data_root.parent]
    return _find_first(_unique_paths(bases), rels)


def _find_tf_pwm_sources(data_root: Path, genome: str = "") -> list[Path]:
    """PWMs disponibles, en orden de preferencia.

    Primero las PWMs específicas del genoma (PRODORIC); después la biblioteca
    global de RegulonDB. Una PWM con el mismo nombre se toma de la primera
    fuente, de modo que la específica del genoma gana.
    """
    rels = []
    if genome:
        rels += [
            Path("regulatory") / "external" / "prodoric" / "pwms" /
            f"{genome}.tsv",
            Path("data") / "regulatory" / "external" / "prodoric" / "pwms" /
            f"{genome}.tsv",
        ]
    rels += [
        Path("regulondb") / "gt" / "tf_pwms.tsv",
        Path("data") / "regulondb" / "gt" / "tf_pwms.tsv",
    ]
    bases = [data_root, data_root.parent]
    paths: list[Path] = []
    seen: set[str] = set()
    for base in bases:
        for rel in rels:
            candidate = base / rel
            key = str(candidate)
            if candidate.exists() and key not in seen:
                seen.add(key)
                paths.append(candidate)
    # PWMs de otras especies: transferencia por nombre de TF. La PWM
    # específica del genoma ya ganó por orden; esto solo rellena ausentes.
    for base in bases:
        folder = base / "regulatory" / "external" / "prodoric" / "pwms"
        if not folder.is_dir():
            folder = base / "data" / "regulatory" / "external" / "prodoric" / "pwms"
        if folder.is_dir():
            for candidate in sorted(folder.glob("*.tsv")):
                if genome and candidate.stem == genome:
                    continue
                key = str(candidate)
                if key not in seen:
                    seen.add(key); paths.append(candidate)
    return paths


def _find_tf_pwms(data_root: Path, genome: str = "") -> Path:
    """Ruta de la primera fuente de PWMs (compatibilidad con ``sources``)."""
    paths = _find_tf_pwm_sources(data_root, genome)
    if paths:
        return paths[0]
    if genome:
        rel = (Path("regulatory") / "external" / "prodoric" / "pwms" /
               f"{genome}.tsv")
    else:
        rel = Path("regulondb") / "gt" / "tf_pwms.tsv"
    return data_root / rel


def _resolve_path(data_root: Path, raw: str) -> Path:
    path = Path(raw)
    if path.is_absolute():
        return path
    for base in (data_root, data_root.parent, Path.cwd()):
        candidate = base / path
        if candidate.exists():
            return candidate
    return data_root / path


# ---------------------------------------------------------------------------
# Secuencias
# ---------------------------------------------------------------------------
def _read_fasta(path: Path) -> dict[str, str]:
    opener = gzip.open if path.name.endswith(".gz") else open
    sequences: dict[str, str] = {}
    name: str | None = None
    buffer: list[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name and buffer:
                    sequences[name] = "".join(buffer).upper()
                name = line[1:].split()[0] if line[1:].strip() else None
                buffer = []
            elif name:
                buffer.append("".join(ch for ch in line if ch in "ACGTNacgtn"))
    if name and buffer:
        sequences[name] = "".join(buffer).upper()
    return {key: value for key, value in sequences.items() if value}


def _read_gbff(path: Path) -> dict[str, str]:
    opener = gzip.open if path.name.endswith(".gz") else open
    sequences: dict[str, str] = {}
    name: str | None = None
    buffer: list[str] = []
    in_origin = False
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                parts = line.split()
                name = parts[1] if len(parts) > 1 else None
                buffer = []
                in_origin = False
            elif line.startswith("ORIGIN"):
                in_origin = True
            elif line.startswith("//"):
                if name and buffer:
                    sequences[name] = "".join(buffer).upper()
                name = None
                buffer = []
                in_origin = False
            elif in_origin:
                buffer.append("".join(ch for ch in line
                                      if ch in "ACGTNacgtn"))
    if name and buffer:
        sequences[name] = "".join(buffer).upper()
    return {key: value for key, value in sequences.items() if value}


def _load_sequence_file(path: Path) -> dict[str, str]:
    lower = path.name.lower()
    if lower.endswith(_FASTA_SUFFIXES):
        return _read_fasta(path)
    if lower.endswith(_GBFF_SUFFIXES):
        return _read_gbff(path)
    sequences = _read_fasta(path)
    return sequences or _read_gbff(path)


def _sequence_candidates(data_root: Path, genome: str) -> list[Path]:
    base = data_root / "regulation" / genome
    paths: list[Path] = []
    for meta_name in ("genes_meta.json", "meta.json"):
        meta_path = base / meta_name
        if not meta_path.exists():
            continue
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            meta = {}
        source = meta.get("seq_source") or {}
        if source.get("path") and source.get("kind") not in (None, "", "none"):
            paths.append(_resolve_path(data_root, str(source["path"])))
        break
    for root, patterns in (
        (data_root / "reference_genomes" / genome,
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          "*.fna.gz", "*.fna", "*.gbff.gz", "*.gbff")),
        (data_root / "annotations" / genome,
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna",
          f"{genome}_genomic.gbff.gz", f"{genome}_genomic.gbff",
          f"{genome}.gbff")),
        (data_root / "raw" / genome,
         (f"{genome}_genomic.fna.gz", f"{genome}_genomic.fna")),
    ):
        for pattern in patterns:
            if "*" in pattern:
                paths.extend(sorted(root.glob(pattern)))
            else:
                paths.append(root / pattern)
    return _unique_paths(paths)


def _load_genome(data_root: Path, genome: str) -> tuple[dict[str, str], str]:
    for path in _sequence_candidates(data_root, genome):
        if not path.exists():
            continue
        try:
            sequences = _load_sequence_file(path)
        except Exception:  # noqa: BLE001 - se prueba el siguiente archivo
            continue
        if sequences:
            return sequences, str(path)
    return {}, ""


def _find_contig(sequences: dict[str, str], contig: str) -> str | None:
    if not contig:
        return None
    if contig in sequences:
        return contig
    wanted = [contig, contig.split(".")[0], contig.casefold(),
              contig.split(".")[0].casefold()]
    for key in sequences:
        for value in wanted:
            if value and (key == value or key.casefold() == value
                          or key.split(".")[0] == value):
                return key
    for key in sequences:
        if contig and (key.startswith(contig) or contig.startswith(key)):
            return key
    return None


def _revcomp(sequence: str) -> str:
    return sequence.translate(_COMP)[::-1]


def _terminal_window(sequence: str, length: int) -> str:
    sequence = (sequence or "").upper()
    if not sequence:
        return ""
    return sequence[-length:] if length > 0 else sequence


def _window_from_genome(sequences: dict[str, str], contig: str,
                        start: Any, end: Any, strand: Any,
                        length: int) -> str:
    key = _find_contig(sequences, contig)
    if key is None:
        return ""
    sequence = sequences[key]
    left = max(0, _to_int(start) - 1)
    right = min(len(sequence), _to_int(end))
    if right <= left:
        return ""
    window = sequence[left:right]
    if _strand_value(strand) < 0:
        window = _revcomp(window)
    return _terminal_window(window, length)


def _read_promoters_seq(path: Path) -> list[str]:
    """Lee ``treemm/promoters.seq`` (``N L`` y luego ``pN<TAB>SEQ``)."""
    if not path.exists():
        return []
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return []
    if not lines:
        return []
    try:
        expected = int(lines[0].split()[0])
    except (IndexError, ValueError):
        expected = 0
    sequences: list[str] = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < 2:
            continue
        sequences.append(_terminal_window(parts[1], 10_000))
    if expected and len(sequences) != expected:
        return []
    return sequences


def _merge_records(promoter_rows: list[dict[str, str]],
                   de_novo_rows: list[dict[str, str]],
                   class_by_operon: dict[str, str]) -> list[dict[str, Any]]:
    """Une promotores y clases por ``operon_id``; conserva filas sin clase."""
    records: list[dict[str, Any]] = []
    seen: set[str] = set()
    for index, row in enumerate(promoter_rows):
        operon = _clean(row.get("operon_id"))
        if not operon or operon in seen:
            continue
        seen.add(operon)
        records.append({
            "operon_id": operon,
            "contig": _clean(row.get("contig")),
            "strand": _clean(row.get("strand")),
            "window_start": _clean(row.get("window_start")),
            "window_end": _clean(row.get("window_end")),
            "tss": _clean(row.get("tss")),
            "motif_class": class_by_operon.get(operon, ""),
            "window_seq": _clean(row.get("window_seq")),
            "pro_index": index,
        })
    for row in de_novo_rows:
        operon = _clean(row.get("operon_id"))
        if not operon or operon in seen:
            continue
        seen.add(operon)
        records.append({
            "operon_id": operon,
            "contig": _clean(row.get("contig")),
            "strand": _clean(row.get("strand")),
            "window_start": _clean(row.get("window_start")),
            "window_end": _clean(row.get("window_end")),
            "tss": _clean(row.get("tss")),
            "motif_class": class_by_operon.get(operon, ""),
            "window_seq": "",
            "pro_index": None,
        })
    return records


def _attach_sequences(records: list[dict[str, Any]], promoter_path: Path,
                      data_root: Path, genome: str, window: int,
                      warnings: list[str]) -> str:
    """Completa ``seq`` por fila, por ``promoters.seq`` o por genoma."""
    source = ""
    pending: list[dict[str, Any]] = []
    for record in records:
        raw = record.get("window_seq") or ""
        if raw:
            record["seq"] = _terminal_window(raw, window)
            source = "promoter_candidates:window_seq"
        else:
            pending.append(record)
    if pending:
        seq_path = promoter_path.parent / "treemm" / "promoters.seq"
        sequences = _read_promoters_seq(seq_path)
        if sequences and len(sequences) == len(records):
            for record in pending:
                index = record.get("pro_index")
                if isinstance(index, int) and 0 <= index < len(sequences):
                    record["seq"] = _terminal_window(sequences[index], window)
            source = str(seq_path)
        elif sequences:
            warnings.append(
                "promoters.seq no coincide con las filas de "
                "promoter_candidates; no se usa por posición")
    pending = [record for record in records if not record.get("seq")]
    if pending:
        genome_sequences, genome_source = _load_genome(data_root, genome)
        if genome_sequences:
            for record in pending:
                record["seq"] = _window_from_genome(
                    genome_sequences, record.get("contig", ""),
                    record.get("window_start"), record.get("window_end"),
                    record.get("strand"), window)
            source = genome_source if not source else f"{source};{genome_source}"
        else:
            warnings.append(
                "sin secuencia de promotor (ni promoters.seq ni genoma): "
                "la rama PWM queda sin evaluar")
    for record in records:
        record.setdefault("seq", "")
    return source


# ---------------------------------------------------------------------------
# Inventario TF y PWMs
# ---------------------------------------------------------------------------
def _load_pwms(path: Path) -> dict[str, dict[str, Any]]:
    """Carga una tabla de PWMs. La clave es el nombre en minúsculas."""
    pwms: dict[str, dict[str, Any]] = {}
    for row in _read_tsv(path):
        name = _clean(row.get("tf"))
        if not name:
            continue
        try:
            matrix = np.asarray(json.loads(row.get("pwm") or ""),
                                dtype=np.float32)
        except (TypeError, ValueError, json.JSONDecodeError):
            continue
        if matrix.ndim != 2 or matrix.shape[1] != 4 or matrix.shape[0] < 2:
            continue
        if not np.isfinite(matrix).all():
            continue
        pwms[name.casefold()] = {
            "tf": name,
            "width": matrix.shape[0],
            "consensus": _clean(row.get("consensus")),
            "info_bits": _to_float(row.get("info_bits")),
            "matrix": matrix,
            "source": str(path),
        }
    return pwms


def _load_pwm_sources(paths: Sequence[Path]) -> dict[str, dict[str, Any]]:
    """Une varias fuentes de PWM; la primera fuente gana por nombre."""
    pwms: dict[str, dict[str, Any]] = {}
    for path in paths:
        for key, pwm in _load_pwms(path).items():
            pwms.setdefault(key, pwm)
    return pwms


def _family_from_patterns(text: str) -> str:
    """Familia DBD reconocida por patrón, sin aceptar nombres arbitrarios."""
    text = _clean(text)
    for pattern, label in _FAMILY_LABELS:
        if pattern.search(text):
            return label if label.casefold() not in _GENERIC_FAMILIES else ""
    return ""


def _family_label(record: dict[str, Any] | None) -> str:
    """Familia DBD transferible de un TF, o ``""`` si no hay una específica.

    ``tf_family`` suele traer etiquetas genéricas (``other``, ``sigma``); en
    ese caso se normaliza ``hmm_dbd`` (``LysR_substrate`` → ``LysR``,
    ``TetR_N`` → ``TetR``). Las etiquetas amplias (HTH, UTRA,
    response_regulator) no se transfieren.
    """
    if not record:
        return ""
    family = _family_from_patterns(record.get("tf_family") or "")
    if family:
        return family
    return _family_from_patterns(record.get("hmm_dbd") or "")


def _family_pwm_index(
        pwms: dict[str, dict[str, Any]],
        inventory: dict[str, dict[str, Any]],
        reference: dict[str, dict[str, Any]]) -> dict[str, list[dict[str, Any]]]:
    """Agrupa PWMs por familia del TF donante.

    El donante se identifica por nombre en el inventario del genoma y, si no
    está, en el inventario de referencia. Una PWM sin familia específica no se
    usa para transferir.
    """
    index: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for key, pwm in pwms.items():
        record = inventory.get(key) or reference.get(key)
        family = _family_label(record)
        if not family:
            # Una PWM puede estar nombrada directamente por su familia
            # (p. ej. ``LysR``, ``TetR``); también sirve como donante.
            family = _family_from_patterns(pwm["tf"])
        pwm["family"] = family
        if family:
            index[family].append(pwm)
    for family in index:
        index[family].sort(key=lambda item: str(item["tf"]).casefold())
    return index


def _is_known_dbd(row: dict[str, str]) -> bool:
    if _clean(row.get("hmm_dbd")):
        return True
    if _clean(row.get("diamond_tf")).casefold() == "yes":
        return True
    family = _clean(row.get("tf_family")).casefold()
    return bool(family) and family not in {"other", "unknown"}


def _dbd_label(record: dict[str, Any]) -> str:
    """Etiqueta verificable del prior DBD, sin inventar un dominio."""
    if record.get("hmm_dbd"):
        return str(record["hmm_dbd"])
    if str(record.get("diamond_tf") or "").casefold() == "yes":
        return "diamond"
    family = str(record.get("tf_family") or "")
    if family and family.casefold() not in {"other", "unknown"}:
        return f"familia:{family}"
    return "no"


def _load_tf_inventory(
        data_root: Path, genome: str,
) -> tuple[dict[str, dict[str, Any]], Path, bool]:
    """Inventario TF. Si falta la tabla, se usan solo los nombres con PWM."""
    path = _find_tf_inventory(data_root, genome)
    rows = _read_tsv(path)
    inventory: dict[str, dict[str, Any]] = {}
    if rows:
        for row in rows:
            candidate = _clean(row.get("tf_candidate")).casefold()
            if candidate and candidate not in {"yes", "unknown"}:
                continue
            if _clean(row.get("architecture")).casefold() == "non_tf_mobile":
                continue
            gene = _clean(row.get("gene"))
            protein = _clean(row.get("protein_id"))
            name = gene or protein
            if not name:
                continue
            record = {
                "tf": name,
                "gene": gene,
                "protein_id": protein,
                "tf_family": _clean(row.get("tf_family")),
                "hmm_dbd": _clean(row.get("hmm_dbd")),
                "architecture": _clean(row.get("architecture")),
                "diamond_tf": _clean(row.get("diamond_tf")),
                "context_operon": _clean(row.get("context_operon")),
                "context_sigmas": _clean(row.get("context_sigmas")),
                "status": _clean(row.get("status")),
                "known_dbd": _is_known_dbd(row),
                "source": "tf_candidates",
            }
            key = name.casefold()
            previous = inventory.get(key)
            if previous is None:
                inventory[key] = record
                continue
            # Un mismo gen puede aparecer en varias filas: conservar la más
            # informativa, sin inventar una segunda identidad.
            previous_score = (previous["known_dbd"], bool(previous["hmm_dbd"]),
                              previous["status"] == "candidate")
            current_score = (record["known_dbd"], bool(record["hmm_dbd"]),
                             record["status"] == "candidate")
            if current_score > previous_score:
                inventory[key] = record
        return inventory, path, True
    return {}, path, False


def _inventory_from_pwms(pwms: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    return {
        name.casefold(): {
            "tf": name,
            "gene": name,
            "protein_id": "",
            "tf_family": "",
            "hmm_dbd": "",
            "architecture": "",
            "diamond_tf": "",
            "context_operon": "",
            "context_sigmas": "",
            "status": "pwm_only",
            "known_dbd": False,
            "source": "tf_pwms",
        }
        for name in pwms
    }


# ---------------------------------------------------------------------------
# PWM: escaneo, umbral nulo y enriquecimiento
# ---------------------------------------------------------------------------
def _encode(sequences: Sequence[str], length: int) -> np.ndarray:
    codes = np.full((len(sequences), length), 4, dtype=np.int8)
    for index, sequence in enumerate(sequences):
        raw = np.frombuffer(sequence[:length].encode("ascii", "replace"),
                            dtype=np.uint8)
        codes[index] = _TABLE[raw]
    return codes


def _reverse_complement_codes(codes: np.ndarray) -> np.ndarray:
    return np.where(codes < 4, 3 - codes, 4)[:, ::-1]


def _best_scores(codes: np.ndarray, matrix: np.ndarray,
                 chunk: int = CHUNK) -> np.ndarray:
    """Mejor score PWM por secuencia, escaneando todas las posiciones."""
    width = matrix.shape[0]
    if codes.shape[1] < width:
        return np.full(codes.shape[0], -np.inf, dtype=np.float32)
    # Columna extra para N/ambiguo: nunca gana.
    extended = np.concatenate(
        [matrix, np.full((width, 1), float(matrix.min()) - 1.0,
                         dtype=np.float32)], axis=1)
    offsets = np.arange(width)
    scores = np.empty(codes.shape[0], dtype=np.float32)
    for start in range(0, codes.shape[0], chunk):
        block = codes[start:start + chunk]
        windows = np.lib.stride_tricks.sliding_window_view(block, width,
                                                           axis=1)
        values = extended[offsets[None, None, :], windows].sum(axis=2)
        scores[start:start + len(block)] = values.max(axis=1)
    return scores


def _null_threshold(codes: np.ndarray, matrix: np.ndarray,
                    rng: np.random.Generator, replicates: int,
                    indices: np.ndarray) -> float:
    """Percentil nulo del mejor score por secuencia barajada."""
    sample = codes[indices].copy()
    values: list[np.ndarray] = []
    for _ in range(max(1, replicates)):
        shuffled = rng.permuted(sample, axis=1)
        values.append(np.maximum(
            _best_scores(shuffled, matrix),
            _best_scores(_reverse_complement_codes(shuffled), matrix)))
    return float(np.percentile(np.concatenate(values), NULL_PERCENTILE))


def _rankdata(values: np.ndarray) -> np.ndarray:
    """Rangos con promedio de empates, sin depender de scipy."""
    order = np.argsort(values, kind="mergesort")
    ordered = values[order]
    ranks = np.empty(len(values), dtype=np.float64)
    start = 0
    while start < len(values):
        stop = start + 1
        while stop < len(values) and ordered[stop] == ordered[start]:
            stop += 1
        ranks[order[start:stop]] = (start + 1 + stop) / 2.0
        start = stop
    return ranks


def _auc_pvalue(class_scores: np.ndarray,
                background_scores: np.ndarray) -> tuple[float, float]:
    """AUC (dirección alta) y p de una cola por aproximación normal."""
    n_class = len(class_scores)
    n_background = len(background_scores)
    if n_class == 0 or n_background == 0:
        return 0.5, 1.0
    ranks = _rankdata(np.concatenate([class_scores, background_scores]))
    u_value = ranks[:n_class].sum() - n_class * (n_class + 1) / 2.0
    auc = float(u_value / (n_class * n_background))
    se = math.sqrt((n_class + n_background + 1) /
                   (12.0 * n_class * n_background))
    if se <= 0:
        return auc, 1.0
    z_value = (auc - 0.5) / se
    p_value = 0.5 * math.erfc(z_value / math.sqrt(2.0))
    return auc, float(min(1.0, max(0.0, p_value)))


def _bh_fdr(pvalues: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg; devuelve q-valores en el orden de entrada."""
    count = len(pvalues)
    if count == 0:
        return []
    ordered = sorted(range(count), key=lambda i: (pvalues[i], i))
    qvalues = [1.0] * count
    previous = 1.0
    for position in range(count - 1, -1, -1):
        index = ordered[position]
        value = pvalues[index] * count / (position + 1)
        previous = min(previous, value)
        qvalues[index] = min(1.0, previous)
    return qvalues


# ---------------------------------------------------------------------------
# Asignación
# ---------------------------------------------------------------------------
def _class_candidates(class_operons: set[str],
                      evaluated_operons: set[str],
                      candidates: Sequence[dict[str, Any]],
                      max_fdr: float, min_auc: float,
                      min_coverage: float, min_margin: float,
                      min_class_size: int) -> dict[str, Any]:
    """Evalúa una clase y decide su fila de salida."""
    class_evaluated = class_operons & evaluated_operons
    background = evaluated_operons - class_operons
    n_class = len(class_evaluated)
    best_rows: list[dict[str, Any]] = []
    if len(class_operons) < min_class_size or n_class < min_class_size:
        return {"status": NOT_CHECKED, "candidate": None, "eligible": [],
                "best": [], "reason_kind": "class_size",
                "reason": (f"clase con {len(class_operons)} promotores "
                           f"({n_class} evaluables) < "
                           f"min_class_size={min_class_size}")}
    if n_class < 1 or len(background) < 1:
        return {"status": NOT_CHECKED, "candidate": None, "eligible": [],
                "best": [], "reason_kind": "no_background",
                "reason": "sin promotores evaluables o sin fondo"}
    mask = np.array([record["operon_id"] in class_evaluated
                     for record in candidates[0]["records"]], dtype=bool) \
        if candidates else np.zeros(0, dtype=bool)
    background_mask = np.array(
        [record["operon_id"] in background for record in candidates[0]["records"]],
        dtype=bool) if candidates else np.zeros(0, dtype=bool)
    evaluated: list[dict[str, Any]] = []
    for candidate in candidates:
        scores = candidate["scores"]
        class_scores = scores[mask]
        background_scores = scores[background_mask]
        auc, pvalue = _auc_pvalue(class_scores, background_scores)
        coverage = float((class_scores >= candidate["threshold"]).mean()) \
            if len(class_scores) else 0.0
        evaluated.append({
            "tf": candidate["tf"],
            "record": candidate["record"],
            "auc": auc,
            "pvalue": pvalue,
            "coverage": coverage,
            "threshold": candidate["threshold"],
            "n_hit": int((class_scores >= candidate["threshold"]).sum()),
            "n_class": n_class,
        })
    if not evaluated:
        return {"status": NOT_CHECKED, "candidate": None, "eligible": [],
                "best": [], "reason_kind": "no_pwm",
                "reason": "sin TF con PWM evaluable"}
    qvalues = _bh_fdr([item["pvalue"] for item in evaluated])
    for item, qvalue in zip(evaluated, qvalues):
        item["qvalue"] = qvalue
    evaluated.sort(key=lambda item: (-item["auc"], -item["coverage"],
                                     item["qvalue"], item["tf"]))
    best_rows = evaluated[:3]
    eligible = [item for item in evaluated
                if item["qvalue"] <= max_fdr
                and item["auc"] >= min_auc
                and item["coverage"] >= min_coverage]
    top = evaluated[0]
    second_auc = evaluated[1]["auc"] if len(evaluated) > 1 else None
    top_eligible = (top["qvalue"] <= max_fdr
                    and top["auc"] >= min_auc
                    and top["coverage"] >= min_coverage)
    second_eligible = (len(evaluated) > 1
                       and evaluated[1]["qvalue"] <= max_fdr
                       and evaluated[1]["auc"] >= min_auc
                       and evaluated[1]["coverage"] >= min_coverage)
    ambiguous = (top_eligible and second_eligible
                 and second_auc is not None
                 and (top["auc"] - second_auc) < min_margin)
    if ambiguous:
        return {
            "status": NOT_CHECKED, "candidate": None, "eligible": eligible,
            "best": best_rows, "reason_kind": "ambiguous",
            "reason": (f"PWM empatadas: {top['tf']} AUC={top['auc']:.3f} "
                       f"vs {evaluated[1]['tf']} AUC={second_auc:.3f}; "
                       "la clase no distingue un TF"),
            "top": top, "second_auc": second_auc,
        }
    if not eligible:
        return {
            "status": NOT_CHECKED, "candidate": None, "eligible": [],
            "best": best_rows, "reason_kind": "no_eligible",
            "reason": (f"sin TF que alcance AUC>={min_auc:.2f}, "
                       f"cobertura>={min_coverage:.2f} y FDR<={max_fdr:.2f}"),
            "top": top, "second_auc": second_auc,
        }
    chosen = eligible[0]
    record = chosen["record"]
    operon_hit = record.get("context_operon", "") in class_operons
    other_tfs = record.get("operon_other_tfs", [])
    cooccurrence = bool(operon_hit and other_tfs)
    auc_component = _clamp((chosen["auc"] - 0.5) / 0.30)
    coverage_component = _clamp((chosen["coverage"] - 0.05) / 0.25)
    specificity = 1.0 if second_auc is None else _clamp(
        (chosen["auc"] - second_auc) / 0.10)
    pwm_component = (0.50 * auc_component + 0.20 * coverage_component
                     + 0.10 * specificity)
    score = _clamp(pwm_component
                   + W_DBD * (1.0 if record.get("known_dbd") else 0.0)
                   + W_OPERON * (1.0 if operon_hit else 0.0)
                   + W_COOCCURRENCE * (1.0 if cooccurrence else 0.0))
    if score < MIN_SCORE:
        return {
            "status": NOT_CHECKED, "candidate": None, "eligible": eligible,
            "best": best_rows, "reason_kind": "low_score",
            "reason": (f"mejor {chosen['tf']} score={score:.3f} < "
                       f"{MIN_SCORE:.2f}; no se eleva a candidato"),
            "top": chosen, "second_auc": second_auc,
        }
    return {
        "status": ASSIGNED, "candidate": chosen, "eligible": eligible,
        "best": best_rows, "score": score, "operon_hit": operon_hit,
        "cooccurrence": cooccurrence, "top": chosen,
        "second_auc": second_auc, "reason_kind": "assigned",
    }


def _family_score(item: dict[str, Any], class_operons: set[str],
                  penalty: float) -> dict[str, Any]:
    """Score de una transferencia familiar: sin especificidad y penalizado."""
    record = item["record"]
    operon_hit = record.get("context_operon", "") in class_operons
    other_tfs = record.get("operon_other_tfs", [])
    cooccurrence = bool(operon_hit and other_tfs)
    auc_component = _clamp((item["auc"] - 0.5) / 0.30)
    coverage_component = _clamp((item["coverage"] - 0.05) / 0.25)
    # Sin componente de especificidad: la PWM es compartida por la familia.
    pwm_component = (0.50 * auc_component + 0.20 * coverage_component) * penalty
    score = _clamp(pwm_component
                   + W_DBD * (1.0 if record.get("known_dbd") else 0.0)
                   + W_OPERON * (1.0 if operon_hit else 0.0)
                   + W_COOCCURRENCE * (1.0 if cooccurrence else 0.0))
    return {
        "score": min(score, FAMILY_MAX_SCORE),
        "operon_hit": operon_hit,
        "cooccurrence": cooccurrence,
    }


def _family_class_candidates(
        class_operons: set[str], evaluated_operons: set[str],
        candidates: Sequence[dict[str, Any]], max_fdr: float, min_auc: float,
        min_coverage: float, min_margin: float, min_class_size: int,
        family_penalty: float) -> dict[str, Any]:
    """Evalúa PWMs familiares como prior débil para TFs sin PWM exacta."""
    class_evaluated = class_operons & evaluated_operons
    background = evaluated_operons - class_operons
    n_class = len(class_evaluated)
    if len(class_operons) < min_class_size or n_class < min_class_size:
        return {"status": NOT_CHECKED, "candidate": None, "eligible": [],
                "best": [], "reason_kind": "family_class_size",
                "reason": "clase demasiado pequeña para PWM familiar"}
    if n_class < 1 or len(background) < 1:
        return {"status": NOT_CHECKED, "candidate": None, "eligible": [],
                "best": [], "reason_kind": "family_no_background",
                "reason": "sin fondo para PWM familiar"}
    if not candidates:
        return {"status": NOT_CHECKED, "candidate": None, "eligible": [],
                "best": [], "reason_kind": "family_no_pwm",
                "reason": "sin PWM familiar evaluable"}
    records = candidates[0]["records"]
    mask = np.array([record["operon_id"] in class_evaluated
                     for record in records], dtype=bool)
    background_mask = np.array([record["operon_id"] in background
                                for record in records], dtype=bool)
    evaluated: list[dict[str, Any]] = []
    for candidate in candidates:
        scores = candidate["scores"]
        class_scores = scores[mask]
        background_scores = scores[background_mask]
        auc, pvalue = _auc_pvalue(class_scores, background_scores)
        coverage = float((class_scores >= candidate["threshold"]).mean()) \
            if len(class_scores) else 0.0
        evaluated.append({
            "tf": candidate["tf"],
            "record": candidate["record"],
            "family": candidate["family"],
            "donor": candidate["donor"],
            "donor_key": candidate["donor_key"],
            "pwm_source": candidate.get("pwm_source", ""),
            "auc": auc,
            "pvalue": pvalue,
            "coverage": coverage,
            "threshold": candidate["threshold"],
            "n_hit": int((class_scores >= candidate["threshold"]).sum()),
            "n_class": n_class,
        })
    qvalues = _bh_fdr([item["pvalue"] for item in evaluated])
    for item, qvalue in zip(evaluated, qvalues):
        item["qvalue"] = qvalue
    eligible = [item for item in evaluated
                if item["qvalue"] <= max_fdr
                and item["auc"] >= min_auc
                and item["coverage"] >= min_coverage]
    best_rows = sorted(
        evaluated, key=lambda item: (-item["auc"], -item["coverage"],
                                     item["qvalue"], item["tf"]
                                     ))[:3]
    if not eligible:
        return {
            "status": NOT_CHECKED, "candidate": None, "eligible": [],
            "best": best_rows, "reason_kind": "family_no_eligible",
            "top": best_rows[0] if best_rows else None,
            "reason": (f"sin PWM familiar que alcance AUC>={min_auc:.2f}, "
                       f"cobertura>={min_coverage:.2f} y "
                       f"FDR<={max_fdr:.2f}"),
        }
    # Un donante por (TF, familia): la mejor PWM familiar de esa familia.
    by_tf: dict[str, dict[str, Any]] = {}
    for item in eligible:
        key = (item["tf"].casefold(), item["family"])
        previous = by_tf.get(key)
        if previous is None or (item["auc"], item["coverage"]) > (
                previous["auc"], previous["coverage"]):
            by_tf[key] = item
    scored: list[dict[str, Any]] = []
    for item in by_tf.values():
        item.update(_family_score(item, class_operons, family_penalty))
        if item["score"] >= FAMILY_MIN_SCORE:
            scored.append(item)
    if not scored:
        best_low = max(by_tf.values(), key=lambda item: item["score"])
        return {
            "status": NOT_CHECKED, "candidate": None, "eligible": [],
            "best": best_rows, "reason_kind": "family_low_score",
            "top": best_low,
            "reason": (f"PWM familiar penalizada sin score "
                       f">={FAMILY_MIN_SCORE:.2f}"),
        }
    scored.sort(key=lambda item: (not item["operon_hit"],
                                  not item["cooccurrence"],
                                  -item["score"], -item["auc"],
                                  item["tf"].casefold(), item["donor"]))
    top = scored[0]
    same_donor = [item for item in scored
                  if item["donor_key"] == top["donor_key"]]
    if len(same_donor) > 1:
        # Dos TFs de la misma familia comparten la PWM: solo se elige si el
        # contexto de operón distingue a uno; si no, la familia es ambigua.
        contextual = [item for item in same_donor if item["operon_hit"]]
        if len(contextual) != 1 or contextual[0] is not top:
            names = ", ".join(item["tf"] for item in same_donor[:3])
            return {
                "status": NOT_CHECKED, "candidate": None, "eligible": scored,
                "best": best_rows, "reason_kind": "family_ambiguous",
                "top": top,
                "reason": (f"familia {top['family']} ambigua: {names} "
                           "comparten la PWM familiar"),
            }
    second = next((item for item in scored
                   if item["donor_key"] != top["donor_key"]), None)
    if (second is not None
            and (top["auc"] - second["auc"]) < min_margin
            and not (top["operon_hit"] and not second["operon_hit"])):
        return {
            "status": NOT_CHECKED, "candidate": None, "eligible": scored,
            "best": best_rows, "reason_kind": "family_ambiguous",
            "top": top,
            "reason": (f"PWMs familiares empatadas: {top['family']} "
                       f"({top['donor']}) AUC={top['auc']:.3f} vs "
                       f"{second['family']} ({second['donor']}) "
                       f"AUC={second['auc']:.3f}"),
        }
    return {
        "status": ASSIGNED_FAMILY, "candidate": top, "eligible": scored,
        "best": best_rows, "score": top["score"],
        "operon_hit": top["operon_hit"],
        "cooccurrence": top["cooccurrence"], "top": top,
        "second_auc": second["auc"] if second is not None else None,
        "reason_kind": "assigned_family",
    }


def _evidence_assigned(motif_class: str, result: dict[str, Any]) -> str:
    chosen = result["candidate"]
    record = chosen["record"]
    parts = [
        f"PWM {record['tf']} predice sitios en promotores de "
        f"{motif_class}: AUC={chosen['auc']:.3f}, "
        f"cobertura={chosen['coverage']:.3f} "
        f"({chosen['n_hit']}/{chosen['n_class']}), "
        f"q={chosen['qvalue']:.3g}, umbral={chosen['threshold']:.2f}",
        f"DBD={_dbd_label(record)}",
        f"familia={record.get('tf_family') or 'no'}",
        f"operon_context={'si' if result.get('operon_hit') else 'no'}",
        f"coocurrencia_TF={'si' if result.get('cooccurrence') else 'no'}",
        f"score={result['score']:.3f}",
        "asignación suave; no demuestra unión in vivo",
    ]
    return "; ".join(parts)


def _evidence_family(motif_class: str, result: dict[str, Any],
                     family_penalty: float) -> str:
    chosen = result["candidate"]
    record = chosen["record"]
    family = chosen["family"]
    parts = [
        f"pwm_transfer=family:{family}",
        f"PWM familiar {family} (donante {chosen['donor']}, no específica "
        f"de {record['tf']}) predice sitios en promotores de "
        f"{motif_class}: AUC={chosen['auc']:.3f}, "
        f"cobertura={chosen['coverage']:.3f} "
        f"({chosen['n_hit']}/{chosen['n_class']}), "
        f"q={chosen['qvalue']:.3g}, umbral={chosen['threshold']:.2f}",
        f"DBD={_dbd_label(record)}",
        f"familia={family}",
        f"operon_context={'si' if result.get('operon_hit') else 'no'}",
        f"coocurrencia_TF={'si' if result.get('cooccurrence') else 'no'}",
        f"penalizacion={family_penalty:.2f}",
        f"score={result['score']:.3f}",
        "asignación suave por familia; no demuestra unión in vivo",
    ]
    return "; ".join(parts)


def _evidence_best(result: dict[str, Any], reason: str) -> str:
    text = reason
    top = result.get("top")
    if top and "AUC=" not in text:
        text += (f"; mejor PWM {top['tf']} AUC={top['auc']:.3f} "
                 f"cobertura={top['coverage']:.3f} "
                 f"q={top['qvalue']:.3g}")
    if top and top.get("family") and "familia" not in text:
        text += (f"; mejor PWM familiar {top['family']} "
                 f"(donante {top['donor']}) AUC={top['auc']:.3f}")
    return text + "; no demuestra unión in vivo"


#: Estados donde vale la pena intentar la PWM familiar: no hay candidato
#: exacto que pase los umbrales, o el mejor exacto no alcanza el score mínimo.
#: Si la rama exacta es ambigua, no se sustituye por una familia (la familia
#: no resuelve la especificidad).
_FAMILY_ALLOWED_REASONS = frozenset({"no_eligible", "no_pwm", "low_score"})


def _class_rows(genome: str, classes: Sequence[str],
                class_operons: dict[str, set[str]],
                evaluated_operons: set[str],
                candidates: Sequence[dict[str, Any]],
                family_candidates: Sequence[dict[str, Any]],
                params: dict[str, Any]) -> tuple[list[dict[str, str]],
                                                list[dict[str, Any]]]:
    rows: list[dict[str, str]] = []
    summary_classes: list[dict[str, Any]] = []
    use_family = bool(params.get("use_family_pwm"))
    penalty = float(params.get("family_penalty", DEFAULT_FAMILY_PENALTY))
    for motif_class in classes:
        operons = class_operons.get(motif_class, set())
        result = _class_candidates(
            operons, evaluated_operons, candidates,
            params["max_fdr"], params["min_auc"], params["min_coverage"],
            params["min_margin"], params["min_class_size"])
        branch = "exact"
        family_attempted = False
        family_result: dict[str, Any] | None = None
        if (use_family and result["status"] != ASSIGNED
                and result.get("reason_kind") in _FAMILY_ALLOWED_REASONS
                and family_candidates):
            family_attempted = True
            family_result = _family_class_candidates(
                operons, evaluated_operons, family_candidates,
                params["max_fdr"], params["min_auc"],
                params["min_coverage"], params["min_margin"],
                params["min_class_size"], penalty)
            if family_result["status"] == ASSIGNED_FAMILY:
                result = family_result
                branch = "family"
            elif family_result.get("reason"):
                note = family_result["reason"]
                top = family_result.get("top")
                if top is not None and "AUC=" not in note:
                    note += (f"; mejor PWM familiar {top['family']} "
                             f"(donante {top['donor']}) "
                             f"AUC={top['auc']:.3f} "
                             f"cobertura={top['coverage']:.3f}")
                result["reason"] = (
                    f"{result.get('reason', 'sin evidencia')}; {note}")
        status = result["status"]
        if status == ASSIGNED:
            chosen = result["candidate"]
            row = {
                "genome": genome,
                "motif_class": motif_class,
                "tf": chosen["tf"],
                "score": f"{result['score']:.3f}",
                "evidence": _evidence_assigned(motif_class, result),
                "claim_level": CLAIM_LEVEL,
                "status": ASSIGNED,
            }
        elif status == ASSIGNED_FAMILY:
            chosen = result["candidate"]
            row = {
                "genome": genome,
                "motif_class": motif_class,
                "tf": chosen["tf"],
                "score": f"{result['score']:.3f}",
                "evidence": _evidence_family(motif_class, result, penalty),
                "claim_level": CLAIM_LEVEL,
                "status": ASSIGNED_FAMILY,
            }
        else:
            row = {
                "genome": genome,
                "motif_class": motif_class,
                "tf": "",
                "score": "",
                "evidence": _evidence_best(result, result.get("reason",
                                                              "sin evidencia")),
                "claim_level": CLAIM_LEVEL,
                "status": NOT_CHECKED,
            }
        if status == NOT_CHECKED and family_attempted:
            branch = "family_attempt"
        rows.append(row)
        chosen = result.get("candidate") or {}
        summary_classes.append({
            "motif_class": motif_class,
            "n_promoters": len(operons),
            "n_evaluated": len(operons & evaluated_operons),
            "status": status,
            "branch": branch,
            "family_attempt": family_attempted,
            "tf": row["tf"],
            "score": float(row["score"]) if row["score"] else None,
            "family": chosen.get("family", "") if branch == "family" else "",
            "pwm_donor": chosen.get("donor", "") if branch == "family" else "",
            "pwm_transfer": (f"family:{chosen.get('family')}"
                             if branch == "family" else ""),
            "best": [
                {"tf": item["tf"], "auc": round(item["auc"], 4),
                 "coverage": round(item["coverage"], 4),
                 "qvalue": item["qvalue"],
                 "threshold": round(item["threshold"], 4),
                 **({"family": item.get("family", ""),
                     "donor": item.get("donor", "")}
                    if item.get("family") else {})}
                for item in result.get("best", [])
            ],
            "evidence": row["evidence"],
        })
    return rows, summary_classes


def build(data_root: Path, out_root: Path, genome: str,
          *, max_fdr: float = DEFAULTS["max_fdr"],
          min_auc: float = DEFAULTS["min_auc"],
          min_coverage: float = DEFAULTS["min_coverage"],
          min_margin: float = DEFAULTS["min_margin"],
          null_replicates: int = DEFAULTS["null_replicates"],
          seed: int = DEFAULTS["seed"], window: int = DEFAULTS["window"],
          min_class_size: int = DEFAULTS["min_class_size"],
          use_family_pwm: bool = DEFAULTS["use_family_pwm"],
          family_penalty: float = DEFAULTS["family_penalty"],
          ) -> dict[str, Any]:
    """Construye la asignación suave para un genoma.

    Devuelve ``rows`` (contrato TSV), ``summary`` y métricas de cobertura.
    No escribe archivos; ``run_fn`` los publica.
    """
    warnings: list[str] = []
    data_root = Path(data_root)
    out_root = Path(out_root)
    de_novo_path = _find_de_novo(data_root, out_root, genome)
    promoter_path = _find_promoter_candidates(data_root, out_root, genome)
    de_novo_rows = _read_tsv(de_novo_path)
    promoter_rows = _read_tsv(promoter_path)
    params = {
        "max_fdr": _clamp(_to_float(max_fdr, 0.05)),
        "min_auc": _clamp(_to_float(min_auc, 0.55), 0.5, 1.0),
        "min_coverage": _clamp(_to_float(min_coverage, 0.10)),
        "min_margin": max(0.0, _to_float(min_margin, 0.02)),
        "null_replicates": max(1, _to_int(null_replicates, 2)),
        "seed": max(0, _to_int(seed, 17)),
        "window": max(20, _to_int(window, 100)),
        "min_class_size": max(2, _to_int(min_class_size, 5)),
        "use_family_pwm": bool(use_family_pwm),
        "family_penalty": _clamp(_to_float(family_penalty,
                                           DEFAULT_FAMILY_PENALTY), 0.0, 1.0),
    }
    summary: dict[str, Any] = {
        "module": MODULE_ID, "version": VERSION,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "genome": genome, "available": bool(de_novo_rows),
        "n_classes": 0, "n_assigned": 0, "n_assigned_family": 0,
        "n_assigned_total": 0, "n_not_checked": 0,
        "n_promoters": len(promoter_rows),
        "n_promoters_with_sequence": 0,
        "n_tf_inventory": 0, "n_tf_with_pwm": 0, "n_pwm_library": 0,
        "n_tf_with_family_pwm": 0, "n_family_pwms": 0,
        "n_family_candidates": 0,
        "parameters": params,
        "sources": {
            "de_novo_tfbs": str(de_novo_path),
            "promoter_candidates": str(promoter_path),
            "sequences": "",
            "tf_candidates": str(_find_tf_inventory(data_root, genome)),
            "tf_pwms": str(_find_tf_pwms(data_root, genome)),
            "tf_pwm_sources": [
                str(path) for path in _find_tf_pwm_sources(data_root, genome)],
            "reference_tf_candidates": "",
        },
        "classes": [], "warnings": warnings,
        "claims": ("claim_level=soft_assignment; una clase asignada es un "
                   "candidato, no una unión demostrada"),
        "benchmark": {
            "status": "partial", "gold": "no_gold",
            "metric": "asignación suave clase→TF; no F1",
            "note": ("no existe un gold universal de asignación de motivos "
                     "de novo a TF; no se reporta exactitud"),
        },
        "limitations": [
            "Una PWM que predice sitios no demuestra unión in vivo.",
            "Una clase TREEMM no es un operador ni un nombre de TF.",
            "El contexto de operón es apoyo, no una prueba de regulación.",
            "El FDR es BH por clase entre TF con PWM; no cubre todo el "
            "espacio de motivos.",
            "Una misma PWM puede explicar varias clases; el margen AUC "
            "marca ambigüedad en vez de elegir en silencio.",
            "Sin secuencias de promotor no se evalúa PWM y la clase queda "
            "not_checked.",
            "Una PWM de familia es un prior compartido: no identifica al TF "
            "dentro de la familia y su score está penalizado y acotado por "
            "debajo de una PWM exacta.",
        ],
    }
    if not de_novo_rows:
        warnings.append(
            "sin de_novo_tfbs.tsv para el genoma; no hay clases que asignar")
        summary["n_not_checked"] = 0
        return {"rows": [], "summary": summary, "available": False,
                "n_assigned": 0, "n_assigned_family": 0,
                "n_assigned_total": 0, "n_not_checked": 0,
                "warnings": warnings}
    if not promoter_rows:
        warnings.append(
            "sin promoter_candidates.tsv; solo se usan las ventanas de "
            "de_novo_tfbs y no hay fondo para estimar enriquecimiento")
    # Clases por operón. Un operón con dos clases es un conflicto explícito:
    # se excluye de ambas para no inventar una pertenencia.
    class_by_operon: dict[str, str] = {}
    conflicts: set[str] = set()
    for row in de_novo_rows:
        operon = _clean(row.get("operon_id"))
        motif_class = _clean(row.get("motif_class"))
        if not operon or not motif_class:
            continue
        previous = class_by_operon.get(operon)
        if previous and previous != motif_class:
            conflicts.add(operon)
        else:
            class_by_operon[operon] = motif_class
    for operon in conflicts:
        class_by_operon.pop(operon, None)
    if conflicts:
        warnings.append(f"{len(conflicts)} operones con más de una clase; "
                        "se excluyen de la asignación")
    classes = sorted({motif_class for motif_class in class_by_operon.values()})
    summary["n_classes"] = len(classes)
    if not classes:
        warnings.append("de_novo_tfbs.tsv no contiene clases de motivo")
        return {"rows": [], "summary": summary, "available": False,
                "n_assigned": 0, "n_assigned_family": 0,
                "n_assigned_total": 0, "n_not_checked": 0,
                "warnings": warnings}
    records = _merge_records(promoter_rows, de_novo_rows, class_by_operon)
    sequence_source = _attach_sequences(records, promoter_path, data_root,
                                        genome, params["window"], warnings)
    summary["sources"]["sequences"] = sequence_source
    summary["n_promoters_with_sequence"] = sum(
        1 for record in records if record.get("seq"))
    if not summary["n_promoters_with_sequence"]:
        # Sin secuencia no hay PWM: todas las clases quedan not_checked.
        rows = [{
            "genome": genome, "motif_class": motif_class, "tf": "",
            "score": "",
            "evidence": ("sin secuencia de promotor evaluable; no se inventa "
                         "un TF; no demuestra unión in vivo"),
            "claim_level": CLAIM_LEVEL, "status": NOT_CHECKED,
        } for motif_class in classes]
        summary["classes"] = [{
            "motif_class": motif_class,
            "n_promoters": sum(1 for record in records
                               if record.get("motif_class") == motif_class),
            "n_evaluated": 0, "status": NOT_CHECKED, "branch": "none",
            "tf": "", "score": None, "family": "", "pwm_donor": "",
            "pwm_transfer": "", "best": [],
            "evidence": rows[index]["evidence"],
        } for index, motif_class in enumerate(classes)]
        summary["n_not_checked"] = len(rows)
        summary["warnings"] = warnings
        return {"rows": rows, "summary": summary, "available": True,
                "n_assigned": 0, "n_assigned_family": 0,
                "n_assigned_total": 0, "n_not_checked": len(rows),
                "warnings": warnings}
    class_operons: dict[str, set[str]] = defaultdict(set)
    for operon, motif_class in class_by_operon.items():
        class_operons[motif_class].add(operon)
    # Solo se evalúan clases con tamaño mínimo; las demás no se fuerzan.
    evaluable_classes = [motif_class for motif_class in classes
                         if len(class_operons[motif_class]) >= params[
                             "min_class_size"]]
    for motif_class in classes:
        if motif_class not in evaluable_classes:
            warnings.append(
                f"{motif_class}: {len(class_operons[motif_class])} promotores "
                f"< min_class_size={params['min_class_size']}")
    # Secuencias evaluables: mismas posiciones para todas las PWMs. El fondo
    # incluye promotores sin clase (si los hay) y las demás clases.
    min_sequence = 20
    evaluated_records = [record for record in records
                         if len(record.get("seq") or "") >= min_sequence]
    evaluated_operons = {record["operon_id"] for record in evaluated_records}
    if not evaluated_operons:
        warnings.append("sin promotores evaluables para las clases")
    length = min((len(record["seq"]) for record in evaluated_records),
                 default=0)
    length = min(params["window"], length)
    pwm_sources = _find_tf_pwm_sources(data_root, genome)
    pwms = _load_pwm_sources(pwm_sources)
    summary["n_pwm_library"] = len(pwms)
    summary["sources"]["tf_pwm_sources"] = [str(path) for path in pwm_sources]
    inventory, inventory_path, inventory_available = _load_tf_inventory(
        data_root, genome)
    summary["sources"]["tf_candidates"] = str(inventory_path)
    if not inventory_available:
        inventory = _inventory_from_pwms(pwms)
        warnings.append(
            "sin tf_candidates.tsv: se usan solo nombres de PWM; no hay "
            "DBD, familia ni contexto de operón")
    summary["n_tf_inventory"] = len(inventory)
    # Inventario de referencia (K-12) solo para etiquetar la familia del TF
    # donante de cada PWM global; no aporta TFs al genoma consultado.
    reference_inventory: dict[str, dict[str, Any]] = {}
    reference_path, reference_available = Path(""), False
    if params["use_family_pwm"]:
        reference_inventory, reference_path, reference_available = \
            _load_tf_inventory(data_root, "ecoli_k12")
        summary["sources"]["reference_tf_candidates"] = (
            str(reference_path) if reference_available else "")
    # TFs del inventario que están en el operón (co-ocurrencia).
    tfs_by_operon: dict[str, list[str]] = defaultdict(list)
    for record in inventory.values():
        operon = record.get("context_operon", "")
        if operon:
            tfs_by_operon[operon].append(record["tf"])
    for record in inventory.values():
        others = [name for name in tfs_by_operon.get(
            record.get("context_operon", ""), []) if name != record["tf"]]
        record["operon_other_tfs"] = others
    if not pwms:
        warnings.append("sin tf_pwms.tsv: no se puede evaluar la rama PWM")
    # Familias DBD de las PWMs donantes. El inventario del genoma resuelve
    # nombres propios; el de referencia etiqueta PWMs globales de otra especie.
    family_pwms = _family_pwm_index(pwms, inventory, reference_inventory)
    summary["n_family_pwms"] = sum(len(items) for items in family_pwms.values())
    family_targets: list[tuple[str, dict[str, Any], str]] = []
    for key, record in inventory.items():
        if not params["use_family_pwm"] or key in pwms:
            continue
        family = _family_label(record)
        if family and family_pwms.get(family):
            family_targets.append((key, record, family))
    summary["n_tf_with_family_pwm"] = len(family_targets)
    # Matriz de secuencias (una vez).
    ordered_records = evaluated_records
    if not ordered_records or length < 2:
        evaluated_operons = set()
        codes = np.zeros((0, 2), dtype=np.int8)
        reversed_codes = codes
    else:
        codes = _encode([record["seq"] for record in ordered_records], length)
        reversed_codes = _reverse_complement_codes(codes)
    # Se evalúa cada PWM una sola vez: sirve como PWM exacta de su TF y como
    # donante familiar de otros TFs. No se escanea dos veces la misma matriz.
    needed: set[str] = set()
    if inventory_available:
        needed.update(key for key in pwms if key in inventory)
    else:
        needed.update(pwms)
    for _key, _record, family in family_targets:
        for donor in family_pwms.get(family, []):
            needed.add(str(donor["tf"]).casefold())
    pwm_scores: dict[str, dict[str, Any]] = {}
    for key in sorted(needed):
        pwm = pwms.get(key)
        if pwm is None or pwm["width"] > length:
            continue
        best = np.maximum(_best_scores(codes, pwm["matrix"]),
                          _best_scores(reversed_codes, pwm["matrix"]))
        rng = np.random.default_rng(params["seed"])
        sample_size = min(NULL_MAX_SEQUENCES, len(codes))
        indices = np.linspace(0, len(codes) - 1,
                              num=sample_size).astype(int) if sample_size else \
            np.array([], dtype=int)
        threshold = _null_threshold(codes, pwm["matrix"], rng,
                                    params["null_replicates"], indices) \
            if sample_size else float("nan")
        pwm_scores[key] = {"scores": best, "threshold": threshold}
    # Rama exacta: solo TFs del inventario con PWM propia. Si no hay
    # inventario, los nombres de la biblioteca actúan como TFs.
    tf_candidates: list[dict[str, Any]] = []
    for key in sorted(pwm_scores):
        if inventory_available:
            record = inventory.get(key)
            if record is None:
                continue
        else:
            display = pwms[key]["tf"]
            record = _inventory_from_pwms({display: pwms[key]})[key]
        tf_candidates.append({
            "tf": record["tf"],
            "record": record,
            "scores": pwm_scores[key]["scores"],
            "threshold": pwm_scores[key]["threshold"],
            "records": ordered_records,
        })
    summary["n_tf_with_pwm"] = len(tf_candidates)
    # Rama familiar: TFs sin PWM exacta cuya familia sí tiene donante.
    family_candidates: list[dict[str, Any]] = []
    for _key, record, family in family_targets:
        for donor in family_pwms.get(family, []):
            donor_key = str(donor["tf"]).casefold()
            if donor_key not in pwm_scores:
                continue
            family_candidates.append({
                "tf": record["tf"],
                "record": record,
                "family": family,
                "donor": donor["tf"],
                "donor_key": donor_key,
                "pwm_source": donor.get("source", ""),
                "scores": pwm_scores[donor_key]["scores"],
                "threshold": pwm_scores[donor_key]["threshold"],
                "records": ordered_records,
            })
    summary["n_family_candidates"] = len(family_candidates)
    # La misma lista de candidatos se evalúa para cada clase; las máscaras se
    # construyen con los registros ordenados una sola vez.
    rows, summary_classes = _class_rows(
        genome, classes, class_operons, evaluated_operons, tf_candidates,
        family_candidates, params)
    assigned = sum(1 for row in rows if row["status"] == ASSIGNED)
    assigned_family = sum(1 for row in rows
                          if row["status"] == ASSIGNED_FAMILY)
    summary["classes"] = summary_classes
    summary["n_assigned"] = assigned
    summary["n_assigned_family"] = assigned_family
    summary["n_assigned_total"] = assigned + assigned_family
    summary["n_not_checked"] = len(rows) - assigned - assigned_family
    summary["warnings"] = list(dict.fromkeys(warnings))
    return {"rows": rows, "summary": summary, "available": True,
            "n_assigned": assigned, "n_assigned_family": assigned_family,
            "n_assigned_total": assigned + assigned_family,
            "n_not_checked": len(rows) - assigned - assigned_family,
            "warnings": summary["warnings"]}


def status_fn(data_root: Path) -> ModuleStatus:
    data_root = Path(data_root)
    inventory = data_root / "tf_candidates"
    pwm_sources = _find_tf_pwm_sources(data_root)
    prodoric = (data_root / "regulatory" / "external" / "prodoric" /
                "pwms")
    prodoric_available = prodoric.is_dir() and any(prodoric.glob("*.tsv"))
    available = inventory.exists() or bool(pwm_sources) or prodoric_available
    reasons = () if available else (
        "faltan data/tf_candidates y las tablas de PWMs "
        "(RegulonDB/PRODORIC)",)
    return ModuleStatus(available, reasons=reasons, detail={
        "tf_candidates": inventory.exists(),
        "tf_pwms": bool(pwm_sources),
        "tf_pwm_sources": [str(path) for path in pwm_sources],
        "prodoric": prodoric_available,
        "inputs": "de_novo_tfbs + promoter_candidates por genoma",
    })


@credit("SRC:treemm", role="motivos de entrada")
def run_fn(ctx: RunContext, genome: str = "") -> ModuleResult:
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Falta genoma.")
    config = ctx.config or {}
    params = {key: config.get(key, value) for key, value in DEFAULTS.items()}
    try:
        result = build(ctx.data_root, ctx.out_root, genome, **params)
    except Exception as exc:  # noqa: BLE001 - la GUI recibe el error
        return ModuleResult(MODULE_ID, False, error=str(exc))
    table = ctx.out_root / MODULE_ID / genome / "motif_tf_assignment.tsv"
    summary_path = ctx.out_root / MODULE_ID / genome / "summary.json"
    _write_tsv(table, result["rows"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2),
        encoding="utf-8")
    warnings = tuple(result.get("warnings") or ())
    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table, "summary": summary_path},
        metrics={
            "n_classes": result["summary"]["n_classes"],
            "n_assigned": result["n_assigned"],
            "n_assigned_family": result.get("n_assigned_family", 0),
            "n_assigned_total": result.get("n_assigned_total",
                                          result["n_assigned"]),
            "n_not_checked": result["n_not_checked"],
            "n_tf_with_pwm": result["summary"]["n_tf_with_pwm"],
            "n_tf_with_family_pwm": result["summary"].get(
                "n_tf_with_family_pwm", 0),
        },
        warnings=warnings)


def _selftest_fixture(root: Path) -> tuple[Path, Path]:
    """Fixture sintético: PWM exacta, PWM familiar y clase sin señal."""
    import random

    data = root / "data"
    out = root / "out"
    rng = random.Random(17)
    motif = "ACGTACGTAC"
    family_motif = "TTGACATATA"
    bases = "ACGT"

    def random_sequence(length: int = 100) -> str:
        return "".join(rng.choice(bases) for _ in range(length))

    def planted_sequence(seed_motif: str) -> str:
        sequence = list(random_sequence(100))
        sequence[20:20 + len(seed_motif)] = seed_motif
        return "".join(sequence)

    def matrix_for(seed_motif: str) -> list[list[float]]:
        matrix = []
        for base in seed_motif:
            row = [-0.5, -0.5, -0.5, -0.5]
            row[bases.index(base)] = 2.0
            matrix.append(row)
        return matrix

    rows: list[dict[str, str]] = []
    de_novo: list[dict[str, str]] = []
    for index in range(8):
        operon = f"g:c:{index + 1}:+"
        rows.append({"genome": "g", "operon_id": operon, "contig": "c",
                     "strand": "1", "tss": str(index + 1),
                     "window_start": "1", "window_end": "100",
                     "window_seq": planted_sequence(motif),
                     "treemm_motif": "treemm:0"})
        de_novo.append({"genome": "g", "operon_id": operon,
                        "motif_class": "treemm:0"})
    for index in range(8):
        operon = f"g:c:{index + 101}:+"
        rows.append({"genome": "g", "operon_id": operon, "contig": "c",
                     "strand": "1", "tss": str(index + 101),
                     "window_start": "1", "window_end": "100",
                     "window_seq": random_sequence(), "treemm_motif": "treemm:1"})
        de_novo.append({"genome": "g", "operon_id": operon,
                        "motif_class": "treemm:1"})
    for index in range(8):
        operon = f"g:c:{index + 201}:+"
        rows.append({"genome": "g", "operon_id": operon, "contig": "c",
                     "strand": "1", "tss": str(index + 201),
                     "window_start": "1", "window_end": "100",
                     "window_seq": planted_sequence(family_motif),
                     "treemm_motif": "treemm:2"})
        de_novo.append({"genome": "g", "operon_id": operon,
                        "motif_class": "treemm:2"})
    for index in range(24):
        operon = f"g:c:{index + 1001}:+"
        rows.append({"genome": "g", "operon_id": operon, "contig": "c",
                     "strand": "1", "tss": str(index + 1001),
                     "window_start": "1", "window_end": "100",
                     "window_seq": random_sequence(), "treemm_motif": ""})
    promoter_dir = out / "sigma_general" / "g"
    promoter_dir.mkdir(parents=True, exist_ok=True)
    _write_rows(promoter_dir / "promoter_candidates.tsv", rows)
    de_novo_dir = out / "de_novo_tfbs" / "g"
    de_novo_dir.mkdir(parents=True, exist_ok=True)
    _write_rows(de_novo_dir / "de_novo_tfbs.tsv", de_novo)
    inventory_dir = data / "tf_candidates" / "g"
    inventory_dir.mkdir(parents=True, exist_ok=True)
    _write_rows(inventory_dir / "tf_candidates.tsv", [{
        "genome": "g", "protein_id": "P1", "gene": "TFX",
        "tf_candidate": "yes", "status": "candidate", "hmm_dbd": "HTH_1",
        "tf_family": "lysr", "architecture": "tf_like",
        "diamond_tf": "yes", "context_operon": "g:c:1:+",
    }, {
        "genome": "g", "protein_id": "P2", "gene": "TFY",
        "tf_candidate": "yes", "status": "candidate", "hmm_dbd": "HTH_3",
        "tf_family": "other", "architecture": "tf_like",
        "diamond_tf": "yes", "context_operon": "g:c:101:+",
    }, {
        "genome": "g", "protein_id": "P3", "gene": "TFF",
        "tf_candidate": "yes", "status": "candidate",
        "hmm_dbd": "LysR_substrate", "tf_family": "other",
        "architecture": "tf_like", "diamond_tf": "yes",
        "context_operon": "g:c:201:+",
    }])
    # Inventario de referencia: etiqueta la familia del donante DONOR.
    reference_dir = data / "tf_candidates" / "ecoli_k12"
    reference_dir.mkdir(parents=True, exist_ok=True)
    _write_rows(reference_dir / "tf_candidates.tsv", [{
        "genome": "ecoli_k12", "protein_id": "R1", "gene": "DONOR",
        "tf_candidate": "yes", "status": "candidate",
        "hmm_dbd": "LysR_substrate", "tf_family": "other",
        "architecture": "tf_like", "diamond_tf": "yes",
        "context_operon": "",
    }])
    pwm_dir = data / "regulondb" / "gt"
    pwm_dir.mkdir(parents=True, exist_ok=True)
    _write_rows(pwm_dir / "tf_pwms.tsv", [{
        "tf": "TFX", "n_sites": "8", "width": str(len(motif)),
        "consensus": motif, "info_bits": "20.0",
        "pwm": json.dumps(matrix_for(motif)),
    }, {
        "tf": "DONOR", "n_sites": "8", "width": str(len(family_motif)),
        "consensus": family_motif, "info_bits": "20.0",
        "pwm": json.dumps(matrix_for(family_motif)),
    }])
    return data, out


def _write_rows(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def selftest_fn() -> str:
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        data, out = _selftest_fixture(Path(tmp))
        result = build(data, out, "g")
        assert result["n_assigned"] == 1, result["summary"]["classes"]
        assert result["n_assigned_family"] == 1, result["summary"]["classes"]
        by_status = {row["motif_class"]: row for row in result["rows"]}
        assert by_status["treemm:0"]["tf"] == "TFX"
        assert by_status["treemm:0"]["status"] == ASSIGNED
        assert by_status["treemm:2"]["tf"] == "TFF"
        assert by_status["treemm:2"]["status"] == ASSIGNED_FAMILY
        assert "pwm_transfer=family:LysR" in by_status["treemm:2"]["evidence"]
        assert all(row["claim_level"] == CLAIM_LEVEL
                   for row in result["rows"])
        assert any(row["status"] == NOT_CHECKED for row in result["rows"])
    return ("motif_tf_assignment OK: PWM exacta asigna TFX; PWM familiar "
            "asigna TFF como prior débil; clase sin señal queda not_checked")


MODULE = Module(
    id=MODULE_ID,
    name="Asignación suave de motivos a TF",
    summary=("Asigna clases de motivo de de_novo_tfbs a TF candidatos con "
             "PWM, DBD y contexto de operón; incluye transferencia débil por "
             "PWM de familia; soft_assignment, sin regulón documentado."),
    order=48, category="regulación", scope="species", modes=("species",),
    version=VERSION, requires=("numpy",), experimental=True,
    consumes=("de_novo_tfbs", "promoter_candidates", "tf_candidates"),
    produces=("motif_tf_assignment",),
    options=(
        Option("max_fdr", "FDR máximo (BH por clase)", "float",
               DEFAULTS["max_fdr"], min=0.0, max=1.0, step=0.01,
               advanced=True),
        Option("min_auc", "AUC mínima", "float", DEFAULTS["min_auc"],
               min=0.5, max=1.0, step=0.01, advanced=True),
        Option("min_coverage", "Cobertura mínima de la clase", "float",
               DEFAULTS["min_coverage"], min=0.0, max=1.0, step=0.01,
               advanced=True),
        Option("min_margin", "Margen AUC sobre el segundo TF", "float",
               DEFAULTS["min_margin"], min=0.0, max=0.5, step=0.01,
               advanced=True),
        Option("null_replicates", "Réplicas nulas de PWM", "int",
               DEFAULTS["null_replicates"], min=1, max=10, advanced=True),
        Option("seed", "Semilla", "int", DEFAULTS["seed"],
               min=0, max=2_147_483_647, advanced=True),
        Option("window", "Ventana terminal (pb)", "int", DEFAULTS["window"],
               min=20, max=300, advanced=True),
        Option("min_class_size", "Promotores mínimos por clase", "int",
               DEFAULTS["min_class_size"], min=2, max=1000, advanced=True),
        Option("use_family_pwm", "Usar PWM de familia como prior débil",
               "bool", DEFAULTS["use_family_pwm"], advanced=True,
               help=("Si el TF no tiene PWM exacta, usa una PWM de su familia "
                     "DBD; la fila queda assigned_candidate_family.")),
        Option("family_penalty", "Penalización de la PWM familiar", "float",
               DEFAULTS["family_penalty"], min=0.0, max=1.0, step=0.05,
               advanced=True, depends_on="use_family_pwm"),
    ),
    docs="modules/motif_tf_assignment/README.md", input_kind="genome",
                                      deliverable="motif_tf_assignment",
    run_label="Asignar motivos a TF", run_fn=run_fn,
    selftest_fn=selftest_fn, status_fn=status_fn,
)
