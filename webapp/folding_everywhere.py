"""ESMFold1 local en CPU vía Folding Everywhere (opcional).

No importa torch ni fair-esm: ejecuta el binario Rust ``fold`` sobre los pesos
``pytorch_model.bin`` de ``facebook/esmfold_v1``. El objetivo es permitir
plegar proteínas de 50–400 aa en equipos sin GPU, con caché y límites claros.

El binario y los pesos NO se versionan ni se redistribuyen:
``.scratch/folding-everywhere/``. Los pesos son de Meta/ESM y tienen sus
propias condiciones de uso (no comerciales).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BASE = PROJECT_ROOT / ".scratch" / "folding-everywhere"
DEFAULT_OUT = PROJECT_ROOT / "out_fl" / "esmfold_cpu"

BINARY_URL = ("https://raw.githubusercontent.com/lingxusb/folding-everywhere/"
              "main/dist/linux-x86_64/fold")
BINARY_SHA256 = "76af7addeb3608b8644c97cad9af5a7618a455179a1839102d949d899a00f571"
WEIGHTS_URL = "https://huggingface.co/facebook/esmfold_v1/resolve/main/pytorch_model.bin"
WEIGHTS_SIZE = 8442062570
REPO_URL = "https://github.com/lingxusb/folding-everywhere"
WEIGHTS_HOME = "https://huggingface.co/facebook/esmfold_v1"
INSTALL_SCRIPT = PROJECT_ROOT / "scripts" / "install_folding_everywhere.sh"

MIN_LEN = 50
MAX_LEN = 400
INTERACTIVE_LEN = 200
AA = set("ACDEFGHIKLMNPQRSTVWY")
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5,
    "Q": -3.5, "E": -3.5, "G": -0.4, "H": -3.2, "I": 4.5,
    "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8, "P": -1.6,
    "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
TERMS_VERSION = "esmfold1-folding-everywhere-2026-12"

TERMS_TEXT = (
    "ESMFold1 usa los pesos publicados por Meta AI / ESM (facebook/esmfold_v1). "
    "Los pesos tienen condiciones de uso propias, incluido uso no comercial; "
    "no se redistribuyen. El código de Folding Everywhere es MIT. Las "
    "predicciones son hipótesis computacionales, no estructuras experimentales."
)


@dataclass(frozen=True)
class FoldInstall:
    """Estado de la instalación local del backend."""

    base: Path
    binary: Path
    weights: Path
    binary_ok: bool
    weights_ok: bool
    binary_size: int
    weights_size: int

    @property
    def available(self) -> bool:
        return self.binary_ok and self.weights_ok

    @property
    def missing(self) -> list[str]:
        missing: list[str] = []
        if not self.binary_ok:
            missing.append("binario fold")
        if not self.weights_ok:
            missing.append("pesos ESMFold1 (~8,4 GB)")
        return missing

    def as_dict(self) -> dict[str, Any]:
        return {
            "base": str(self.base), "binary": str(self.binary),
            "weights": str(self.weights), "available": self.available,
            "binary_ok": self.binary_ok, "weights_ok": self.weights_ok,
            "binary_size": self.binary_size,
            "weights_size": self.weights_size,
            "missing": self.missing,
        }


def install_state(base: str | Path | None = None) -> FoldInstall:
    """Comprueba binario y pesos sin ejecutarlos."""
    root = Path(base or DEFAULT_BASE)
    binary = root / "fold"
    weights = root / "weights" / "pytorch_model.bin"
    bsize = binary.stat().st_size if binary.is_file() else 0
    wsize = weights.stat().st_size if weights.is_file() else 0
    return FoldInstall(
        base=root, binary=binary, weights=weights,
        binary_ok=bool(bsize),
        weights_ok=wsize >= WEIGHTS_SIZE * 0.95,
        binary_size=bsize, weights_size=wsize)


def installer_command(*, yes: bool = True) -> list[str]:
    """Comando del instalador; ``yes`` evita repetir la confirmación ya aceptada."""
    command = ["bash", str(INSTALL_SCRIPT)]
    return command + ["--yes"] if yes else command


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:20]


def clean_sequence(sequence: str) -> str:
    return "".join(ch for ch in str(sequence or "").upper()
                   if ch.isalpha() and ch.isascii()).replace("U", "C")


def validate_sequence(sequence: str) -> tuple[str, str | None]:
    """Normaliza y valida una secuencia para ESMFold1 (50–400 aa)."""
    seq = clean_sequence(sequence)
    if not seq:
        return "", "La secuencia está vacía."
    bad = sorted(set(seq) - AA)
    if bad:
        return seq, ("Aminoácidos no estándar: " + ", ".join(bad)
                     + ". Usa solo las 20 letras.")
    if len(seq) < MIN_LEN:
        return seq, f"Secuencia demasiado corta ({len(seq)} aa); mínimo {MIN_LEN}."
    if len(seq) > MAX_LEN:
        return seq, (f"Secuencia demasiado larga ({len(seq)} aa); máximo "
                     f"{MAX_LEN} para este backend CPU.")
    return seq, None


def fasta_sequences(text: str) -> list[tuple[str, str]]:
    """Lee todas las secuencias FASTA de un texto (nombre, secuencia)."""
    rows: list[tuple[str, str]] = []
    name = ""
    seq: list[str] = []
    for line in str(text or "").splitlines():
        line = line.strip()
        if not line or line.startswith(";"):
            continue
        if line.startswith(">"):
            if name and seq:
                rows.append((name, "".join(seq)))
            name = line[1:].strip().split()[0] or f"seq{len(rows) + 1}"
            seq = []
        else:
            seq.append("".join(ch for ch in line if ch.isalpha()))
    if name and seq:
        rows.append((name, "".join(seq)))
    return rows


def estimate_minutes(length: int) -> float:
    """Estimación orientativa basada en 98 aa ≈ 12,8 min en 4 núcleos.

    El coste de ESMFold crece de forma superlineal; usamos una aproximación
    cuadrática para no prometer tiempos optimistas.
    """
    return round(12.8 * (max(int(length), 1) / 98.0) ** 2, 1)


def aa_analysis(sequence: str) -> dict[str, Any]:
    """Análisis local de aminoácidos (sin red ni estructura)."""
    seq, error = validate_sequence(sequence)
    if error:
        raise ValueError(error)
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    analysis = ProteinAnalysis(seq)
    counts = {aa: seq.count(aa) for aa in sorted(AA)}
    return {
        "sequence": seq,
        "length": len(seq),
        "mw_kda": round(analysis.molecular_weight() / 1000.0, 2),
        "pI": round(analysis.isoelectric_point(), 2),
        "gravy": round(analysis.gravy(), 3),
        "aromaticity": round(analysis.aromaticity(), 3),
        "instability": round(analysis.instability_index(), 2),
        "charge_ph7": round(analysis.charge_at_pH(7.0), 2),
        "positive": seq.count("K") + seq.count("R") + seq.count("H"),
        "negative": seq.count("D") + seq.count("E"),
        "composition": counts,
        "hydrophobicity": [KD.get(aa, 0.0) for aa in seq],
    }


def pdb_metrics(pdb_text: str) -> dict[str, Any]:
    """Extrae pLDDT por residuo y media del PDB (B-factor)."""
    residues: dict[int, dict[str, Any]] = {}
    atom_count = 0
    for line in str(pdb_text or "").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        atom_count += 1
        if line.startswith("HETATM"):
            continue
        try:
            resnum = int(line[22:26])
            b = float(line[60:66])
        except (ValueError, IndexError):
            continue
        aa = line[17:20].strip()
        if line[12:16].strip() == "CA":
            residues[resnum] = {"resnum": resnum, "aa": aa,
                                "plddt": round(b, 2)}
    plddts = [r["plddt"] for r in residues.values()]
    return {
        "atoms": atom_count,
        "residues": len(residues),
        "plddt_mean": round(sum(plddts) / len(plddts), 2) if plddts else None,
        "per_residue": [residues[k] for k in sorted(residues)],
    }


def parse_fold_output(text: str) -> dict[str, Any]:
    """Lee la línea de resumen que imprime el CLI ``fold``."""
    match = re.search(
        r"protein:\s*L=(\d+)\s+time=([\d.]+)s\s+plddt_mean=([\d.]+)"
        r"(?:\s+ptm=([\d.]+))?", str(text or ""))
    if not match:
        return {}
    out: dict[str, Any] = {
        "length": int(match.group(1)),
        "seconds": float(match.group(2)),
        "plddt": float(match.group(3)),
    }
    if match.group(4) is not None:
        out["ptm"] = float(match.group(4))
    return out


def terms_path(out_root: str | Path) -> Path:
    return Path(out_root) / "licenses" / "folding_everywhere.json"


def terms_accepted(out_root: str | Path) -> bool:
    try:
        data = json.loads(terms_path(out_root).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return (isinstance(data, dict)
            and data.get("terms_version") == TERMS_VERSION
            and bool(data.get("accepted_at")))


def record_terms(out_root: str | Path, *, user: str = "") -> dict[str, Any]:
    record = {
        "provider": "Folding Everywhere",
        "model": "ESMFold1",
        "terms_version": TERMS_VERSION,
        "terms_text": TERMS_TEXT,
        "accepted_at": datetime.now(timezone.utc).isoformat(),
        "user": str(user or ""),
    }
    path = terms_path(out_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, ensure_ascii=False, indent=2),
                    encoding="utf-8")
    return record


def cache_dir(out_root: str | Path, sequence: str) -> Path:
    return Path(out_root) / _sha(sequence)


def fold_sequence(sequence: str, *, out_root: str | Path = DEFAULT_OUT,
                  name: str = "protein", install: FoldInstall | None = None,
                  base: str | Path | None = None,
                  timeout: int | None = None,
                  force: bool = False) -> dict[str, Any]:
    """Pliega una secuencia con el CLI ``fold`` y cachea el resultado."""
    seq, error = validate_sequence(sequence)
    if error:
        return {"ok": False, "error": error}
    state = install or install_state(base)
    if not state.available:
        return {"ok": False, "error": "Falta la instalación local: "
                + ", ".join(state.missing), "missing": state.missing}
    folder = cache_dir(out_root, seq)
    result_path = folder / "result.json"
    if result_path.is_file() and not force:
        try:
            cached = json.loads(result_path.read_text(encoding="utf-8"))
            if cached.get("ok"):
                cached["cached"] = True
                return cached
        except (OSError, ValueError):
            pass
    folder.mkdir(parents=True, exist_ok=True)
    pdb_path = folder / "model.pdb"
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(name or "protein"))[:45] or "protein"
    env = dict(os.environ)
    env["ESMFOLD_WEIGHTS"] = str(state.weights)
    if timeout is None:
        timeout = max(900, int(estimate_minutes(len(seq)) * 60 * 2.5))
    try:
        proc = subprocess.run(
            [str(state.binary), "--seq", seq, "--name", safe,
             "-o", str(pdb_path)],
            cwd=str(PROJECT_ROOT), env=env, text=True,
            capture_output=True, timeout=timeout, check=False)
    except subprocess.TimeoutExpired:
        return {"ok": False, "error": f"Tiempo agotado tras {timeout} s."}
    except OSError as exc:
        return {"ok": False, "error": f"No se pudo ejecutar fold: {exc}"}
    output = (proc.stdout or "") + "\n" + (proc.stderr or "")
    if proc.returncode != 0 or not pdb_path.is_file():
        return {"ok": False, "error": "fold falló.",
                "returncode": proc.returncode, "output": output[-4000:]}
    pdb_text = pdb_path.read_text(encoding="utf-8", errors="replace")
    metrics = pdb_metrics(pdb_text)
    parsed = parse_fold_output(output)
    result = {
        "ok": True,
        "provider": "Folding Everywhere",
        "model": "ESMFold1",
        "sequence": seq,
        "length": len(seq),
        "name": safe,
        "pdb": str(pdb_path),
        "plddt": parsed.get("plddt", metrics.get("plddt_mean")),
        "ptm": parsed.get("ptm"),
        "seconds": parsed.get("seconds"),
        "per_residue": metrics["per_residue"],
        "atoms": metrics["atoms"],
        "cached": False,
        "output": output[-4000:],
        "created_at": datetime.now(timezone.utc).isoformat(),
    }
    result_path.write_text(json.dumps(result, ensure_ascii=False, indent=2),
                           encoding="utf-8")
    return result


__all__ = [
    "AA", "BINARY_SHA256", "BINARY_URL", "DEFAULT_BASE", "DEFAULT_OUT",
    "FoldInstall", "INSTALL_SCRIPT", "INTERACTIVE_LEN", "KD", "MAX_LEN",
    "MIN_LEN", "PROJECT_ROOT", "REPO_URL", "TERMS_TEXT", "TERMS_VERSION",
    "WEIGHTS_HOME", "WEIGHTS_SIZE", "WEIGHTS_URL", "aa_analysis",
    "cache_dir", "clean_sequence", "estimate_minutes", "fasta_sequences",
    "fold_sequence", "install_state", "installer_command", "parse_fold_output",
    "pdb_metrics", "record_terms", "terms_accepted", "terms_path",
    "validate_sequence",
]
