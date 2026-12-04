"""Adaptador de fpocket: ejecuta/parsea pockets y sus descriptores.

No integra fpocket al scoring de función. Solo expone cavidades geométricas
con volumen, druggability, SASA e hidrofobicidad para la capa de evidencia.
"""
from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

CANDIDATES = (
    Path.home() / ".local/bin/fpocket",
    Path("/usr/local/bin/fpocket"),
    Path("/usr/bin/fpocket"),
)
_FIELD = re.compile(r"^\s*([^:]+?)\s*:\s*(.*)$")


def find_fpocket() -> str | None:
    for p in CANDIDATES:
        if p.exists() and p.is_file():
            return str(p)
    return shutil.which("fpocket")


def _num(value: str):
    try:
        return float(value.strip().replace(",", "."))
    except (TypeError, ValueError):
        return None


def parse_info(text: str) -> list[dict]:
    """Convierte `<stem>_info.txt` en pockets estructurados."""
    pockets = []
    cur = None
    for line in text.splitlines():
        m = re.match(r"^\s*Pocket\s+(\d+)\s*:\s*$", line)
        if m:
            if cur is not None:
                pockets.append(cur)
            cur = {"pocket_id": int(m.group(1))}
            continue
        if cur is None:
            continue
        f = _FIELD.match(line)
        if not f:
            continue
        key, val = f.group(1).strip().lower(), f.group(2).strip()
        mapping = {
            "score": "score",
            "druggability score": "druggability",
            "number of alpha spheres": "alpha_spheres",
            "total sasa": "sasa_total",
            "polar sasa": "sasa_polar",
            "apolar sasa": "sasa_apolar",
            "volume": "volume",
            "mean local hydrophobic density": "hydrophobic_density",
            "mean alpha sphere radius": "alpha_radius",
            "mean alp. sph. solvent access": "solvent_access",
            "apolar alpha sphere proportion": "apolar_proportion",
            "hydrophobicity score": "hydrophobicity",
            "volume score": "volume_score",
            "polarity score": "polarity",
            "charge score": "charge",
            "proportion of polar atoms": "polar_atom_pct",
            "alpha sphere density": "alpha_density",
            "flexibility": "flexibility",
        }
        out = mapping.get(key)
        if out:
            cur[out] = int(val) if out in {"alpha_spheres"} and val.isdigit() else _num(val)
    if cur is not None:
        pockets.append(cur)
    return pockets


def parse_pocket_atoms(path: Path) -> list[str]:
    """Residuos contactados por una cavidad fpocket (pocketN_atm.pdb)."""
    out: list[str] = []
    if not path.exists():
        return out
    for line in path.read_text(errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            resname = line[17:20].strip()
            chain = line[21:22].strip() or "-"
            resseq = line[22:26].strip()
        except Exception:
            continue
        key = f"{resname}{resseq}:{chain}"
        if key not in out:
            out.append(key)
    return out


def run_fpocket(pdb: Path, outdir: Path, timeout: int = 120) -> dict:
    """Ejecuta fpocket y devuelve pockets + salida cruda.

    fpocket escribe ``<stem>_out`` en el cwd; se usa un directorio dedicado.
    """
    pdb = Path(pdb)
    exe = find_fpocket()
    if not exe:
        return {"pockets": [], "error": "fpocket no instalado", "outdir": str(outdir)}
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    local = outdir / pdb.name
    shutil.copy2(pdb, local)
    try:
        r = subprocess.run([exe, "-f", local.name], cwd=outdir,
                           capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {"pockets": [], "error": "timeout", "outdir": str(outdir)}
    stem = pdb.stem
    info = outdir / f"{stem}_out" / f"{stem}_info.txt"
    if r.returncode != 0 or not info.exists():
        return {"pockets": [], "error": (r.stderr or r.stdout)[-300:],
                "outdir": str(outdir)}
    pockets = parse_info(info.read_text(errors="replace"))
    pdir = outdir / f"{stem}_out" / "pockets"
    for p in pockets:
        p["residues"] = parse_pocket_atoms(pdir / f"pocket{p['pocket_id']}_atm.pdb")
    return {"pockets": pockets, "error": "", "outdir": str(outdir / f"{stem}_out")}
