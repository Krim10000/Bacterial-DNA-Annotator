"""Pipeline AlloPred (port Python 3) con API de función.

Uso típico::

    from tools.allopred_py3.run_allopred import run
    result = run(pdb, [(chead, resnum), ...], workdir)

``workdir`` debe poder contener ``<stem>.pdb`` y ``<stem>_out`` (fpocket). Si
``run_fpocket=True`` (por defecto), el PDB se copia y se ejecuta fpocket ahí.
"""
from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from operator import itemgetter

import numpy as np
from prody import ANM, parsePDB, sliceModel

from .nma_methods import GammaResidue, quantify_difference
from .pocket_methods import (count_pockets, dist_to_active, extract_info,
                             extract_pockets, pocket_labels)
from .svm_model import SVMLightRBF

POCKET_INFO = [
    "Score :", "Druggability Score :", "Number of Alpha Spheres :",
    "Total SASA :", "Polar SASA :", "Apolar SASA :", "Volume :",
    "Mean local hydrophobic density :", "Mean alpha sphere radius :",
    "Mean alp. sph. solvent access :", "Apolar alpha sphere proportion :",
    "Hydrophobicity score:", "Volume score:", "Polarity score:",
    "Charge score :", "Proportion of polar atoms:", "Alpha sphere density :",
    "Cent. of mass - Alpha Sphere max dist:", "Flexibility :",
]

SVM_FEATURES = [
    ("Number of Alpha Spheres", "raw"),
    ("E_200", "ranked"),
    ("Score", "raw"),
    ("E_all", "ranked"),
    ("dist_to_active", "raw"),
    ("pocket_size", "raw"),
    ("fpocket_rank", "raw"),
]
SVM_RANGES = {
    "Number of Alpha Spheres": (36.0, 2276.0),
    "Score": (-6.782, 70.118),
    "dist_to_active": (0.1, 110.6),
    "pocket_size": (2.0, 275.0),
    "fpocket_rank": (0.0, 83.0),
}

MODEL_PATH = Path(__file__).with_name("svm_model.txt")


def active_selector(active_residues) -> str:
    parts = [f"(chain {chain} and resnum {int(num)})"
             for chain, num in active_residues]
    return " or ".join(parts)


def _run_fpocket(workdir: Path, stem: str, fpocket_exe: str) -> str:
    exe = shutil.which(fpocket_exe) or fpocket_exe
    proc = subprocess.run([exe, "-f", f"{stem}.pdb"], cwd=workdir,
                          capture_output=True, text=True, timeout=600)
    out = workdir / f"{stem}_out"
    if not out.is_dir():
        return (proc.stderr or proc.stdout or "fpocket no generó salida")[-300:]
    return ""


def _features(records: list[dict]) -> np.ndarray:
    """Vector de 7 features SVM por pocket, con el ranking del original."""
    n = len(records)
    order = list(range(n))

    def raw(name: str) -> dict[int, float]:
        lo, hi = SVM_RANGES[name]
        return {i: round((records[i][name] - lo) / (hi - lo), 4)
                for i in range(n)}

    def ranked(name: str) -> dict[int, float]:
        order.sort(key=lambda i: records[i][name], reverse=True)
        return {index: round((pos + 1) / float(n), 4)
                for pos, index in enumerate(order)}

    values: dict[str, dict[int, float]] = {}
    for name, kind in SVM_FEATURES:
        values[name] = ranked(name) if kind == "ranked" else raw(name)
    matrix = np.zeros((n, len(SVM_FEATURES)))
    for col, (name, _kind) in enumerate(SVM_FEATURES):
        for index in range(n):
            matrix[index, col] = values[name].get(index, 0.0)
    return matrix


def run(pdb_path: Path | str, active_residues, workdir: Path | str,
        model_path: Path | str = MODEL_PATH, spring_frac: float = 1.5,
        nma_cutoff: float = 15.0, fpocket_exe: str = "fpocket",
        run_fpocket: bool = True, max_residues: int = 800,
        max_pockets: int = 40, max_modes: int = 0) -> dict:
    """Ejecuta AlloPred sobre un PDB y devuelve pockets con score y ranking."""
    pdb_path = Path(pdb_path)
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    stem = pdb_path.stem
    local_pdb = workdir / f"{stem}.pdb"
    if pdb_path.resolve() != local_pdb.resolve():
        shutil.copyfile(pdb_path, local_pdb)
    if run_fpocket:
        error = _run_fpocket(workdir, stem, fpocket_exe)
        if error:
            return {"pdb": str(pdb_path), "error": f"fpocket: {error}",
                    "pockets": []}

    out_dir = workdir / f"{stem}_out"
    info_path = out_dir / f"{stem}_info.txt"
    pockets_dir = out_dir / "pockets"
    if not info_path.is_file():
        return {"pdb": str(pdb_path), "error": "sin *_info.txt de fpocket",
                "pockets": []}

    pro = parsePDB(str(local_pdb))
    if pro is None:
        return {"pdb": str(pdb_path), "error": "PDB ilegible", "pockets": []}
    calphas = pro.select("calpha")
    if calphas is None or len(calphas) < 20:
        return {"pdb": str(pdb_path), "error": "sin suficientes Cα",
                "pockets": []}
    n_res = len(calphas)
    if n_res > max_residues:
        return {"pdb": str(pdb_path),
                "error": f"{n_res} residuos > máximo {max_residues}",
                "pockets": []}

    selector = active_selector(active_residues)
    try:
        act_res_indices = list(calphas.select(selector).getResindices())
    except Exception:  # noqa: BLE001 - residuos no presentes
        act_res_indices = []
    if not act_res_indices:
        return {"pdb": str(pdb_path),
                "error": "residuos activos no encontrados en el PDB",
                "pockets": []}

    labels = pocket_labels(info_path)
    pockets_info = extract_info(info_path, POCKET_INFO)
    pockets_res, pockets_name = extract_pockets(pockets_dir, labels, calphas)
    pockets_dist = dist_to_active(calphas, act_res_indices, pockets_res)
    valid = [rank for rank in pockets_res if pockets_res[rank]]
    if max_pockets and len(valid) > max_pockets:
        valid = valid[:max_pockets]
    if not valid:
        return {"pdb": str(pdb_path), "error": "fpocket sin residuos",
                "pockets": []}

    anm = ANM("normal")
    anm.buildHessian(calphas, cutoff=nma_cutoff, gamma=1)
    anm.calcModes(n_modes=(max_modes or None))
    anm_active = sliceModel(anm, calphas, selector)[0]

    records: list[dict] = []
    for rank in valid:
        modified = ANM("modified")
        perturb = [i for i in pockets_res[rank] if i not in act_res_indices]
        gamma = GammaResidue(calphas, res_nos=perturb, frac_change=spring_frac)
        modified.buildHessian(calphas, cutoff=nma_cutoff, gamma=gamma)
        modified.calcModes(n_modes=(max_modes or None))
        modified_active = sliceModel(modified, calphas, selector)[0]
        c_100 = quantify_difference(anm_active, modified_active, 100)
        c_200 = quantify_difference(anm_active, modified_active, 200)
        c_all = quantify_difference(anm_active, modified_active, len(anm))
        size = len(pockets_res[rank])
        info = pockets_info.get(rank, {})
        records.append({
            "fpocket_rank": rank,
            "pocket_size": size,
            "dist_to_active": pockets_dist.get(rank),
            "no_pockets": len(valid),
            "C_100": c_100, "E_100": c_100 / size,
            "C_200": c_200, "E_200": c_200 / size,
            "C_all": c_all, "E_all": c_all / size,
            "Number of Alpha Spheres": info.get("Number of Alpha Spheres :"),
            "Score": info.get("Score :"),
            "residues": pockets_name.get(rank, []),
            "info": info,
        })

    model = SVMLightRBF.load(Path(model_path))
    features = _features(records)
    scores = model.predict(features)
    for record, score in zip(records, scores):
        record["allopred_score"] = float(score)
    ranking = sorted(range(len(records)), key=lambda i: -records[i]["allopred_score"])
    for position, index in enumerate(ranking):
        records[index]["allopred_rank"] = position

    return {"pdb": str(pdb_path), "error": "", "n_residues": n_res,
            "n_pockets": len(records), "active_residues": list(active_residues),
            "pockets": records}


def run_in_tempdir(pdb_path: Path | str, active_residues, **kwargs) -> dict:
    """Igual que ``run`` pero con un directorio temporal que se borra."""
    with tempfile.TemporaryDirectory(prefix="allopred_") as tmp:
        return run(pdb_path, active_residues, tmp, **kwargs)
