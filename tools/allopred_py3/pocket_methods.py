"""Parseo de pockets de fpocket para AlloPred (port Python 3)."""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

_POCKET = re.compile(r"Pocket\s+(\d+)\s*:")


def pocket_labels(info_path: Path) -> list[int]:
    """Etiquetas ``Pocket N`` del ``*_info.txt``, en orden."""
    labels = []
    for line in Path(info_path).read_text(errors="replace").splitlines():
        found = _POCKET.match(line)
        if found:
            labels.append(int(found.group(1)))
    return labels


def count_pockets(info_path: Path) -> int:
    return len(pocket_labels(info_path))


def _numbering_base(pockets_dir: Path) -> int:
    """fpocket 2 nombra ``pocket0``; fpocket 4, ``pocket1``."""
    if (pockets_dir / "pocket0_atm.pdb").is_file():
        return 0
    return 1


def extract_info(info_path: Path, info_ids: list[str]) -> dict[int, dict[str, float]]:
    """``{rank: {info_id: valor}}``; ``rank`` es el orden 0-based del info."""
    blocks: list[list[str]] = []
    for line in Path(info_path).read_text(errors="replace").splitlines():
        if _POCKET.match(line):
            blocks.append([])
        elif blocks:
            blocks[-1].append(line)
    out: dict[int, dict[str, float]] = {}
    for rank, block in enumerate(blocks):
        values: dict[str, float] = {}
        for info_id in info_ids:
            for line in block:
                if line.lstrip()[:len(info_id)] == info_id:
                    try:
                        values[info_id] = float(re.split(r"\s+", line.rstrip())[-1])
                    except ValueError:
                        pass
                    break
        out[rank] = values
    return out


def extract_pockets(pockets_dir: Path, labels: list[int],
                    selection) -> tuple[dict[int, list[int]],
                                        dict[int, list[str]]]:
    """Residuos (``resindices``) y nombres ``num:cadena`` por pocket."""
    base = _numbering_base(Path(pockets_dir))
    pockets_res: dict[int, list[int]] = {}
    pockets_name: dict[int, list[str]] = {}
    for rank in range(len(labels)):
        pockets_res[rank] = []
        pockets_name[rank] = []
        atm = Path(pockets_dir) / f"pocket{rank + base}_atm.pdb"
        if not atm.is_file():
            continue
        for line in atm.read_text(errors="replace").splitlines():
            if line[:4] != "ATOM":
                continue
            name = line[22:26].lstrip() + ":" + line[21]
            if name not in pockets_name[rank]:
                pockets_name[rank].append(name)
            selector = f"chain {line[21]} and resnum {line[22:26].lstrip()}"
            try:
                index = selection.select(selector).getResindices()[0]
            except Exception:  # noqa: BLE001 - selección inválida
                continue
            if index not in pockets_res[rank]:
                pockets_res[rank].append(index)
    return pockets_res, pockets_name


def dist_to_active(calphas, active_indices, pockets_res) -> dict[int, float]:
    """Distancia entre el centro del pocket y el centro del sitio activo."""
    active_coords = np.asarray(calphas[list(active_indices)].getCoords())
    active_site = active_coords.sum(axis=0) / float(len(active_indices))
    distances: dict[int, float] = {}
    for rank, residues in pockets_res.items():
        if not residues:
            distances[rank] = float("nan")
            continue
        pocket_coords = np.asarray(calphas[list(residues)].getCoords())
        pocket_center = pocket_coords.sum(axis=0) / float(len(residues))
        distances[rank] = round(float(np.linalg.norm(pocket_center - active_site)), 1)
    return distances
