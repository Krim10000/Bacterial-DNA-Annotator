"""NMA con perturbación de AlloPred (port Python 3)."""
from __future__ import annotations

import numpy as np
from prody import Gamma


class GammaResidue(Gamma):
    """Constante de resorte normal salvo en los residuos del pocket."""

    def __init__(self, atoms, res_nos, frac_change, gamma=1):
        self._rnum = atoms.getResindices()
        self._res_nos = set(res_nos)
        self._frac_change = float(frac_change)
        self._gamma = float(gamma)

    def gamma(self, dist2, i, j):
        if self._rnum[i] in self._res_nos or self._rnum[j] in self._res_nos:
            return self._gamma * self._frac_change
        return self._gamma


def vector_difference(mode1, mode2) -> float:
    """Magnitud media del vector diferencia entre dos autovectores."""
    mode1 = np.asarray(mode1)
    mode2 = np.asarray(mode2)
    n = len(mode1) // 3
    diff = (mode1.reshape(n, 3) - mode2.reshape(n, 3))
    return float(np.linalg.norm(diff, axis=1).mean())


def weight_by_eval(evals, diffs) -> float:
    """Promedio de las diferencias ponderado por 1/sqrt(autovalor)."""
    evals = np.asarray(evals)
    diffs = np.asarray(diffs)
    weights = 1.0 / np.sqrt(evals)
    return float((weights * diffs).sum() / weights.sum())


def quantify_difference(anm_active, anm_mod_active, no_modes: int) -> float:
    """Efecto de la perturbación sobre los modos del sitio activo.

    Versión vectorizada de la original: usa ``getEigvecs()`` y opera por
    matrices en vez de recorrer modo a modo.
    """
    vecs = np.asarray(anm_active.getEigvecs())
    vecs_mod = np.asarray(anm_mod_active.getEigvecs())
    no_modes = int(min(no_modes, vecs.shape[1], vecs_mod.shape[1]))
    if no_modes <= 0:
        return float("nan")
    vecs = vecs[:, :no_modes]
    vecs_mod = vecs_mod[:, :no_modes]
    n_atoms = vecs.shape[0] // 3
    evals = np.asarray(anm_active.getEigvals()[:no_modes])
    delta = (vecs - vecs_mod).reshape(n_atoms, 3, no_modes)
    delta_alt = (vecs + vecs_mod).reshape(n_atoms, 3, no_modes)
    mags = np.minimum(np.linalg.norm(delta, axis=1).mean(axis=0),
                      np.linalg.norm(delta_alt, axis=1).mean(axis=0))
    return weight_by_eval(evals, mags)
