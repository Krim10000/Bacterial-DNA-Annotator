"""SVM-light RBF scorer en NumPy (sustituye al binario ``svm_light``).

AlloPred publica ``svm_model.txt`` en formato SVM-light con kernel RBF
(tipo 2). La predicción es::

    f(x) = sum_i alpha_i * exp(-gamma * ||x - sv_i||^2) + b

Reproduce el ranking del ejemplo oficial (``example/1fx2.svm`` →
``example/1fx2.out``).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np


class SVMLightRBF:
    """Modelo SVM-light de kernel RBF cargado en memoria."""

    def __init__(self, alphas, vectors, gamma: float, bias: float,
                 n_features: int):
        self.alphas = np.asarray(alphas, dtype=float)
        self.vectors = np.asarray(vectors, dtype=float)
        self.gamma = float(gamma)
        self.bias = float(bias)
        self.n_features = int(n_features)

    @classmethod
    def load(cls, path: Path) -> "SVMLightRBF":
        lines = Path(path).read_text(errors="replace").splitlines()

        def find(marker: str) -> int:
            for index, line in enumerate(lines):
                if marker in line:
                    return index
            raise ValueError(f"modelo SVM-light sin '{marker}'")

        kernel = int(lines[find("# kernel type")].split()[0])
        if kernel != 2:
            raise ValueError(f"kernel {kernel} no soportado (solo RBF=2)")
        gamma = float(lines[find("# kernel parameter -g")].split()[0])
        start = find("# highest feature index")
        n_features = int(lines[start].split()[0])
        bias = float(lines[start + 3].split()[0])
        alphas, vectors = [], []
        for line in lines[start + 4:]:
            parts = line.split()
            if len(parts) < 2:
                continue
            alphas.append(float(parts[0]))
            vector = np.zeros(n_features)
            for token in parts[1:]:
                if token.startswith("#"):
                    break
                key, _, value = token.partition(":")
                vector[int(key) - 1] = float(value)
            vectors.append(vector)
        return cls(alphas, vectors, gamma, bias, n_features)

    def predict(self, features) -> np.ndarray:
        x = np.asarray(features, dtype=float)
        if x.ndim == 1:
            x = x[None, :]
        distances = ((self.vectors[None, :, :] - x[:, None, :]) ** 2).sum(axis=2)
        return (np.exp(-self.gamma * distances) @ self.alphas) + self.bias
