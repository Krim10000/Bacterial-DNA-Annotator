"""Pruebas del port Python 3 de AlloPred (``tools/allopred_py3``).

Validan que el scorer SVM reproduce el ranking del ejemplo oficial y que el
parseo de fpocket funciona con numeración 0-based (fpocket 2) y 1-based
(fpocket 4). No ejecutan NMA (lento); eso se valida contra ``1fx2.out`` en el
informe.
"""
from __future__ import annotations

import pytest

pytest.importorskip("prody")

from pathlib import Path

import numpy as np

from tools.allopred_py3.pocket_methods import (count_pockets, extract_info,
                                               pocket_labels)
from tools.allopred_py3.run_allopred import _features, active_selector
from tools.allopred_py3.svm_model import SVMLightRBF

ROOT = Path(__file__).resolve().parents[1]
MODEL = ROOT / "tools" / "allopred_py3" / "svm_model.txt"

#: Vectores de features del ejemplo oficial (``example/1fx2.svm``).
EXAMPLE_SVM = [
    [0.0129, 0.5, 0.4799, 0.625, 0.1158, 0.0403, 0.0],
    [0.025, 0.75, 0.4414, 0.875, 0.1801, 0.0476, 0.012],
    [0.0089, 0.875, 0.4017, 1.0, 0.1421, 0.0513, 0.0241],
    [0.0067, 0.25, 0.3508, 0.25, 0.2036, 0.0293, 0.0361],
    [0.0036, 0.375, 0.302, 0.375, 0.1294, 0.0366, 0.0482],
    [0.0045, 0.625, 0.2823, 0.5, 0.0452, 0.0403, 0.0602],
    [0.0009, 1.0, 0.2775, 0.75, 0.114, 0.0403, 0.0723],
    [0.0018, 0.125, 0.2437, 0.125, 0.1756, 0.022, 0.0843],
]
#: Orden de ``fpocket_rank`` que publica ``example/1fx2.out``.
EXPECTED_ORDER = [2, 6, 1, 0, 5, 4, 3, 7]


def test_svm_reproduces_official_example():
    model = SVMLightRBF.load(MODEL)
    scores = model.predict(EXAMPLE_SVM)
    order = sorted(range(len(scores)), key=lambda i: -scores[i])
    assert order == EXPECTED_ORDER
    assert model.n_features == 7


def test_pocket_labels_accepts_both_fpocket_numbering():
    text = (
        "Pocket 1 :\n\tScore : \t1.5\n\tNumber of Alpha Spheres : \t80\n"
        "Pocket 2 :\n\tScore : \t2.5\n\tNumber of Alpha Spheres : \t90\n")
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "x_info.txt"
        path.write_text(text, encoding="utf-8")
        assert pocket_labels(path) == [1, 2]
        assert count_pockets(path) == 2
        info = extract_info(path, ["Score :", "Number of Alpha Spheres :"])
    assert info[0]["Score :"] == 1.5
    assert info[1]["Number of Alpha Spheres :"] == 90


def test_features_matrix_shape_and_ranking():
    records = [
        {"fpocket_rank": 0, "pocket_size": 10, "dist_to_active": 5.0,
         "Number of Alpha Spheres": 50, "Score": 1.0,
         "E_200": 0.1, "E_all": 0.2},
        {"fpocket_rank": 1, "pocket_size": 20, "dist_to_active": 10.0,
         "Number of Alpha Spheres": 100, "Score": 2.0,
         "E_200": 0.3, "E_all": 0.1},
    ]
    matrix = _features(records)
    assert matrix.shape == (2, 7)
    # E_200 rankeado: el mayor (record 1) recibe 0.5, el menor 1.0
    assert matrix[1, 1] == 0.5
    assert matrix[0, 1] == 1.0
    # E_all rankeado: record 0 tiene el mayor
    assert matrix[0, 3] == 0.5
    assert np.all(np.isfinite(matrix))


def test_active_selector_format():
    assert active_selector([("A", 14), ("B", 202)]) == (
        "(chain A and resnum 14) or (chain B and resnum 202)")
