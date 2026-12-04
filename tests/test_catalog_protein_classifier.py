"""Contratos sintéticos del clasificador de proteínas del catálogo.

No tocan ``data/`` real: crean un catálogo mínimo en ``tmp_path`` con las
mismas tablas que usa el módulo (``genes.tsv``, ``tf_candidates.tsv``,
``sigma_factors.tsv`` y ``functional.tsv``). Verifican split por genoma,
features, predicción, ausencia de fuga, exclusión de ``unknown``, benchmark y
el orden exacto de columnas de ``predictions.tsv``.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import joblib
import pytest

from modules.catalog_protein_classifier import module as classifier

GENOMES = [f"g{i}" for i in range(1, 7)]
VALIDATION_FRACTION = 0.34
SEED = 7

GENES_HEADER = [
    "genome", "contig", "start", "end", "strand", "gene_id", "locus_tag",
    "gene_name", "product",
]
TF_HEADER = [
    "genome", "protein_id", "gene", "length", "basic_frac", "acidic_frac",
    "aromatic_frac", "hydrophobic_frac", "tf_candidate", "hmm_dbd",
    "diamond_tf", "tf_family", "architecture", "confidence", "status",
]
SIGMA_HEADER = [
    "genome", "gene_id", "locus_tag", "gene_name", "product", "sigma_type",
    "sigma_class", "status", "confidence", "countable",
]
FUNCTIONAL_HEADER = ["protein_id", "gene", "product"]

#: Un gen por clase del contrato, más dos que quedan ``unknown``.
PRODUCTS: list[tuple[str, str, str, int]] = [
    ("g_tf", "lysR", "DNA-binding transcriptional regulator LysR", 300),
    ("g_sigma", "rpoS", "RNA polymerase sigma factor RpoS", 250),
    ("g_nap", "hns", "DNA-binding protein H-NS", 140),
    ("g_repair", "mutS", "DNA mismatch repair protein MutS", 800),
    ("g_pol", "polA", "DNA polymerase I", 900),
    ("g_lig", "ligA", "DNA ligase", 600),
    ("g_ssb", "ssb", "single-stranded DNA-binding protein", 150),
    ("g_rec", "intA", "phage integrase", 350),
    ("g_heli", "gyrA", "DNA gyrase subunit A", 800),
    ("g_rm", "hsdR", "restriction endonuclease", 500),
    ("g_nuc", "nucA", "DNA endonuclease", 280),
    ("g_gap", "gap", "Glyceraldehyde-3-phosphate dehydrogenase", 330),
    ("g_hyp", "hyp", "hypothetical protein", 200),
    ("g_rnap", "rpoB", "RNA polymerase subunit beta", 1300),
]
UNIQUE_PRODUCT = ("g_uniq", "unk", "Zebrafish-specific kinase", 410)


def _write_tsv(path: Path, header: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=header, delimiter="\t",
            extrasaction="ignore", lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def _make_catalog(data_root: Path) -> tuple[list[str], list[str]]:
    """Crea 6 genomas; el token ``zebrafish`` existe solo en validación."""
    train, validation = classifier.split_genomes(
        GENOMES, validation_fraction=VALIDATION_FRACTION, seed=SEED)
    for genome in GENOMES:
        products = list(PRODUCTS)
        if genome == validation[0]:
            products.append(UNIQUE_PRODUCT)
        genes: list[dict] = []
        tf_rows: list[dict] = []
        sigma_rows: list[dict] = []
        functional_rows: list[dict] = []
        for index, (gene_id, gene_name, product, length) in enumerate(products):
            start = 100 + index * 2000
            end = start + length * 3
            genes.append({
                "genome": genome,
                "contig": f"ctg{index % 2 + 1}",
                "start": start,
                "end": end,
                "strand": "+" if index % 2 == 0 else "-",
                "gene_id": gene_id,
                "locus_tag": gene_id,
                "gene_name": gene_name,
                "product": product,
            })
            is_tf = gene_id == "g_tf"
            tf_rows.append({
                "genome": genome,
                "protein_id": gene_id,
                "gene": gene_name,
                "length": length,
                "basic_frac": f"{0.10 + index * 0.002:.4f}",
                "acidic_frac": f"{0.12 + index * 0.001:.4f}",
                "aromatic_frac": f"{0.06 + index * 0.001:.4f}",
                "hydrophobic_frac": f"{0.38 + index * 0.001:.4f}",
                "tf_candidate": "yes" if is_tf else "no",
                "hmm_dbd": "LysR_substrate" if is_tf else "",
                "diamond_tf": "yes" if is_tf else "no",
                "tf_family": "LysR" if is_tf else "",
                "architecture": "tf_like",
                "confidence": "high" if is_tf else "low",
                "status": "candidate" if is_tf else "not_candidate",
            })
            if gene_id == "g_sigma":
                sigma_rows.append({
                    "genome": genome,
                    "gene_id": gene_id,
                    "locus_tag": gene_id,
                    "gene_name": gene_name,
                    "product": product,
                    "sigma_type": "sigma70",
                    "sigma_class": "housekeeping",
                    "status": "validated",
                    "confidence": "high",
                    "countable": "yes",
                })
            if gene_id == "g_gap" or gene_id == "g_uniq":
                functional_rows.append({
                    "protein_id": gene_id,
                    "gene": gene_name,
                    "product": product,
                })
        _write_tsv(data_root / "regulation" / genome / "genes.tsv",
                   GENES_HEADER, genes)
        _write_tsv(data_root / "tf_candidates" / genome / "tf_candidates.tsv",
                   TF_HEADER, tf_rows)
        _write_tsv(data_root / "sigma" / genome / "sigma_factors.tsv",
                   SIGMA_HEADER, sigma_rows)
        _write_tsv(
            data_root / "annotations_ab_initio" / genome / "functional.tsv",
            FUNCTIONAL_HEADER, functional_rows,
        )
    return train, validation


@pytest.fixture(scope="module")
def trained(tmp_path_factory: pytest.TempPathFactory):
    root = tmp_path_factory.mktemp("catalog_classifier")
    data_root = root / "data"
    out_root = root / "out"
    train_genomes, validation_genomes = _make_catalog(data_root)
    summary = classifier.train_catalog(
        data_root, out_root,
        validation_fraction=VALIDATION_FRACTION,
        seed=SEED,
        max_per_class_per_genome=1000,
        max_benchmark_per_class=1000,
        model_params={
            "max_iter": 12,
            "min_samples_leaf": 1,
            "max_leaf_nodes": 8,
            "learning_rate": 0.2,
        },
    )
    return {
        "data_root": data_root,
        "out_root": out_root,
        "train_genomes": train_genomes,
        "validation_genomes": validation_genomes,
        "summary": summary,
    }


# ---------------------------------------------------------------------------
# Split
# ---------------------------------------------------------------------------


def test_split_grouped_by_genome_is_deterministic():
    train_a, val_a = classifier.split_genomes(
        GENOMES, validation_fraction=0.34, seed=SEED)
    train_b, val_b = classifier.split_genomes(
        list(reversed(GENOMES)), validation_fraction=0.34, seed=SEED)
    assert train_a == train_b and val_a == val_b
    assert train_a and val_a
    assert not (set(train_a) & set(val_a))
    assert set(train_a) | set(val_a) == set(GENOMES)
    assert train_a == sorted(train_a) and val_a == sorted(val_a)


def test_split_two_genomes_keeps_both_sides_non_empty():
    train, validation = classifier.split_genomes(["a", "b"])
    assert train and validation
    assert set(train) != set(validation)


# ---------------------------------------------------------------------------
# Features
# ---------------------------------------------------------------------------


def test_raw_features_with_and_without_tf_table(tmp_path: Path):
    rows = list(classifier._iter_genome_rows(tmp_path, "no_existe"))
    assert rows == []  # no inventa filas si no hay genoma

    # Con tf_candidates: longitud y composición agregada disponibles.
    row = {
        "product": "DNA polymerase I", "functional_text": "",
        "gene_name": "polA", "structure_available": True,
        "tf": {
            "length": "900", "basic_frac": "0.14", "acidic_frac": "0.12",
            "aromatic_frac": "0.07", "hydrophobic_frac": "0.40",
            "tf_candidate": "yes", "hmm_dbd": "HTH_3", "diamond_tf": "yes",
            "tf_family": "LysR", "architecture": "tf_like",
        },
        "sigma": None, "go_terms": [],
    }
    features = classifier.raw_features(row)
    assert features["length_from_tf"] == 1.0
    assert features["has_composition"] == 1.0
    assert features["tf_candidate"] == "yes"
    assert features["hmm_dbd"] == "HTH_3"
    assert features["length_log"] > 0

    # Sin tf_candidates: se aproxima la longitud desde el tramo nucleotídico.
    row_no_tf = {
        "product": "Zebrafish-specific kinase", "functional_text": "",
        "gene_name": "unk", "start": "100", "end": "1330",
        "tf": None, "sigma": None, "go_terms": [],
        "structure_available": False,
    }
    features_no_tf = classifier.raw_features(row_no_tf)
    assert features_no_tf["length_from_tf"] == 0.0
    assert features_no_tf["has_composition"] == 0.0
    assert features_no_tf["has_length"] == 1.0


def test_feature_vector_matches_names_and_is_finite(trained):
    examples, _ = classifier.build_examples(
        trained["data_root"], [trained["train_genomes"][0]],
        max_per_class_per_genome=1000,
    )
    artifact = joblib.load(
        trained["out_root"] / classifier.MODULE_ID / "model.joblib")
    tfidf = classifier.ProductTfidf.from_dict(artifact["tfidf"])
    names = classifier.feature_names(artifact["vocabulary"], tfidf)
    vector = classifier.vectorize_raw(
        examples[0]["raw_features"], artifact["vocabulary"], tfidf)
    assert len(vector) == len(names)
    assert vector
    assert all(isinstance(value, float) for value in vector)
    assert all(value == value for value in vector)  # no NaN
    forbidden = {"label_class", "label_subclass", "protein_class", "evidence"}
    assert not (set(names) & forbidden)


# ---------------------------------------------------------------------------
# Etiquetas y unknown
# ---------------------------------------------------------------------------


def test_unknown_is_excluded_from_training(trained):
    examples, stats = classifier.build_examples(
        trained["data_root"], GENOMES, max_per_class_per_genome=1000)
    labels = {example["label_class"] for example in examples}
    assert classifier.UNKNOWN not in labels
    assert labels <= set(classifier.TRAIN_CLASSES)
    assert stats["skipped_unknown"] > 0
    assert stats["kept_label_counts"][classifier.UNKNOWN] == 0
    assert not any(example["gene_id"] in {"g_hyp", "g_rnap"}
                   for example in examples)
    # non_DNA exige functional.tsv específico, no solo un producto raro.
    assert classifier.NON_DNA in labels


def test_label_row_non_dna_requires_specific_functional_annotation():
    base = {
        "gene_id": "x", "gene_name": "x", "protein_id": "x",
        "product": "hypothetical protein", "functional_text": "",
        "tf": None, "sigma": None, "go_terms": [],
        "label_source": "genes.tsv", "structure_available": False,
    }
    assert classifier.label_row(base) is None
    annotated = dict(base, functional_text=(
        "Glyceraldehyde-3-phosphate dehydrogenase"))
    labelled = classifier.label_row(annotated)
    assert labelled is not None
    assert labelled["label_class"] == classifier.NON_DNA
    # Un indicio de ADN no se convierte en non_DNA.
    dna_hint = dict(base, functional_text="RecBCD enzyme subunit RecB")
    assert classifier.label_row(dna_hint) is None
    dnaa_hint = dict(
        base, functional_text="Chromosomal replication initiator protein DnaA")
    assert classifier.label_row(dnaa_hint) is None


# ---------------------------------------------------------------------------
# No fuga train/validación
# ---------------------------------------------------------------------------


def test_no_leakage_between_train_and_validation(trained):
    artifact = joblib.load(
        trained["out_root"] / classifier.MODULE_ID / "model.joblib")
    train = set(artifact["train_genomes"])
    validation = set(artifact["validation_genomes"])
    assert train and validation
    assert not (train & validation)
    assert train | validation == set(GENOMES)
    assert artifact["split"]["grouped_by_genome"] is True
    assert trained["summary"]["split"]["overlap"] == 0
    # El token exclusivo de validación no entra al vocabulario de train.
    assert "zebrafish" not in artifact["tfidf"]["tokens"]
    assert not any("zebrafish" in name
                   for name in artifact["feature_names"])


# ---------------------------------------------------------------------------
# Predicción y contrato exacto de columnas
# ---------------------------------------------------------------------------


def test_predictions_columns_and_values(trained):
    genome = trained["validation_genomes"][0]
    summary = classifier.predict_genome(
        trained["data_root"], trained["out_root"], genome)
    assert summary["seen_in_training"] is False
    path = (trained["out_root"] / classifier.MODULE_ID / genome
            / "predictions.tsv")
    assert path.exists()
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = list(reader)
    assert tuple(header) == classifier.OUTPUT_COLUMNS
    assert len(header) == 14
    assert rows
    # El genoma objetivo tiene un gen extra exclusivo de validación.
    assert len(rows) == len(PRODUCTS) + 1
    for row in rows:
        record = dict(zip(header, row))
        assert record["genome"] == genome
        assert record["protein_class"] in classifier.TRAIN_CLASSES
        assert record["confidence"] in classifier.CONFIDENCES
        assert record["source"] == "classifier"
        assert re.search(r"p=\d+\.\d{4}", record["evidence"])
        assert "status=candidate" in record["evidence"]
        assert "seen_in_training=no" in record["evidence"]


def test_predictions_subclass_and_family_are_descriptive(trained):
    genome = trained["validation_genomes"][0]
    path = (trained["out_root"] / classifier.MODULE_ID / genome
            / "predictions.tsv")
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    by_gene = {row["gene_id"]: row for row in rows}
    assert by_gene["g_tf"]["protein_subclass"] == "LysR"
    assert by_gene["g_tf"]["family"] == "LysR"
    assert by_gene["g_sigma"]["protein_subclass"] == "sigma70"
    # La subclase fina viene de las reglas cuando coinciden con la clase.
    assert by_gene["g_pol"]["protein_subclass"].startswith("DNA_polymerase")
    assert by_gene["g_repair"]["protein_subclass"] != "unresolved"


def test_predict_abstains_without_evidence(trained, tmp_path: Path):
    """Sin composición, tablas ni producto informativo no se inventa clase."""
    genes = tmp_path / "regulation" / "empty_genome" / "genes.tsv"
    genes.parent.mkdir(parents=True)
    _write_tsv(genes, GENES_HEADER, [{
        "genome": "empty_genome", "contig": "ctg1", "start": "1",
        "end": "300", "strand": "+", "gene_id": "cds_1",
        "locus_tag": "cds_1", "gene_name": "", "product": (
            "hypothetical protein"),
    }])
    summary = classifier.predict_genome(
        tmp_path, trained["out_root"], "empty_genome")
    assert summary["abstained"] == 1
    path = (trained["out_root"] / classifier.MODULE_ID / "empty_genome"
            / "predictions.tsv")
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["protein_class"] == classifier.UNKNOWN
    assert rows[0]["confidence"] == "low"
    assert "abstain=insufficient_features" in rows[0]["evidence"]


# ---------------------------------------------------------------------------
# Benchmark
# ---------------------------------------------------------------------------


def test_benchmark_columns_and_no_gold(trained):
    metrics_path = (
        trained["out_root"] / classifier.MODULE_ID / "metrics.json")
    metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
    assert metrics["status"] == "no_gold"
    assert metrics["gold"] is False
    assert metrics["grouped_by_genome"] is True
    assert metrics["overlap"] == 0
    assert set(metrics["overall"]) >= {
        "macro_f1", "balanced_accuracy", "accuracy", "weighted_f1", "n"}
    assert set(metrics["per_class"]) == set(classifier.TRAIN_CLASSES)
    assert metrics["confusion_matrix"]["labels"] == list(
        classifier.TRAIN_CLASSES)
    size = len(classifier.TRAIN_CLASSES)
    matrix = metrics["confusion_matrix"]["matrix"]
    assert len(matrix) == size and all(len(row) == size for row in matrix)
    assert len(metrics["per_genome"]) == len(trained["validation_genomes"])
    assert sum(row["n"] for row in metrics["per_genome"]) == metrics["overall"]["n"]

    per_class_path = (
        trained["out_root"] / classifier.MODULE_ID / "per_class.tsv")
    with per_class_path.open(encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = list(reader)
    assert tuple(header) == (
        "class", "support", "predicted", "precision", "recall", "f1")
    assert len(rows) == size
    assert {row[0] for row in rows} == set(classifier.TRAIN_CLASSES)

    summary = json.loads(
        (trained["out_root"] / classifier.MODULE_ID / "summary.json")
        .read_text(encoding="utf-8"))
    assert summary["benchmark"]["status"] == "no_gold"
    assert summary["split"]["overlap"] == 0
    assert summary["rows"]["train"] > 0 and summary["rows"]["validation"] > 0


def test_benchmark_mode_recomputes_without_leakage(trained):
    summary = classifier.benchmark_catalog(
        trained["data_root"], trained["out_root"],
        max_benchmark_per_class=1000,
    )
    assert summary["stage"] == "benchmark"
    assert summary["benchmark"]["status"] == "no_gold"
    assert summary["split"]["overlap"] == 0
    assert summary["rows"]["validation"] > 0


# ---------------------------------------------------------------------------
# Contrato del módulo
# ---------------------------------------------------------------------------


def test_module_contract_and_selftest():
    assert classifier.MODULE.id == classifier.MODULE_ID
    assert classifier.MODULE.scope == "catalog"
    assert classifier.UNKNOWN not in classifier.TRAIN_CLASSES
    assert classifier.selftest_fn()
    assert classifier.OUTPUT_COLUMNS[:3] == (
        "genome", "protein_id", "gene_id")
    assert classifier.OUTPUT_COLUMNS[-1] == "source"
