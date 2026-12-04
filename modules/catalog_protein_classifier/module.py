"""Clasificador de proteínas a nivel de catálogo, con split agrupado por genoma.

Entrena un modelo supervisado con proteínas ya presentes en el catálogo y lo
aplica a un genoma nuevo o mal documentado. La etiqueta no es un *gold*
biológico: se deriva de las reglas de
:func:`modules.dna_binding_proteins.module.classify_protein`, que es el
generador de etiquetas documentado de este módulo. ``unknown`` nunca entra al
entrenamiento.

Salidas (bajo ``out/catalog_protein_classifier``)::

    model.joblib
    metrics.json
    per_class.tsv
    summary.json
    <genoma>/predictions.tsv

``predictions.tsv`` usa exactamente este contrato, en este orden::

    genome  protein_id  gene_id  gene_name  contig  start  end  strand
    protein_class  protein_subclass  family  confidence  evidence  source

Reglas deliberadamente conservadoras:

- El split es **agrupado por genoma**: un genoma está en train o en validación,
  nunca en ambos. El benchmark se reporta por especie, no por filas al azar.
- ``benchmark.status="no_gold"``: se evalúa la reproducibilidad de etiquetas
  derivadas de reglas, no una verdad experimental de unión al ADN.
- Las features de ``tf_candidates`` y ``sigma`` son las mismas tablas que usa
  el generador de etiquetas; por eso el benchmark mide consistencia con el
  catálogo, no generalización biológica independiente. Es una limitación
  explícita, no un resultado oculto.
- La estructura solo aporta un flag de disponibilidad del dataset
  (``data/structures/pdb_contacts``); no se mapea PDB→gen.
- No se leen CASES, PRODORIC, gold ni redes externas.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import random
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Iterator, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.dna_binding_proteins.module import (
    classify_protein,
    detect_structure_contacts,
    load_functional,
    load_go,
    read_tsv,
)
from modules.credits import credit

MODULE_ID = "catalog_protein_classifier"
VERSION = "1.0.0"
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Clases del contrato. ``unknown`` no se usa para entrenar.
CLASSES: tuple[str, ...] = (
    "TF",
    "sigma",
    "NAP",
    "DNA_repair",
    "DNA_polymerase",
    "DNA_ligase",
    "ssDNA_binding",
    "recombinase",
    "helicase_topoisomerase",
    "restriction_modification",
    "nuclease_other",
    "non_DNA",
    "unknown",
)
TRAIN_CLASSES: tuple[str, ...] = tuple(c for c in CLASSES if c != "unknown")
UNKNOWN = "unknown"
NON_DNA = "non_DNA"

#: Columnas exactas de ``predictions.tsv`` (orden obligatorio).
OUTPUT_COLUMNS: tuple[str, ...] = (
    "genome",
    "protein_id",
    "gene_id",
    "gene_name",
    "contig",
    "start",
    "end",
    "strand",
    "protein_class",
    "protein_subclass",
    "family",
    "confidence",
    "evidence",
    "source",
)

#: Etiqueta canónica a partir del resultado de ``classify_protein``.
LABEL_MAP: dict[str, str] = {
    "TF": "TF",
    "sigma": "sigma",
    "NAP": "NAP",
    "DNA_repair": "DNA_repair",
    "DNA_polymerase": "DNA_polymerase",
    "DNA_ligase": "DNA_ligase",
    "ssDNA_binding": "ssDNA_binding",
    "recombinase_integrase_transposase": "recombinase",
    "helicase_topoisomerase_gyrase": "helicase_topoisomerase",
    "restriction_modification_methyltransferase": "restriction_modification",
    "nuclease_other_DNA_binding": "nuclease_other",
    # RNAP no está en el contrato de clases del catálogo: se deja como
    # ``unknown`` y no se entrena con ella.
    "RNAP_subunit": "unknown",
    "unknown": "unknown",
}

MODEL_KIND = "HistGradientBoostingClassifier"
CLAIM_LEVEL = "functional_prior"
STATUS_CANDIDATE = "candidate"
BENCHMARK_STATUS = "no_gold"

GENES_TEMPLATE = "regulation/{genome}/genes.tsv"
TF_TEMPLATE = "tf_candidates/{genome}/tf_candidates.tsv"
SIGMA_TEMPLATE = "sigma/{genome}/sigma_factors.tsv"
FUNCTIONAL_TEMPLATE = "annotations_ab_initio/{genome}/functional.tsv"

#: Confianza categórica derivada de la probabilidad del modelo.
CONFIDENCE_HIGH = 0.75
CONFIDENCE_MEDIUM = 0.50
CONFIDENCES = ("high", "medium", "low")

#: Vocabulario categórico limitado y determinista. El tope es por campo.
CATEGORICAL_FIELDS: tuple[tuple[str, int], ...] = (
    ("tf_candidate", 6),
    ("hmm_dbd", 40),
    ("tf_family", 16),
    ("architecture", 8),
    ("sigma_class", 12),
    ("sigma_type", 12),
)

#: Nombres numéricos fijos. No dependen de los datos y no incluyen etiquetas.
NUMERIC_FEATURES: tuple[str, ...] = (
    "length_log",
    "basic_frac",
    "acidic_frac",
    "aromatic_frac",
    "hydrophobic_frac",
    "net_charge",
    "has_composition",
    "has_length",
    "length_from_tf",
    "has_product",
    "product_token_count",
    "has_functional",
    "go_term_count",
    "has_tf_row",
    "hmm_dbd_present",
    "diamond_tf",
    "tf_family_specific",
    "architecture_non_tf_mobile",
    "has_sigma_row",
    "sigma_countable",
    "structure_available",
    "is_hypothetical",
    "has_gene_name",
)

#: Palabras de producto que no aportan señal y sí ruido de anotación.
_STOPWORDS = frozenset({
    "protein", "subunit", "putative", "probable", "uncharacterized",
    "hypothetical", "domain", "family", "chain", "enzyme", "conserved",
    "unknown", "other", "the", "and", "for", "with", "type", "like",
    "related", "containing", "precursor", "fragment", "homolog",
})

_GENERIC_PRODUCT = re.compile(
    r"^(?:hypothetical|uncharacterized|unknown|conserved|putative\s+"
    r"uncharacterized|protein\s+of\s+unknown|duf\d+|upf\d+|orf\b)",
    re.I,
)

#: Guardia conservadora para no convertir en ``non_DNA`` una proteína de ADN
#: que las reglas no supieron resolver (p. ej. RecBCD). Si hay cualquier
#: indicio de ácido nucleico, la fila queda ``unknown`` y no se entrena.
_DNA_HINT = re.compile(
    r"\b(?:dna|deoxyribo\w*|dna[a-z]\w*|nucle\w*|helicase|topoisomerase|"
    r"gyrase|polymerase|ligase|recombinase|integrase|transposase|restriction|"
    r"methyltransfer\w*|endonuclease|exonuclease|nuclease|holliday|"
    r"rec(?:a|b|c|d|f|g|j|n|o|q|r|x)\w*|sbc\w*|uvr\w*|mut[ls]\w*|"
    r"ruv\w*|ssb|crispr|cas\d+\w*|plasmid|replication|replicative|"
    r"replisome|chromosome|chromosomal)\b",
    re.I,
)

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_TOKEN_RE = re.compile(r"[a-z0-9]{2,}")


# ---------------------------------------------------------------------------
# Utilidades
# ---------------------------------------------------------------------------


def _clean(value: Any) -> str:
    text = str(value or "").replace("\t", " ").replace("\n", " ")
    text = text.replace("\r", " ").replace("|", "/")
    return re.sub(r"\s+", " ", text).strip()


def _lower(value: Any) -> str:
    return _clean(value).lower()


def _clip(value: Any, limit: int = 400) -> str:
    text = _clean(value)
    return text if len(text) <= limit else text[: limit - 1] + "…"


def _join(parts: Iterable[Any]) -> str:
    seen: list[str] = []
    for part in parts:
        text = _clean(part)
        if text and text not in seen:
            seen.append(text)
    return "; ".join(seen)


def _to_float(value: Any) -> float | None:
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def _to_int(value: Any) -> int | None:
    number = _to_float(value)
    return int(number) if number is not None else None


def _safe_genome(value: Any) -> str:
    genome = _clean(value)
    if not genome or not _GENOME_RE.match(genome) or genome in {".", ".."} \
            or ".." in genome:
        raise ValueError(f"Nombre de genoma inválido: {value!r}")
    return genome


def write_tsv(path: Path, rows: Iterable[Mapping[str, Any]],
              fields: Sequence[str]) -> None:
    """Escribe un TSV con columnas explícitas y saltos de línea estables."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(fields), delimiter="\t",
            extrasaction="ignore", lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _clean(row.get(key)) for key in fields})


# ---------------------------------------------------------------------------
# Descubrimiento de genomas y split agrupado
# ---------------------------------------------------------------------------


def discover_genomes(data_root: Path | str) -> list[str]:
    """Genomas con ``regulation/<genoma>/genes.tsv``, ordenados."""
    root = Path(data_root)
    regulation = root / "regulation"
    if not regulation.is_dir():
        return []
    genomes: list[str] = []
    for path in regulation.iterdir():
        if not path.is_dir():
            continue
        if not _GENOME_RE.match(path.name):
            continue
        if (path / "genes.tsv").exists():
            genomes.append(path.name)
    return sorted(genomes)


def split_genomes(
    genomes: Sequence[str],
    *,
    validation_fraction: float = 0.25,
    seed: int = 42,
) -> tuple[list[str], list[str]]:
    """Divide genomas en train/validación sin compartir filas.

    El split es determinista para el mismo conjunto ordenado de genomas y la
    misma semilla. Con dos o más genomas ambas particiones quedan no vacías.
    """
    names = sorted({_safe_genome(g) for g in genomes})
    if len(names) < 2:
        raise ValueError("Se necesitan al menos 2 genomas para dividir.")
    fraction = max(0.0, min(1.0, float(validation_fraction)))
    shuffled = list(names)
    random.Random(int(seed)).shuffle(shuffled)
    n_validation = int(round(len(names) * fraction))
    n_validation = max(1, min(len(names) - 1, n_validation))
    validation = sorted(shuffled[:n_validation])
    train = sorted(shuffled[n_validation:])
    return train, validation


# ---------------------------------------------------------------------------
# Lectura por genoma: genes + tf_candidates + sigma + functional + GO
# ---------------------------------------------------------------------------


def _index_rows(
    rows: Sequence[Mapping[str, Any]], keys: Sequence[str]
) -> dict[tuple[str, str], list[Mapping[str, Any]]]:
    index: dict[tuple[str, str], list[Mapping[str, Any]]] = defaultdict(list)
    for row in rows:
        for key in keys:
            value = _lower(row.get(key))
            if value:
                index[(key, value)].append(row)
    return index


def _lookup(
    index: Mapping[tuple[str, str], list[Mapping[str, Any]]],
    pairs: Sequence[tuple[str, Any]],
) -> Mapping[str, Any] | None:
    """Devuelve la fila solo si la coincidencia es única; nunca adivina."""
    for key, value in pairs:
        hits = index.get((key, _lower(value)), [])
        if len(hits) == 1:
            return hits[0]
    return None


def _go_for(
    go: Mapping[str, Any], protein_id: str, gene: str
) -> list[dict[str, str]]:
    terms: list[dict[str, str]] = []
    for source in (
        go.get("by_pid", {}).get(_clean(protein_id), []),
        go.get("by_gene", {}).get(_lower(gene), []),
    ):
        terms.extend(source)
    seen: set[tuple[str, str]] = set()
    unique: list[dict[str, str]] = []
    for term in terms:
        key = (_clean(term.get("go_id")), _clean(term.get("go_name")))
        if key not in seen:
            seen.add(key)
            unique.append(term)
    return unique


def _length_for(row: Mapping[str, Any], tf_row: Mapping[str, Any] | None) -> tuple[float, bool]:
    """Longitud en aminoácidos y si viene de ``tf_candidates.length``.

    ``genes.tsv`` no trae longitud proteica: si falta la tabla TF se aproxima
    ``(end - start + 1) / 3 - 1`` y se marca ``length_from_tf=0``.
    """
    if tf_row:
        exact = _to_float(tf_row.get("length"))
        if exact is not None and exact > 0:
            return exact, True
    start = _to_int(row.get("start"))
    end = _to_int(row.get("end"))
    if start is not None and end is not None and end >= start:
        return max(1.0, (end - start + 1) / 3.0 - 1.0), False
    return 0.0, False


def _iter_genome_rows(
    data_root: Path | str,
    genome: str,
    *,
    use_functional: bool = True,
    use_go: bool = False,
    structure_available: bool = False,
) -> Iterator[dict[str, Any]]:
    """Itera las proteínas de ``genes.tsv`` enriquecidas con tablas laterales.

    El join es por identificador único. Una fila TF/sigma ambigua o ausente no
    se inventa: la proteína sigue existiendo y se clasifica solo con su texto.
    """
    root = Path(data_root)
    genome = _safe_genome(genome)
    genes = read_tsv(root / GENES_TEMPLATE.format(genome=genome))
    tf_rows = read_tsv(root / TF_TEMPLATE.format(genome=genome))
    sigma_rows = read_tsv(root / SIGMA_TEMPLATE.format(genome=genome))
    tf_index = _index_rows(tf_rows, ("protein_id", "gene"))
    sigma_index = _index_rows(
        sigma_rows, ("gene_id", "locus_tag", "gene_name"))
    functional = (
        load_functional(root / FUNCTIONAL_TEMPLATE.format(genome=genome))
        if use_functional else {"by_pid": {}, "by_gene": {}, "source": ""}
    )
    go = load_go(root, genome) if use_go else {"by_pid": {}, "by_gene": {}}

    for raw in genes:
        gene_id = _clean(raw.get("gene_id") or raw.get("locus_tag"))
        gene_name = _clean(raw.get("gene_name") or raw.get("gene"))
        protein_id = _clean(raw.get("protein_id")) or gene_id or gene_name
        product = _clean(raw.get("product"))
        functional_text = _clean(
            functional.get("by_pid", {}).get(protein_id)
            or functional.get("by_gene", {}).get(_lower(gene_name))
            or functional.get("by_gene", {}).get(_lower(gene_id))
        )
        tf_row = _lookup(tf_index, (
            ("protein_id", protein_id), ("gene", gene_name),
            ("gene", gene_id),
        ))
        sigma_row = _lookup(sigma_index, (
            ("gene_id", gene_id), ("locus_tag", gene_id),
            ("gene_name", gene_name),
        ))
        if sigma_row is not None:
            label_source = "sigma_factors"
        elif tf_row is not None:
            label_source = "tf_candidates"
        else:
            label_source = "catalog_label"
        yield {
            "genome": genome,
            "gene_id": gene_id,
            "gene_name": gene_name,
            "protein_id": protein_id,
            "contig": _clean(raw.get("contig")),
            "start": _clean(raw.get("start")),
            "end": _clean(raw.get("end")),
            "strand": _clean(raw.get("strand")),
            "product": product,
            "functional_text": functional_text,
            "tf": tf_row,
            "sigma": sigma_row,
            "go_terms": _go_for(go, protein_id, gene_name or gene_id),
            "label_source": label_source,
            "structure_available": bool(structure_available),
        }


# ---------------------------------------------------------------------------
# Etiqueta: reglas de dna_binding_proteins + non_DNA con anotación funcional
# ---------------------------------------------------------------------------


def _is_non_dna_annotation(functional_text: Any) -> bool:
    """``True`` si hay anotación funcional específica y sin indicios de ADN.

    No se usa el producto solo: se exige ``functional.tsv`` (anotación
    funcional) para dar la etiqueta ``non_DNA``. Si el texto es genérico o
    menciona ADN/ARN/plásmido, la fila queda ``unknown`` y no se entrena.
    """
    text = _clean(functional_text)
    if len(text) < 4 or _GENERIC_PRODUCT.match(text):
        return False
    if _DNA_HINT.search(text):
        return False
    return True


def label_row(row: Mapping[str, Any]) -> dict[str, Any] | None:
    """Etiqueta una fila con ``classify_protein``.

    Devuelve ``None`` para ``unknown`` (excluida del entrenamiento). La
    etiqueta ``non_DNA`` sólo se asigna cuando la regla no resuelve la clase
    y existe anotación funcional no-ADN específica.
    """
    structure_available = bool(row.get("structure_available"))
    result = classify_protein(
        gene=_clean(row.get("gene_name") or row.get("gene_id")),
        protein_id=_clean(row.get("protein_id")),
        product=_clean(row.get("product")),
        functional_text=_clean(row.get("functional_text")),
        tf_row=row.get("tf"),
        sigma_row=row.get("sigma"),
        go_terms=row.get("go_terms") or (),
        source=_clean(row.get("label_source")) or "catalog_label",
        structure_available=structure_available,
    )
    protein_class = LABEL_MAP.get(_clean(result.get("class")), UNKNOWN)
    subclass = _clean(result.get("subclass")) or "unresolved"
    evidence = _clean(result.get("evidence"))
    source = _clean(row.get("label_source")) or "catalog_label"
    if protein_class == UNKNOWN and _is_non_dna_annotation(
            row.get("functional_text")):
        protein_class = NON_DNA
        subclass = "annotated_non_DNA"
        evidence = _join([evidence, "rule=functional_non_DNA"])
        source = "functional.tsv"
    if protein_class == UNKNOWN:
        return None
    enriched = dict(row)
    enriched.update({
        "label_class": protein_class,
        "label_subclass": subclass,
        "label_evidence": evidence,
        "label_confidence": _clean(result.get("confidence")) or "low",
        "label_source": source,
    })
    return enriched


# ---------------------------------------------------------------------------
# Features
# ---------------------------------------------------------------------------


def _tokenize(text: Any) -> list[str]:
    words = _TOKEN_RE.findall(_lower(text))
    return [word for word in words if word not in _STOPWORDS]


class ProductTfidf:
    """TF-IDF determinista de palabras del producto, con vocabulario top-N.

    El vocabulario se ajusta **solo** con filas de entrenamiento. En inferencia
    las palabras fuera del vocabulario se ignoran; no se reajusta.
    """

    def __init__(self, tokens: Sequence[str], idf: Sequence[float]) -> None:
        self.tokens = [_clean(token) for token in tokens]
        self.idf = [float(value) for value in idf]

    @classmethod
    def fit(
        cls,
        products: Sequence[Any],
        *,
        max_features: int = 96,
        min_df: int = 2,
    ) -> "ProductTfidf":
        docs = [_tokenize(product) for product in products]
        document_frequency: Counter[str] = Counter()
        for doc in docs:
            document_frequency.update(set(doc))
        if not document_frequency:
            return cls([], [])
        threshold = max(1, int(min_df))
        candidates = [
            token for token, df in document_frequency.items() if df >= threshold
        ]
        if not candidates:
            candidates = list(document_frequency)
        ranked = sorted(
            candidates,
            key=lambda token: (-document_frequency[token], token),
        )[: max(1, int(max_features))]
        n_docs = max(1, len(docs))
        idf = [
            math.log((1.0 + n_docs) / (1.0 + document_frequency[token])) + 1.0
            for token in ranked
        ]
        return cls(ranked, idf)

    def transform(self, text: Any) -> list[float]:
        if not self.tokens:
            return []
        counts = Counter(_tokenize(text))
        values: list[float] = []
        for token, idf in zip(self.tokens, self.idf):
            count = counts.get(token, 0)
            tf = 1.0 + math.log(count) if count > 0 else 0.0
            values.append(tf * idf)
        norm = math.sqrt(sum(value * value for value in values))
        if norm > 0:
            values = [value / norm for value in values]
        return values

    def as_dict(self) -> dict[str, Any]:
        return {"tokens": list(self.tokens), "idf": list(self.idf)}

    @classmethod
    def from_dict(cls, payload: Mapping[str, Any]) -> "ProductTfidf":
        return cls(payload.get("tokens") or [], payload.get("idf") or [])


def _family_specific(value: Any) -> bool:
    return _lower(value) not in {
        "", "-", "none", "no", "na", "n/a", "unknown", "other",
        "antitoxin", "sensor_kinase", "architectural", "sigma",
        "sigma_regulator",
    }


def raw_features(row: Mapping[str, Any]) -> dict[str, Any]:
    """Features crudas de una fila, sin mirar la etiqueta.

    La composición aminoacídica disponible en el catálogo son las fracciones
    agregadas ``basic/acidic/aromatic/hydrophobic`` de ``tf_candidates.tsv``.
    No se inventan frecuencias de 20 aminoácidos cuando el FASTA completo no
    existe para el genoma.
    """
    tf = row.get("tf") or {}
    sigma = row.get("sigma") or {}
    product = _clean(row.get("product"))
    functional = _clean(row.get("functional_text"))
    length, from_tf = _length_for(row, tf)
    basic = _to_float(tf.get("basic_frac"))
    acidic = _to_float(tf.get("acidic_frac"))
    aromatic = _to_float(tf.get("aromatic_frac"))
    hydrophobic = _to_float(tf.get("hydrophobic_frac"))
    has_composition = all(
        value is not None for value in (basic, acidic, aromatic, hydrophobic)
    )
    tf_candidate = _lower(tf.get("tf_candidate")) if tf else ""
    dbd = _clean(tf.get("hmm_dbd")) if tf else ""
    family = _clean(tf.get("tf_family")) if tf else ""
    architecture = _clean(tf.get("architecture")) if tf else ""
    sigma_class = _clean(sigma.get("sigma_class")) if sigma else ""
    sigma_type = _clean(sigma.get("sigma_type")) if sigma else ""
    tokens = _tokenize(product)
    return {
        "length_log": math.log1p(max(0.0, length)),
        "basic_frac": basic or 0.0,
        "acidic_frac": acidic or 0.0,
        "aromatic_frac": aromatic or 0.0,
        "hydrophobic_frac": hydrophobic or 0.0,
        "net_charge": (basic or 0.0) - (acidic or 0.0),
        "has_composition": 1.0 if has_composition else 0.0,
        "has_length": 1.0 if length > 0 else 0.0,
        "length_from_tf": 1.0 if from_tf else 0.0,
        "has_product": 1.0 if product else 0.0,
        "product_token_count": float(min(len(tokens), 50)),
        "has_functional": 1.0 if functional else 0.0,
        "go_term_count": float(min(len(row.get("go_terms") or []), 5)),
        "has_tf_row": 1.0 if tf else 0.0,
        "hmm_dbd_present": 1.0 if dbd else 0.0,
        "diamond_tf": 1.0 if _lower(tf.get("diamond_tf")) == "yes" else 0.0,
        "tf_family_specific": 1.0 if _family_specific(family) else 0.0,
        "architecture_non_tf_mobile": (
            1.0 if _lower(architecture) == "non_tf_mobile" else 0.0
        ),
        "has_sigma_row": 1.0 if sigma else 0.0,
        "sigma_countable": (
            1.0 if _lower(sigma.get("countable")) in {"yes", "true", "1"}
            else 0.0
        ),
        "structure_available": (
            1.0 if row.get("structure_available") else 0.0
        ),
        "is_hypothetical": (
            1.0 if _GENERIC_PRODUCT.match(product) else 0.0
        ),
        "has_gene_name": 1.0 if _clean(row.get("gene_name")) else 0.0,
        # Categóricas crudas; se codifican con el vocabulario persistido.
        "tf_candidate": tf_candidate,
        "hmm_dbd": dbd,
        "tf_family": family,
        "architecture": architecture,
        "sigma_class": sigma_class,
        "sigma_type": sigma_type,
        "product_text": product,
    }


def fit_feature_vocabulary(examples: Sequence[Mapping[str, Any]]) -> dict[str, list[str]]:
    """Vocabulario categórico top-N por campo, ajustado solo en train."""
    vocabulary: dict[str, list[str]] = {}
    for field, limit in CATEGORICAL_FIELDS:
        counts: Counter[str] = Counter()
        for example in examples:
            value = _clean(example["raw_features"].get(field))
            if value:
                counts[value] += 1
        ranked = [
            value for value, _ in sorted(
                counts.items(), key=lambda kv: (-kv[1], kv[0]))
        ][: max(1, int(limit))]
        ranked.append("<other>")
        vocabulary[field] = ranked
    return vocabulary


def _one_hot(value: Any, values: Sequence[str]) -> list[float]:
    text = _clean(value)
    if text not in values or text == "<other>":
        text = "<other>"
    return [1.0 if item == text else 0.0 for item in values]


def feature_names(
    vocabulary: Mapping[str, Sequence[str]], tfidf: ProductTfidf
) -> list[str]:
    names = list(NUMERIC_FEATURES)
    for field, _ in CATEGORICAL_FIELDS:
        names.extend(f"cat:{field}={value}" for value in vocabulary.get(field, []))
    names.extend(f"tfidf:{token}" for token in tfidf.tokens)
    return names


def vectorize_raw(
    features: Mapping[str, Any],
    vocabulary: Mapping[str, Sequence[str]],
    tfidf: ProductTfidf,
) -> list[float]:
    vector = [float(features.get(name, 0.0)) for name in NUMERIC_FEATURES]
    for field, _ in CATEGORICAL_FIELDS:
        vector.extend(_one_hot(features.get(field), vocabulary.get(field, [])))
    vector.extend(tfidf.transform(features.get("product_text", "")))
    return vector


# ---------------------------------------------------------------------------
# Construcción de ejemplos etiquetados
# ---------------------------------------------------------------------------


def _cap_examples(
    examples: Sequence[dict[str, Any]], cap: int, genome: str, label: str
) -> list[dict[str, Any]]:
    """Muestreo determinista por hash si una clase/genoma excede el tope."""
    if cap <= 0 or len(examples) <= cap:
        return list(examples)

    def key(example: Mapping[str, Any]) -> str:
        seed = f"{genome}\t{example.get('protein_id')}\t{label}"
        return hashlib.sha256(seed.encode("utf-8")).hexdigest()

    return sorted(examples, key=key)[:cap]


def build_examples(
    data_root: Path | str,
    genomes: Sequence[str],
    *,
    max_per_class_per_genome: int = 200,
    use_functional: bool = True,
    use_go: bool = False,
    structure_available: bool | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Etiqueta los genomas pedidos y devuelve ejemplos con features.

    ``unknown`` se cuenta y se descarta. El tope por clase/genoma evita que
    ``non_DNA`` domine; el muestreo es determinista por SHA-256.
    """
    root = Path(data_root)
    if structure_available is None:
        structure_available = detect_structure_contacts(root) is not None
    examples: list[dict[str, Any]] = []
    raw_counts: Counter[str] = Counter()
    kept_counts: Counter[str] = Counter()
    skipped_unknown = 0
    rows_total = 0
    for genome in sorted({_safe_genome(g) for g in genomes}):
        buckets: dict[str, list[dict[str, Any]]] = defaultdict(list)
        for row in _iter_genome_rows(
            root, genome,
            use_functional=use_functional,
            use_go=use_go,
            structure_available=bool(structure_available),
        ):
            rows_total += 1
            labelled = label_row(row)
            if labelled is None:
                skipped_unknown += 1
                continue
            label = labelled["label_class"]
            raw_counts[label] += 1
            labelled["raw_features"] = raw_features(labelled)
            buckets[label].append(labelled)
        for label in sorted(buckets):
            selected = _cap_examples(
                buckets[label], int(max_per_class_per_genome), genome, label)
            kept_counts[label] += len(selected)
            examples.extend(selected)
    stats = {
        "genomes": sorted({_safe_genome(g) for g in genomes}),
        "rows_total": rows_total,
        "skipped_unknown": skipped_unknown,
        "kept": len(examples),
        "raw_label_counts": {
            label: (skipped_unknown if label == UNKNOWN
                    else raw_counts.get(label, 0))
            for label in CLASSES
        },
        "kept_label_counts": {
            label: kept_counts.get(label, 0) for label in CLASSES
        },
        "max_per_class_per_genome": int(max_per_class_per_genome),
        "unknown_excluded_from_training": True,
        "structure_available": bool(structure_available),
    }
    return examples, stats


# ---------------------------------------------------------------------------
# Modelo y evaluación
# ---------------------------------------------------------------------------


def _model_params(overrides: Mapping[str, Any] | None = None) -> dict[str, Any]:
    params: dict[str, Any] = {
        "max_iter": 120,
        "learning_rate": 0.1,
        "max_leaf_nodes": 31,
        "min_samples_leaf": 20,
        "l2_regularization": 0.0,
        "random_state": 42,
        "early_stopping": False,
        "class_weight": "balanced",
    }
    if overrides:
        params.update({k: v for k, v in overrides.items() if v is not None})
    return params


def train_model(
    examples: Sequence[Mapping[str, Any]],
    *,
    vocabulary: Mapping[str, Sequence[str]],
    tfidf: ProductTfidf,
    params: Mapping[str, Any] | None = None,
):
    """Entrena ``HistGradientBoostingClassifier`` con balance de clases."""
    from sklearn.ensemble import HistGradientBoostingClassifier

    if not examples:
        raise ValueError("No hay ejemplos etiquetados para entrenar.")
    X = [
        vectorize_raw(example["raw_features"], vocabulary, tfidf)
        for example in examples
    ]
    y = [example["label_class"] for example in examples]
    if len(set(y)) < 2:
        raise ValueError("Se necesitan al menos 2 clases para entrenar.")
    model = HistGradientBoostingClassifier(**_model_params(params))
    model.fit(X, y)
    return model


def _confidence_from_probability(probability: float) -> str:
    if probability >= CONFIDENCE_HIGH:
        return "high"
    if probability >= CONFIDENCE_MEDIUM:
        return "medium"
    return "low"


def _subclass_hint(protein_class: str, row: Mapping[str, Any]) -> str:
    tf = row.get("tf") or {}
    sigma = row.get("sigma") or {}
    if protein_class == "TF":
        family = _clean(tf.get("tf_family"))
        if _family_specific(family):
            return family
        return _clean(tf.get("hmm_dbd")) or "unresolved"
    if protein_class == "sigma":
        sigma_type = _clean(sigma.get("sigma_type"))
        if sigma_type and _lower(sigma_type) not in {
                "sigma_unresolved", "unknown", "other"}:
            return sigma_type
        return _clean(sigma.get("sigma_class")) or "sigma_factor"
    if protein_class == NON_DNA:
        return (
            "annotated_non_DNA"
            if _clean(row.get("functional_text")) else "predicted_non_DNA"
        )
    # Para el resto, la subclase es un descriptor de las reglas, no una
    # segunda predicción. Solo se usa si la regla coincide con la clase del
    # modelo; si no, queda "unresolved".
    result = classify_protein(
        gene=_clean(row.get("gene_name") or row.get("gene_id")),
        protein_id=_clean(row.get("protein_id")),
        product=_clean(row.get("product")),
        functional_text=_clean(row.get("functional_text")),
        tf_row=row.get("tf"),
        sigma_row=row.get("sigma"),
        go_terms=row.get("go_terms") or (),
        source=_clean(row.get("label_source")) or "catalog_label",
        structure_available=bool(row.get("structure_available")),
    )
    if LABEL_MAP.get(_clean(result.get("class"))) == protein_class:
        return _clean(result.get("subclass")) or "unresolved"
    return "unresolved"


def _family_for(protein_class: str, row: Mapping[str, Any]) -> str:
    tf = row.get("tf") or {}
    sigma = row.get("sigma") or {}
    family = _clean(tf.get("tf_family"))
    if family:
        return family
    if protein_class == "sigma":
        return _clean(sigma.get("sigma_class"))
    return ""


def _feature_channels(features: Mapping[str, Any]) -> str:
    channels: list[str] = []
    if features.get("has_length"):
        channels.append("length")
    if features.get("has_composition"):
        channels.append("composition")
    if features.get("hmm_dbd_present") or features.get("diamond_tf"):
        channels.append("domains")
    if features.get("has_sigma_row"):
        channels.append("sigma")
    if features.get("has_product"):
        channels.append("product_tfidf")
    if features.get("has_functional"):
        channels.append("functional")
    if features.get("go_term_count"):
        channels.append("go")
    if features.get("structure_available"):
        channels.append("structure_dataset")
    return "+".join(channels) if channels else "none"


def _insufficient_features(features: Mapping[str, Any]) -> bool:
    """``True`` cuando no hay ninguna señal tabular informativa.

    Un genoma sin ``tf_candidates`` (sin composición), sin ``functional.tsv``,
    sin sigma y sin GO solo aporta longitud y producto. Predecir una clase de
    ADN con alta probabilidad en ese escenario sería inventar: se devuelve
    ``unknown`` con confianza baja y ``abstain=insufficient_features``. La
    abstención es preferible a una llamada de apariencia segura pero sin
    evidencia.
    """
    return not (
        features.get("has_composition")
        or features.get("has_tf_row")
        or features.get("has_sigma_row")
        or features.get("has_functional")
        or features.get("go_term_count")
    )


def predictions_for_genome(
    artifact: Mapping[str, Any],
    data_root: Path | str,
    genome: str,
    *,
    use_functional: bool = True,
    use_go: bool = False,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Predice todas las proteínas ``genes.tsv`` de un genoma.

    Si una proteína no tiene composición, tablas laterales ni señal de
    producto, se abstiene con ``protein_class=unknown`` y confianza ``low``.
    ``unknown`` no se entrena, pero sí puede emitirse como abstención.
    """
    root = Path(data_root)
    genome = _safe_genome(genome)
    genome_path = root / GENES_TEMPLATE.format(genome=genome)
    if not genome_path.exists():
        raise FileNotFoundError(f"Sin genes para {genome}: {genome_path}")
    model = artifact["model"]
    vocabulary = artifact["vocabulary"]
    tfidf = ProductTfidf.from_dict(artifact["tfidf"])
    classes = list(getattr(model, "classes_", artifact.get("classes", [])))
    structure_available = (
        detect_structure_contacts(root) is not None
        if artifact.get("structure_available") is None
        else bool(artifact.get("structure_available"))
    )
    training_genomes = set(artifact.get("train_genomes", []))
    rows: list[dict[str, Any]] = []
    abstained = 0
    for row in _iter_genome_rows(
        root, genome,
        use_functional=use_functional,
        use_go=use_go,
        structure_available=structure_available,
    ):
        features = raw_features(row)
        vector = vectorize_raw(features, vocabulary, tfidf)
        probabilities = model.predict_proba([vector])[0]
        best = int(max(range(len(classes)), key=lambda i: probabilities[i]))
        top_class = classes[best]
        probability = float(probabilities[best])
        abstain = _insufficient_features(features)
        if abstain:
            abstained += 1
            protein_class = UNKNOWN
            confidence = "low"
            subclass = "unresolved"
            family = ""
        else:
            protein_class = top_class
            confidence = _confidence_from_probability(probability)
            # Sin composición la llamada es más débil; no se permite high.
            if not features.get("has_composition") and confidence == "high":
                confidence = "medium"
            subclass = _subclass_hint(protein_class, row)
            family = _family_for(protein_class, row)
        evidence_parts = [
            f"model={MODEL_KIND}",
            f"p={probability:.4f}",
            f"top_class={top_class}",
            f"status={STATUS_CANDIDATE}",
            f"claim_level={CLAIM_LEVEL}",
            "label_rule=dna_binding_proteins.classify_protein",
            f"features={_feature_channels(features)}",
            "structure_contact=available"
            if structure_available else "structure_contact=absent",
            "split=grouped_by_genome",
            f"seen_in_training={'yes' if genome in training_genomes else 'no'}",
        ]
        if abstain:
            evidence_parts.append("abstain=insufficient_features")
        rows.append({
            "genome": genome,
            "protein_id": _clean(row.get("protein_id")),
            "gene_id": _clean(row.get("gene_id")),
            "gene_name": _clean(row.get("gene_name")),
            "contig": _clean(row.get("contig")),
            "start": _clean(row.get("start")),
            "end": _clean(row.get("end")),
            "strand": _clean(row.get("strand")),
            "protein_class": protein_class,
            "protein_subclass": subclass,
            "family": family,
            "confidence": confidence,
            "evidence": _clip(_join(evidence_parts), 500),
            "source": "classifier",
        })
    rows.sort(key=lambda item: (
        item["contig"],
        _to_int(item["start"]) if _to_int(item["start"]) is not None else 0,
        item["protein_id"],
    ))
    summary = {
        "genome": genome,
        "rows": len(rows),
        "abstained": abstained,
        "seen_in_training": genome in training_genomes,
        "by_class": dict(sorted(Counter(
            row["protein_class"] for row in rows).items())),
        "by_confidence": dict(sorted(Counter(
            row["confidence"] for row in rows).items())),
        "structure_available": structure_available,
        "output": str(
            Path(artifact.get("out_root", "")) / MODULE_ID / genome
            / "predictions.tsv") if artifact.get("out_root") else "",
    }
    return rows, summary


# ---------------------------------------------------------------------------
# Evaluación
# ---------------------------------------------------------------------------


def evaluate_examples(
    artifact: Mapping[str, Any],
    examples: Sequence[Mapping[str, Any]],
) -> dict[str, Any]:
    """Macro-F1, balanced accuracy, per-class y matriz de confusión."""
    from sklearn.metrics import (
        accuracy_score,
        balanced_accuracy_score,
        confusion_matrix,
        f1_score,
        precision_recall_fscore_support,
    )

    if not examples:
        raise ValueError("No hay ejemplos de validación para evaluar.")
    model = artifact["model"]
    vocabulary = artifact["vocabulary"]
    tfidf = ProductTfidf.from_dict(artifact["tfidf"])
    X = [
        vectorize_raw(example["raw_features"], vocabulary, tfidf)
        for example in examples
    ]
    y_true = [example["label_class"] for example in examples]
    y_pred = [str(value) for value in model.predict(X)]
    labels = list(TRAIN_CLASSES)
    precision, recall, f1, support = precision_recall_fscore_support(
        y_true, y_pred, labels=labels, zero_division=0)
    matrix = confusion_matrix(y_true, y_pred, labels=labels)
    per_class: dict[str, dict[str, Any]] = {}
    for index, label in enumerate(labels):
        per_class[label] = {
            "support": int(support[index]),
            "predicted": int(sum(1 for value in y_pred if value == label)),
            "precision": float(precision[index]),
            "recall": float(recall[index]),
            "f1": float(f1[index]),
        }
    overall = {
        "n": len(examples),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(
            y_true, y_pred, labels=labels, average="macro", zero_division=0)),
        "weighted_f1": float(f1_score(
            y_true, y_pred, labels=labels, average="weighted",
            zero_division=0)),
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
    }
    per_genome: list[dict[str, Any]] = []
    genomes = sorted({example["genome"] for example in examples})
    for genome in genomes:
        indexes = [
            i for i, example in enumerate(examples)
            if example["genome"] == genome
        ]
        true_g = [y_true[i] for i in indexes]
        pred_g = [y_pred[i] for i in indexes]
        present = [
            label for label in labels
            if label in set(true_g) or label in set(pred_g)
        ]
        per_genome.append({
            "genome": genome,
            "n": len(indexes),
            "macro_f1": float(f1_score(
                true_g, pred_g, labels=present or labels,
                average="macro", zero_division=0)),
            "balanced_accuracy": float(
                balanced_accuracy_score(true_g, pred_g)),
            "support": {
                label: int(true_g.count(label)) for label in labels
                if true_g.count(label)
            },
        })
    return {
        "status": BENCHMARK_STATUS,
        "gold": False,
        "grouped_by_genome": True,
        "labels": labels,
        "overall": overall,
        "per_class": per_class,
        "confusion_matrix": {
            "labels": labels,
            "matrix": [[int(value) for value in row] for row in matrix],
        },
        "per_genome": per_genome,
        "n_genomes": len(genomes),
    }


# ---------------------------------------------------------------------------
# Persistencia de artefactos
# ---------------------------------------------------------------------------


def _model_path(out_root: Path | str) -> Path:
    return Path(out_root) / MODULE_ID / "model.joblib"


def _write_per_class(path: Path, metrics: Mapping[str, Any]) -> None:
    rows = []
    for label in metrics["labels"]:
        values = metrics["per_class"].get(label, {})
        rows.append({
            "class": label,
            "support": values.get("support", 0),
            "predicted": values.get("predicted", 0),
            "precision": f"{values.get('precision', 0.0):.6f}",
            "recall": f"{values.get('recall', 0.0):.6f}",
            "f1": f"{values.get('f1', 0.0):.6f}",
        })
    write_tsv(path, rows, (
        "class", "support", "predicted", "precision", "recall", "f1",
    ))


def _write_metrics(
    out_root: Path | str,
    metrics: Mapping[str, Any],
    *,
    extra: Mapping[str, Any] | None = None,
) -> Path:
    path = Path(out_root) / MODULE_ID / "metrics.json"
    payload = dict(metrics)
    if extra:
        payload.update(extra)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return path


def _limits() -> list[str]:
    return [
        "benchmark status=no_gold: no hay verdad experimental de unión al ADN.",
        "Las etiquetas se derivan de reglas del catálogo "
        "(dna_binding_proteins.classify_protein), no de un gold.",
        "tf_candidates y sigma son a la vez features y fuente de etiqueta: "
        "el benchmark mide reproducibilidad, no biología independiente.",
        "producto/TF-IDF y functional.tsv también participan en la etiqueta; "
        "las métricas están infladas por construcción.",
        "structure_contact solo indica disponibilidad del dataset; no hay "
        "mapeo PDB→gen ni contacto por proteína.",
        "unknown no se entrena: el modelo nunca predice unknown y una llamada "
        "de baja probabilidad no es evidencia.",
        "La composición aminoacídica son las fracciones agregadas de "
        "tf_candidates; no se calculan 20 frecuencias sin FASTA completo.",
        "El split por genoma evita fuga entre especies, pero no sustituye una "
        "validación experimental ni un benchmark externo.",
    ]


def _summary_payload(
    *,
    stage: str,
    data_root: Path | str,
    out_root: Path | str,
    genomes: Sequence[str],
    train_genomes: Sequence[str],
    validation_genomes: Sequence[str],
    train_stats: Mapping[str, Any],
    validation_stats: Mapping[str, Any],
    metrics: Mapping[str, Any] | None,
    model_params: Mapping[str, Any],
    target: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    out = Path(out_root) / MODULE_ID
    payload: dict[str, Any] = {
        "module": MODULE_ID,
        "version": VERSION,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "stage": stage,
        "data_root": str(data_root),
        "out_root": str(out_root),
        "genomes_catalog": len(genomes),
        "split": {
            "grouped_by_genome": True,
            "train_genomes": len(train_genomes),
            "validation_genomes": len(validation_genomes),
            "overlap": len(set(train_genomes) & set(validation_genomes)),
            "train": list(train_genomes),
            "validation": list(validation_genomes),
        },
        "rows": {
            "train": train_stats.get("kept", 0),
            "validation": validation_stats.get("kept", 0),
            "catalog_total": train_stats.get("rows_total", 0),
            "unknown_excluded": train_stats.get("skipped_unknown", 0),
        },
        "class_distribution": {
            "train": train_stats.get("kept_label_counts", {}),
            "validation": validation_stats.get("kept_label_counts", {}),
        },
        "model": {
            "kind": MODEL_KIND,
            "path": str(out / "model.joblib"),
            "params": dict(model_params),
            "class_weight": "balanced",
        },
        "benchmark": {
            "status": BENCHMARK_STATUS,
            "gold": False,
            "scope": "held_out_genomes",
            "note": ("Sin gold: se evalúa la reproducibilidad de etiquetas "
                     "derivadas de reglas, no unión demostrada."),
        },
        "outputs": {
            "model": str(out / "model.joblib"),
            "metrics": str(out / "metrics.json"),
            "per_class": str(out / "per_class.tsv"),
            "summary": str(out / "summary.json"),
        },
        "limits": _limits(),
    }
    if metrics is not None:
        payload["benchmark"].update({
            "macro_f1": metrics["overall"]["macro_f1"],
            "balanced_accuracy": metrics["overall"]["balanced_accuracy"],
            "accuracy": metrics["overall"]["accuracy"],
            "n": metrics["overall"]["n"],
            "n_genomes": metrics.get("n_genomes", 0),
        })
        payload["per_genome"] = metrics.get("per_genome", [])
    if target is not None:
        payload["target"] = dict(target)
    return payload


def _write_summary(out_root: Path | str, payload: Mapping[str, Any]) -> Path:
    path = Path(out_root) / MODULE_ID / "summary.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
    return path


# ---------------------------------------------------------------------------
# Entrenamiento
# ---------------------------------------------------------------------------


def train_catalog(
    data_root: Path | str,
    out_root: Path | str,
    *,
    validation_fraction: float = 0.25,
    seed: int = 42,
    max_per_class_per_genome: int = 200,
    max_benchmark_per_class: int = 500,
    use_functional: bool = True,
    use_go: bool = False,
    model_params: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Entrena con genomas de train y evalúa en genomas retenidos."""
    import joblib

    root = Path(data_root)
    out = Path(out_root)
    genomes = discover_genomes(root)
    if len(genomes) < 2:
        raise ValueError("Se necesitan al menos 2 genomas en el catálogo.")
    train_genomes, validation_genomes = split_genomes(
        genomes, validation_fraction=validation_fraction, seed=seed)
    if set(train_genomes) & set(validation_genomes):  # pragma: no cover
        raise AssertionError("fuga de genomas entre train y validación")
    structure_available = detect_structure_contacts(root) is not None

    train_examples, train_stats = build_examples(
        root, train_genomes,
        max_per_class_per_genome=max_per_class_per_genome,
        use_functional=use_functional,
        use_go=use_go,
        structure_available=structure_available,
    )
    if not train_examples:
        raise ValueError("El catálogo no produjo ejemplos etiquetados.")
    vocabulary = fit_feature_vocabulary(train_examples)
    tfidf = ProductTfidf.fit(
        [example["product"] for example in train_examples],
        max_features=96,
        min_df=2,
    )
    params = _model_params({**dict(model_params or {}), "random_state": seed})
    model = train_model(
        train_examples,
        vocabulary=vocabulary,
        tfidf=tfidf,
        params=params,
    )
    validation_examples, validation_stats = build_examples(
        root, validation_genomes,
        max_per_class_per_genome=max_benchmark_per_class,
        use_functional=use_functional,
        use_go=use_go,
        structure_available=structure_available,
    )
    if not validation_examples:
        raise ValueError("La validación no produjo ejemplos etiquetados.")
    artifact: dict[str, Any] = {
        "version": VERSION,
        "model": model,
        "model_kind": MODEL_KIND,
        "classes": list(getattr(model, "classes_", [])),
        "vocabulary": vocabulary,
        "tfidf": tfidf.as_dict(),
        "feature_names": feature_names(vocabulary, tfidf),
        "train_genomes": list(train_genomes),
        "validation_genomes": list(validation_genomes),
        "split": {
            "grouped_by_genome": True,
            "validation_fraction": float(validation_fraction),
            "seed": int(seed),
        },
        "label_rule": (
            "modules.dna_binding_proteins.module.classify_protein "
            "+ non_DNA con functional.tsv"
        ),
        "unknown_excluded_from_training": True,
        "structure_available": structure_available,
        "out_root": str(out),
        "model_params": params,
        "created_utc": datetime.now(timezone.utc).isoformat(),
    }
    model_file = _model_path(out)
    model_file.parent.mkdir(parents=True, exist_ok=True)
    joblib.dump(artifact, model_file)

    metrics = evaluate_examples(artifact, validation_examples)
    metrics.update({
        "module": MODULE_ID,
        "version": VERSION,
        "model": MODEL_KIND,
        "label_rule": artifact["label_rule"],
        "train_rows": len(train_examples),
        "validation_rows": len(validation_examples),
        "train_genomes": len(train_genomes),
        "validation_genomes": len(validation_genomes),
        "overlap": 0,
        "limits": _limits(),
    })
    _write_metrics(out, metrics)
    _write_per_class(out / MODULE_ID / "per_class.tsv", metrics)
    summary = _summary_payload(
        stage="train",
        data_root=root,
        out_root=out,
        genomes=genomes,
        train_genomes=train_genomes,
        validation_genomes=validation_genomes,
        train_stats=train_stats,
        validation_stats=validation_stats,
        metrics=metrics,
        model_params=params,
    )
    _write_summary(out, summary)
    return summary


# ---------------------------------------------------------------------------
# Predicción
# ---------------------------------------------------------------------------


def select_target_genome(
    data_root: Path | str,
    training_genomes: Sequence[str],
) -> str:
    """Elige un genoma retenido, priorizando los mal documentados.

    Prefiere un genoma sin ``functional.tsv`` (poca anotación) pero con
    ``tf_candidates.tsv``, para conservar longitud y composición. Si no hay,
    cae a cualquier genoma no usado en train.
    """
    root = Path(data_root)
    excluded = set(training_genomes)
    candidates = [g for g in discover_genomes(root) if g not in excluded]
    if not candidates:
        raise ValueError("No hay genomas retenidos para predecir.")

    def score(genome: str) -> tuple[int, int, str]:
        no_functional = not (
            root / FUNCTIONAL_TEMPLATE.format(genome=genome)).exists()
        has_tf = (root / TF_TEMPLATE.format(genome=genome)).exists()
        # Primero sin functional, luego con tf_candidates (composición).
        return (-int(no_functional), -int(has_tf), genome)

    return sorted(candidates, key=score)[0]


def predict_genome(
    data_root: Path | str,
    out_root: Path | str,
    genome: str,
    *,
    model_path: Path | str | None = None,
    use_functional: bool = True,
    use_go: bool = False,
) -> dict[str, Any]:
    """Aplica el modelo a un genoma y escribe ``predictions.tsv``."""
    import joblib

    root = Path(data_root)
    out = Path(out_root)
    genome = _safe_genome(genome)
    path = Path(model_path) if model_path else _model_path(out)
    if not path.exists():
        raise FileNotFoundError(f"Falta el modelo entrenado: {path}")
    artifact = joblib.load(path)
    rows, summary = predictions_for_genome(
        artifact, root, genome,
        use_functional=use_functional,
        use_go=use_go,
    )
    output = out / MODULE_ID / genome / "predictions.tsv"
    write_tsv(output, rows, OUTPUT_COLUMNS)
    summary["output"] = str(output)
    summary["columns"] = list(OUTPUT_COLUMNS)
    return summary


# ---------------------------------------------------------------------------
# Benchmark
# ---------------------------------------------------------------------------


def benchmark_catalog(
    data_root: Path | str,
    out_root: Path | str,
    *,
    model_path: Path | str | None = None,
    max_benchmark_per_class: int = 500,
    use_functional: bool = True,
    use_go: bool = False,
) -> dict[str, Any]:
    """Recalcula el benchmark sobre los genomas retenidos del artefacto."""
    import joblib

    root = Path(data_root)
    out = Path(out_root)
    path = Path(model_path) if model_path else _model_path(out)
    if not path.exists():
        raise FileNotFoundError(f"Falta el modelo entrenado: {path}")
    artifact = joblib.load(path)
    validation_genomes = list(artifact.get("validation_genomes", []))
    train_genomes = list(artifact.get("train_genomes", []))
    if not validation_genomes:
        raise ValueError("El modelo no guarda genomas de validación.")
    if set(train_genomes) & set(validation_genomes):  # pragma: no cover
        raise AssertionError("fuga de genomas entre train y validación")
    examples, stats = build_examples(
        root, validation_genomes,
        max_per_class_per_genome=max_benchmark_per_class,
        use_functional=use_functional,
        use_go=use_go,
        structure_available=artifact.get("structure_available"),
    )
    metrics = evaluate_examples(artifact, examples)
    metrics.update({
        "module": MODULE_ID,
        "version": VERSION,
        "model": MODEL_KIND,
        "label_rule": artifact.get("label_rule", ""),
        "train_rows": 0,
        "validation_rows": len(examples),
        "train_genomes": len(train_genomes),
        "validation_genomes": len(validation_genomes),
        "overlap": 0,
        "limits": _limits(),
    })
    _write_metrics(out, metrics)
    _write_per_class(out / MODULE_ID / "per_class.tsv", metrics)
    summary = _summary_payload(
        stage="benchmark",
        data_root=root,
        out_root=out,
        genomes=discover_genomes(root),
        train_genomes=train_genomes,
        validation_genomes=validation_genomes,
        train_stats={"kept": 0, "rows_total": 0, "skipped_unknown": 0,
                     "kept_label_counts": {}},
        validation_stats=stats,
        metrics=metrics,
        model_params=artifact.get("model_params", {}),
    )
    _write_summary(out, summary)
    return summary


# ---------------------------------------------------------------------------
# Contrato de módulo GUI
# ---------------------------------------------------------------------------


def status_fn(data_root: Path) -> ModuleStatus:
    genomes = discover_genomes(data_root)
    if len(genomes) < 2:
        return ModuleStatus(False, (
            "Se necesitan al menos 2 genomas con regulation/<genoma>/genes.tsv.",
            "Este módulo no descarga datos.",
        ))
    model = _model_path(Path(data_root).parent / "out")
    return ModuleStatus(True, detail={
        "genomes": len(genomes),
        "model_present": model.exists(),
        "model": str(model),
    })


def selftest_fn() -> str:
    assert OUTPUT_COLUMNS == (
        "genome", "protein_id", "gene_id", "gene_name", "contig", "start",
        "end", "strand", "protein_class", "protein_subclass", "family",
        "confidence", "evidence", "source",
    )
    assert UNKNOWN not in TRAIN_CLASSES
    assert set(TRAIN_CLASSES) | {UNKNOWN} == set(CLASSES)
    train, validation = split_genomes([f"g{i}" for i in range(10)], seed=7)
    assert train and validation and not (set(train) & set(validation))
    tfidf = ProductTfidf.fit(["DNA polymerase alpha", "DNA ligase"])
    vector = tfidf.transform("DNA polymerase")
    assert len(vector) == len(tfidf.tokens)
    assert all(math.isfinite(value) for value in vector)
    return "contrato de columnas, split por genoma y TF-IDF OK"


def _options() -> tuple[Option, ...]:
    return (
        Option("stage", "Etapa", "select", "train",
               help="train entrena y evalúa; predict aplica a un genoma; "
                    "benchmark recalcula sobre genomas retenidos.",
               choices=("train", "predict", "benchmark")),
        Option("genome", "Genoma objetivo", "text", "",
               help="Para predict; vacío elige un genoma retenido mal "
                    "documentado."),
        Option("validation_fraction", "Fracción de validación", "float", 0.25,
               help="Genomas retenidos; nunca filas sueltas.", min=0.1,
               max=0.5, step=0.05),
        Option("seed", "Semilla", "int", 42, min=0, max=2_147_483_647),
        Option("max_per_class_per_genome", "Tope train por clase/genoma",
               "int", 200, min=1, max=100_000,
               help="Submuestreo determinista de clases mayoritarias."),
        Option("max_benchmark_per_class", "Tope benchmark por clase/genoma",
               "int", 500, min=1, max=100_000),
        Option("max_iter", "Iteraciones del modelo", "int", 120, min=10,
               max=1000),
        Option("learning_rate", "Learning rate", "float", 0.1, min=0.01,
               max=1.0, step=0.01),
        Option("max_leaf_nodes", "Hojas máximas", "int", 31, min=3,
               max=255),
        Option("min_samples_leaf", "Muestras mínimas por hoja", "int", 20,
               min=1, max=1000),
        Option("use_functional", "Usar functional.tsv", "bool", True,
               help="Anotación ab initio opcional; también genera non_DNA."),
        Option("use_go", "Usar GO local", "bool", False,
               help="Opcional y offline; baja la confianza de la etiqueta."),
    )


@credit("SRC:hmmer", "SRC:pfam", "SRC:diamond", "SRC:uniprot", "SRC:go", role="features de entrada del clasificador")
def run_fn(ctx: RunContext, genome: str = "") -> ModuleResult:
    config = dict(ctx.config or {})
    stage = str(config.get("stage", "train"))
    target = _clean(config.get("genome") or genome)
    params = {
        "max_iter": config.get("max_iter"),
        "learning_rate": config.get("learning_rate"),
        "max_leaf_nodes": config.get("max_leaf_nodes"),
        "min_samples_leaf": config.get("min_samples_leaf"),
    }
    try:
        if stage == "train":
            summary = train_catalog(
                ctx.data_root, ctx.out_root,
                validation_fraction=float(config.get("validation_fraction", 0.25)),
                seed=int(config.get("seed", 42)),
                max_per_class_per_genome=int(
                    config.get("max_per_class_per_genome", 200)),
                max_benchmark_per_class=int(
                    config.get("max_benchmark_per_class", 500)),
                use_functional=bool(config.get("use_functional", True)),
                use_go=bool(config.get("use_go", False)),
                model_params=params,
            )
            out = Path(ctx.out_root) / MODULE_ID
            return ModuleResult(
                MODULE_ID, True,
                outputs={
                    "model": out / "model.joblib",
                    "metrics": out / "metrics.json",
                    "per_class": out / "per_class.tsv",
                    "summary": out / "summary.json",
                },
                metrics={
                    "macro_f1": summary["benchmark"].get("macro_f1"),
                    "balanced_accuracy": summary["benchmark"].get(
                        "balanced_accuracy"),
                    "train_rows": summary["rows"].get("train"),
                    "validation_rows": summary["rows"].get("validation"),
                    "train_genomes": summary["split"]["train_genomes"],
                    "validation_genomes": summary["split"]["validation_genomes"],
                },
                warnings=_limits(),
            )
        if stage == "benchmark":
            summary = benchmark_catalog(
                ctx.data_root, ctx.out_root,
                max_benchmark_per_class=int(
                    config.get("max_benchmark_per_class", 500)),
                use_functional=bool(config.get("use_functional", True)),
                use_go=bool(config.get("use_go", False)),
            )
            return ModuleResult(
                MODULE_ID, True,
                outputs={
                    "metrics": Path(ctx.out_root) / MODULE_ID / "metrics.json",
                    "per_class": Path(ctx.out_root) / MODULE_ID / "per_class.tsv",
                    "summary": Path(ctx.out_root) / MODULE_ID / "summary.json",
                },
                metrics=summary["benchmark"],
                warnings=_limits(),
            )
        if stage == "predict":
            if not target:
                import joblib

                model_path = _model_path(ctx.out_root)
                if not model_path.exists():
                    return ModuleResult(
                        MODULE_ID, False,
                        error="Entrena primero o indica un genoma objetivo.")
                artifact = joblib.load(model_path)
                target = select_target_genome(
                    ctx.data_root, artifact.get("train_genomes", []))
            summary = predict_genome(
                ctx.data_root, ctx.out_root, target,
                use_functional=bool(config.get("use_functional", True)),
                use_go=bool(config.get("use_go", False)),
            )
            out = Path(ctx.out_root) / MODULE_ID / target / "predictions.tsv"
            return ModuleResult(
                MODULE_ID, True,
                outputs={"predictions": out},
                metrics={
                    "genome": target,
                    "rows": summary["rows"],
                    "abstained": summary.get("abstained", 0),
                    "seen_in_training": summary["seen_in_training"],
                    "by_class": summary["by_class"],
                },
                warnings=[
                    "Todas las predicciones son candidate/functional_prior.",
                    "Sin composición ni tablas laterales ni functional el "
                    "modelo se abstiene con unknown/low.",
                ],
            )
        return ModuleResult(MODULE_ID, False, error=f"Etapa inválida: {stage}")
    except (ValueError, FileNotFoundError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))


MODULE = Module(
    id=MODULE_ID,
    name="Clasificador de proteínas del catálogo",
    summary="Entrena con proteínas ya anotadas del catálogo y aplica el "
            "modelo a un genoma nuevo; split y benchmark agrupados por "
            "genoma, sin gold.",
    order=29,
    category="anotación",
    scope="catalog",
    modes=("catalog", "benchmark"),
    version=VERSION,
    docs="modules/catalog_protein_classifier/README.md",
    options=_options(),
    input_kind=None,
    run_label="Entrenar / predecir / evaluar",
    consumes=("genes", "tf_candidates", "functional_annotation"),
    produces=("catalog_protein_class_labels",),
    deliverable="catalog_protein_class_labels",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: (
        "minutos a decenas de minutos sobre 442 genomas"
        if (cfg or {}).get("stage", "train") != "predict"
        else "~1 minuto por genoma objetivo"
    ),
)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("train", "predict", "benchmark"),
                        default="train")
    parser.add_argument("--data-root", type=Path,
                        default=PROJECT_ROOT / "data")
    parser.add_argument("--out-root", type=Path,
                        default=PROJECT_ROOT / "out")
    parser.add_argument("--genome", default="")
    parser.add_argument("--validation-fraction", type=float, default=0.25)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--max-per-class", type=int, default=200)
    parser.add_argument("--max-benchmark-per-class", type=int, default=500)
    parser.add_argument("--max-iter", type=int, default=120)
    parser.add_argument("--learning-rate", type=float, default=0.1)
    parser.add_argument("--max-leaf-nodes", type=int, default=31)
    parser.add_argument("--min-samples-leaf", type=int, default=20)
    parser.add_argument("--no-functional", action="store_true")
    parser.add_argument("--use-go", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    params = {
        "max_iter": args.max_iter,
        "learning_rate": args.learning_rate,
        "max_leaf_nodes": args.max_leaf_nodes,
        "min_samples_leaf": args.min_samples_leaf,
    }
    try:
        if args.mode == "train":
            summary = train_catalog(
                args.data_root, args.out_root,
                validation_fraction=args.validation_fraction,
                seed=args.seed,
                max_per_class_per_genome=args.max_per_class,
                max_benchmark_per_class=args.max_benchmark_per_class,
                use_functional=not args.no_functional,
                use_go=args.use_go,
                model_params=params,
            )
        elif args.mode == "predict":
            genome = args.genome
            if not genome:
                import joblib

                artifact = joblib.load(_model_path(args.out_root))
                genome = select_target_genome(
                    args.data_root, artifact.get("train_genomes", []))
            summary = predict_genome(
                args.data_root, args.out_root, genome,
                use_functional=not args.no_functional,
                use_go=args.use_go,
            )
        else:
            summary = benchmark_catalog(
                args.data_root, args.out_root,
                max_benchmark_per_class=args.max_benchmark_per_class,
                use_functional=not args.no_functional,
                use_go=args.use_go,
            )
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}")
        return 2
    if args.json:
        print(json.dumps(summary, ensure_ascii=False, indent=2))
    elif args.mode == "train":
        bench = summary["benchmark"]
        print(f"train={summary['rows']['train']} "
              f"validation={summary['rows']['validation']} "
              f"genomas train/val="
              f"{summary['split']['train_genomes']}/"
              f"{summary['split']['validation_genomes']} "
              f"macro_f1={bench.get('macro_f1', 0):.4f} "
              f"balanced_acc={bench.get('balanced_accuracy', 0):.4f} "
              f"status={bench['status']}")
    elif args.mode == "predict":
        print(f"genoma={summary['genome']} filas={summary['rows']} "
              f"abstenidos={summary.get('abstained', 0)} "
              f"visto_en_train={summary['seen_in_training']} "
              f"salida={summary['output']}")
    else:
        bench = summary["benchmark"]
        print(f"macro_f1={bench.get('macro_f1', 0):.4f} "
              f"balanced_acc={bench.get('balanced_accuracy', 0):.4f} "
              f"n={bench.get('n', 0)} status={bench['status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
