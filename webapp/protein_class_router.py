"""Router heurístico de clase de proteína (sin red y sin modelos).

Clasifica una fila de anotación en una de las siete clases del rediseño y
elige la rama de análisis. Es una heurística conservadora: no infiere
función, sustrato ni reacción, y no confirma ninguna anotación.

Regla clave
-----------
``sigma_regulator`` nunca se enruta como ``enzyme``. En esta rama F2
(EnzyMM/M-CSA) y F3 (P2Rank) detectan plantilla y cavidad, no reacción: no
son evidencia enzimática. Un factor sigma no es un enzima fallido, es otra
rama. Por eso ``route`` es ``sigma_regulator`` aunque el texto contenga
palabras como "polymerase" (p. ej. "RNA polymerase sigma factor").

Supuestos
---------
- ``tm`` se interpreta como número/indicador de segmentos transmembrana. Un
  flotante entre 0 y 1 no se cuenta, porque podría ser un TM-score de
  Foldseek y no un conteo de hélices.
- ``context`` y ``neighbor_products`` se leen solo para explicar un
  ``unknown``; no asignan clase a esta proteína.
- HTH se envía a la rama sigma/regulador según el diseño. HTH no es
  específico de sigma: la confianza baja salvo que exista texto sigma
  explícito. Por la prioridad del diseño, un regulador con HTH también cae
  en ``sigma_regulator``; ``other_regulator`` queda para texto de regulador
  sin HTH ni señal sigma.
- Las subunidades core de la RNA polimerasa (rpoA/B/C/Z, "subunit",
  "DNA-directed") se dejan en la rama enzima. Solo "RNA polymerase" sin marca
  de core se trata como sigma tentativo de baja confianza.
- "membrane" + TM es una señal débil: se usa como transportador tentativo
  solo cuando no hay una clase más específica (enzima, regulador o
  estructural). No toda proteína de membrana es un transportador.
- Además de la lista base de palabras enzimáticas se aceptan sufijos
  frecuentes (p. ej. lactamase, dismutase); no se usa una regla genérica
  "-asa" para evitar falsos positivos.
- Un ``ec`` presente en la fila se acepta como evidencia enzimática de
  confianza media; el router no valida ni completa ese EC.
- Una fila sin señales devuelve ``unknown``; la ausencia de señal no
  demuestra ausencia de función.
"""
from __future__ import annotations

import re
from collections.abc import Mapping
from typing import Any

PROTEIN_CLASSES: tuple[str, ...] = (
    "enzyme_like",
    "sigma_regulator",
    "other_regulator",
    "transporter",
    "ribosomal",
    "structural_accessory",
    "unknown",
)

ROUTES: tuple[str, ...] = (
    "enzyme",
    "sigma_regulator",
    "regulator",
    "transporter",
    "ribosomal",
    "structural",
    "unknown",
)

_CLASS_ROUTE: dict[str, str] = {
    "enzyme_like": "enzyme",
    "sigma_regulator": "sigma_regulator",
    "other_regulator": "regulator",
    "transporter": "transporter",
    "ribosomal": "ribosomal",
    "structural_accessory": "structural",
    "unknown": "unknown",
}

#: Campos que describen a la propia proteína, no a sus vecinas.
_PRIMARY_FIELDS: tuple[str, ...] = (
    "description", "product", "name", "gene", "gene_name",
)
_SECONDARY_FIELDS: tuple[str, ...] = ("domain", "pfam", "uniprot", "family")
_WEAK_FIELDS: tuple[str, ...] = ("context", "neighbor_products")

#: Palabras enzimáticas del diseño, más sufijos frecuentes y explícitos.
_ENZYME_TERMS: tuple[str, ...] = (
    "synthase", "dehydrogenase", "reductase", "transferase", "kinase",
    "peptidase", "protease", "hydrolase", "oxidase", "decarboxylase",
    "aminotransferase", "isomerase", "epimerase", "phosphatase", "esterase",
    "lipase", "nuclease", "polymerase", "oxidoreductase",
    "lactamase", "lysozyme", "amylase", "cellulase", "chitinase", "peroxidase",
    "catalase", "phosphorylase", "carboxylase", "lyase", "ligase",
    "sulfatase", "lactonase", "amidase", "deaminase",
    "synthetase", "dismutase", "mutase", "gyrase", "helicase",
    "oxygenase", "cyclase", "recombinase", "integrase", "transposase",
)

_SIGMA_FACTOR_RE = re.compile(
    r"\bsigma factor\b|"
    r"\brna polymerase sigma\b|"
    r"\bsigma[- ]?(?:70|54|43|38|32|28|24|19|18)[- ]?factor\b|"
    r"\becf sigma\b|\bsigma[- ]?ecf\b",
    re.I,
)
_SIGMA_GENE_RE = re.compile(
    r"\b(?:sig[abcdefghiklmvwxyz]|rpo[defhns]|flia|feci|algu)\b",
    re.I,
)
_SIGMA_FAMILY_RE = re.compile(
    r"\bsigma[- ]?(?:70|54|43|38|32|28|24|19|18)\b",
    re.I,
)
_SIGMA_BARE_RE = re.compile(r"\bsigma\b", re.I)
_RNAP_RE = re.compile(r"\brna polymerases?\b", re.I)
_RNAP_CORE_RE = re.compile(
    r"\brna polymerase (?:core|holoenzyme|subunit)\b|"
    r"\bdna[- ]directed rna polymerase\b|\brpo[abcz]\b",
    re.I,
)
_ANTI_SIGMA_RE = re.compile(
    r"anti[- ]?sigma|regulator of sigma|"
    r"sigma[- ]?(?:factor[- ]?)?regulator|"
    r"\brsd\b|\brse[ab]\b|\bflgm\b",
    re.I,
)
_SIGMA_PFAM: frozenset[str] = frozenset(
    {"PF00140", "PF04539", "PF04542", "PF04545", "PF08281"}
)

_HTH_TEXT_RE = re.compile(
    r"\bhth\b|\bhth[_-]|helix[- ]turn[- ]helix",
    re.I,
)
_HTH_PFAM: frozenset[str] = frozenset(
    {"PF01381", "PF00196", "PF12833", "PF13412", "PF12728"}
)

_TRANSPORT_EXPLICIT_RE = re.compile(
    r"\btransporters?\b|\bpermeases?\b|\bsymporters?\b|\bantiporters?\b|"
    r"\btranslocases?\b|\babc transporters?\b|\bmfs transporters?\b|"
    r"\befflux pumps?\b|\btonb\b|\bporins?\b|\bchannels?\b|"
    r"\btransport proteins?\b|\btransport systems?\b",
    re.I,
)
_TRANSPORT_GENERIC_RE = re.compile(
    r"\btransport\b|\babc\b|\bmfs\b|\brnd\b|\bmate\b|\befflux\b|"
    r"\buptake\b|\bpumps?\b|\bcarriers?\b",
    re.I,
)
_MEMBRANE_RE = re.compile(
    r"\bmembranes?\b|\btransmembrane\b|\b7tm\b|\bintegral membrane\b",
    re.I,
)
_ELECTRON_TRANSFER_RE = re.compile(r"\belectron[- ](?:transport|transfer)\b", re.I)

_RIBOSOMAL_RE = re.compile(
    r"\bribosomal\b|\bribosomes?\b|\brrnas?\b|\b(?:30|50|70)s\b",
    re.I,
)
_RIBOSOMAL_GENE_RE = re.compile(r"\b(?:rps|rpl|rpm)[a-z]\b", re.I)

_REGULATOR_TF_RE = re.compile(
    r"\btranscriptional regulator\b|\btranscription factor\b", re.I,
)
_REGULATOR_DNA_RE = re.compile(r"\bdna[- ]binding\b", re.I)
_REGULATOR_RESPONSE_RE = re.compile(r"\bresponse regulator\b", re.I)
_REGULATOR_REPRESSOR_RE = re.compile(r"\brepressor\b", re.I)
_REGULATOR_GENERIC_RE = re.compile(
    r"\bregulator\b|\bregulatory protein\b|\btwo[- ]component\b|"
    r"\b(?:luxr|lysr|arac|tetr|crp|fnr|marr|soxr|soxs)\b",
    re.I,
)

_STRUCTURAL_CHAPERONE_RE = re.compile(
    r"\bchaperon(?:e|in)?s?\b|\bchaperonins?\b", re.I,
)
_STRUCTURAL_TOXIN_RE = re.compile(r"\bantitoxins?\b|\btoxins?\b", re.I)
_STRUCTURAL_RE = re.compile(
    r"\bstructural\b|\baccessory\b|\bscaffolds?\b|\bcurli\b|"
    r"\bfimbri\w*\b|\bpili\w*\b|\bcapsules?\b",
    re.I,
)

_GENERIC_TEXT_RE = re.compile(
    r"\bhypothetical protein\b|\buncharacteri[sz]ed\b|"
    r"\bunknown protein\b|\bduf\d+\b|\bpredicted protein\b|"
    r"\bconserved protein\b",
    re.I,
)

_EC_RE = re.compile(r"\b[1-7]\.\d{1,2}\.\d{1,2}\.\d{1,2}\b")

_FALSE_STRINGS = frozenset({
    "", "0", "0.0", "false", "no", "none", "null", "nan", "unknown", "unk",
    "-", "n/a", "na", "absent", "negative",
})
_TRUE_STRINGS = frozenset({
    "1", "true", "yes", "y", "si", "sí", "present", "detected", "positive",
    "+", "tm", "transmembrane", "hth", "helix-turn-helix", "helix turn helix",
})
_NO_TM_STRINGS = (
    "no tm", "sin tm", "no transmembrane", "sin transmembrane", "without",
    "absent", "negative", "none", "null", "nan", "unknown", "not detected",
    "not present",
)
_NUMBER_RE = re.compile(r"-?\d+(?:[.,]\d+)?")


def _text(value: Any) -> str:
    """Convierte cualquier valor de fila en texto, sin perder anidamientos."""
    if value is None:
        return ""
    if isinstance(value, str):
        return value
    if isinstance(value, Mapping):
        return " ".join(
            f"{_text(key)} {_text(item)}" for key, item in value.items()
        )
    if isinstance(value, (list, tuple, set, frozenset)):
        return " ".join(_text(item) for item in value)
    return str(value)


def _field_text(row: Mapping[str, Any], fields: tuple[str, ...]) -> str:
    return " ".join(
        _text(row.get(field)) for field in fields if row.get(field) is not None
    )


def _flag(value: Any) -> bool:
    """Interpreta banderas y conteos: ``True``, 1+, "yes", "6", [1, 2]..."""
    if value is None:
        return False
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return float(value) >= 1.0
    if isinstance(value, str):
        low = value.strip().lower()
        if low in _FALSE_STRINGS:
            return False
        if any(token in low for token in _NO_TM_STRINGS):
            return False
        if low in _TRUE_STRINGS:
            return True
        match = _NUMBER_RE.search(low)
        if match:
            try:
                return float(match.group(0).replace(",", ".")) >= 1.0
            except ValueError:
                pass
        return any(
            token in low
            for token in ("tm", "transmembrane", "helix", "hth", "present")
        )
    if isinstance(value, Mapping):
        for key in ("count", "n", "tm", "segments", "n_tm", "value", "present"):
            if key in value:
                return _flag(value[key])
        return any(_flag(item) for item in value.values())
    if isinstance(value, (list, tuple, set, frozenset)):
        return any(_flag(item) for item in value)
    return bool(value)


def _has_tm(row: Mapping[str, Any]) -> bool:
    return _flag(row.get("tm"))


def _has_hth(row: Mapping[str, Any], strong_text: str) -> bool:
    value = row.get("hth")
    if isinstance(value, str):
        if _HTH_TEXT_RE.search(value) or _flag(value):
            return True
    elif _flag(value):
        return True
    if _HTH_TEXT_RE.search(strong_text):
        return True
    upper = strong_text.upper()
    return any(accession in upper for accession in _HTH_PFAM)


def _first_term(text: str, terms: tuple[str, ...]) -> str:
    """Primer término presente, prefiriendo el más largo (``oxidoreductase``)."""
    low = text.lower()
    for term in sorted(terms, key=len, reverse=True):
        if term in low:
            return term
    return ""


def _sigma_evidence(text: str) -> tuple[str, str]:
    """Devuelve ``(tipo, etiqueta)``; ``tipo`` vacío si no hay señal sigma."""
    if _ANTI_SIGMA_RE.search(text):
        return "", ""
    match = _SIGMA_FACTOR_RE.search(text)
    if match:
        return "factor", "factor sigma explícito"
    upper = text.upper()
    if any(accession in upper for accession in _SIGMA_PFAM):
        return "pfam", "dominio Pfam de sigma"
    match = _SIGMA_GENE_RE.search(text)
    if match:
        return "gene", "gen/nombre de factor sigma"
    match = _SIGMA_FAMILY_RE.search(text)
    if match:
        return "family", "familia sigma"
    if _SIGMA_BARE_RE.search(text):
        return "sigma", "señal sigma"
    # Las subunidades core de la RNA polimerasa no son factores sigma; se
    # dejan a la rama enzima (contienen "polymerase").
    if _RNAP_CORE_RE.search(text):
        return "", ""
    if _RNAP_RE.search(text):
        return "rnap", "RNA polimerasa (posible factor sigma)"
    return "", ""


def _transport_evidence(text: str) -> tuple[str, str]:
    """Devuelve ``(tipo, etiqueta)`` para transporte; ``tipo`` vacío si no hay."""
    if _ELECTRON_TRANSFER_RE.search(text):
        # "electron transport" describe una cadena redox, no un transportador.
        return "", ""
    if _TRANSPORT_EXPLICIT_RE.search(text):
        return "explicit", "transportador/permeasa"
    if _TRANSPORT_GENERIC_RE.search(text):
        return "generic", "señal de transporte"
    if _MEMBRANE_RE.search(text):
        return "membrane", "membrana"
    return "", ""


def _ribosomal_evidence(text: str) -> tuple[str, str]:
    if _RIBOSOMAL_RE.search(text):
        return "strong", "ribosomal"
    if _RIBOSOMAL_GENE_RE.search(text):
        return "gene", "gen ribosomal"
    return "", ""


def _regulator_evidence(text: str) -> tuple[str, str]:
    if _REGULATOR_TF_RE.search(text):
        return "strong", "regulador transcripcional/factor de transcripción"
    if _REGULATOR_DNA_RE.search(text):
        return "strong", "proteína de unión a ADN"
    if _REGULATOR_RESPONSE_RE.search(text):
        return "strong", "regulador de respuesta"
    if _REGULATOR_REPRESSOR_RE.search(text):
        return "strong", "represor"
    if _REGULATOR_GENERIC_RE.search(text):
        return "generic", "regulador"
    return "", ""


def _structural_evidence(text: str) -> tuple[str, str]:
    if _STRUCTURAL_CHAPERONE_RE.search(text):
        return "chaperone", "chaperona"
    if _STRUCTURAL_TOXIN_RE.search(text):
        return "toxin", "toxina/antitoxina"
    if _STRUCTURAL_RE.search(text):
        return "structural", "proteína estructural/accesoria"
    return "", ""


def _ec_text(row: Mapping[str, Any]) -> str:
    match = _EC_RE.search(_text(row.get("ec")))
    return match.group(0) if match else ""


def _result(
    protein_class: str,
    confidence: str,
    reason: str,
) -> dict[str, Any]:
    return {
        "protein_class": protein_class,
        "class_confidence": confidence,
        "class_reason": reason,
        "route": _CLASS_ROUTE[protein_class],
    }


def _downgrade(confidence: str) -> str:
    if confidence == "high":
        return "medium"
    if confidence == "medium":
        return "low"
    return confidence


def route_record(row: Mapping[str, Any]) -> dict[str, Any]:
    """Asigna clase, confianza, motivo y rama a una fila de anotación.

    Solo usa los campos presentes en ``row``; no consulta red, bases de datos
    ni modelos. La función es pura y no modifica la fila de entrada.

    Orden explícito de prioridad:
    anti-sigma -> sigma/HTH -> transportador con TM -> ribosomal -> enzima ->
    regulador -> estructural -> membrana con TM (tentativa) -> desconocida.
    """
    if row is None:
        return _result(
            "unknown", "unknown", "sin fila para clasificar",
        )
    if not isinstance(row, Mapping) and not callable(getattr(row, "get", None)):
        return _result(
            "unknown", "unknown", "la fila no es un mapeo; no se clasifica",
        )

    primary = _field_text(row, _PRIMARY_FIELDS)
    secondary = _field_text(row, _SECONDARY_FIELDS)
    strong = f"{primary} {secondary}".strip()
    weak = _field_text(row, _WEAK_FIELDS)
    has_tm = _has_tm(row)
    has_hth = _has_hth(row, strong)

    anti_sigma = bool(_ANTI_SIGMA_RE.search(strong))
    sigma_kind, sigma_label = _sigma_evidence(strong)
    transport_kind, transport_label = _transport_evidence(strong)
    ribosomal_kind, ribosomal_label = _ribosomal_evidence(strong)
    regulator_kind, regulator_label = _regulator_evidence(strong)
    structural_kind, structural_label = _structural_evidence(strong)

    enzyme_primary = _first_term(primary, _ENZYME_TERMS)
    enzyme_secondary = _first_term(secondary, _ENZYME_TERMS)
    enzyme_term = enzyme_primary or enzyme_secondary
    ec_value = _ec_text(row)

    # 1. Un anti-sigma regula a sigma pero no es un factor sigma.
    if anti_sigma:
        return _result(
            "other_regulator",
            "medium",
            "regulador de sigma; no es factor sigma; "
            "rama regulador; F2/F3 no aplican como enzima",
        )

    # 2. Sigma explícito, gen/familia sigma o dominio HTH.
    if sigma_kind:
        if sigma_kind in {"factor", "pfam"}:
            confidence = "high"
        elif sigma_kind in {"rnap", "sigma"}:
            confidence = "low"
        else:
            confidence = "medium"
        if sigma_kind in {"rnap", "sigma"}:
            reason = (
                f"{sigma_label}; rama sigma/regulador tentativa; "
                "F2/F3 no aplican como enzima"
            )
        else:
            reason = f"{sigma_label}; rama sigma; F2/F3 no aplican como enzima"
        if enzyme_term:
            reason = (
                f"{sigma_label}; señal enzimática subordinada por prioridad; "
                "F2/F3 no aplican como enzima"
            )
        return _result("sigma_regulator", confidence, reason)

    if has_hth:
        confidence = "low"
        if enzyme_term:
            reason = (
                "dominio HTH; señal enzimática subordinada; "
                "F2/F3 no aplican como enzima"
            )
        else:
            reason = (
                "dominio HTH; rama sigma/regulador tentativa; "
                "F2/F3 no aplican como enzima"
            )
        return _result("sigma_regulator", confidence, reason)

    # 3. Transportador: la palabra de transporte debe venir con TM.
    if has_tm and transport_kind == "explicit":
        confidence = "high"
        if enzyme_term:
            confidence = _downgrade(confidence)
        return _result(
            "transporter",
            confidence,
            f"{transport_label} con TM; rama transportador, "
            "sustrato no inferido",
        )
    if has_tm and transport_kind == "generic":
        confidence = "medium"
        if enzyme_term:
            confidence = _downgrade(confidence)
        return _result(
            "transporter",
            confidence,
            f"{transport_label} con TM; rama transportador, "
            "sustrato no inferido",
        )

    # 4. Ribosomal antes que enzima: no forzar la rama enzimática.
    if ribosomal_kind:
        confidence = "high" if ribosomal_kind == "strong" else "medium"
        reason = (
            f"{ribosomal_label}; rama ribosomal; "
            "no se fuerza hipótesis enzimática"
        )
        if enzyme_term:
            reason = (
                f"{ribosomal_label}; señal enzimática subordinada; "
                "rama ribosomal"
            )
        return _result("ribosomal", confidence, reason)

    # 5. Enzima por palabra clave o EC anotado.
    if enzyme_term:
        confidence = "high" if enzyme_primary else "medium"
        if regulator_kind or structural_kind:
            confidence = _downgrade(confidence)
        reason = f"palabra clave enzimática ({enzyme_term}); rama enzima"
        return _result("enzyme_like", confidence, reason)
    if ec_value:
        return _result(
            "enzyme_like",
            "medium",
            f"EC anotado ({ec_value}); rama enzima",
        )

    # 6. Regulador sin señal sigma/HTH.
    if regulator_kind:
        confidence = "high" if regulator_kind == "strong" else "medium"
        if structural_kind:
            confidence = _downgrade(confidence)
        return _result(
            "other_regulator",
            confidence,
            f"{regulator_label}; rama regulador (diana no inferida)",
        )

    # 7. Estructural/accesoria.
    if structural_kind:
        confidence = "high" if structural_kind != "structural" else "medium"
        return _result(
            "structural_accessory",
            confidence,
            f"{structural_label}; rama estructural",
        )

    # 8. Membrana con TM pero sin palabra clave de transporte: tentativa.
    if has_tm and transport_kind == "membrane":
        return _result(
            "transporter",
            "low",
            "membrana con TM sin palabra clave de transporte; "
            "rama transportador tentativa, sustrato no inferido",
        )

    # 9. Sin evidencia suficiente.
    if _GENERIC_TEXT_RE.search(strong):
        reason = (
            "anotación genérica (hypothetical/uncharacterized); "
            "sin señal de clase"
        )
    elif transport_kind == "membrane" and not has_tm:
        reason = "membrana sin TM; no se enruta como transportador"
    elif transport_kind and not has_tm:
        reason = (
            "señal de transporte sin TM; no se enruta como transportador"
        )
    elif has_tm:
        reason = (
            "TM sin palabra clave de transporte; "
            "no se enruta como transportador"
        )
    elif weak:
        reason = "solo contexto/vecindad; no se infiere la clase de esta proteína"
    elif _flag(row.get("signal_peptide")):
        reason = "péptido señal sin señal de clase; no se infiere función"
    else:
        reason = "sin evidencia de clase en los campos disponibles"
    return _result("unknown", "unknown", reason)


__all__ = ["PROTEIN_CLASSES", "ROUTES", "route_record"]
