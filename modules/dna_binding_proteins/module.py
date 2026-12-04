"""``dna_binding_proteins``: clasificación conservadora de proteínas que se
unen al ADN en bacterias, más allá de TF y sigma.

El módulo **no** demuestra unión ni función: emite un *prior* funcional a
partir de anotación textual (producto/función), dominios declarados en
``tf_candidates.tsv``/``sigma_factors.tsv``, GO local opcional, una tabla
``functional.tsv`` opcional y, si existe, un dataset estructural de contactos.
Todas las filas llevan ``claim_level=functional_prior`` y
``status=candidate``.

Reglas de diseño:

- Un candidato TF solo se clasifica como ``TF`` si ``tf_candidates.tsv``
  declara un dominio DBD (``hmm_dbd``) o homología TF (``diamond_tf=yes``).
  Un ``tf_candidate=yes`` sin DBD queda como ``unknown``/otra clase.
- No se usa el nombre del gen como única evidencia. Las reglas leen
  producto/función/dominio/GO; un gen llamado ``recA`` con producto
  ``hypothetical protein`` no se clasifica como reparación.
- Ante señales ambiguas (p. ej. una nucleasa sin sustrato DNA declarado,
  un inhibidor de una enzima, una helicasa sin DNA) la clase es ``unknown``.
- ``data/structures/pdb_contacts`` solo aporta la marca
  ``structure_contact=available`` a nivel de dataset: no se asigna un PDB a
  un gen, no se afirma contacto y no se cuenta como canal de confianza sin
  identidad proteína-estructura.
- No hay red, ni descarga de datos, ni modificación de otros módulos.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any, Iterable, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "dna_binding_proteins"
VERSION = "0.1.0"

#: Clases estables de salida. Ver ``CLASS_LABELS`` para la etiqueta legible.
CLASS_TF = "TF"
CLASS_SIGMA = "sigma"
CLASS_NAP = "NAP"
CLASS_RNAP = "RNAP_subunit"
CLASS_DNA_POLYMERASE = "DNA_polymerase"
CLASS_DNA_LIGASE = "DNA_ligase"
CLASS_SSDNA_BINDING = "ssDNA_binding"
CLASS_RECOMBINASE = "recombinase_integrase_transposase"
CLASS_DNA_REPAIR = "DNA_repair"
CLASS_HELICASE = "helicase_topoisomerase_gyrase"
CLASS_RM = "restriction_modification_methyltransferase"
CLASS_NUCLEASE = "nuclease_other_DNA_binding"
CLASS_UNKNOWN = "unknown"

CLASSES = (
    CLASS_TF,
    CLASS_SIGMA,
    CLASS_NAP,
    CLASS_RNAP,
    CLASS_DNA_POLYMERASE,
    CLASS_DNA_LIGASE,
    CLASS_SSDNA_BINDING,
    CLASS_RECOMBINASE,
    CLASS_DNA_REPAIR,
    CLASS_HELICASE,
    CLASS_RM,
    CLASS_NUCLEASE,
    CLASS_UNKNOWN,
)

#: Etiqueta legible (español) de cada clase.
CLASS_LABELS = {
    CLASS_TF: "factor de transcripción con DBD",
    CLASS_SIGMA: "factor sigma",
    CLASS_NAP: "NAP / proteína del nucleoide",
    CLASS_RNAP: "subunidad de RNA polimerasa",
    CLASS_DNA_POLYMERASE: "ADN polimerasa",
    CLASS_DNA_LIGASE: "ADN ligasa",
    CLASS_SSDNA_BINDING: "unión a ADN de cadena sencilla",
    CLASS_RECOMBINASE: "recombinasa / integrasa / transposasa",
    CLASS_DNA_REPAIR: "reparación del ADN",
    CLASS_HELICASE: "helicasa / topoisomerasa / girasa",
    CLASS_RM: "restricción-modificación / metiltransferasa",
    CLASS_NUCLEASE: "nucleasa / otra proteína de unión al ADN",
    CLASS_UNKNOWN: "no resuelta",
}

#: Niveles de confianza admitidos (confianza en la clasificación, no en la
#: función biológica).
CONFIDENCES = ("high", "medium", "low")

CLAIM_LEVEL = "functional_prior"
STATUS_CANDIDATE = "candidate"

#: El benchmark es declarativo: no hay gold de unión al ADN para estas
#: anotaciones. K-12/RegulonDB/DBTBS son referencia parcial, nunca gold.
BENCHMARK_STATUS = "no_gold"
REFERENCE_STATUS = "partial_reference"

FIELDS = (
    "genome",
    "gene",
    "protein_id",
    "class",
    "subclass",
    "evidence",
    "confidence",
    "claim_level",
    "status",
)

GENES_PATH = "regulation/{genome}/genes.tsv"
TF_PATH = "tf_candidates/{genome}/tf_candidates.tsv"
SIGMA_PATH = "sigma/{genome}/sigma_factors.tsv"
FUNCTIONAL_PATH = "annotations_ab_initio/{genome}/functional.tsv"
STRUCTURE_CONTACTS_PATH = "structures/pdb_contacts"
GO_PATHS = (
    "labels/go_mf_cc/{genome}/gene_go.tsv",
    "labels/go_bp/{genome}/gene_go.tsv",
    "labels/go_cc/{genome}/gene_go.tsv",
    "go/{genome}/gene_go.tsv",
    "go/{genome}.tsv",
    "annotations/{genome}/go.tsv",
)

_GENOME_RE = re.compile(r"^[A-Za-z0-9_.-]+$")

_OPTIONS = (
    Option(
        "include_unknown", "Incluir filas unknown", "bool", True,
        help="Si se desactiva, la tabla solo conserva clases resueltas; "
             "el resumen sigue contando las no resueltas.",
    ),
    Option(
        "use_go", "Usar GO local", "bool", True,
        help="Lee data/labels/go_*/<genoma>/gene_go.tsv si existe; no usa red.",
    ),
    Option(
        "use_functional", "Usar functional.tsv ab initio", "bool", True,
        help="Lee data/annotations_ab_initio/<genoma>/functional.tsv si "
             "existe; la homología sola baja la confianza.",
    ),
)

# ---------------------------------------------------------------------------
# Normalización
# ---------------------------------------------------------------------------


def _clean(value: Any) -> str:
    text = str(value or "").replace("\t", " ").replace("\n", " ")
    text = text.replace("\r", " ")
    return re.sub(r"\s+", " ", text).strip()


def _clip(value: Any, limit: int = 220) -> str:
    text = _clean(value)
    return text if len(text) <= limit else text[: limit - 1] + "…"


def _lower(value: Any) -> str:
    return _clean(value).lower()


def _confidence(value: Any, default: str = "low") -> str:
    text = _lower(value)
    return text if text in CONFIDENCES else default


def _join_evidence(parts: Iterable[str]) -> str:
    seen: list[str] = []
    for part in parts:
        text = _clean(part)
        if text and text not in seen:
            seen.append(text)
    return "; ".join(seen)


def _result(
    cls: str,
    subclass: str,
    confidence: str,
    evidence: Sequence[str],
) -> dict[str, str]:
    return {
        "class": cls,
        "subclass": _clean(subclass) or "unresolved",
        "evidence": _join_evidence(evidence),
        "confidence": _confidence(confidence),
        "claim_level": CLAIM_LEVEL,
        "status": STATUS_CANDIDATE,
    }


# ---------------------------------------------------------------------------
# Patrones de anotación
# ---------------------------------------------------------------------------

#: Factores NAP contemplados explícitamente por el módulo.
NAP_FACTORS = ("H-NS", "Fis", "IHF", "HU", "StpA", "Lsr2")

_NAP_PATTERNS = {
    "H-NS": re.compile(r"(?<![A-Za-z0-9])H-?NS(?![A-Za-z0-9])", re.I),
    "Fis": re.compile(r"\bFis\b", re.I),
    "IHF": re.compile(r"\bIHF[AB]?\b|\bintegration host factor\b", re.I),
    "HU": re.compile(
        r"\bDNA[- ]binding protein HU(?:[- ]?(?:alpha|beta|a|b))?\b|"
        r"\bHU[- ]?(?:alpha|beta|a|b)\b|\bHU\b",
        re.I,
    ),
    "StpA": re.compile(r"\bStpA\b", re.I),
    "Lsr2": re.compile(r"\bLsr2\b", re.I),
}

#: «X-binding protein», «X-interacting protein»: una proteína que une el factor
#: no es el factor. Ejemplo real: ``cnu`` = «H-NS- and StpA-binding protein».
_NAP_TARGET = re.compile(
    r"\b(?:H-?NS|Fis|IHF[AB]?|HU|StpA|Lsr2)[- ]"
    r"(?:and\s+[A-Za-z0-9-]+[- ])?(?:binding|interacting)\b",
    re.I,
)

#: Producto que es esencialmente el nombre del factor, sin contexto adicional.
#: Evita que un líder de operón como «pheST-ihfA operon leader peptide» se
#: confunda con IHF.
_NAP_NAME_ONLY = {
    "H-NS": re.compile(
        r"^(?:putative\s+)?H-?NS(?:\s+(?:family\s+)?protein)?$", re.I),
    "Fis": re.compile(
        r"^(?:putative\s+)?Fis(?:\s+(?:family\s+)?protein)?$", re.I),
    "IHF": re.compile(
        r"^(?:putative\s+)?(?:IHF[AB]?|integration host factor)"
        r"(?:\s+(?:family\s+)?protein)?$", re.I),
    "HU": re.compile(
        r"^(?:putative\s+)?HU(?:[- ]?(?:alpha|beta|a|b))?"
        r"(?:\s+(?:family\s+)?protein)?$", re.I),
    "StpA": re.compile(
        r"^(?:putative\s+)?StpA(?:\s+(?:family\s+)?protein)?$", re.I),
    "Lsr2": re.compile(
        r"^(?:putative\s+)?Lsr2(?:\s+(?:family\s+)?protein)?$", re.I),
}

_DNA_BINDING_TEXT = re.compile(
    r"\bDNA[- ]binding\b|\bdouble[- ]stranded DNA[- ]binding\b|"
    r"\bDNA[- ]binding domain\b",
    re.I,
)
_NAP_CONTEXT = re.compile(
    r"\bDNA[- ]binding\b|\bhistone[- ]like\b|\bnucleoid\b|"
    r"\btranscriptional (?:dual )?(?:regulator|repressor|activator)\b|"
    r"\bintegration host factor\b|\bHU[- ]?(?:alpha|beta)\b|"
    r"\bbacterial nucleoid\b",
    re.I,
)
_NUCLEOID_OTHER = re.compile(
    r"\bnucleoid[- ]associated\b|\bnucleoid occlusion\b|"
    r"\bnucleoid[- ]binding\b",
    re.I,
)
_HISTONE_LIKE = re.compile(r"\bhistone[- ]like\b", re.I)

_ANTI_SIGMA = re.compile(
    r"\banti[- ]?sigma\b|\bsigma factor (?:regulator|inhibitor|antagonist|"
    r"binding)\b|\bsigma[- ]?(?:70|54|32|28|38|24)[- ]"
    r"(?:interaction|binding|regulator|modulator)\b",
    re.I,
)
_SIGMA_TEXT = re.compile(
    r"\bRNA polymerase sigma(?: factor)?\b|\bsigma factor\b|"
    r"\bsigma[- ]?(?:70|54|32|28|38|24)\b",
    re.I,
)

_RNAP_SUBUNIT = re.compile(
    r"\bRNA polymerase (?:core )?subunit\b|\bRNAP subunit\b|"
    r"\bDNA[- ]directed RNA polymerase subunit\b",
    re.I,
)
_RNAP_GENE_SUBUNIT = {
    "rpoa": "alpha",
    "rpob": "beta",
    "rpoc": "beta_prime",
    "rpoz": "omega",
}

_INHIBITOR = re.compile(r"\b(inhibitor|antagonist)\b", re.I)

_REPAIR_STRONG = re.compile(
    r"\bDNA repair\b|\bDNA recombination\b|"
    r"\brecombination[/ -]repair\b|\bmismatch repair\b|"
    r"\bexcision repair\b|\bnucleotide excision repair\b|"
    r"\bbase excision repair\b|\bUvrABC\b|\bexcision nuclease\b|"
    r"\bSOS response\b|"
    r"\bHolliday junction\b|\bcrossover junction\b|\bphotolyase\b|"
    r"\bssDNA[- ]binding\b|\bsingle[- ]stranded DNA[- ]binding\b|"
    r"\bDNA ligase\b",
    re.I,
)
_REPAIR_FAMILIES = (
    ("RecA", re.compile(r"\bRecA\b|\brecombinase A\b", re.I)),
    ("LexA", re.compile(r"\bLexA\b", re.I)),
    ("UvrA", re.compile(r"\bUvrA\b", re.I)),
    ("UvrB", re.compile(r"\bUvrB\b", re.I)),
    ("UvrC", re.compile(r"\bUvrC\b", re.I)),
    ("UvrD", re.compile(r"\bUvrD\b", re.I)),
    ("MutS", re.compile(r"\bMutS\b", re.I)),
    ("MutL", re.compile(r"\bMutL\b", re.I)),
    ("MutH", re.compile(r"\bMutH\b", re.I)),
    ("SSB", re.compile(r"\bSSB\b|\bssDNA[- ]binding\b", re.I)),
    ("RecN", re.compile(r"\bRecN\b", re.I)),
    ("RecF", re.compile(r"\bRecF\b", re.I)),
    ("RecO", re.compile(r"\bRecO\b", re.I)),
    ("RecR", re.compile(r"\bRecR\b", re.I)),
    ("RecQ", re.compile(r"\bRecQ\b", re.I)),
    ("RecJ", re.compile(r"\bRecJ\b", re.I)),
    ("RuvA", re.compile(r"\bRuvA\b", re.I)),
    ("RuvB", re.compile(r"\bRuvB\b", re.I)),
    ("RuvC", re.compile(r"\bRuvC\b", re.I)),
)
_REPAIR_GENE_SUBCLASS = {
    "reca": "RecA",
    "lexa": "LexA",
    "uvra": "UvrA",
    "uvrb": "UvrB",
    "uvrc": "UvrC",
    "uvrd": "UvrD",
    "muts": "MutS",
    "mutl": "MutL",
    "muth": "MutH",
    "ssb": "SSB",
    "recn": "RecN",
    "recf": "RecF",
    "reco": "RecO",
    "recr": "RecR",
    "recq": "RecQ",
    "recj": "RecJ",
    "ruva": "RuvA",
    "ruvb": "RuvB",
    "ruvc": "RuvC",
}

_RECOMBINASE_RULES = (
    ("transposase", re.compile(r"\btransposase\b", re.I)),
    ("integrase", re.compile(r"\bintegrase\b", re.I)),
    ("resolvase", re.compile(r"\bresolvase\b", re.I)),
    ("invertase", re.compile(r"\binvertase\b", re.I)),
    ("excisionase", re.compile(r"\bexcisionase\b", re.I)),
    ("recombinase", re.compile(r"\brecombinase\b", re.I)),
)

_RNA_HELICASE = re.compile(
    r"\bRNA helicase\b|\bATP[- ]dependent RNA helicase\b|"
    r"\bhelicase[^.;]{0,40}\bRNA\b",
    re.I,
)
_HELICASE_RULES = (
    ("reverse_gyrase", re.compile(r"\breverse gyrase\b", re.I)),
    ("DNA_gyrase", re.compile(r"\bgyrase\b", re.I)),
    ("topoisomerase_I", re.compile(r"\btopoisomerase I\b", re.I)),
    ("topoisomerase_III", re.compile(r"\btopoisomerase III\b", re.I)),
    ("topoisomerase_IV", re.compile(r"\btopoisomerase IV\b", re.I)),
    ("topoisomerase", re.compile(r"\btopoisomerase\b", re.I)),
    ("DNA_helicase", re.compile(r"\bhelicase\b", re.I)),
)

_RM_TEXT = re.compile(
    r"\brestriction[- ]modification\b|\brestriction (?:enzyme|endonuclease|"
    r"system)\b|\bDNA[- ]?(?:adenine|cytosine)?[- ]?methyltransferase\b|"
    r"\bDNA[- ]?methylase\b|\bmodification methylase\b",
    re.I,
)
_RNA_NUCLEASE = re.compile(
    r"\bribonuclease\b|\bendoribonuclease\b|\bexoribonuclease\b|"
    r"\bRNase\b|\bRNA nuclease\b",
    re.I,
)
#: Anotación claramente RNA que no debe heredar una clase de ADN por GO.
_RNA_ONLY = re.compile(
    r"\bRNA[- ](?:splicing )?ligase\b|\bRNA helicase\b|"
    r"\bATP[- ]dependent RNA helicase\b|\bRNA[- ]polymerase\b|"
    r"\bribonuclease\b|\bendoribonuclease\b|\bexoribonuclease\b|\bRNase\b",
    re.I,
)
_DNA_NUCLEASE = re.compile(
    r"\bDNA nuclease\b|\bdeoxyribonuclease\b|\bDNase\b|"
    r"\bendodeoxyribonuclease\b|\bexodeoxyribonuclease\b|"
    r"\bDNA[- ](?:endonuclease|exonuclease)\b|"
    r"\bstructure[- ]specific DNA nuclease\b|\bHNH nuclease\b|"
    r"\bHolliday junction\b|\bcrossover junction\b",
    re.I,
)
_HTH_TEXT = re.compile(r"\bHTH\b|\bhelix[- ]turn[- ]helix\b", re.I)

#: ADN polimerasas. Se exige «DNA polymerase» (o «DNA-directed DNA
#: polymerase»); «RNA polymerase» y «DNA-directed RNA polymerase» quedan
#: fuera de esta regla y se resuelven como RNAP/sigma/unknown.
_DNA_POLYMERASE_TEXT = re.compile(
    r"\bDNA[- ](?:directed )?(?:DNA )?polymerase\b|"
    r"\bDNA polymerase (?:I|II|III|IV|V)\b|"
    r"\bDNA pol (?:I|II|III|IV|V)\b",
    re.I,
)
_DNA_POLYMERASE_ROMAN = re.compile(
    r"\bDNA[- ](?:directed )?(?:DNA )?polymerase (III|II|IV|V|I)\b|"
    r"\bDNA pol (III|II|IV|V|I)\b",
    re.I,
)

#: ADN ligasas. «RNA ligase» no entra; «DNA ligase inhibitor» lo bloquea la
#: regla de inhibidores antes de llegar aquí.
_DNA_LIGASE_TEXT = re.compile(
    r"\bDNA[- ]ligase\b|\bDNA[- ]joining enzyme\b", re.I)

#: Unión explícita a ADN monocatenario (SSB y similares).
_SSDNA_TEXT = re.compile(
    r"\bsingle[- ]stranded DNA[- ]binding\b|\bssDNA[- ]binding\b|"
    r"\bsingle[- ]stranded[- ]DNA[- ]specific\b|"
    r"\bSSB\b",
    re.I,
)

#: «X-binding protein» / «X-interacting protein»: una proteína que une la
#: enzima o el factor no es la enzima/factor. Generaliza ``_NAP_TARGET`` a
#: polimerasas, ligasas, helicasas y otras dianas de ADN. El tramo intermedio
#: cubre «DNA polymerase III subunit beta-binding protein».
_TARGET_BINDING = re.compile(
    r"\b(?:DNA[- ](?:polymerase|ligase|helicase|gyrase|topoisomerase|"
    r"nuclease|recombinase|integrase|methyltransferase)|"
    r"RNA[- ]polymerase|RecA|LexA|SSB|Uvr[A-C]|Mut[HSL]|"
    r"H-?NS|Fis|IHF[AB]?|HU|StpA|Lsr2)"
    r"(?:[^.;]{0,40})?[- ](?:binding|interacting)\s+"
    r"(?:protein|factor|subunit|partner)\b",
    re.I,
)

#: Inhibidor/antagonista de una diana de ADN. Se evalúa antes de clasificar
#: para no convertir al inhibidor en la enzima diana.
_TARGET_INHIBITOR = re.compile(
    r"\b(?:DNA[- ]binding(?: protein)?|"
    r"DNA[- ](?:polymerase|ligase|helicase|gyrase|topoisomerase|nuclease|"
    r"recombinase|integrase|methyltransferase)|RNA[- ]polymerase|"
    r"RecA|LexA|SSB|Uvr[A-C]|Mut[HSL])\b"
    r"[^.;]{0,40}\b(?:inhibitor|antagonist)\b",
    re.I,
)
_TARGET_INHIBITOR_REVERSED = re.compile(
    r"\b(?:inhibitor|antagonist)\s+of\s+(?:the\s+)?"
    r"(?:[A-Za-z0-9-]+\s+){0,3}"
    r"(?:DNA[- ]binding(?: protein)?|"
    r"DNA[- ](?:polymerase|ligase|helicase|gyrase|topoisomerase|nuclease|"
    r"recombinase|integrase|methyltransferase)|RNA[- ]polymerase|"
    r"RecA|LexA|SSB|Uvr[A-C]|Mut[HSL])\b",
    re.I,
)

_HYPOTHETICAL_PRODUCT = re.compile(
    r"^(?:hypothetical|uncharacterized|putative|unknown|conserved)\b",
    re.I,
)
_TRANSCRIPTION_REGULATOR = re.compile(
    r"\btranscriptional (?:dual )?(?:regulator|repressor|activator)\b|"
    r"\btranscription (?:factor|regulator)\b",
    re.I,
)

#: Reglas GO: (clase, subclase, ids, palabras clave del nombre).
_GO_RULES: tuple[tuple[str, str, frozenset[str], tuple[str, ...]], ...] = (
    (CLASS_SIGMA, "sigma_factor_GO", frozenset({"GO:0016987"}),
     ("sigma factor activity",)),
    (CLASS_DNA_POLYMERASE, "DNA_polymerase_GO",
     frozenset({"GO:0003887", "GO:0034061", "GO:0003890"}),
     ("dna-directed dna polymerase", "dna polymerase activity",
      "dna-directed dna polymerase activity")),
    (CLASS_DNA_LIGASE, "DNA_ligase_GO",
     frozenset({"GO:0003909", "GO:0003910", "GO:0003911"}),
     ("dna ligase activity", "dna ligase (atp)",
      "dna ligase (nad+)")),
    (CLASS_SSDNA_BINDING, "ssDNA_binding_GO", frozenset({"GO:0003697"}),
     ("single-stranded dna binding", "ssdna binding")),
    (CLASS_DNA_REPAIR, "DNA_repair_GO",
     frozenset({"GO:0006281", "GO:0006289", "GO:0006298", "GO:0006301",
                "GO:0006302", "GO:0006303", "GO:0000715", "GO:0000725"}),
     ("dna repair", "mismatch repair", "excision repair", "sos response")),
    (CLASS_HELICASE, "DNA_helicase_GO", frozenset({"GO:0003678"}),
     ("dna helicase",)),
    (CLASS_HELICASE, "topoisomerase_GO",
     frozenset({"GO:0003916", "GO:0003917", "GO:0003918"}),
     ("dna topoisomerase", "dna gyrase")),
    (CLASS_RECOMBINASE, "transposase_GO", frozenset({"GO:0004803"}),
     ("transposase activity",)),
    (CLASS_RECOMBINASE, "integrase_GO", frozenset({"GO:0008907"}),
     ("integrase activity",)),
    (CLASS_RECOMBINASE, "recombinase_GO",
     frozenset({"GO:0000150", "GO:0006310"}),
     ("recombinase activity", "dna recombination")),
    (CLASS_RM, "restriction_endonuclease_GO", frozenset({"GO:0009036"}),
     ("restriction endonuclease", "type ii site-specific deoxyribonuclease")),
    (CLASS_RM, "DNA_methyltransferase_GO",
     frozenset({"GO:0009007", "GO:0009008"}),
     ("dna-methyltransferase", "dna methyltransferase",
      "site-specific dna-methyltransferase")),
    (CLASS_NUCLEASE, "DNA_nuclease_GO",
     frozenset({"GO:0004519", "GO:0004527", "GO:0004536"}),
     ("deoxyribonuclease", "endodeoxyribonuclease", "exodeoxyribonuclease")),
    (CLASS_NUCLEASE, "DNA_binding_transcription_factor_GO",
     frozenset({"GO:0003700"}),
     ("dna-binding transcription factor activity",)),
    (CLASS_NUCLEASE, "other_DNA_binding_GO",
     frozenset({"GO:0003677", "GO:0003690"}),
     ("dna binding", "double-stranded dna binding")),
)


# ---------------------------------------------------------------------------
# Lectura/escritura TSV
# ---------------------------------------------------------------------------


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si no existe."""
    if not path.exists():
        return []
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: Iterable[dict[str, Any]],
              fields: Sequence[str] = FIELDS) -> None:
    """Escribe un TSV con columnas explícitas; crea el directorio padre."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fields), delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: _clean(row.get(key)) for key in fields})


# ---------------------------------------------------------------------------
# Clasificación
# ---------------------------------------------------------------------------


#: Familias que NO implican un DBD por sí mismas. Una familia específica
#: (p. ej. ``LysR_substrate``) sí es evidencia de familia con DBD, aunque la
#: tabla no traiga ``hmm_dbd``; ``other``/``antitoxin``/``sensor_kinase`` no.
_TF_NON_DBD_FAMILIES = frozenset({
    "", "-", "none", "no", "na", "n/a", "unknown", "other",
    "antitoxin", "sensor_kinase", "architectural", "sigma",
    "sigma_regulator",
})

_TF_NON_DBD_ARCHITECTURES = frozenset({"non_tf_mobile"})

#: Normalización de ``hmm_dbd`` para ``subclass`` cuando ``tf_family`` es
#: genérica (``other``/vacía): HTH_18 → HTH, TetR_N → TetR, etc. Una familia
#: específica de la tabla se conserva tal cual porque suele ser más precisa.
_TF_DBD_LABELS = (
    (re.compile(r"winged|wHTH|WHTH", re.I), "winged_helix"),
    (re.compile(r"^HTH", re.I), "HTH"),
    (re.compile(r"^LysR", re.I), "LysR"),
    (re.compile(r"^LacI", re.I), "LacI"),
    (re.compile(r"^TetR", re.I), "TetR"),
    (re.compile(r"^response_regulator$", re.I), "response_regulator"),
)


def _tf_dbd(tf_row: dict[str, Any] | None) -> dict[str, Any] | None:
    """Devuelve la evidencia DBD de un candidato TF, o ``None``.

    No basta ``tf_candidate=yes``: se exige ``hmm_dbd`` no vacío,
    ``diamond_tf=yes`` o una familia TF específica (que implica un DBD). Un
    HTH móvil sin homología TF fuerte tampoco se trata como TF: es una
    proteína móvil con DBD, no un factor de transcripción.
    """
    if not tf_row:
        return None
    if _lower(tf_row.get("tf_candidate")) != "yes":
        return None
    dbd = _clean(tf_row.get("hmm_dbd"))
    if dbd.lower() in {"", "-", "none", "no", "na", "n/a", "unknown"}:
        dbd = ""
    diamond = _lower(tf_row.get("diamond_tf")) == "yes"
    family = _clean(tf_row.get("tf_family"))
    family_dbd = _lower(family) not in _TF_NON_DBD_FAMILIES
    if not dbd and not diamond and not family_dbd:
        return None
    architecture = _clean(tf_row.get("architecture"))
    if not diamond and (
        _lower(architecture) in _TF_NON_DBD_ARCHITECTURES
        or dbd.upper().startswith("HTH_TNP")
    ):
        return None
    return {
        "dbd": dbd,
        "diamond": diamond,
        "family": family,
        "family_dbd": family_dbd,
        "architecture": architecture,
        "confidence": _confidence(tf_row.get("confidence"), "low"),
    }


def _sigma_subclass(sigma_row: dict[str, Any]) -> str:
    sigma_type = _clean(sigma_row.get("sigma_type"))
    if sigma_type and _lower(sigma_type) not in {
        "sigma_unresolved", "unknown", "other",
    }:
        return sigma_type
    sigma_class = _clean(sigma_row.get("sigma_class"))
    if sigma_class and _lower(sigma_class) not in {"unknown", "other"}:
        return sigma_class
    return "sigma_factor"


def _sigma_confidence(sigma_row: dict[str, Any]) -> str:
    confidence = _lower(sigma_row.get("confidence"))
    if confidence in CONFIDENCES:
        return confidence
    status = _lower(sigma_row.get("status"))
    if status == "validated":
        return "high"
    if status == "consensus":
        return "medium"
    return "low"


def _nap_factor(text: str) -> tuple[str, str] | None:
    """Factor NAP y confianza si el texto lo declara.

    Un nombre de factor en el producto/función es anotación funcional, no solo
    el símbolo del gen. Se excluyen las proteínas que *unen* un factor
    (``H-NS-binding protein``), que no son el factor.
    """
    if not text:
        return None
    if _NAP_TARGET.search(text):
        return None
    context = bool(_NAP_CONTEXT.search(text))
    primary = text.split(" ; ")[0].strip()
    for factor in NAP_FACTORS:
        if not _NAP_PATTERNS[factor].search(text):
            continue
        if context:
            return factor, "high" if _DNA_BINDING_TEXT.search(text) else "medium"
        if _NAP_NAME_ONLY[factor].match(primary):
            return factor, "medium"
    if _NUCLEOID_OTHER.search(text) or _HISTONE_LIKE.search(text):
        return "other_nucleoid", "medium"
    return None


def _rna_polymerase_subclass(text: str, gene: str) -> str:
    clean = _clean(text)
    if re.search(r"beta\s*['’]|beta prime", clean, re.I):
        return "beta_prime"
    if re.search(r"\bsubunit alpha\b|\balpha subunit\b", clean, re.I):
        return "alpha"
    if re.search(r"\bsubunit beta\b|\bbeta subunit\b", clean, re.I):
        return "beta"
    if re.search(r"\bsubunit omega\b|\bomega subunit\b", clean, re.I):
        return "omega"
    return _RNAP_GENE_SUBUNIT.get(_lower(gene), "other_subunit")


def _repair_subclass(text: str, gene: str) -> str:
    for subclass, pattern in _REPAIR_FAMILIES:
        if pattern.search(text):
            return subclass
    gene_subclass = _REPAIR_GENE_SUBCLASS.get(_lower(gene))
    if gene_subclass:
        return gene_subclass
    lower = _lower(text)
    if "mismatch repair" in lower:
        return "mismatch_repair"
    if "excision repair" in lower or "uvrabc" in lower:
        return "excision_repair"
    if "photolyase" in lower:
        return "photolyase"
    if "holliday junction" in lower or "crossover junction" in lower:
        return "Holliday_junction"
    if "dna ligase" in lower:
        return "DNA_ligase"
    if "sos response" in lower:
        return "SOS_response"
    if "recombination" in lower:
        return "recombination_repair"
    return "DNA_repair_other"


def _recombinase_subclass(text: str) -> str | None:
    for subclass, pattern in _RECOMBINASE_RULES:
        if pattern.search(text):
            return subclass
    return None


def _helicase_subclass(text: str) -> str | None:
    if _RNA_HELICASE.search(text):
        return None
    if not re.search(r"\b(?:DNA )?(?:helicase|topoisomerase|gyrase)\b", text,
                     re.I):
        return None
    if re.search(r"\bhelicase\b", text, re.I) and not re.search(
            r"\bDNA\b", text, re.I):
        return None
    for subclass, pattern in _HELICASE_RULES:
        if pattern.search(text):
            return subclass
    return None


def _rm_subclass(text: str) -> str | None:
    if not _RM_TEXT.search(text):
        return None
    lower = _lower(text)
    if "methyltransferase" in lower or "methylase" in lower:
        return "DNA_methyltransferase"
    if "restriction" in lower and "endonuclease" in lower:
        return "restriction_endonuclease"
    return "restriction_modification"


def _dna_polymerase_subclass(text: str, gene: str) -> str:
    """Subclase fina de ADN polimerasa (I–V) a partir del texto.

    El gen solo afina la subclase después de que el texto ya declaró una ADN
    polimerasa; nunca es la única evidencia.
    """
    match = _DNA_POLYMERASE_ROMAN.search(text)
    if match:
        roman = (match.group(1) or match.group(2) or "").upper()
        if roman:
            return f"DNA_polymerase_{roman}"
    gene_map = {
        "pola": "DNA_polymerase_I",
        "polb": "DNA_polymerase_II",
        "dnae": "DNA_polymerase_III",
        "dnaq": "DNA_polymerase_III",
        "dnax": "DNA_polymerase_III",
        "dnan": "DNA_polymerase_III",
    }
    gene_key = _lower(gene)
    if gene_key in gene_map:
        return gene_map[gene_key]
    return "DNA_polymerase"


def _dna_ligase_subclass(text: str) -> str:
    if re.search(r"\bNAD[- ]dependent\b", text, re.I):
        return "DNA_ligase_NAD"
    if re.search(r"\bATP[- ]dependent\b", text, re.I):
        return "DNA_ligase_ATP"
    return "DNA_ligase"


def _ssdna_subclass(text: str, gene: str) -> str:
    if re.search(r"\bSSB\b", text, re.I) or _lower(gene) == "ssb":
        return "SSB"
    return "ssDNA_binding"


def _tf_subclass(tf: dict[str, Any]) -> str:
    """Subclase TF a partir de ``tf_family`` o, si es genérica, de ``hmm_dbd``.

    ``LysR_substrate``/``LacI``/``TetR``/``response_regulator`` se conservan
    desde la familia. ``HTH_18`` → ``HTH`` y ``TetR_N`` → ``TetR`` cuando la
    familia no aporta un nombre específico. ``winged_helix``/``wHTH`` se
    normaliza a ``winged_helix``.
    """
    family = _clean(tf.get("family"))
    if _lower(family) not in _TF_NON_DBD_FAMILIES:
        return family
    dbd = _clean(tf.get("dbd"))
    for pattern, label in _TF_DBD_LABELS:
        if pattern.search(dbd):
            return label
    return dbd or "DBD_unresolved"


def _specific_product(product: str) -> bool:
    """Producto con contenido funcional, no una etiqueta genérica."""
    text = _clean(product)
    if not text:
        return False
    return not re.match(
        r"^(?:hypothetical|uncharacterized|unknown|conserved)\b", text, re.I)


def _nuclease_subclass(text: str) -> str | None:
    if _RNA_NUCLEASE.search(text) or not _DNA_NUCLEASE.search(text):
        return None
    if re.search(r"\bHNH nuclease\b", text, re.I):
        return "HNH_nuclease"
    if re.search(r"\b(?:endodeoxyribonuclease|endonuclease)\b", text, re.I):
        return "DNA_endonuclease"
    if re.search(r"\b(?:exodeoxyribonuclease|exonuclease)\b", text, re.I):
        return "DNA_exonuclease"
    return "DNA_nuclease"


def _go_class(go_terms: Sequence[dict[str, Any]]) -> dict[str, str] | None:
    """Clase de respaldo a partir de GO local; siempre confianza ``low``."""
    for term in go_terms:
        go_id = _clean(term.get("go_id")).upper()
        go_name = _lower(term.get("go_name"))
        for cls, subclass, ids, names in _GO_RULES:
            if go_id in ids or any(name in go_name for name in names):
                return _result(
                    cls, subclass, "low",
                    [f"go={go_id or 'NA'}", f"go_name={go_name}"],
                )
    return None


def _inhibitor_only(text: str) -> bool:
    """Un inhibidor no es la enzima ni la proteína de unión al ADN.

    La regla general evita forzar una clase cuando solo hay «inhibitor» o
    «antagonist». La regla específica cubre inhibidores de dianas de ADN
    (``DNA gyrase inhibitor``, ``single-stranded DNA-binding protein
    inhibitor``) que de otro modo podrían heredar la clase de su diana.
    """
    if not _INHIBITOR.search(text):
        return False
    if _TARGET_INHIBITOR.search(text) or _TARGET_INHIBITOR_REVERSED.search(text):
        return True
    return not (_DNA_BINDING_TEXT.search(text) or _NAP_CONTEXT.search(text))


def _classify_core(
    *,
    gene: str = "",
    protein_id: str = "",
    product: str = "",
    functional_text: str = "",
    tf_row: dict[str, Any] | None = None,
    sigma_row: dict[str, Any] | None = None,
    go_terms: Sequence[dict[str, Any]] = (),
    source: str = "genes.tsv",
) -> dict[str, str]:
    """Motor puro de clasificación.

    La confianza que devuelven las reglas es indicativa; ``classify_protein``
    la recalcula después por canales (texto/dominio/GO/estructura).
    """
    product = _clean(product)
    functional_text = _clean(functional_text)
    gene = _clean(gene)
    protein_id = _clean(protein_id)
    text = " ; ".join(part for part in (product, functional_text) if part)
    base = [f"source={_clean(source) or 'genes.tsv'}"]
    if gene:
        base.append(f"gene={gene}")
    if protein_id:
        base.append(f"protein_id={protein_id}")
    if product:
        base.append(f"product={_clip(product)}")
    if functional_text:
        base.append(f"functional={_clip(functional_text)}")

    # 1. Sigma: tabla dedicada o anotación textual explícita.
    if sigma_row:
        return _result(
            CLASS_SIGMA, _sigma_subclass(sigma_row),
            _sigma_confidence(sigma_row),
            base + [
                "source=sigma_factors.tsv",
                f"sigma_type={_clean(sigma_row.get('sigma_type'))}",
                f"sigma_class={_clean(sigma_row.get('sigma_class'))}",
                f"sigma_status={_clean(sigma_row.get('status'))}",
                f"domains={_clean(sigma_row.get('evidence'))}",
                "rule=sigma_table",
            ],
        )
    if text and not _ANTI_SIGMA.search(text) and _SIGMA_TEXT.search(text):
        return _result(
            CLASS_SIGMA, "sigma_factor", "medium",
            base + ["rule=sigma_factor_text"],
        )
    if text and _ANTI_SIGMA.search(text):
        return _result(
            CLASS_UNKNOWN, "anti_sigma_or_regulator", "low",
            base + ["rule=anti_sigma_not_a_sigma_factor"],
        )

    # 2. Inhibidores: no son la enzima diana ni una proteína de unión al ADN.
    if text and _inhibitor_only(text):
        return _result(
            CLASS_UNKNOWN, "inhibitor_or_antagonist", "low",
            base + ["rule=inhibitor_not_the_DNA_binding_enzyme"],
        )

    # 2b. «X-binding protein»: una proteína que une la enzima/factor no es la
    # enzima/factor. Generaliza el control de ``cnu`` (H-NS/StpA-binding).
    if text and _TARGET_BINDING.search(text):
        return _result(
            CLASS_UNKNOWN, "target_binding_protein", "low",
            base + ["rule=target_binding_not_the_target"],
        )

    # 3. NAP / nucleoide.
    nap = _nap_factor(text)
    if nap:
        factor, confidence = nap
        return _result(
            CLASS_NAP, factor, confidence,
            base + [f"nap_factor={factor}", "rule=NAP_function_text"],
        )

    # 4. Subunidades de RNA polimerasa (sigma ya se resolvió arriba).
    if text and _RNAP_SUBUNIT.search(text):
        return _result(
            CLASS_RNAP, _rna_polymerase_subclass(text, gene), "medium",
            base + ["rule=RNAP_subunit_text"],
        )

    # 4b. ADN polimerasas: clase fina propia (no RNAP, no reparación).
    if text and _DNA_POLYMERASE_TEXT.search(text):
        return _result(
            CLASS_DNA_POLYMERASE, _dna_polymerase_subclass(text, gene), "medium",
            base + ["rule=DNA_polymerase_text"],
        )

    # 4c. ADN ligasas: clase fina propia; «RNA ligase» no entra.
    if text and _DNA_LIGASE_TEXT.search(text):
        return _result(
            CLASS_DNA_LIGASE, _dna_ligase_subclass(text), "medium",
            base + ["rule=DNA_ligase_text"],
        )

    # 4d. Unión explícita a ADN monocatenario (SSB y similares).
    if text and _SSDNA_TEXT.search(text):
        return _result(
            CLASS_SSDNA_BINDING, _ssdna_subclass(text, gene), "medium",
            base + ["rule=ssDNA_binding_text"],
        )

    # 5. Reparación del ADN (antes de recombinasas y helicasas).
    repair_family = None
    for subclass, pattern in _REPAIR_FAMILIES:
        if pattern.search(text):
            repair_family = subclass
            break
    if text and (_REPAIR_STRONG.search(text) or repair_family):
        confidence = "high" if (
            _REPAIR_STRONG.search(text) and repair_family
        ) else ("high" if _REPAIR_STRONG.search(text) else "medium")
        return _result(
            CLASS_DNA_REPAIR, _repair_subclass(text, gene), confidence,
            base + [
                f"repair_family={repair_family or 'NA'}",
                "rule=DNA_repair_function_text",
            ],
        )

    # 6. Recombinasas, integrasas y transposasas.
    recombinase = _recombinase_subclass(text) if text else None
    if recombinase:
        return _result(
            CLASS_RECOMBINASE, recombinase, "medium",
            base + ["rule=recombinase_integrase_transposase_text"],
        )

    # 7. Helicasa, topoisomerasa o girasa (excluye RNA helicasas).
    helicase = _helicase_subclass(text) if text else None
    if helicase:
        return _result(
            CLASS_HELICASE, helicase, "high" if _DNA_BINDING_TEXT.search(text)
            or re.search(r"\bDNA\b", text, re.I) else "medium",
            base + ["rule=DNA_helicase_topoisomerase_text"],
        )

    # 8. Restricción-modificación / metiltransferasas de ADN.
    rm_subclass = _rm_subclass(text) if text else None
    if rm_subclass:
        return _result(
            CLASS_RM, rm_subclass, "high",
            base + ["rule=restriction_modification_text"],
        )

    # 9. Nucleasas de ADN (no ribonucleasas).
    nuclease = _nuclease_subclass(text) if text else None
    if nuclease:
        return _result(
            CLASS_NUCLEASE, nuclease, "medium",
            base + ["rule=DNA_nuclease_text"],
        )

    # 10. TF: solo con DBD declarado en tf_candidates.tsv.
    tf = _tf_dbd(tf_row)
    if tf:
        subclass = _tf_subclass(tf)
        confidence = "high" if (tf["dbd"] and tf["diamond"]) else (
            "high" if tf["confidence"] == "high" else "medium"
        )
        dbd_label = tf["dbd"] or (
            f"family:{tf['family']}" if tf["family_dbd"] else "NA")
        return _result(
            CLASS_TF, subclass, confidence,
            base + [
                f"tf_candidate=yes",
                f"dbd={dbd_label}",
                f"diamond_tf={'yes' if tf['diamond'] else 'no'}",
                f"tf_family={tf['family'] or 'NA'}",
                f"tf_subclass={subclass}",
                f"architecture={tf['architecture'] or 'NA'}",
                "rule=DBD_present_in_tf_candidates",
            ],
        )
    if tf_row and _lower(tf_row.get("tf_candidate")) == "yes":
        base.append("note=tf_candidate_without_DBD_not_TF")

    # 10b. Anotación claramente RNA: GO no debe convertirla en ADN ligasa,
    # ADN polimerasa, ssDNA, etc. (p. ej. ``rtcB`` = RNA-splicing ligase).
    if text and _RNA_ONLY.search(text) and not _DNA_BINDING_TEXT.search(text):
        return _result(
            CLASS_UNKNOWN, "RNA_related_annotation", "low",
            base + ["rule=RNA_annotation_not_DNA_binding"],
        )

    # 11. GO local específico (reparación, helicasa, etc.).
    go_result = _go_class(go_terms)
    if go_result:
        go_result["evidence"] = _join_evidence([*base, go_result["evidence"]])
        return go_result

    # 12. Otra proteína de unión al ADN declarada como tal.
    if text and _DNA_BINDING_TEXT.search(text):
        if _TRANSCRIPTION_REGULATOR.search(text):
            subclass = "DNA_binding_transcriptional_regulator"
        elif _HTH_TEXT.search(text):
            subclass = "HTH_DNA_binding"
        else:
            subclass = "other_DNA_binding"
        return _result(
            CLASS_NUCLEASE, subclass, "medium",
            base + ["rule=DNA_binding_text_without_specific_class"],
        )
    if text and _HTH_TEXT.search(text):
        return _result(
            CLASS_NUCLEASE, "HTH_DNA_binding", "low",
            base + ["rule=HTH_domain_text_without_TF_DBD"],
        )

    # 13. Sin evidencia específica: no forzar.
    note = "no_specific_DNA_binding_evidence"
    if text and re.search(r"\bRNA\b|\bribonucle", text, re.I):
        note = "RNA_related_annotation_not_DNA_binding"
    if not text:
        note = "no_annotation"
    return _result(
        CLASS_UNKNOWN, "unresolved", "low",
        base + [f"note={note}"],
    )


_STRONG_CHANNELS = ("text", "domain", "structure")


def _confidence_from_channels(channels: Sequence[str]) -> str:
    """Confianza por número de canales fuertes independientes.

    ``text`` (producto específico), ``domain`` (tabla DBD/sigma) y
    ``structure`` (contacto proteína-estructura con identidad) son canales
    fuertes. GO es un canal débil: por sí solo deja la confianza en ``low``.
    ``structure_contact=available`` a nivel de dataset no cuenta como canal
    porque no asigna una estructura a una proteína.
    """
    strong = sum(1 for channel in channels if channel in _STRONG_CHANNELS)
    if strong >= 2:
        return "high"
    if strong == 1:
        return "medium"
    return "low"


def _protein_channels(
    *,
    product: str,
    tf_row: dict[str, Any] | None,
    sigma_row: dict[str, Any] | None,
    go_terms: Sequence[dict[str, Any]],
    structure_contact: bool,
) -> list[str]:
    """Canales de evidencia realmente presentes para esta proteína."""
    channels: list[str] = []
    if _specific_product(product):
        channels.append("text")
    if sigma_row is not None or _tf_dbd(tf_row):
        channels.append("domain")
    if _go_class(go_terms):
        channels.append("go")
    if structure_contact:
        channels.append("structure")
    return channels


def _finalize(
    result: dict[str, str],
    *,
    channels: Sequence[str],
    structure_available: bool,
    structure_contact: bool,
) -> dict[str, str]:
    """Añade canales, marca estructural y confianza final a una clase."""
    tokens: list[str] = []
    if structure_contact:
        tokens.extend([
            "structure_contact=available",
            "structure_scope=protein_contact",
        ])
    elif structure_available:
        # Disponibilidad de dataset, no contacto de esta proteína ni mapeo
        # PDB→gen: no se afirma unión y no cuenta como canal de confianza.
        tokens.extend([
            "structure_contact=available",
            "structure_scope=dataset_level_no_gene_mapping",
        ])
    tokens.append("channels=" + ("+".join(channels) if channels else "none"))
    result["evidence"] = _join_evidence([result.get("evidence", ""), *tokens])
    if result.get("class") == CLASS_UNKNOWN:
        # unknown no es un negativo, pero tampoco puede subir de confianza:
        # la ausencia de clase resuelta es siempre ``low``.
        result["confidence"] = "low"
    else:
        result["confidence"] = _confidence_from_channels(channels)
    return result


def classify_protein(
    *,
    gene: str = "",
    protein_id: str = "",
    product: str = "",
    functional_text: str = "",
    tf_row: dict[str, Any] | None = None,
    sigma_row: dict[str, Any] | None = None,
    go_terms: Sequence[dict[str, Any]] = (),
    source: str = "genes.tsv",
    structure_available: bool = False,
    structure_contact: bool = False,
) -> dict[str, str]:
    """Clasifica una proteína con evidencia textual/dominio/GO/estructura.

    Devuelve un dict con ``class``, ``subclass``, ``evidence``, ``confidence``,
    ``claim_level`` y ``status``. La función es pura y no lee archivos.

    ``structure_available`` marca que existe el dataset
    ``data/structures/pdb_contacts`` (nivel de genoma): añade
    ``structure_contact=available`` sin afirmar unión ni mapear PDB→gen.
    ``structure_contact`` solo debe usarse cuando el llamador ya dispone de
    identidad proteína-estructura; en ese caso cuenta como canal estructural.
    """
    result = _classify_core(
        gene=gene,
        protein_id=protein_id,
        product=product,
        functional_text=functional_text,
        tf_row=tf_row,
        sigma_row=sigma_row,
        go_terms=go_terms,
        source=source,
    )
    channels = _protein_channels(
        product=product,
        tf_row=tf_row,
        sigma_row=sigma_row,
        go_terms=go_terms,
        structure_contact=structure_contact,
    )
    return _finalize(
        result,
        channels=channels,
        structure_available=structure_available,
        structure_contact=structure_contact,
    )


# ---------------------------------------------------------------------------
# Entradas opcionales
# ---------------------------------------------------------------------------


def _strip_uniprot(text: str) -> str:
    text = _clean(text)
    text = re.sub(r"^[a-z]{2}\|[^|]+\|[^ ]+\s+", "", text)
    return text.split(" OS=")[0].strip()


def detect_structure_contacts(data_root: Path) -> Path | None:
    """Devuelve ``data/structures/pdb_contacts`` si el directorio existe.

    Solo comprueba presencia; no lee PDB, no parsea cabeceras y no intenta
    asignar una estructura a un gen. Devuelve ``None`` si el dataset no está.
    """
    path = data_root / STRUCTURE_CONTACTS_PATH
    try:
        return path if path.is_dir() else None
    except OSError:
        return None


def load_functional(path: Path) -> dict[str, Any]:
    """Carga ``functional.tsv`` (cabecera o DIAMOND m8 sin cabecera).

    Devuelve índices por proteína y por gen. No inventa correspondencias: si no
    puede mapear una fila a un gen, queda solo en ``by_pid``.
    """
    empty: dict[str, Any] = {"by_pid": {}, "by_gene": {}, "source": ""}
    if not path.exists():
        return empty
    with path.open(encoding="utf-8", errors="replace", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    rows = [row for row in rows if any(_clean(cell) for cell in row)]
    if not rows:
        return empty
    header = [_lower(cell) for cell in rows[0]]
    header_mode = any(
        token in header
        for token in ("protein_id", "gene_id", "gene", "product", "function",
                      "description", "stitle", "query")
    )
    by_pid: dict[str, str] = {}
    by_gene: dict[str, str] = {}
    if header_mode:
        for raw in rows[1:]:
            row = dict(zip(rows[0], raw))
            pid = _clean(row.get("protein_id") or row.get("gene_id")
                         or row.get("query"))
            gene = _clean(row.get("gene") or row.get("gene_name"))
            description = _clean(
                row.get("product") or row.get("function")
                or row.get("description") or row.get("stitle")
            )
            if not description:
                continue
            description = _strip_uniprot(description)
            if pid:
                by_pid.setdefault(pid, description)
            if gene:
                by_gene.setdefault(gene.lower(), description)
    else:
        for row in rows:
            if len(row) < 3:
                continue
            query = _clean(row[0])
            description = _strip_uniprot(row[-1])
            if not description:
                continue
            if query:
                by_pid.setdefault(query, description)

    # ``protein_paths.tsv`` permite mapear el query ab initio a un gen.
    paths = path.parent / "protein_paths.tsv"
    if paths.exists():
        for row in read_tsv(paths):
            pid = _clean(row.get("protein_id"))
            gene = _clean(row.get("gene"))
            description = _strip_uniprot(row.get("product") or "")
            if pid and description:
                by_pid.setdefault(pid, description)
            if gene and description:
                by_gene.setdefault(gene.lower(), description)
    return {"by_pid": by_pid, "by_gene": by_gene, "source": str(path)}


def load_go(data_root: Path, genome: str) -> dict[str, Any]:
    """Carga GO local por proteína/gen si existe; nunca usa red."""
    by_pid: dict[str, list[dict[str, str]]] = {}
    by_gene: dict[str, list[dict[str, str]]] = {}
    sources: list[str] = []
    for template in GO_PATHS:
        path = data_root / template.format(genome=genome)
        if not path.exists():
            continue
        sources.append(str(path))
        for row in read_tsv(path):
            term = {
                "go_id": _clean(row.get("go_id")),
                "go_name": _clean(row.get("go_name")),
            }
            if not term["go_id"] and not term["go_name"]:
                continue
            pid = _clean(row.get("gene_id") or row.get("protein_id"))
            gene = _clean(row.get("gene_name") or row.get("gene"))
            if pid:
                by_pid.setdefault(pid, []).append(term)
            if gene:
                by_gene.setdefault(gene.lower(), []).append(term)
    return {"by_pid": by_pid, "by_gene": by_gene, "sources": sources}


def _functional_for(record: dict[str, Any],
                    functional: dict[str, Any]) -> str:
    pid = _clean(record.get("protein_id"))
    gene = _lower(record.get("gene"))
    return (
        functional.get("by_pid", {}).get(pid, "")
        or functional.get("by_gene", {}).get(gene, "")
    )


def _go_for(record: dict[str, Any], go: dict[str, Any]) -> list[dict[str, str]]:
    pid = _clean(record.get("protein_id"))
    gene = _lower(record.get("gene"))
    terms = list(go.get("by_pid", {}).get(pid, []))
    terms.extend(go.get("by_gene", {}).get(gene, []))
    seen: set[tuple[str, str]] = set()
    unique: list[dict[str, str]] = []
    for term in terms:
        key = (term.get("go_id", ""), term.get("go_name", ""))
        if key not in seen:
            seen.add(key)
            unique.append(term)
    return unique


# ---------------------------------------------------------------------------
# Construcción de registros
# ---------------------------------------------------------------------------


def _record(genome: str, row: dict[str, Any], *, in_genes: bool) -> dict[str, Any]:
    gene = _clean(row.get("gene_name") or row.get("gene")
                  or row.get("locus_tag"))
    # Si no hay identificador de proteína, el nombre del gen es el mejor
    # identificador estable disponible; la columna gene conserva el símbolo.
    pid = _clean(row.get("gene_id") or row.get("protein_id")
                 or row.get("locus_tag")) or gene
    return {
        "genome": genome,
        "gene": gene or pid,
        "protein_id": pid,
        "product": _clean(row.get("product")),
        "in_genes": in_genes,
        "tf": None,
        "sigma": None,
    }


def _index(records: Sequence[dict[str, Any]]) -> tuple[
        dict[str, list[dict[str, Any]]], dict[str, list[dict[str, Any]]]]:
    by_pid: dict[str, list[dict[str, Any]]] = {}
    by_gene: dict[str, list[dict[str, Any]]] = {}
    for record in records:
        if record["protein_id"]:
            by_pid.setdefault(record["protein_id"], []).append(record)
        if record["gene"]:
            by_gene.setdefault(record["gene"].lower(), []).append(record)
    return by_pid, by_gene


def _match(index: tuple[dict[str, list[dict[str, Any]]],
                        dict[str, list[dict[str, Any]]]],
           *, pid: str, gene: str) -> dict[str, Any] | None:
    by_pid, by_gene = index
    if pid and len(by_pid.get(pid, [])) == 1:
        return by_pid[pid][0]
    if gene and len(by_gene.get(gene.lower(), [])) == 1:
        return by_gene[gene.lower()][0]
    return None


def _append_record(
    records: list[dict[str, Any]],
    index: tuple[dict[str, list[dict[str, Any]]],
                 dict[str, list[dict[str, Any]]]],
    record: dict[str, Any],
) -> None:
    """Añade un registro y actualiza los índices en O(1)."""
    records.append(record)
    by_pid, by_gene = index
    if record["protein_id"]:
        by_pid.setdefault(record["protein_id"], []).append(record)
    if record["gene"]:
        by_gene.setdefault(record["gene"].lower(), []).append(record)


def build_records(
    genome: str,
    genes: Sequence[dict[str, Any]],
    tf_rows: Sequence[dict[str, Any]],
    sigma_rows: Sequence[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Une ``genes.tsv`` con TF y sigma; añade filas huérfanas sin perderlas."""
    records = [_record(genome, row, in_genes=True) for row in genes]
    index = _index(records)
    for row in tf_rows:
        pid = _clean(row.get("protein_id"))
        gene = _clean(row.get("gene"))
        record = _match(index, pid=pid, gene=gene)
        if record is None:
            record = _record(genome, row, in_genes=False)
            record["product"] = _strip_uniprot(row.get("component_evidence") or "")
            _append_record(records, index, record)
        record["tf"] = row
    for row in sigma_rows:
        pid = _clean(row.get("gene_id") or row.get("protein_id"))
        gene = _clean(row.get("gene_name") or row.get("gene"))
        record = _match(index, pid=pid, gene=gene)
        if record is None:
            record = _record(genome, row, in_genes=False)
            record["product"] = _clean(row.get("product"))
            _append_record(records, index, record)
        record["sigma"] = row
    return records


def _record_product(record: dict[str, Any]) -> str:
    product = _clean(record.get("product"))
    if product:
        return product
    sigma = record.get("sigma") or {}
    if _clean(sigma.get("product")):
        return _clean(sigma.get("product"))
    tf = record.get("tf") or {}
    return _strip_uniprot(tf.get("component_evidence") or "")


def _record_source(record: dict[str, Any]) -> str:
    if record.get("in_genes"):
        return "genes.tsv"
    if record.get("sigma"):
        return "sigma_factors.tsv"
    return "tf_candidates.tsv"


def classify_records(
    genome: str,
    records: Sequence[dict[str, Any]],
    *,
    functional: dict[str, Any] | None = None,
    go: dict[str, Any] | None = None,
    structure_available: bool = False,
) -> list[dict[str, str]]:
    """Clasifica todos los registros y devuelve filas con ``FIELDS``.

    ``structure_available`` solo propaga la disponibilidad del dataset
    estructural; no mapea genes a PDB ni crea un canal por proteína.
    """
    functional = functional or {}
    go = go or {}
    rows: list[dict[str, str]] = []
    for record in records:
        product = _record_product(record)
        functional_text = _functional_for(record, functional)
        result = classify_protein(
            gene=record["gene"],
            protein_id=record["protein_id"],
            product=product,
            functional_text=functional_text,
            tf_row=record.get("tf"),
            sigma_row=record.get("sigma"),
            go_terms=_go_for(record, go),
            source=_record_source(record),
            structure_available=structure_available,
        )
        if functional_text and (
            not _clean(product)
            or _HYPOTHETICAL_PRODUCT.search(_clean(product))
        ):
            result["confidence"] = "low"
        rows.append({
            "genome": genome,
            "gene": record["gene"],
            "protein_id": record["protein_id"],
            "class": result["class"],
            "subclass": result["subclass"],
            "evidence": result["evidence"],
            "confidence": result["confidence"],
            "claim_level": CLAIM_LEVEL,
            "status": STATUS_CANDIDATE,
        })
    return rows


# ---------------------------------------------------------------------------
# Ejecución
# ---------------------------------------------------------------------------


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    return {
        option.key: option.clean(raw.get(option.key, option.default))
        for option in _OPTIONS
    }


def _tf_path(data_root: Path, out_root: Path,
             genome: str) -> tuple[Path, bool]:
    """Prefiere ``out/`` (tabla generada) y cae a ``data/``."""
    for path in (
        out_root / TF_PATH.format(genome=genome),
        data_root / TF_PATH.format(genome=genome),
    ):
        if path.exists():
            return path, True
    return data_root / TF_PATH.format(genome=genome), False


def _table_stats(rows: Sequence[dict[str, str]]) -> dict[str, int]:
    counts = Counter(row["class"] for row in rows)
    return {cls: counts.get(cls, 0) for cls in CLASSES}


@credit("SRC:regulondb", "SRC:dbtbs", role="curaduría regulatoria")
@credit("SRC:go", "SRC:uniprot", role="ontología y anotación")
@credit("SRC:hmmer", "SRC:diamond", role="dominios y homología")
@credit("SRC:pdb", role="estructuras")
def run_fn(ctx: RunContext, genome: str) -> ModuleResult:
    genome = _clean(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    if (not _GENOME_RE.match(genome) or genome in {".", ".."}
            or ".." in genome):
        return ModuleResult(
            MODULE_ID, False, error=f"Nombre de genoma inválido: {genome!r}.")

    params = _params(ctx.config)
    genes_path = ctx.data_root / GENES_PATH.format(genome=genome)
    genes = read_tsv(genes_path)
    if not genes:
        return ModuleResult(
            MODULE_ID, False,
            error=f"Sin genes para {genome}: falta "
                  f"regulation/{genome}/genes.tsv.",
        )

    tf_path, tf_present = _tf_path(ctx.data_root, ctx.out_root, genome)
    tf_rows = read_tsv(tf_path) if tf_present else []
    sigma_path = ctx.data_root / SIGMA_PATH.format(genome=genome)
    sigma_rows = read_tsv(sigma_path)
    functional = (
        load_functional(ctx.data_root / FUNCTIONAL_PATH.format(genome=genome))
        if params["use_functional"] else {}
    )
    go = load_go(ctx.data_root, genome) if params["use_go"] else {}
    structure_dir = detect_structure_contacts(ctx.data_root)
    structure_available = structure_dir is not None

    records = build_records(genome, genes, tf_rows, sigma_rows)
    rows = classify_records(
        genome, records, functional=functional, go=go,
        structure_available=structure_available,
    )
    by_class = _table_stats(rows)
    by_confidence = Counter(row["confidence"] for row in rows)
    output_rows = rows
    if not params["include_unknown"]:
        output_rows = [row for row in rows if row["class"] != CLASS_UNKNOWN]

    outdir = ctx.out_root / MODULE_ID / genome
    table_path = outdir / "dna_binding_proteins.tsv"
    candidates_path = outdir / "dna_binding_candidates.tsv"
    summary_path = outdir / "dna_binding_proteins_summary.json"
    write_tsv(table_path, output_rows)
    write_tsv(candidates_path, [row for row in rows
                                if row["class"] != CLASS_UNKNOWN])

    summary = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "inputs": {
            "genes": str(genes_path),
            "tf_candidates": str(tf_path) if tf_present else "",
            "sigma_factors": str(sigma_path) if sigma_path.exists() else "",
            "functional": functional.get("source", ""),
            "go": list(go.get("sources", [])),
            "pdb_contacts": str(structure_dir) if structure_dir else "",
        },
        "structure_contact": "available" if structure_available else "absent",
        "structure_scope": (
            "dataset_level_no_gene_mapping" if structure_available else ""),
        "proteins_total": len(rows),
        "proteins": len(rows),
        "rows_written": len(output_rows),
        "classified": len(rows) - by_class[CLASS_UNKNOWN],
        "candidates": len(rows) - by_class[CLASS_UNKNOWN],
        "unknown": by_class[CLASS_UNKNOWN],
        "by_class": by_class,
        "by_confidence": {
            level: by_confidence.get(level, 0) for level in CONFIDENCES
        },
        "classes": {cls: CLASS_LABELS[cls] for cls in CLASSES},
        "claim_level": CLAIM_LEVEL,
        "status": STATUS_CANDIDATE,
        "benchmark": {
            "status": BENCHMARK_STATUS,
            "reference_status": REFERENCE_STATUS,
            "gold": False,
            "reference": ("K-12/RegulonDB/DBTBS como referencia parcial de "
                          "anotación; no son gold de unión al ADN."),
            "note": ("Sin gold no se calcula F1, accuracy, precision, recall "
                     "ni AUC."),
        },
        "limits": [
            "functional_prior no es función demostrada.",
            "La presencia de un dominio DBD no demuestra unión in vivo.",
            "GO y functional.tsv son evidencia indirecta; bajan la confianza.",
            "structure_contact=available es disponibilidad de dataset, no "
            "contacto de esta proteína ni mapeo PDB→gen.",
            "unknown no es un negativo: es ausencia de evidencia de unión al ADN; "
        "en un genoma bien anotado, la mayoría de proteínas no son DNA-binding.",
        ],
    }
    outdir.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    ctx.results[MODULE_ID] = [table_path, candidates_path]

    warnings = [
        "Todas las filas son functional_prior/candidate: no hay unión "
        "demostrada.",
        "Un tf_candidate=yes sin DBD no se clasifica como TF.",
        "unknown no significa que la proteína no una ADN; falta evidencia.",
        "El benchmark es no_gold: no se reporta F1 ni accuracy.",
        "K-12/RegulonDB/DBTBS son referencia parcial, no gold.",
    ]
    if not tf_present:
        warnings.append("Sin tf_candidates.tsv: no hay TF por DBD.")
    if not sigma_rows:
        warnings.append("Sin sigma_factors.tsv: solo se detectan sigmas por "
                        "texto.")
    if params["use_functional"] and not functional.get("source"):
        warnings.append("Sin functional.tsv opcional para este genoma.")
    if params["use_go"] and not go.get("sources"):
        warnings.append("Sin GO local para este genoma.")
    if not structure_available:
        warnings.append("Sin data/structures/pdb_contacts: no hay marca "
                        "estructural opcional.")
    else:
        warnings.append("pdb_contacts disponible solo a nivel de dataset: "
                        "structure_contact=available no afirma unión ni "
                        "asigna PDB a genes.")

    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table_path, "summary": summary_path},
        metrics={
            "proteins": len(rows),
            "rows_written": len(output_rows),
            "classified": len(rows) - by_class[CLASS_UNKNOWN],
            "unknown": by_class[CLASS_UNKNOWN],
            "by_class": by_class,
            "structure_contact": (
                "available" if structure_available else "absent"),
        },
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# Estado y autoprueba
# ---------------------------------------------------------------------------


def status_fn(data_root: Path) -> ModuleStatus:
    regulation = data_root / "regulation"
    if not regulation.exists():
        return ModuleStatus(False, ("Falta data/regulation/.",))
    with_genes = sorted(
        directory.name for directory in regulation.iterdir()
        if directory.is_dir() and (directory / "genes.tsv").exists()
    )
    if not with_genes:
        return ModuleStatus(
            False, ("Sin regulation/<genoma>/genes.tsv.",))
    with_tf = [
        name for name in with_genes
        if (data_root / TF_PATH.format(genome=name)).exists()
    ]
    with_sigma = [
        name for name in with_genes
        if (data_root / SIGMA_PATH.format(genome=name)).exists()
    ]
    with_functional = [
        name for name in with_genes
        if (data_root / FUNCTIONAL_PATH.format(genome=name)).exists()
    ]
    structure = detect_structure_contacts(data_root)
    return ModuleStatus(True, detail={
        "hint": ("clasificación conservadora; TF exige DBD, unknown no es "
                 "negativo y pdb_contacts no se mapea a genes"),
        "genomes_with_genes": len(with_genes),
        "genomes_with_tf_candidates": len(with_tf),
        "genomes_with_sigma_factors": len(with_sigma),
        "genomes_with_functional": len(with_functional),
        "pdb_contacts_available": structure is not None,
        "pdb_contacts": str(structure) if structure else "",
        "examples": with_genes[:5],
    })


def selftest_fn() -> str:
    """Autoprueba sintética; sin red, sin datos reales, sin escribir archivos."""
    tf_ok = classify_protein(
        gene="lysR",
        product="DNA-binding transcriptional regulator LysR family",
        tf_row={
            "tf_candidate": "yes", "hmm_dbd": "HTH_1",
            "diamond_tf": "yes", "tf_family": "LysR_substrate",
            "architecture": "tf_like", "confidence": "high",
        },
    )
    assert tf_ok["class"] == CLASS_TF, tf_ok
    assert tf_ok["claim_level"] == CLAIM_LEVEL

    tf_family_only = classify_protein(
        gene="lysR",
        product="LysR family transcriptional regulator",
        tf_row={
            "tf_candidate": "yes", "tf_family": "LysR_substrate",
            "architecture": "tf_like",
        },
    )
    assert tf_family_only["class"] == CLASS_TF, tf_family_only
    assert tf_family_only["confidence"] == "high", tf_family_only

    tf_hth = classify_protein(
        product="HTH domain protein",
        tf_row={
            "tf_candidate": "yes", "hmm_dbd": "HTH_18",
            "diamond_tf": "yes", "tf_family": "other",
            "architecture": "tf_like",
        },
    )
    assert tf_hth["class"] == CLASS_TF, tf_hth
    assert tf_hth["subclass"] == "HTH", tf_hth

    tf_winged = classify_protein(
        product="winged helix transcriptional regulator",
        tf_row={
            "tf_candidate": "yes", "hmm_dbd": "wHTH",
            "diamond_tf": "yes", "tf_family": "other",
            "architecture": "tf_like",
        },
    )
    assert tf_winged["subclass"] == "winged_helix", tf_winged

    tf_no_dbd = classify_protein(
        gene="yxx",
        product="putative transcriptional regulator",
        tf_row={
            "tf_candidate": "yes", "hmm_dbd": "", "diamond_tf": "no",
            "tf_family": "other", "architecture": "tf_like",
        },
    )
    assert tf_no_dbd["class"] == CLASS_UNKNOWN, tf_no_dbd

    sigma = classify_protein(
        gene="rpoD",
        product="RNA polymerase sigma factor RpoD",
        sigma_row={
            "sigma_type": "sigma70", "sigma_class": "housekeeping",
            "confidence": "high", "status": "validated", "evidence": "domains",
        },
    )
    assert sigma["class"] == CLASS_SIGMA, sigma

    nap = classify_protein(
        gene="hns", product="DNA-binding protein H-NS")
    assert nap["class"] == CLASS_NAP and nap["subclass"] == "H-NS", nap

    reca = classify_protein(
        gene="recA", product="DNA recombination/repair protein RecA")
    assert reca["class"] == CLASS_DNA_REPAIR, reca
    assert reca["subclass"] == "RecA", reca

    uvr = classify_protein(
        gene="uvrB", product="UvrABC excision nuclease subunit B")
    assert uvr["class"] == CLASS_DNA_REPAIR, uvr

    polymerase = classify_protein(
        gene="dnaE", product="DNA polymerase III subunit alpha")
    assert polymerase["class"] == CLASS_DNA_POLYMERASE, polymerase
    assert polymerase["subclass"] == "DNA_polymerase_III", polymerase

    ligase = classify_protein(
        gene="ligA", product="NAD-dependent DNA ligase LigA")
    assert ligase["class"] == CLASS_DNA_LIGASE, ligase
    assert ligase["subclass"] == "DNA_ligase_NAD", ligase

    ssb = classify_protein(
        gene="ssb", product="single-stranded DNA-binding protein")
    assert ssb["class"] == CLASS_SSDNA_BINDING, ssb
    assert ssb["subclass"] == "SSB", ssb

    unknown = classify_protein(
        gene="recA", product="hypothetical protein")
    assert unknown["class"] == CLASS_UNKNOWN, unknown
    assert "structure_contact=available" not in unknown["evidence"], unknown

    structured = classify_protein(
        gene="recA", product="hypothetical protein", structure_available=True)
    assert structured["class"] == CLASS_UNKNOWN, structured
    assert "structure_contact=available" in structured["evidence"], structured
    assert "structure_scope=dataset_level_no_gene_mapping" in \
        structured["evidence"], structured

    return ("OK: TF con DBD (HTH/winged_helix), sigma, NAP, RecA, ADN "
            "polimerasa, ligasa, ssDNA, estructura ausente/presente y unknown; "
            "TF sin DBD no se fuerza")


MODULE = Module(
    id=MODULE_ID,
    name="Proteínas de unión al ADN",
    summary="Clasifica proteínas de unión al ADN (TF con subclases HTH/LysR/"
            "LacI/TetR/response_regulator, sigma, NAP, RNAP, ADN polimerasa, "
            "ADN ligasa, ssDNA, recombinasas, reparación, helicasas, RM, "
            "nucleasas y unknown) con evidencia funcional/dominio/GO; TF "
            "exige DBD.",
    order=56,
    category="regulación",
    scope="species",
    modes=("species",),
    version=VERSION,
    experimental=True,
    consumes=("genes", "tf_candidates", "sigma_factors"),
    produces=("dna_binding_proteins",),
    options=_OPTIONS,
    docs="modules/dna_binding_proteins/README.md",
    input_kind="genome",
    run_label="Clasificar unión al ADN",
    deliverable="dna_binding_proteins",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~1 s por 4 000 proteínas (solo tablas locales)",
)
