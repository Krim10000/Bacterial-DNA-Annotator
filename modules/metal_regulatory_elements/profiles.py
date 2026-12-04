"""Catálogo declarativo de familias reguladoras de metal.

Este archivo contiene **metadatos**, no secuencias de motivos. Un PWM solo se
usa si existe en ``data/regulondb/gt/tf_pwms.tsv`` o en una tabla de motivos
``de_novo`` que el usuario declare explícitamente. No hay ningún consenso
inventado aquí: si no hay PWM, el módulo emite ``no_pwm``.

La señal metálica de cada familia es una **referencia bibliográfica**, no una
medición de este genoma. El módulo la marca con
``metal_claimed_by=family_reference`` y, si existe una fuente específica
(``effector_consensus`` o un ``effector`` del regulón local), la fuente
específica reemplaza o acompaña a la referencia.

FNR se mantiene separado: es un regulador redox/O2 con centro Fe-S, no un
sensor metálico obligatorio. Por eso ``metal=""`` y ``metal_required="no"``.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class FamilyProfile:
    """Metadatos de una familia; nunca una secuencia de motivo."""

    id: str
    name: str
    aliases: tuple[str, ...]
    product_phrases: tuple[str, ...]
    signal: str
    signal_type: str           # "metal" | "redox"
    metal: str                 # vacío si la familia no exige metal
    metal_required: str        # "yes" | "no"
    allowed_metals: tuple[str, ...]
    reference: str
    note: str = ""


FAMILIES: tuple[FamilyProfile, ...] = (
    FamilyProfile(
        id="Fur",
        name="Fur (ferric uptake regulator)",
        aliases=("fur", "fura"),
        product_phrases=(
            "ferric uptake regulation protein",
            "ferric uptake regulator",
            "ferric uptake regulatory protein",
        ),
        signal="Fe2+",
        signal_type="metal",
        metal="Fe2+",
        metal_required="yes",
        allowed_metals=("fe", "mn", "zn"),
        reference=(
            "Escolar L, Pérez-Martín J, de Lorenzo V. 1999. Opening the iron "
            "box: transcriptional metalloregulation by the Fur protein. "
            "J Bacteriol 181:6223-6229. "
            "doi:10.1128/JB.181.20.6223-6229.1999"
        ),
        note="Fur puede usar Mn2+ o Zn2+ en algunos organismos; Fe2+ es la "
             "referencia por defecto.",
    ),
    FamilyProfile(
        id="Zur",
        name="Zur (zinc uptake regulator)",
        aliases=("zur",),
        product_phrases=(
            "zinc uptake regulation protein",
            "zinc uptake regulator",
            "zinc-responsive transcriptional regulator",
        ),
        signal="Zn2+",
        signal_type="metal",
        metal="Zn2+",
        metal_required="yes",
        allowed_metals=("zn",),
        reference=(
            "Patzer SI, Hantke K. 1998. The ZnuABC high-affinity zinc uptake "
            "system and its regulator Zur in Escherichia coli. Mol Microbiol "
            "28:1199-1210. doi:10.1046/j.1365-2958.1998.00883.x"
        ),
    ),
    FamilyProfile(
        id="NikR",
        name="NikR (nickel-responsive regulator)",
        aliases=("nikr",),
        product_phrases=(
            "nickel-responsive regulator",
            "nickel responsive regulator",
            "nickel-binding transcriptional regulator",
        ),
        signal="Ni2+",
        signal_type="metal",
        metal="Ni2+",
        metal_required="yes",
        allowed_metals=("ni",),
        reference=(
            "Chivers PT, Sauer RT. 1999. NikR is a ribbon-helix-helix "
            "DNA-binding protein. Nat Struct Biol 6:665-670. "
            "doi:10.1038/10706"
        ),
    ),
    FamilyProfile(
        id="MerR",
        name="MerR (mercury-responsive regulator)",
        aliases=("merr",),
        product_phrases=(
            "mercury resistance protein",
            "mercuric resistance",
            "mercury-responsive regulator",
            "mercury resistance regulatory protein",
        ),
        signal="Hg2+",
        signal_type="metal",
        metal="Hg2+",
        metal_required="yes",
        allowed_metals=("hg",),
        reference=(
            "O'Halloran TV, Frantz B, Shin MK, Ralston DM, Wright JG. 1989. "
            "The MerR heavy metal receptor mediates positive activation in a "
            "topologically novel transcription complex. Cell 56:119-129. "
            "doi:10.1016/0092-8674(89)90990-2"
        ),
    ),
    FamilyProfile(
        id="CueR",
        name="CueR (copper-responsive regulator)",
        aliases=("cuer",),
        product_phrases=(
            "copper efflux regulator",
            "copper-responsive regulator",
            "copper efflux system regulator",
            "cu(i)-responsive regulator",
        ),
        signal="Cu+",
        signal_type="metal",
        metal="Cu+",
        metal_required="yes",
        allowed_metals=("cu", "ag"),
        reference=(
            "Outten FW, Outten CE, Hale J, O'Halloran TV. 2000. "
            "Transcriptional activation of an Escherichia coli copper efflux "
            "regulon by the chromosomal MerR homologue, CueR. J Biol Chem "
            "275:31024-31029. doi:10.1074/jbc.M006508200"
        ),
        note="CueR también responde a Ag+; ambos se aceptan como señal "
             "declarada.",
    ),
    FamilyProfile(
        id="ArsR",
        name="ArsR (arsenical-responsive regulator)",
        aliases=("arsr",),
        product_phrases=(
            "arsenical resistance protein",
            "arsenic resistance protein",
            "arsenite-responsive regulator",
            "arsenical resistance operon repressor",
        ),
        signal="As3+",
        signal_type="metal",
        metal="As3+",
        metal_required="yes",
        allowed_metals=("as",),
        reference=(
            "Giedroc DP, Arunkumar AI. 2007. Metal sensor proteins: nature's "
            "metalloregulated allosteric switches. Dalton Trans 2007:3107-3120. "
            "doi:10.1039/b706769k"
        ),
    ),
    FamilyProfile(
        id="DtxR/IdeR",
        name="DtxR/IdeR (iron-dependent repressor)",
        aliases=("dtxr", "ider", "idtr", "DtxR/IdeR"),
        product_phrases=(
            "diphtheria toxin repressor",
            "iron-dependent repressor",
            "iron-responsive regulator",
            "dtxr family",
        ),
        signal="Fe2+",
        signal_type="metal",
        metal="Fe2+",
        metal_required="yes",
        allowed_metals=("fe",),
        reference=(
            "Tao X, Schiering N, Zeng HY, Ringe D, Murphy JR. 1994. Iron, "
            "DtxR, and the regulation of diphtheria toxin expression. Mol "
            "Microbiol 14:191-197. doi:10.1111/j.1365-2958.1994.tb01280.x"
        ),
    ),
    FamilyProfile(
        id="FNR",
        name="FNR (redox/O2, Fe-S)",
        aliases=("fnr",),
        product_phrases=(
            "fumarate and nitrate reduction",
            "fumarate nitrate reduction",
            "oxygen-responsive regulator",
            "fnr family",
        ),
        signal="O2 / Fe-S cluster",
        signal_type="redox",
        metal="",
        metal_required="no",
        allowed_metals=("fe",),
        reference=(
            "Spiro S, Guest JR. 1990. FNR and its role in oxygen-regulated "
            "gene expression in Escherichia coli. FEMS Microbiol Rev 6:399-428. "
            "doi:10.1111/j.1574-6968.1990.tb04109.x"
        ),
        note="FNR no es un sensor metálico obligatorio: se marca redox/O2 y "
             "metal_required=no.",
    ),
)

FAMILY_ORDER: tuple[str, ...] = tuple(f.id for f in FAMILIES)
FAMILY_BY_ID: dict[str, FamilyProfile] = {f.id: f for f in FAMILIES}


def _key(value: str) -> str:
    """Normaliza un nombre para comparar alias (minúsculas, alfanumérico)."""
    return "".join(ch for ch in str(value or "").casefold() if ch.isalnum())


#: Alias de gen → id de familia. Es un mapa, no una regla de homología.
ALIAS_TO_FAMILY: dict[str, str] = {
    _key(alias): family.id
    for family in FAMILIES
    for alias in family.aliases
}


def family_for_alias(gene: str) -> FamilyProfile | None:
    """Devuelve la familia si el nombre de gen es un alias exacto."""
    return FAMILY_BY_ID.get(ALIAS_TO_FAMILY.get(_key(gene), ""))


def family_for_product(text: str) -> FamilyProfile | None:
    """Devuelve la familia si el texto contiene una frase específica.

    Las frases son deliberadamente específicas (p. ej. "ferric uptake
    regulation protein"), no solo el nombre de un dominio. Un dominio MerR
    aislado no basta para llamar metal-regulador a un TF.
    """
    folded = " ".join(str(text or "").casefold().split())
    if not folded:
        return None
    compact = _key(folded)
    for family in FAMILIES:
        for phrase in family.product_phrases:
            if _key(phrase) and _key(phrase) in compact:
                return family
    return None


def describe() -> list[dict[str, str]]:
    """Vista serializable del catálogo (sin secuencias)."""
    return [
        {
            "id": f.id,
            "name": f.name,
            "signal": f.signal,
            "signal_type": f.signal_type,
            "metal": f.metal,
            "metal_required": f.metal_required,
            "reference": f.reference,
        }
        for f in FAMILIES
    ]
