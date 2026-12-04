"""Evidencia de ligandos holo a partir de estructuras locales.

El módulo lee estructuras **ya presentes en disco** (PDB o mmCIF) y busca
residuos ``HETATM`` que estén en contacto con las cadenas proteicas de un
factor de transcripción del genoma activo. No hace docking, no pliega, no
consulta la red y no escribe en ``data/``.

La idea es deliberadamente estrecha:

- una estructura local es una **observación experimental o un modelo local**,
  no una prueba de unión funcional;
- un HETATM a menos de ``contact_cutoff`` ángstroms de la proteína es un
  **contacto geométrico**, no una afinidad ni una constante de disociación;
- el agua y, por defecto, los iones y aditivos de cristalización se excluyen
  para no confundir un metal o un tampón con un ligando orgánico;
- si el genoma no tiene ninguna estructura local, todos sus TF quedan
  ``not_checked``: eso **no es** ``no_data`` ni una ausencia demostrada.

Estados
-------
``holo_ligand``
    Hay al menos un HETATM incluido y en contacto con la proteína del TF.
``no_ligand``
    Se comprobó al menos una estructura del TF y no se encontró ningún HETATM
    incluido en contacto. No demuestra ausencia in vivo.
``not_checked``
    No hay estructura local utilizable para ese TF. No es una ausencia.

Salidas (bajo ``out/holo_ligand_evidence/<genoma>/``)::

    holo_ligand_evidence.tsv
    summary.json

El contrato de columnas es exacto y está en :data:`CONTRACT_COLUMNS`.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import re
import tempfile
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

MODULE_ID = "holo_ligand_evidence"
VERSION = "1.0.0"
PROJECT_ROOT = Path(__file__).resolve().parents[2]

#: Contrato exacto de la tabla de salida, en este orden.
CONTRACT_COLUMNS: tuple[str, ...] = (
    "genome", "tf", "protein_id", "pdb_id", "ligand_code", "ligand_name",
    "chain", "residue_count", "contact_distance", "source", "evidence",
    "claim_level", "status",
)

#: Estados admitidos. ``no_data`` no existe en este módulo.
STATES: tuple[str, ...] = ("holo_ligand", "no_ligand", "not_checked")
STATE_ORDER = {"holo_ligand": 0, "no_ligand": 1, "not_checked": 2}

#: Único nivel de afirmación que produce este módulo.
CLAIM_LEVEL = "holo_structure"

OUT_DIR = Path("holo_ligand_evidence")
TABLE_NAME = "holo_ligand_evidence.tsv"
SUMMARY_NAME = "summary.json"

TF_CANDIDATES = Path("tf_candidates") / "{genome}" / "tf_candidates.tsv"
GENES = Path("regulation") / "{genome}" / "genes.tsv"
LIGAND_NAMES = Path("reference") / "ligand_names.tsv"
STRUCTURE_TABLES_GLOB = "structures/*_tf_candidate_structures.tsv"
PDB_CONTACTS = Path("structures") / "pdb_contacts"
PRIOR_DIR = Path("tf_ligand_evidence")
PRIOR_TABLE = "tf_ligand_edges.tsv"

WATER_CODES = frozenset({"HOH", "WAT", "DOD", "SOL", "H2O", "TIP", "TIP3"})

#: Metales que se reconocen por elemento; no se interpretan como ligando
#: orgánico. El estado redox no se infiere.
METAL_ELEMENTS = frozenset("""
LI BE NA MG AL K CA SC TI V CR MN FE CO NI CU ZN GA RB SR Y ZR NB MO TC
RU RH PD AG CD IN SN SB CS BA LA CE PR ND SM EU GD TB DY HO ER TM YB LU
HF TA W RE OS IR PT AU HG TL PB BI TH PA U
""".split())

#: Metales pesados que, incluso formando compuestos, se tratan como ion/metal.
HEAVY_METALS = frozenset("""
HG CD PB PT AU AG TL AS U BE BA
""".split())

#: Nombres de metales que pueden aparecer en ``HETNAM``/``_chem_comp``.
METAL_NAMES = frozenset("""
mercury zinc iron copper manganese magnesium calcium cobalt nickel cadmium
gold silver platinum lead barium strontium molybdenum tungsten vanadium
chromium arsenic selenium
""".split())

#: Iones y sales habituales. Se excluyen por defecto para no confundir un ion
#: con un ligando.
COMMON_IONS = frozenset("""
NA CL K MG CA ZN MN FE FE2 FE3 CU CU1 CO NI CD HG CS RB SR BA LI AL BR
IOD F OH NH4 SO4 PO4 NO3 CO3 ACT SCN AZI CYN BCT
""".split())

#: Aditivos de cristalización/tampón habituales. Se excluyen por defecto.
ADDITIVES = frozenset("""
GOL EDO PEG PG4 PGE 1PE P6G MPD DMS TRS MES HEP BIS CIT TAR FMT ACE
EPE IMD DTT TCEP BME
""".split())

STANDARD_AA = frozenset("""
ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP
TYR VAL
""".split())

#: Aminoácidos modificados que suelen venir como HETATM y siguen siendo
#: proteína. No se proponen como ligando.
MODIFIED_AA = frozenset("""
MSE SEC PYL SEP TPO PTR CSO CSD KCX LLP MLY M3L HYP PCA FME ASX GLX UNK
""".split())

PROTEIN_RESIDUES = STANDARD_AA | MODIFIED_AA

_FORMATS = {
    ".pdb": "pdb",
    ".ent": "pdb",
    ".cif": "mmcif",
    ".mmcif": "mmcif",
}
_GZ_SUFFIXES = {".gz"}

_NOISE = frozenset({
    "", "na", "n/a", "nan", "none", "null", "unknown", "not_available",
    "not available", "-", "--", "?", ".",
})
_TRUE = frozenset({"true", "yes", "1", "y", "t", "si", "sí"})

_GENOME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")
_ACC_SPLIT = re.compile(r"[;,|\s]+")
_CODE_SPLIT = re.compile(r"[;,\s]+")


# ---------------------------------------------------------------------------
# Utilidades de texto, números y TSV
# ---------------------------------------------------------------------------
def _text(value: Any) -> str:
    """Texto de una celda sin tabs, saltos ni espacios repetidos."""
    return " ".join(
        str(value or "").replace("\t", " ").replace("\n", " ")
        .replace("\r", " ").split())


def _clean(value: Any) -> str:
    """Como :func:`_text` pero convierte centinelas en cadena vacía."""
    text = _text(value)
    return "" if text.casefold() in _NOISE else text


def _pick(row: Mapping[str, Any], *keys: str) -> str:
    """Primer valor no vacío de ``keys`` (case-insensitive)."""
    lookup = {str(key).casefold(): value for key, value in row.items()}
    for key in keys:
        value = _clean(lookup.get(key.casefold()))
        if value:
            return value
    return ""


def read_tsv(path: Path | str) -> list[dict[str, str]]:
    """Lee un TSV; devuelve ``[]`` si no existe o no se puede leer."""
    path = Path(path)
    if not path.is_file():
        return []
    try:
        with path.open(encoding="utf-8", errors="replace", newline="") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    except OSError:
        return []


def write_tsv(path: Path | str, rows: Iterable[Mapping[str, Any]]) -> None:
    """Escribe el contrato exacto; crea el directorio padre."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(CONTRACT_COLUMNS), delimiter="\t",
            extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({column: _text(row.get(column, ""))
                             for column in CONTRACT_COLUMNS})


def _truthy(value: Any) -> bool:
    return _text(value).casefold() in _TRUE


def _as_int(value: Any, default: int = 0) -> int:
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError, OverflowError):
        return default


def _as_float(value: Any) -> float | None:
    try:
        return float(str(value).strip())
    except (TypeError, ValueError, OverflowError):
        return None


def _rel_path(path: Path, root: Path) -> str:
    """Ruta relativa a ``root`` si es posible; si no, ruta absoluta."""
    try:
        return path.resolve().relative_to(root.resolve()).as_posix()
    except (ValueError, OSError):
        return path.resolve().as_posix()


def _stem(path: Path) -> str:
    """Nombre sin la extensión de estructura, incluido el caso ``.pdb.gz``.

    No usa ``Path.stem`` a secas porque una accesión como ``NP_414879.3``
    perdería el sufijo de versión.
    """
    name = path.name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    for suffix in (".pdb", ".ent", ".cif", ".mmcif"):
        if name.lower().endswith(suffix):
            return name[:-len(suffix)]
    return Path(name).stem


def _split_codes(value: Any) -> list[str]:
    return [part.strip().upper() for part in _CODE_SPLIT.split(_text(value))
            if part.strip()]


def _split_prior_codes(value: Any) -> list[str]:
    """Separa códigos de la evidencia previa sin romper nombres con espacios."""
    return [part.strip() for part in re.split(r"[;,]+", _text(value))
            if part.strip()]


def _split_accessions(value: Any) -> list[str]:
    return [part.strip() for part in _ACC_SPLIT.split(_text(value))
            if part.strip()]


def _format_for(path: Path) -> str:
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    return _FORMATS.get(Path(name).suffix.lower(), "")


def _is_structure_file(path: Path) -> bool:
    return bool(_format_for(path))


def _read_text(path: Path) -> str:
    if path.name.lower().endswith(".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="replace")


# ---------------------------------------------------------------------------
# Modelo de átomos y estructuras
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Atom:
    """Átomo de una estructura local, con lo mínimo para medir contactos."""

    record: str
    name: str
    res_name: str
    chain: str
    res_seq: int
    i_code: str
    x: float
    y: float
    z: float
    element: str
    altloc: str = ""

    @property
    def xyz(self) -> tuple[float, float, float]:
        return (self.x, self.y, self.z)

    @property
    def label(self) -> str:
        chain = self.chain or "-"
        return f"{self.res_name} {chain} {self.res_seq}{self.i_code} {self.name}"


@dataclass
class ParsedStructure:
    """Resultado de leer un PDB o mmCIF local."""

    path: Path
    pdb_id: str
    format: str
    atoms: list[Atom] = field(default_factory=list)
    #: cadena -> accesiones declaradas en ``DBREF``/``_struct_ref``.
    dbref: dict[str, set[str]] = field(default_factory=dict)
    #: código HETATM -> nombre declarado (``HETNAM``/``_chem_comp``).
    names: dict[str, str] = field(default_factory=dict)
    title: str = ""
    warnings: list[str] = field(default_factory=list)

    @property
    def source(self) -> str:
        return "local_pdb" if self.format == "pdb" else "local_mmcif"


def _infer_element(atom_name: str, res_name: str) -> str:
    """Infiere el elemento cuando el PDB no trae columnas 77-78."""
    letters = re.sub(r"[^A-Za-z]", "", atom_name or "").upper()
    if not letters:
        return ""
    if letters in METAL_ELEMENTS and letters == (res_name or "").upper():
        return letters
    return letters[:1]


def _parse_pdb_atom(line: str) -> Atom | None:
    try:
        name = line[12:16].strip()
        altloc = line[16:17].strip()
        res_name = line[17:20].strip().upper()
        chain = line[21:22].strip()
        seq_text = line[22:26].strip()
        res_seq = int(seq_text) if seq_text else 0
        i_code = line[26:27].strip()
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
    except (TypeError, ValueError, IndexError):
        return None
    if not name or not res_name:
        return None
    element = line[76:78].strip().upper() if len(line) >= 78 else ""
    if not element:
        element = _infer_element(name, res_name)
    if element in {"H", "D"}:
        return None
    occupancy = _as_float(line[54:60]) if len(line) >= 60 else None
    if occupancy is not None and occupancy <= 0.0:
        return None
    record = "HETATM" if line.startswith("HETATM") else "ATOM"
    return Atom(record=record, name=name, res_name=res_name, chain=chain,
                res_seq=res_seq, i_code=i_code, x=x, y=y, z=z,
                element=element, altloc=altloc)


def _parse_dbref_line(line: str, dbref: dict[str, set[str]]) -> None:
    parts = line.split()
    if line.startswith("DBREF "):
        # DBREF  pdb  chain  seqBegin seqEnd  db  dbAccession  dbId ...
        if len(parts) >= 7:
            chain = parts[2]
            db = parts[5].upper()
            accession = parts[6]
            if db != "PDB" and accession and accession not in {"?", "."}:
                dbref.setdefault(chain, set()).add(accession)
    elif line.startswith("DBREF1"):
        # Formato partido en dos líneas (accesiones largas).
        if len(parts) >= 7:
            chain = parts[2]
            db = parts[5].upper()
            identifier = parts[6]
            if db != "PDB" and identifier and identifier not in {"?", "."}:
                dbref.setdefault(chain, set()).add(identifier)
    elif line.startswith("DBREF2"):
        if len(parts) >= 4:
            chain = parts[2]
            accession = parts[3]
            if accession and accession not in {"?", "."}:
                dbref.setdefault(chain, set()).add(accession)


def _add_hetnam(names: dict[str, str], line: str) -> None:
    code = line[11:14].strip().upper() if len(line) >= 14 else ""
    if not code:
        parts = line.split()
        code = parts[1].upper() if len(parts) > 1 else ""
        text = " ".join(parts[2:])
    else:
        text = line[15:].strip()
    if not code:
        return
    text = _text(text)
    if not text:
        return
    previous = names.get(code, "")
    names[code] = f"{previous} {text}".strip() if previous else text


def parse_pdb_text(text: str, path: Path | str = "structure.pdb") -> ParsedStructure:
    """Parsea un PDB en texto; conserva solo el primer modelo."""
    path = Path(path)
    structure = ParsedStructure(path=path, pdb_id=_stem(path),
                                format="pdb")
    model = 1
    for line in text.splitlines():
        record = line[:6].strip()
        if record == "HEADER":
            candidate = line[62:66].strip() if len(line) >= 66 else ""
            if candidate:
                structure.pdb_id = candidate.upper()
        elif record == "TITLE":
            structure.title = _text(
                f"{structure.title} {line[10:].strip()}")
        elif record == "HETNAM":
            _add_hetnam(structure.names, line)
        elif record in {"DBREF", "DBREF1", "DBREF2"}:
            _parse_dbref_line(line, structure.dbref)
        elif record == "MODEL":
            number = _as_int(line[10:14], model)
            model = number if number >= 1 else model + 1
        elif record in {"ATOM", "HETATM"}:
            if model > 1:
                continue
            atom = _parse_pdb_atom(line)
            if atom is not None:
                structure.atoms.append(atom)
    if not structure.atoms:
        structure.warnings.append("sin atomos ATOM/HETATM")
    return structure


# ---------------------------------------------------------------------------
# mmCIF mínimo (sin dependencias externas)
# ---------------------------------------------------------------------------
def _cif_tokens(text: str) -> Iterable[str]:
    """Tokeniza CIF: comillas, comentarios y bloques ``;`` multilínea."""
    lines = text.splitlines()
    index = 0
    while index < len(lines):
        line = lines[index]
        if line.startswith(";"):
            block = [line[1:]]
            index += 1
            while index < len(lines) and not lines[index].startswith(";"):
                block.append(lines[index])
                index += 1
            index += 1
            yield "\n".join(block)
            continue
        position = 0
        length = len(line)
        while position < length:
            char = line[position]
            if char in " \t\r":
                position += 1
                continue
            if char == "#":
                break
            if char in "'\"":
                quote = char
                position += 1
                start = position
                buffer: list[str] = []
                while position < length:
                    if line[position] == quote and (
                            position + 1 >= length
                            or line[position + 1] in " \t\r#"):
                        break
                    buffer.append(line[position])
                    position += 1
                yield "".join(buffer)
                if position < length:
                    position += 1
                continue
            start = position
            while position < length and line[position] not in " \t\r#":
                position += 1
            yield line[start:position]
        index += 1


def _cif_parse(text: str) -> tuple[dict[str, str],
                                   list[tuple[list[str], list[dict[str, str]]]],
                                   str]:
    tokens = list(_cif_tokens(text))
    singles: dict[str, str] = {}
    loops: list[tuple[list[str], list[dict[str, str]]]] = []
    data_id = ""
    index = 0
    while index < len(tokens):
        token = tokens[index]
        lower = token.casefold()
        if lower.startswith("data_"):
            data_id = token[5:]
            index += 1
            continue
        if lower == "loop_":
            index += 1
            tags: list[str] = []
            while index < len(tokens) and tokens[index].startswith("_"):
                tags.append(tokens[index])
                index += 1
            values: list[str] = []
            while index < len(tokens):
                candidate = tokens[index]
                if candidate.startswith("_") or candidate.casefold() in {
                        "loop_", "stop_"} or candidate.casefold().startswith(
                            "data_"):
                    break
                values.append(candidate)
                index += 1
            rows: list[dict[str, str]] = []
            if tags:
                width = len(tags)
                for start in range(0, len(values) - width + 1, width):
                    rows.append(dict(zip(tags, values[start:start + width])))
            loops.append((tags, rows))
            continue
        if token.startswith("_"):
            if index + 1 < len(tokens):
                candidate = tokens[index + 1]
                if not candidate.startswith("_") and candidate.casefold() not in {
                        "loop_", "stop_"} and not candidate.casefold().startswith(
                            "data_"):
                    singles[token] = candidate
                    index += 2
                    continue
            singles[token] = ""
        index += 1
    return {key.casefold(): value for key, value in singles.items()}, \
        loops, data_id


def _cif_row(row: Mapping[str, str]) -> dict[str, str]:
    return {str(key).casefold(): value for key, value in row.items()}


def _cif_get(row: Mapping[str, str], *tags: str) -> str:
    for tag in tags:
        value = row.get(tag.casefold())
        if value is None:
            continue
        text = _clean(value)
        if text:
            return text
    return ""


def _cif_loop(
        loops: Sequence[tuple[list[str], list[dict[str, str]]]],
        prefix: str) -> list[tuple[list[str], list[dict[str, str]]]]:
    prefix = prefix.casefold()
    return [item for item in loops
            if item[0] and item[0][0].casefold().startswith(prefix)]


def parse_mmcif_text(text: str,
                     path: Path | str = "structure.cif") -> ParsedStructure:
    """Parsea mmCIF con un subconjunto suficiente de ``_atom_site``."""
    path = Path(path)
    singles, loops, data_id = _cif_parse(text)
    structure = ParsedStructure(
        path=path,
        pdb_id=(_cif_get(singles, "_entry.id") or data_id or _stem(path)),
        format="mmcif",
        title=_cif_get(singles, "_struct.title"),
    )

    # Nombres de compuestos.
    for _tags, rows in _cif_loop(loops, "_chem_comp."):
        for raw in rows:
            row = _cif_row(raw)
            code = _cif_get(row, "_chem_comp.id").upper()
            name = _cif_get(row, "_chem_comp.name")
            if code and name:
                structure.names.setdefault(code, _text(name))
    for _tags, rows in _cif_loop(loops, "_pdbx_entity_nonpoly."):
        for raw in rows:
            row = _cif_row(raw)
            code = _cif_get(row, "_pdbx_entity_nonpoly.comp_id").upper()
            name = _cif_get(row, "_pdbx_entity_nonpoly.name")
            if code and name:
                structure.names.setdefault(code, _text(name))

    # Cadenas declaradas por _struct_ref_seq (fallback de strand).
    ref_strands: dict[str, str] = {}
    for _tags, rows in _cif_loop(loops, "_struct_ref_seq."):
        for raw in rows:
            row = _cif_row(raw)
            ref_id = _cif_get(row, "_struct_ref_seq.ref_id")
            strand = _cif_get(row, "_struct_ref_seq.pdbx_strand_id")
            if ref_id and strand:
                ref_strands[ref_id] = strand
            accession = _cif_get(row,
                                 "_struct_ref_seq.pdbx_db_accession")
            if accession and strand:
                for chain in re.split(r"[,\s]+", strand):
                    if chain.strip():
                        structure.dbref.setdefault(
                            chain.strip(), set()).add(accession)

    # Referencias a bases de datos (UniProt/GenBank) por cadena.
    for _tags, rows in _cif_loop(loops, "_struct_ref."):
        for raw in rows:
            row = _cif_row(raw)
            db = _cif_get(row, "_struct_ref.db_code").upper()
            if db == "PDB":
                continue
            accession = _cif_get(row, "_struct_ref.pdbx_db_accession")
            if not accession:
                continue
            strand = _cif_get(row, "_struct_ref.pdbx_strand_id")
            if not strand:
                ref_id = _cif_get(row, "_struct_ref.id")
                strand = ref_strands.get(ref_id, "")
            chains = [chain.strip() for chain in re.split(r"[,\s]+", strand)
                      if chain.strip()] or [""]
            if not accession:
                continue
            for chain in chains:
                structure.dbref.setdefault(chain, set()).add(accession)

    # Átomos del primer modelo.
    atom_loops = _cif_loop(loops, "_atom_site.")
    if not atom_loops:
        structure.warnings.append("sin loop _atom_site")
        return structure
    for _tags, rows in atom_loops[:1]:
        for raw in rows:
            row = _cif_row(raw)
            record = _cif_get(row, "_atom_site.group_pdb").upper()
            if record not in {"ATOM", "HETATM"}:
                continue
            model = _as_int(_cif_get(row, "_atom_site.pdbx_pdb_model_num"), 1)
            if model > 1:
                continue
            name = _cif_get(row, "_atom_site.auth_atom_id",
                            "_atom_site.label_atom_id")
            res_name = _cif_get(row, "_atom_site.auth_comp_id",
                                "_atom_site.label_comp_id").upper()
            chain = _cif_get(row, "_atom_site.auth_asym_id",
                             "_atom_site.label_asym_id")
            res_seq = _as_int(_cif_get(row, "_atom_site.auth_seq_id",
                                       "_atom_site.label_seq_id"))
            x = _as_float(_cif_get(row, "_atom_site.cartn_x"))
            y = _as_float(_cif_get(row, "_atom_site.cartn_y"))
            z = _as_float(_cif_get(row, "_atom_site.cartn_z"))
            if not name or not res_name or x is None or y is None or z is None:
                continue
            element = _cif_get(row, "_atom_site.type_symbol").upper()
            if not element:
                element = _infer_element(name, res_name)
            if element in {"H", "D"}:
                continue
            structure.atoms.append(Atom(
                record=record, name=name, res_name=res_name, chain=chain,
                res_seq=res_seq, i_code="", x=x, y=y, z=z,
                element=element,
                altloc=_cif_get(row, "_atom_site.label_alt_id",
                                "_atom_site.auth_alt_id")))
    if not structure.atoms:
        structure.warnings.append("sin atomos ATOM/HETATM")
    return structure


def read_structure(path: Path | str) -> ParsedStructure:
    """Lee un PDB/mmCIF local (admite ``.gz``). Lanza ``ValueError`` si falla."""
    path = Path(path)
    fmt = _format_for(path)
    if not fmt:
        raise ValueError(f"formato no soportado: {path.name}")
    text = _read_text(path)
    if fmt == "pdb":
        return parse_pdb_text(text, path)
    return parse_mmcif_text(text, path)


# ---------------------------------------------------------------------------
# Nombres de ligando y clasificación (agua / ion / aditivo / ligando)
# ---------------------------------------------------------------------------
def load_ligand_names(data_root: Path | str,
                      relative: Path | str = LIGAND_NAMES
                      ) -> tuple[dict[str, str], dict[str, str]]:
    """Lee ``ligand_names.tsv`` (``code,name,chebi``) si existe."""
    data_root = Path(data_root)
    relative = Path(relative)
    path = relative if relative.is_absolute() else data_root / relative
    rows = read_tsv(path)
    names: dict[str, str] = {}
    chebi: dict[str, str] = {}
    for row in rows:
        code = _pick(row, "code", "ligand_code", "hetid", "id",
                     "residue").upper()
        if not code:
            continue
        name = _pick(row, "name", "ligand_name", "description")
        if name:
            names[code] = name
        value = _pick(row, "chebi", "chebi_id", "chebi_accession")
        if value:
            chebi[code] = value
    return names, chebi


def classify_ligand(code: str, atoms: Sequence[Atom],
                    name: str = "") -> str:
    """Devuelve ``water``, ``ion``, ``additive`` o ``ligand``.

    Un metal monoatómico nunca se clasifica como ligando orgánico. La
    clasificación no infiere estado redox ni función biológica.
    """
    code = (code or "").upper()
    lower = (name or "").casefold()
    if code in WATER_CODES or "water" in lower:
        return "water"
    heavy = [atom for atom in atoms if atom.element not in {"H", "D"}]
    elements = {atom.element for atom in heavy if atom.element}
    base = re.sub(r"\d+$", "", code)
    if code in COMMON_IONS:
        return "ion"
    if len(elements) == 1:
        element = next(iter(elements))
        if element in METAL_ELEMENTS and (base == element or len(heavy) <= 2):
            return "ion"
    # Compuestos organometálicos pequeños (p. ej. EMC, etilmercurio) no son
    # ligandos orgánicos: se tratan como ion/metal y se excluyen por defecto.
    if elements & HEAVY_METALS:
        return "ion"
    if elements & METAL_ELEMENTS:
        if (any(name_word in lower for name_word in METAL_NAMES)
                or " ion" in lower or lower.endswith("ion")):
            return "ion"
        if len(heavy) <= 4:
            return "ion"
    if code in ADDITIVES:
        return "additive"
    return "ligand"


# ---------------------------------------------------------------------------
# Resolución TF ↔ proteína ↔ estructura
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class TfEntry:
    """Un TF del genoma y la proteína/accesión con la que se busca."""

    genome: str
    tf: str
    protein_id: str
    accession: str

    @property
    def key(self) -> tuple[str, str]:
        return (self.tf, self.protein_id)


@dataclass
class TfIndex:
    entries: list[TfEntry]
    by_acc: dict[str, list[TfEntry]] = field(default_factory=dict)
    by_protein: dict[str, list[TfEntry]] = field(default_factory=dict)
    by_gene: dict[str, list[TfEntry]] = field(default_factory=dict)

    def add(self, entry: TfEntry) -> None:
        self.entries.append(entry)
        if entry.accession:
            self.by_acc.setdefault(entry.accession.upper(), []).append(entry)
        if entry.protein_id:
            self.by_protein.setdefault(entry.protein_id, []).append(entry)
            self.by_protein.setdefault(
                entry.protein_id.casefold(), []).append(entry)
        if entry.tf:
            self.by_gene.setdefault(entry.tf.casefold(), []).append(entry)


@dataclass(frozen=True)
class Target:
    """Un TF al que se atribuye una estructura y sus cadenas proteicas."""

    entry: TfEntry
    chains: frozenset[str] | None
    mappings: tuple[str, ...]


def _load_genes(data_root: Path, genome: str) -> tuple[
        dict[str, Mapping[str, str]], dict[str, Mapping[str, str]], Path]:
    path = data_root / str(GENES).format(genome=genome)
    rows = read_tsv(path)
    by_id: dict[str, Mapping[str, str]] = {}
    by_name: dict[str, Mapping[str, str]] = {}
    for row in rows:
        gene_id = _pick(row, "gene_id", "protein_id", "locus_tag", "id")
        name = _pick(row, "gene_name", "gene", "name")
        if gene_id:
            by_id.setdefault(gene_id, row)
        if name:
            by_name.setdefault(name.casefold(), row)
    return by_id, by_name, path


def load_tf_entries(data_root: Path | str, genome: str,
                    tf_only: bool = True) -> tuple[TfIndex, dict[str, Any]]:
    """Carga ``tf_candidates.tsv`` y resuelve la accesión con ``genes.tsv``."""
    data_root = Path(data_root)
    path = data_root / str(TF_CANDIDATES).format(genome=genome)
    rows = read_tsv(path)
    genes_by_id, genes_by_name, genes_path = _load_genes(data_root, genome)

    has_tf_column = any(str(key).casefold() == "tf_candidate"
                        for key in (rows[0] if rows else {}))
    kept_rows = rows
    if tf_only and has_tf_column:
        kept_rows = [row for row in rows
                     if _truthy(_pick(row, "tf_candidate", "is_tf",
                                      "candidate"))]

    index = TfIndex(entries=[])
    seen: set[tuple[str, str, str]] = set()
    for row in kept_rows:
        protein_id = _pick(row, "protein_id", "protein", "gene_id",
                           "locus_tag", "id")
        accession = _pick(row, "acc", "accession", "uniprot",
                          "uniprot_acc", "uniprot_accession", "uniprot_id",
                          "swissprot", "sp_acc")
        tf = _pick(row, "gene", "gene_name", "name", "locus_tag")
        gene_row = genes_by_id.get(protein_id) if protein_id else None
        if gene_row is None and tf:
            gene_row = genes_by_name.get(tf.casefold())
        if gene_row is not None:
            if not accession:
                accession = _pick(gene_row, "acc", "accession", "uniprot")
            if not tf:
                tf = _pick(gene_row, "gene_name", "gene", "name")
        if not protein_id:
            protein_id = accession
        if not protein_id:
            continue
        if not tf:
            tf = protein_id
        key = (tf, protein_id, accession)
        if key in seen:
            continue
        seen.add(key)
        index.add(TfEntry(genome=genome, tf=tf, protein_id=protein_id,
                          accession=accession))

    info = {
        "path": _rel_path(path, data_root),
        "exists": path.is_file(),
        "rows": len(rows),
        "tf_rows": len(index.entries),
        "tf_only": bool(tf_only),
        "has_tf_column": has_tf_column,
        "genes_path": _rel_path(genes_path, data_root),
        "genes_exists": genes_path.is_file(),
        "genes_rows": len(genes_by_id),
    }
    return index, info


def _resolve_declared_path(value: str, data_root: Path,
                           table_dir: Path) -> Path | None:
    candidate = Path(value)
    options: list[Path] = []
    if candidate.is_absolute():
        options.append(candidate)
    else:
        options.extend([
            PROJECT_ROOT / candidate,
            data_root / candidate,
            data_root.parent / candidate,
            table_dir / candidate,
        ])
    for option in options:
        try:
            if option.is_file():
                return option.resolve()
        except OSError:
            continue
    return None


def load_structure_table_targets(
        data_root: Path | str, genome: str, index: TfIndex
) -> tuple[dict[Path, list[tuple[TfEntry, tuple[str, ...] | None]]],
           dict[str, Any]]:
    """Mapea ``*_tf_candidate_structures.tsv`` a TF y rutas locales."""
    data_root = Path(data_root)
    mapping: dict[Path, list[tuple[TfEntry, tuple[str, ...] | None]]] = \
        defaultdict(list)
    used_tables: list[str] = []
    rows_used = 0
    missing = 0
    for table in sorted((data_root / "structures").glob(
            "*_tf_candidate_structures.tsv")):
        used = False
        for row in read_tsv(table):
            row_genome = _pick(row, "genome", "genome_id")
            if row_genome and row_genome != genome:
                continue
            accession = _pick(row, "accession", "acc", "uniprot")
            protein_id = _pick(row, "protein_id", "protein", "gene_id")
            entries: list[TfEntry] = []
            if accession:
                entries.extend(index.by_acc.get(accession.upper(), []))
            if protein_id:
                entries.extend(index.by_protein.get(protein_id, []))
                entries.extend(index.by_protein.get(
                    protein_id.casefold(), []))
            entries = list({(entry.tf, entry.protein_id, entry.accession): entry
                            for entry in entries}.values())
            if not entries:
                continue
            declared = _pick(row, "structure", "path", "pdb", "file")
            if not declared:
                continue
            resolved = _resolve_declared_path(declared, data_root,
                                              table.parent)
            if resolved is None:
                missing += 1
                continue
            chains_text = _pick(row, "chain", "chains", "protein_chain")
            chains = tuple(part for part in re.split(
                r"[,;\s]+", chains_text) if part) or None
            for entry in entries:
                mapping[resolved].append((entry, chains))
            rows_used += 1
            used = True
        if used:
            used_tables.append(_rel_path(table, data_root))
    info = {
        "paths": used_tables,
        "rows_used": rows_used,
        "rows_missing_path": missing,
    }
    return mapping, info


def _structure_targets(
        structure: ParsedStructure,
        index: TfIndex,
        table_targets: Sequence[tuple[TfEntry, tuple[str, ...] | None]],
) -> list[Target]:
    """Atribuye una estructura a TF por DBREF, nombre de archivo o tabla."""
    found: dict[tuple[str, str, str], dict[str, Any]] = {}

    def add(entry: TfEntry, chain: str | None, mapping: str) -> None:
        key = (entry.tf, entry.protein_id, entry.accession)
        record = found.setdefault(key, {
            "entry": entry, "chains": set(), "all_chains": False,
            "mappings": set(),
        })
        if chain is None:
            record["all_chains"] = True
        else:
            record["chains"].add(chain)
        record["mappings"].add(mapping)

    for chain, accessions in structure.dbref.items():
        for accession in accessions:
            for entry in index.by_acc.get(accession.upper(), []):
                add(entry, chain, "dbref")
            for entry in index.by_protein.get(accession, []):
                add(entry, chain, "dbref")
            for entry in index.by_protein.get(accession.casefold(), []):
                add(entry, chain, "dbref")

    stem = _stem(structure.path)
    for candidate in {stem, stem.upper(), stem.casefold()}:
        for entry in index.by_acc.get(candidate.upper(), []):
            add(entry, None, "filename")
        for entry in index.by_protein.get(candidate, []):
            add(entry, None, "filename")
        for entry in index.by_gene.get(candidate.casefold(), []):
            add(entry, None, "filename")

    for entry, chains in table_targets:
        if chains:
            for chain in chains:
                add(entry, chain, "structure_table")
        else:
            add(entry, None, "structure_table")

    targets: list[Target] = []
    for record in found.values():
        chains = None if record["all_chains"] else frozenset(record["chains"])
        targets.append(Target(entry=record["entry"], chains=chains,
                              mappings=tuple(sorted(record["mappings"]))))
    return targets


# ---------------------------------------------------------------------------
# Contactos
# ---------------------------------------------------------------------------
def protein_atoms(structure: ParsedStructure,
                  chains: frozenset[str] | None = None) -> list[Atom]:
    """Átomos proteicos (aminoácidos y modificados), no ADN/ARN."""
    result = []
    for atom in structure.atoms:
        if atom.res_name not in PROTEIN_RESIDUES:
            continue
        if atom.record not in {"ATOM", "HETATM"}:
            continue
        if chains is not None and atom.chain not in chains:
            continue
        result.append(atom)
    return result


def _nearest_distance(ligand: Sequence[Atom],
                      protein: Sequence[Atom]
                      ) -> tuple[float, Atom, Atom] | None:
    """Distancia mínima ligando↔proteína y los dos átomos implicados."""
    if not ligand or not protein:
        return None
    try:
        import numpy as np  # type: ignore
    except Exception:  # noqa: BLE001 - numpy es opcional en la práctica
        np = None

    if np is not None:
        coordinates = np.asarray([[a.x, a.y, a.z] for a in protein],
                                 dtype=float)
        best = math.inf
        best_ligand = 0
        best_protein = 0
        width = max(1, min(128, 2_000_000 // max(1, len(protein))))
        for start in range(0, len(ligand), width):
            block = ligand[start:start + width]
            query = np.asarray([[a.x, a.y, a.z] for a in block], dtype=float)
            squared = ((query[:, None, :] - coordinates[None, :, :]) ** 2
                       ).sum(axis=2)
            flat = int(np.argmin(squared))
            value = float(squared.flat[flat])
            if value < best:
                best = value
                best_ligand = start + flat // len(protein)
                best_protein = flat % len(protein)
        return (math.sqrt(best), protein[best_protein], ligand[best_ligand])

    best = math.inf
    best_pair: tuple[Atom, Atom] | None = None
    for ligand_atom in ligand:
        for protein_atom in protein:
            distance = math.dist(ligand_atom.xyz, protein_atom.xyz)
            if distance < best:
                best = distance
                best_pair = (protein_atom, ligand_atom)
    if best_pair is None:
        return None
    return (best, best_pair[0], best_pair[1])


# ---------------------------------------------------------------------------
# Ligandos de una estructura
# ---------------------------------------------------------------------------
@dataclass
class LigandGroup:
    """Un residuo HETATM (una copia de un ligando) en una cadena."""

    code: str
    chain: str
    res_seq: int
    i_code: str
    atoms: list[Atom]
    name: str
    kind: str

    @property
    def residue_label(self) -> str:
        return f"{self.code} {self.chain or '-'} {self.res_seq}{self.i_code}"


def ligand_groups(structure: ParsedStructure,
                  names: Mapping[str, str]) -> list[LigandGroup]:
    grouped: dict[tuple[str, int, str, str], list[Atom]] = defaultdict(list)
    for atom in structure.atoms:
        if atom.record != "HETATM":
            continue
        if atom.res_name in PROTEIN_RESIDUES:
            continue
        if atom.element in {"H", "D"}:
            continue
        grouped[(atom.chain, atom.res_seq, atom.i_code, atom.res_name)
                ].append(atom)
    groups: list[LigandGroup] = []
    for (chain, res_seq, i_code, code), atoms in grouped.items():
        if not atoms:
            continue
        name = _text(names.get(code, ""))
        groups.append(LigandGroup(
            code=code, chain=chain, res_seq=res_seq, i_code=i_code,
            atoms=atoms, name=name, kind=classify_ligand(code, atoms, name)))
    groups.sort(key=lambda group: (group.chain, group.res_seq, group.i_code,
                                   group.code))
    return groups


def _merged_names(reference: Mapping[str, str],
                  structure: ParsedStructure) -> dict[str, str]:
    """Nombres de referencia con ``HETNAM``/``_chem_comp`` como respaldo."""
    merged = dict(reference)
    for code, name in structure.names.items():
        if name and code not in merged:
            merged[code] = name
    return merged


def _keep_codes(value: Any) -> set[str]:
    return {code for code in _split_codes(value)}


def _included(group: LigandGroup, *, exclude_water: bool,
              exclude_ions: bool, exclude_additives: bool,
              keep: set[str]) -> bool:
    if group.code in keep:
        return True
    if group.kind == "water":
        return not exclude_water
    if group.kind == "ion":
        return not exclude_ions
    if group.kind == "additive":
        return not exclude_additives
    return True


# ---------------------------------------------------------------------------
# Evidencia previa (opcional) para no duplicar
# ---------------------------------------------------------------------------
@dataclass
class PriorEvidence:
    path: Path
    rows: int = 0
    pairs: dict[tuple[str, str], set[str]] = field(
        default_factory=lambda: defaultdict(set))

    @property
    def exists(self) -> bool:
        return self.path.is_file()

    def codes(self, tf: str) -> set[str]:
        return self.pairs.get(tf.casefold(), set())

    def matches(self, tf: str, code: str, name: str = "") -> bool:
        values = {value.casefold() for value in self.codes(tf)}
        return bool(values & {code.casefold(), _text(name).casefold()})


def load_prior_evidence(data_root: Path | str, genome: str,
                        out_root: Path | str | None) -> PriorEvidence:
    path = Path(out_root) / PRIOR_DIR / genome / PRIOR_TABLE \
        if out_root is not None else Path("")
    prior = PriorEvidence(path=path)
    for row in read_tsv(path):
        status = _pick(row, "status", "claim_level")
        if status.casefold() != "holo_structure":
            continue
        tf = _pick(row, "tf", "gene", "gene_name")
        if not tf:
            continue
        codes = _split_prior_codes(
            _pick(row, "ligand_code", "ligand", "ligand_name"))
        if not codes:
            continue
        prior.rows += 1
        prior.pairs[tf.casefold()].update(codes)
    return prior


# ---------------------------------------------------------------------------
# Construcción de filas
# ---------------------------------------------------------------------------
def _source_for(structure: ParsedStructure) -> str:
    parts = set(structure.path.resolve().parts)
    if "pdb_contacts" in parts:
        return "pdb_contacts"
    if "afdb" in parts:
        return "afdb"
    if "sigma" in parts:
        return "sigma_local"
    return structure.source


def _evidence_base(structure: ParsedStructure, data_root: Path) -> list[str]:
    return [f"ruta={_rel_path(structure.path, data_root)}"]


def _holo_evidence(
        structure: ParsedStructure, data_root: Path, entry: TfEntry,
        group: LigandGroup, residue_count: int, distance: float,
        protein_atom: Atom, ligand_atom: Atom, mappings: Sequence[str],
        prior: bool, chebi: str = "", extra: str = "") -> str:
    parts = _evidence_base(structure, data_root)
    parts.insert(0, f"HETATM {group.code}" + (
        f" ({group.name})" if group.name else ""))
    parts.append(f"cadena={group.chain or '-'}")
    parts.append(f"residuos={residue_count}")
    parts.append(f"contacto_min={distance:.2f} A")
    parts.append(f"atomo_proteico={protein_atom.label}")
    parts.append(f"atomo_ligando={ligand_atom.name}")
    if group.kind != "ligand":
        parts.append(f"tipo={group.kind}: no es un ligando organico")
    parts.append(f"mapeo={','.join(mappings)}")
    if entry.accession:
        parts.append(f"uniprot={entry.accession}")
    if chebi:
        parts.append(f"chebi={chebi}")
    if prior:
        parts.append("holo previo en out/tf_ligand_evidence: fila consolidada "
                     "sin duplicar")
    if extra:
        parts.append(extra)
    parts.append("no demuestra afinidad, union funcional ni Kd")
    return "; ".join(part for part in parts if part) + "."


def _row(entry: TfEntry, *, pdb_id: str = "", ligand_code: str = "",
         ligand_name: str = "", chain: str = "", residue_count: int = 0,
         contact_distance: str = "", source: str = "", evidence: str = "",
         status: str, claim_level: str = "") -> dict[str, str]:
    return {
        "genome": entry.genome,
        "tf": entry.tf,
        "protein_id": entry.protein_id,
        "pdb_id": pdb_id,
        "ligand_code": ligand_code,
        "ligand_name": ligand_name,
        "chain": chain,
        "residue_count": str(residue_count) if residue_count else "0",
        "contact_distance": contact_distance,
        "source": source,
        "evidence": evidence,
        "claim_level": claim_level,
        "status": status,
    }


def _describe_structure_reason(info: Mapping[str, Any]) -> str:
    pdb_id = info.get("pdb_id", "")
    reason = info.get("reason", "")
    if reason == "no_hetatm":
        detail = "sin HETATM"
    elif reason == "only_excluded":
        detail = "solo agua/iones/aditivos excluidos"
    elif reason == "out_of_contact":
        distance = info.get("min_distance")
        detail = (f"HETATM fuera de contacto (min {distance:.2f} A)"
                  if isinstance(distance, float) else "HETATM fuera de contacto")
    elif reason == "no_protein":
        detail = "sin atomos proteicos para las cadenas del TF"
    elif reason == "empty":
        detail = "sin atomos"
    else:
        detail = reason or "sin ligando"
    return f"{pdb_id} ({detail})"


def _no_ligand_row(entry: TfEntry, infos: Sequence[Mapping[str, Any]],
                   prior_only: Sequence[str], genome_has_structures: bool
                   ) -> dict[str, str]:
    ordered = sorted(infos, key=lambda info: info.get("pdb_id", ""))
    first = ordered[0] if ordered else {}
    details = ", ".join(_describe_structure_reason(info) for info in ordered)
    if details:
        evidence = (f"{len(ordered)} estructura(s) local(es) comprobada(s) "
                    f"sin HETATM unido: {details}")
    else:
        evidence = "estructura local comprobada sin HETATM unido"
    if prior_only:
        evidence += ("; holo previo no reproducido localmente: "
                     + ", ".join(sorted(prior_only)))
    evidence += ("; no demuestra ausencia de ligando in vivo"
                 if genome_has_structures else
                 "; no es ausencia (no_data)")
    evidence += "; no demuestra afinidad, union funcional ni Kd."
    return _row(entry, pdb_id=first.get("pdb_id", ""),
                source=first.get("source", ""), evidence=evidence,
                status="no_ligand", claim_level=CLAIM_LEVEL)


def _not_checked_row(entry: TfEntry, infos: Sequence[Mapping[str, Any]],
                     genome_has_structures: bool) -> dict[str, str]:
    if not genome_has_structures:
        evidence = ("no hay estructuras locales para el genoma; no es "
                    "ausencia (no_data)")
    elif infos:
        details = ", ".join(_describe_structure_reason(info) for info in infos)
        evidence = (f"estructura local mapeada pero no utilizable: {details}; "
                    f"no es ausencia (no_data)")
    else:
        evidence = ("sin estructura local mapeada para este TF; no es "
                    "ausencia (no_data)")
    evidence += ("; no demuestra afinidad, union funcional ni Kd.")
    return _row(entry, evidence=evidence, status="not_checked",
                claim_level="")


# ---------------------------------------------------------------------------
# Núcleo
# ---------------------------------------------------------------------------
def _module_config(values: Mapping[str, Any] | None) -> dict[str, Any]:
    allowed = set(MODULE.defaults())
    raw = {key: value for key, value in (values or {}).items()
           if key in allowed}
    return MODULE.config(raw)


def _discover_structure_paths(
        data_root: Path, structures_dir: str, include_pdb_contacts: bool,
        extra_paths: Iterable[Path], max_structures: int = 0) -> list[Path]:
    roots: list[Path] = []
    root = Path(structures_dir)
    roots.append(root if root.is_absolute() else data_root / root)
    if include_pdb_contacts:
        roots.append(data_root / PDB_CONTACTS)

    found: dict[Path, Path] = {}
    for base in roots:
        if not base.is_dir():
            continue
        try:
            candidates = base.rglob("*")
        except OSError:
            continue
        for path in candidates:
            if not path.is_file() or not _is_structure_file(path):
                continue
            if "__pycache__" in path.parts:
                continue
            try:
                found.setdefault(path.resolve(), path)
            except OSError:
                continue
    for path in extra_paths:
        if path.is_file() and _is_structure_file(path):
            try:
                found.setdefault(path.resolve(), path)
            except OSError:
                continue
    paths = sorted(found.values(), key=lambda item: item.as_posix())
    if max_structures and max_structures > 0:
        paths = paths[:max_structures]
    return paths


def _scan_structures(
        paths: Sequence[Path], index: TfIndex,
        table_targets: Mapping[Path, Sequence[
            tuple[TfEntry, tuple[str, ...] | None]]],
        *, data_root: Path, names: Mapping[str, str],
        chebi: Mapping[str, str],
        exclude_water: bool, exclude_ions: bool, exclude_additives: bool,
        keep: set[str], contact_cutoff: float, prior: PriorEvidence,
        include_no_ligand: bool, include_not_checked: bool) -> dict[str, Any]:
    rows: list[dict[str, str]] = []
    tf_holo: set[tuple[str, str]] = set()
    tf_holo_codes: dict[tuple[str, str], set[str]] = defaultdict(set)
    tf_checked: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    tf_unusable: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    tf_with_structure: set[tuple[str, str]] = set()
    no_protein_ids: set[str] = set()

    counters = {
        "discovered": len(paths),
        "scanned": 0,
        "with_target": 0,
        "unassigned": 0,
        "errors": 0,
        "with_ligand": 0,
        "excluded_water": 0,
        "excluded_ions": 0,
        "excluded_additives": 0,
        "out_of_contact": 0,
        "included_ions": 0,
        "included_additives": 0,
        "included_water": 0,
    }
    by_source: Counter[str] = Counter()
    by_format: Counter[str] = Counter()
    unassigned_examples: list[str] = []
    error_examples: list[str] = []
    metals_included: set[str] = set()
    unique_tf_ligand: set[tuple[str, str]] = set()
    prior_matched = 0

    for path in paths:
        try:
            structure = read_structure(path)
        except (OSError, ValueError, UnicodeError) as exc:
            counters["errors"] += 1
            if len(error_examples) < 10:
                error_examples.append(f"{path.name}: {_text(exc)}")
            continue
        counters["scanned"] += 1
        by_source[_source_for(structure)] += 1
        by_format[structure.format] += 1

        targets = _structure_targets(
            structure, index, table_targets.get(path.resolve(), ()))
        if not targets:
            counters["unassigned"] += 1
            if len(unassigned_examples) < 10:
                unassigned_examples.append(structure.pdb_id)
            continue
        counters["with_target"] += 1

        groups = ligand_groups(structure, _merged_names(names, structure))
        # Contadores de exclusión por residuo, una sola vez por estructura.
        for group in groups:
            if group.kind == "water" and not _included(
                    group, exclude_water=exclude_water,
                    exclude_ions=exclude_ions,
                    exclude_additives=exclude_additives, keep=keep):
                counters["excluded_water"] += 1
            elif group.kind == "ion" and not _included(
                    group, exclude_water=exclude_water,
                    exclude_ions=exclude_ions,
                    exclude_additives=exclude_additives, keep=keep):
                counters["excluded_ions"] += 1
            elif group.kind == "additive" and not _included(
                    group, exclude_water=exclude_water,
                    exclude_ions=exclude_ions,
                    exclude_additives=exclude_additives, keep=keep):
                counters["excluded_additives"] += 1

        structure_rows: list[dict[str, str]] = []
        structure_had_holo = False
        for target in targets:
            entry = target.entry
            key = entry.key
            tf_with_structure.add(key)
            protein = protein_atoms(structure, target.chains)
            if not protein:
                no_protein_ids.add(structure.pdb_id)
                tf_unusable[key].append({
                    "pdb_id": structure.pdb_id,
                    "source": _source_for(structure),
                    "reason": "no_protein",
                })
                continue

            # Ligandos incluidos y su contacto con esta proteína.
            contacts: dict[tuple[str, str], list[tuple[LigandGroup, float,
                                                       Atom, Atom]]] = \
                defaultdict(list)
            min_any: float | None = None
            for group in groups:
                if not _included(
                        group, exclude_water=exclude_water,
                        exclude_ions=exclude_ions,
                        exclude_additives=exclude_additives, keep=keep):
                    continue
                nearest = _nearest_distance(group.atoms, protein)
                if nearest is None:
                    continue
                distance, protein_atom, ligand_atom = nearest
                if min_any is None or distance < min_any:
                    min_any = distance
                if distance <= contact_cutoff:
                    contacts[(group.code, group.chain)].append(
                        (group, distance, protein_atom, ligand_atom))
                else:
                    counters["out_of_contact"] += 1

            if not contacts:
                if not groups:
                    reason = "no_hetatm"
                elif not any(_included(
                        group, exclude_water=exclude_water,
                        exclude_ions=exclude_ions,
                        exclude_additives=exclude_additives, keep=keep)
                             for group in groups):
                    reason = "only_excluded"
                else:
                    reason = "out_of_contact"
                tf_checked[key].append({
                    "pdb_id": structure.pdb_id,
                    "source": _source_for(structure),
                    "reason": reason,
                    "min_distance": min_any,
                })
                continue

            structure_had_holo = True
            tf_holo.add(key)
            for (code, chain), matches in contacts.items():
                # Todas las copias del mismo código/cadena en la estructura.
                copies = [group for group in groups
                          if group.code == code and group.chain == chain
                          and _included(
                              group, exclude_water=exclude_water,
                              exclude_ions=exclude_ions,
                              exclude_additives=exclude_additives, keep=keep)]
                best_group, distance, protein_atom, ligand_atom = min(
                    matches, key=lambda item: item[1])
                residue_count = len(copies)
                if best_group.kind == "ion":
                    counters["included_ions"] += 1
                    metals_included.add(code)
                elif best_group.kind == "additive":
                    counters["included_additives"] += 1
                elif best_group.kind == "water":
                    counters["included_water"] += 1
                is_prior = prior.matches(entry.tf, code, best_group.name)
                if is_prior:
                    prior_matched += 1
                evidence = _holo_evidence(
                    structure, data_root, entry, best_group, residue_count,
                    distance, protein_atom, ligand_atom, target.mappings,
                    is_prior, chebi=chebi.get(code, ""))
                source_value = _source_for(structure)
                if is_prior:
                    source_value = f"{source_value};tf_ligand_evidence"
                row = _row(
                    entry, pdb_id=structure.pdb_id, ligand_code=code,
                    ligand_name=best_group.name or code, chain=chain,
                    residue_count=residue_count,
                    contact_distance=f"{distance:.2f}",
                    source=source_value, evidence=evidence,
                    status="holo_ligand", claim_level=CLAIM_LEVEL)
                structure_rows.append(row)
                unique_tf_ligand.add((entry.tf.casefold(), code.upper()))
                tf_holo_codes[key].add(code.upper())
                tf_holo_codes[key].add(best_group.name.casefold())

        if structure_had_holo:
            counters["with_ligand"] += 1
        rows.extend(structure_rows)

    # Filas de no_ligand / not_checked por TF.
    genome_has_structures = counters["scanned"] > 0
    keys: set[tuple[str, str]] = set(tf_with_structure)
    keys.update(tf_checked)
    keys.update(tf_unusable)
    for entry in index.entries:
        keys.add(entry.key)
    entry_by_key = {entry.key: entry for entry in index.entries}
    prior_only: dict[tuple[str, str], set[str]] = defaultdict(set)
    for key, entry in entry_by_key.items():
        prior_codes = {value.upper() for value in prior.codes(entry.tf)}
        local = {value.casefold()
                 for value in tf_holo_codes.get(key, set())}
        if key in tf_holo and prior_codes:
            remaining = {code for code in prior_codes
                         if code.casefold() not in local}
            if remaining:
                prior_only[key].update(remaining)
        elif prior_codes and key in tf_checked:
            prior_only[key].update(prior_codes)

    for key in sorted(keys, key=lambda item: (item[0].casefold(), item[1])):
        if key not in entry_by_key:
            continue
        entry = entry_by_key[key]
        if key in tf_holo:
            continue
        if key in tf_checked:
            if include_no_ligand:
                rows.append(_no_ligand_row(
                    entry, tf_checked[key], sorted(prior_only.get(key, ())),
                    genome_has_structures))
            continue
        if include_not_checked:
            rows.append(_not_checked_row(
                entry, tf_unusable.get(key, ()), genome_has_structures))

    # Orden determinista.
    rows.sort(key=lambda row: (
        row["genome"], row["tf"].casefold(), row["protein_id"],
        STATE_ORDER.get(row["status"], 9), row["pdb_id"],
        row["ligand_code"], row["chain"]))

    return {
        "rows": rows,
        "counters": counters,
        "by_source": dict(sorted(by_source.items())),
        "by_format": dict(sorted(by_format.items())),
        "unassigned_examples": unassigned_examples,
        "error_examples": error_examples,
        "no_protein": len(no_protein_ids),
        "metals_included": sorted(metals_included),
        "unique_tf_ligand": len(unique_tf_ligand),
        "prior_matched": prior_matched,
        "prior_only": {f"{key[0]}:{key[1]}": sorted(values)
                       for key, values in prior_only.items()},
        "tf_holo": tf_holo,
        "tf_checked": tf_checked,
        "tf_unusable": tf_unusable,
        "tf_with_structure": tf_with_structure,
    }


def build(data_root: Path | str, genome: str,
          out_root: Path | str | None = None, *,
          structures_dir: str = "structures",
          include_pdb_contacts: bool = True,
          contact_cutoff: float = 4.0,
          exclude_water: bool = True,
          exclude_ions: bool = True,
          exclude_additives: bool = True,
          keep_codes: str = "",
          tf_only: bool = True,
          use_structure_tables: bool = True,
          use_prior_evidence: bool = True,
          include_no_ligand: bool = True,
          include_not_checked: bool = True,
          max_structures: int = 0,
          ligand_names: str = str(LIGAND_NAMES)) -> dict[str, Any]:
    """Construye las filas y el resumen **sin escribir** en disco.

    ``data_root`` aporta ``tf_candidates``, ``genes``, ``structures`` y, si
    existe, ``reference/ligand_names.tsv``. ``out_root`` solo se usa para leer
    la evidencia previa de ``tf_ligand_evidence``; puede ser ``None``.
    """
    genome = _text(genome)
    if not genome:
        raise ValueError("Falta el genoma.")
    if not _GENOME_RE.match(genome) or ".." in genome:
        raise ValueError(f"Nombre de genoma no válido: {genome!r}")
    data_root = Path(data_root)
    out_root_path = Path(out_root) if out_root is not None else None
    cutoff = max(0.0, float(contact_cutoff or 0.0))
    keep = _keep_codes(keep_codes)

    index, tf_info = load_tf_entries(data_root, genome, tf_only=tf_only)
    table_targets, table_info = ({}, {"paths": [], "rows_used": 0,
                                      "rows_missing_path": 0})
    if use_structure_tables and index.entries:
        table_targets, table_info = load_structure_table_targets(
            data_root, genome, index)
    extra_paths = list(table_targets)

    paths = _discover_structure_paths(
        data_root, structures_dir, include_pdb_contacts, extra_paths,
        max_structures=max_structures)
    reference_names, chebi = load_ligand_names(data_root, ligand_names)
    prior = (load_prior_evidence(data_root, genome, out_root_path)
             if use_prior_evidence else
             PriorEvidence(path=Path("")))

    scan = _scan_structures(
        paths, index, table_targets, data_root=data_root,
        names=reference_names, chebi=chebi,
        exclude_water=bool(exclude_water),
        exclude_ions=bool(exclude_ions),
        exclude_additives=bool(exclude_additives), keep=keep,
        contact_cutoff=cutoff, prior=prior,
        include_no_ligand=bool(include_no_ligand),
        include_not_checked=bool(include_not_checked))

    rows = scan["rows"]
    counters = scan["counters"]
    by_status = Counter(row["status"] for row in rows)
    tf_status: Counter[str] = Counter()
    for key in {entry.key for entry in index.entries}:
        if key in scan["tf_holo"]:
            tf_status["holo_ligand"] += 1
        elif key in scan["tf_checked"]:
            tf_status["no_ligand"] += 1
        else:
            tf_status["not_checked"] += 1

    n_tfs = len({entry.key for entry in index.entries})
    warnings: list[str] = []
    if not tf_info["exists"]:
        warnings.append(
            f"Falta data/tf_candidates/{genome}/tf_candidates.tsv: no hay "
            f"lista de TF para {genome}.")
    elif n_tfs == 0:
        warnings.append(
            "tf_candidates.tsv no tiene filas TF utilizables"
            + (" (tf_candidate distinto de sí)" if tf_info["has_tf_column"]
               else "") + ".")
    if counters["discovered"] == 0:
        warnings.append(
            "No se encontraron estructuras locales .pdb/.cif en "
            f"{structures_dir}: los TF quedan not_checked.")
    if counters["errors"]:
        warnings.append(
            f"{counters['errors']} estructura(s) no se pudieron leer.")
    if counters["unassigned"]:
        warnings.append(
            f"{counters['unassigned']} estructura(s) no se pudieron mapear "
            f"a un TF de {genome}.")

    unique_tf_ligand = scan["unique_tf_ligand"]
    if n_tfs == 0:
        overall = "empty"
    elif not (scan["tf_holo"] or scan["tf_checked"]):
        overall = "not_checked"
    elif (counters["unassigned"] or counters["errors"]
          or tf_status.get("not_checked", 0)):
        overall = "partial"
    else:
        overall = "ok"

    summary: dict[str, Any] = {
        "module": MODULE_ID,
        "version": VERSION,
        "genome": genome,
        "status": overall,
        "contract": list(CONTRACT_COLUMNS),
        "n_rows": len(rows),
        "n_tfs": n_tfs,
        "by_status": {state: by_status.get(state, 0) for state in STATES},
        "tfs_by_status": {state: tf_status.get(state, 0)
                          for state in STATES},
        "tf_with_structure": len(scan["tf_with_structure"]),
        "tf_checked": len(scan["tf_checked"]),
        "tf_with_unusable_structure": len(scan["tf_unusable"]),
        "inputs": {
            "tf_candidates": tf_info,
            "structure_tables": table_info,
            "structures_dir": {
                "path": structures_dir,
                "exists": (Path(structures_dir) if Path(
                    structures_dir).is_absolute() else data_root / Path(
                        structures_dir)).is_dir(),
            },
            "pdb_contacts": {
                "path": PDB_CONTACTS.as_posix(),
                "exists": (data_root / PDB_CONTACTS).is_dir(),
            },
            "ligand_names": {
                "path": ligand_names,
                "exists": (Path(ligand_names).is_file()
                           if Path(ligand_names).is_absolute()
                           else (data_root / ligand_names).is_file()),
                "rows": len(reference_names),
            },
            "prior_evidence": {
                "path": (_rel_path(prior.path, data_root)
                         if out_root_path is not None else ""),
                "exists": prior.exists,
                "rows": prior.rows,
                "holo_tfs": len(prior.pairs),
            },
        },
        "structures": {
            "discovered": counters["discovered"],
            "scanned": counters["scanned"],
            "with_target": counters["with_target"],
            "with_ligand": counters["with_ligand"],
            "unassigned": counters["unassigned"],
            "errors": counters["errors"],
            "no_protein": scan["no_protein"],
            "by_source": scan["by_source"],
            "by_format": scan["by_format"],
            "examples_unassigned": scan["unassigned_examples"],
            "examples_errors": scan["error_examples"],
        },
        "ligands": {
            "holo_rows": sum(1 for row in rows
                             if row["status"] == "holo_ligand"),
            "unique_tf_ligand": unique_tf_ligand,
            "codes": dict(sorted(Counter(
                row["ligand_code"] for row in rows
                if row["status"] == "holo_ligand").items())),
            "excluded": {
                "water": counters["excluded_water"],
                "ion": counters["excluded_ions"],
                "additive": counters["excluded_additives"],
            },
            "included": {
                "water": counters["included_water"],
                "ion": counters["included_ions"],
                "additive": counters["included_additives"],
            },
            "out_of_contact": counters["out_of_contact"],
            "metals_included": scan["metals_included"],
        },
        "prior": {
            "rows": prior.rows,
            "matched_local": scan["prior_matched"],
            "only_prior": scan["prior_only"],
        },
        "benchmark": {
            "status": "partial",
            "gold": False,
            "no_gold": True,
            "metric": "cobertura por estado y procedencia, sin F1",
            "note": ("No existe un gold universal de union TF-ligando in "
                     "vivo; holo_ligand es una observacion estructural "
                     "local, no afinidad ni Kd."),
        },
        "warnings": warnings,
        "limits": [
            "Un contacto HETATM-proteína no demuestra unión funcional, "
            "afinidad ni Kd.",
            "Agua, iones y aditivos se excluyen por defecto; un metal no se "
            "interpreta como ligando orgánico.",
            "Sin estructura local el estado es not_checked, no no_data.",
            "Una estructura AlphaFold/ESMFold es un modelo, no una "
            "estructura experimental.",
            "El mapeo estructura↔TF depende de DBREF/_struct_ref, del nombre "
            "del archivo o de las tablas *_tf_candidate_structures.tsv.",
        ],
    }
    return {"rows": rows, "summary": summary, "paths": paths}


# ---------------------------------------------------------------------------
# Ejecución, estado y autoprueba
# ---------------------------------------------------------------------------
def status_fn(data_root: Path) -> ModuleStatus:
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("Falta data_root.",))
    tf_dir = root / "tf_candidates"
    tf_examples = list(tf_dir.glob("*/tf_candidates.tsv")) \
        if tf_dir.is_dir() else []
    detail = {
        "tf_candidates": bool(tf_examples),
        "structures": (root / "structures").is_dir(),
        "pdb_contacts": (root / PDB_CONTACTS).is_dir(),
        "ligand_names": (root / LIGAND_NAMES).is_file(),
    }
    reasons: list[str] = []
    if not detail["tf_candidates"]:
        reasons.append("Sin data/tf_candidates/<genoma>/tf_candidates.tsv: "
                       "no hay lista de TF.")
    if not detail["structures"] and not detail["pdb_contacts"]:
        reasons.append("Sin data/structures: todos los TF quedarán "
                       "not_checked.")
    if not detail["ligand_names"]:
        reasons.append("Sin data/reference/ligand_names.tsv: los nombres se "
                       "toman de HETNAM/_chem_comp.")
    return ModuleStatus(True, tuple(reasons), detail=detail)


@credit("SRC:pdb", "SRC:afdb", "SRC:uniprot", role="estructuras y anotación")
@credit("SRC:chebi", role="moléculas")
def run_fn(ctx: RunContext, genome: Any) -> ModuleResult:
    if isinstance(genome, Mapping):
        genome = str(genome.get("genome") or "")
    genome = _text(genome)
    if not genome:
        return ModuleResult(MODULE_ID, False, error="Selecciona un genoma.")
    cfg = _module_config(ctx.config)
    try:
        result = build(Path(ctx.data_root), genome, Path(ctx.out_root), **cfg)
    except (FileNotFoundError, ValueError, OSError) as exc:
        return ModuleResult(MODULE_ID, False, error=str(exc))
    outdir = Path(ctx.out_root) / OUT_DIR / genome
    table = outdir / TABLE_NAME
    summary_path = outdir / SUMMARY_NAME
    write_tsv(table, result["rows"])
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(
        json.dumps(result["summary"], ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8")
    ctx.results[MODULE_ID] = [table, summary_path]
    summary = result["summary"]
    return ModuleResult(
        MODULE_ID, True,
        outputs={"table": table, "summary": summary_path},
        metrics={
            "n_rows": summary["n_rows"],
            "n_tfs": summary["n_tfs"],
            "n_holo_ligand": summary["by_status"].get("holo_ligand", 0),
            "n_no_ligand": summary["by_status"].get("no_ligand", 0),
            "n_not_checked": summary["by_status"].get("not_checked", 0),
            "n_structures": summary["structures"]["scanned"],
            "n_unique_tf_ligand": summary["ligands"]["unique_tf_ligand"],
        },
        warnings=list(summary["warnings"]),
    )


def _selftest_pdb() -> str:
    def atom(record: str, serial: int, name: str, res: str, chain: str,
             seq: int, x: float, y: float, z: float, element: str) -> str:
        return (f"{record:<6}{serial:>5} {name:<4} {res:>3} {chain:1}"
                f"{seq:>4}    {x:8.3f}{y:8.3f}{z:8.3f}"
                f"{1.00:6.2f}{20.00:6.2f}          {element:>2}")

    return "\n".join([
        "HEADER    TEST                                    01-JAN-00   9TST",
        "DBREF  9TST A    1     2  UNP    P99999   TEST_ECOLI       1      2",
        "HETNAM     LIG LIGANDO DE PRUEBA",
        atom("ATOM", 1, "CA", "ALA", "A", 1, 0.0, 0.0, 0.0, "C"),
        atom("ATOM", 2, "CB", "ALA", "A", 1, 0.0, 1.0, 0.0, "C"),
        atom("HETATM", 3, "C1", "LIG", "A", 101, 0.0, 0.0, 3.0, "C"),
        atom("HETATM", 4, "C2", "LIG", "A", 101, 0.0, 0.0, 3.5, "C"),
        atom("HETATM", 5, "O", "HOH", "A", 201, 20.0, 20.0, 20.0, "O"),
        "END",
    ]) + "\n"


def selftest_fn() -> str:
    """Autoprueba sintética, sin red y sin datos del proyecto."""
    with tempfile.TemporaryDirectory() as tmp:
        data = Path(tmp) / "data"
        out = Path(tmp) / "out"
        genome = "g1"

        def write(path: Path, text: str) -> None:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8")

        write(data / "tf_candidates" / genome / "tf_candidates.tsv",
              "genome\tprotein_id\tgene\ttf_candidate\n"
              f"{genome}\tNP_1\ttf1\tyes\n"
              f"{genome}\tNP_2\ttf2\tyes\n"
              f"{genome}\tNP_3\ttf3\tyes\n")
        write(data / "regulation" / genome / "genes.tsv",
              "genome\tgene_id\tgene_name\tacc\n"
              f"{genome}\tNP_1\ttf1\tP99999\n"
              f"{genome}\tNP_2\ttf2\tP88888\n"
              f"{genome}\tNP_3\ttf3\tP77777\n")
        write(data / "structures" / "9TST.pdb", _selftest_pdb())
        write(data / "structures" / "8TST.pdb",
              "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  "
              "1.00 20.00           C\nEND\n")

        result = build(data, genome, out)
        by_tf = {row["tf"]: row for row in result["rows"]}
        assert by_tf["tf1"]["status"] == "holo_ligand", by_tf.get("tf1")
        assert by_tf["tf1"]["ligand_code"] == "LIG"
        assert by_tf["tf1"]["contact_distance"] == "3.00"
        assert by_tf["tf2"]["status"] == "not_checked"
        assert by_tf["tf3"]["status"] == "not_checked"
        assert result["summary"]["by_status"]["holo_ligand"] == 1
        assert result["summary"]["benchmark"]["status"] == "partial"
        assert result["summary"]["benchmark"]["gold"] is False
        assert result["summary"]["ligands"]["excluded"]["water"] == 1
    return ("holo_ligand_evidence OK: HETATM en contacto -> holo_ligand; "
            "sin estructura -> not_checked; agua excluida; sin red")


MODULE = Module(
    id=MODULE_ID,
    name="Evidencia de ligando holo",
    summary="Lee estructuras holo locales (PDB/mmCIF) y extrae ligandos "
            "HETATM en contacto con TF, sin docking ni red. Separa "
            "holo_ligand, no_ligand y not_checked.",
    order=47,
    category="estructura",
    scope="catalog_species",
    modes=("species",),
    version=VERSION,
    consumes=("tf_candidates", "genes", "structures", "tf_ligand_evidence",
             "ligand_names",),
    produces=("holo_ligand_evidence",),
    options=(
        Option("structures_dir", "Carpeta de estructuras", "text",
               "structures",
               help="Carpeta bajo data/ que se recorre en busca de .pdb/.cif; "
                    "admite ruta absoluta."),
        Option("include_pdb_contacts", "Incluir pdb_contacts", "bool", True,
               help="Lee data/structures/pdb_contacts si existe, aunque "
                    "structures_dir apunte a otra carpeta."),
        Option("contact_cutoff", "Distancia de contacto (Å)", "float", 4.0,
               min=0.5, max=10.0, step=0.1,
               help="Distancia mínima ligando-proteína para considerar "
                    "contacto; no es una afinidad."),
        Option("exclude_water", "Excluir agua", "bool", True,
               help="Descarta HOH/WAT/DOD/SOL y nombres con 'water'."),
        Option("exclude_ions", "Excluir iones comunes", "bool", True,
               help="Descarta iones monoatómicos y sales habituales; evita "
                    "confundir un metal con un ligando."),
        Option("exclude_additives", "Excluir aditivos", "bool", True,
               help="Descarta aditivos de cristalización/tampón (GOL, SO4, "
                    "PEG, MPD, ...)."),
        Option("keep_codes", "Forzar códigos HETATM", "text", "",
               help="Códigos separados por coma que se conservan aunque estén "
                    "excluidos (p. ej. ZN,FE)."),
        Option("tf_only", "Solo TF candidatos", "bool", True,
               help="Si tf_candidates.tsv trae tf_candidate, conserva solo "
                    "los marcados como sí."),
        Option("use_structure_tables", "Usar tablas de estructuras", "bool",
               True,
               help="Lee data/structures/*_tf_candidate_structures.tsv para "
                    "mapear proteína→estructura y rutas declaradas."),
        Option("use_prior_evidence", "Usar evidencia holo previa", "bool",
               True,
               help="Lee out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv "
                    "para consolidar filas holo sin duplicar."),
        Option("include_no_ligand", "Incluir no_ligand", "bool", True,
               help="Emite una fila no_ligand por TF con estructura "
                    "comprobada y sin HETATM unido."),
        Option("include_not_checked", "Incluir not_checked", "bool", True,
               help="Emite una fila not_checked por TF sin estructura local "
                    "utilizable."),
        Option("max_structures", "Máximo de estructuras", "int", 0, min=0,
               advanced=True,
               help="0 = todas; útil para pruebas o cachés enormes."),
        Option("ligand_names", "Tabla de nombres de ligando", "text",
               str(LIGAND_NAMES), advanced=True,
               help="TSV opcional code,name,chebi relativo a data/."),
    ),
    docs="modules/holo_ligand_evidence/README.md",
    input_kind="genome",
    run_label="Extraer ligandos holo",
    deliverable="holo_ligand_evidence",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: "~2-20 s por genoma (solo lee PDB/mmCIF locales)",
)

__all__ = [
    "ADDITIVES", "CLAIM_LEVEL", "COMMON_IONS", "CONTRACT_COLUMNS",
    "HEAVY_METALS", "LIGAND_NAMES", "METAL_ELEMENTS", "METAL_NAMES", "MODULE",
    "MODULE_ID",
    "OUT_DIR",
    "PROTEIN_RESIDUES", "STATES", "TABLE_NAME", "TfEntry", "TfIndex",
    "Atom", "LigandGroup", "ParsedStructure", "PriorEvidence", "Target",
    "build", "classify_ligand", "ligand_groups", "load_ligand_names",
    "load_prior_evidence", "load_structure_table_targets", "load_tf_entries",
    "parse_mmcif_text", "parse_pdb_text", "protein_atoms", "read_structure",
    "read_tsv", "run_fn", "selftest_fn", "status_fn", "write_tsv",
]
