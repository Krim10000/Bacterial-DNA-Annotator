"""``dna_interface_dictionary``: diccionario de contactos proteína–ADN.

El módulo lee PDB locales, detecta cadenas de ácido nucleico y cadenas
proteicas, y tabula **contactos atómicos** a una distancia menor que un corte
configurable (4.0 Å por defecto). No es un modelo: no infiere especificidad,
afinidad, unión *in vivo* ni una secuencia canónica de unión.

Reglas de diseño
----------------
- El contacto es una relación geométrica entre átomos del PDB. No es un enlace
  químico, una energía ni una prueba de función.
- Cada contacto se clasifica por el átomo del ADN en ``base``, ``phosphate`` o
  ``sugar``. Átomos de ADN no reconocidos caen en ``base`` solo como *fallback*
  documentado.
- El contexto de secuencia es un k-mer de la cadena de ADN en el orden de
  residuos del archivo. La orientación 5'→3' se intenta inferir con las
  distancias O3'–P / O5'–P; si no alcanza, el k-mer queda marcado como
  ``file_order_unknown``.
- La firma de interfaz es por cadena proteica: composición de residuos en
  contacto y número de contactos a base/fosfato/azúcar. No es un descriptor
  aprendido ni un score.
- Los estados admitidos son ``observed`` (hay contactos) y ``not_checked``
  (se recorrieron PDB pero no hay contactos o no hay ADN).
- ``claim_level=structural_contact``. No se afirma especificidad, unión in vivo
  ni secuencia canónica.
- Sin red y sin descargas: solo ``data/**/*.pdb`` locales.

Los PDB son heterogéneos (cristalografía, AlphaFold, modelos preparados). Las
copias locales de una misma estructura se cuentan como instancias distintas.
"""
from __future__ import annotations

import csv
import json
import math
import os
import re
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Iterator, Sequence

from modules.base import Module, ModuleResult, ModuleStatus, Option, RunContext
from modules.credits import credit

try:  # numpy acelera el producto de distancias; el módulo funciona sin él.
    import numpy as _np
except Exception:  # pragma: no cover - entorno sin numpy
    _np = None

MODULE_ID = "dna_interface_dictionary"
VERSION = "0.1.0"

CLAIM_LEVEL = "structural_contact"
STATUS_OBSERVED = "observed"
STATUS_NOT_CHECKED = "not_checked"
STATUSES = (STATUS_OBSERVED, STATUS_NOT_CHECKED)

BENCHMARK_STATUS = "no_gold"
REFERENCE_STATUS = "partial"

DEFAULT_DISTANCE_CUTOFF = 4.0
DEFAULT_KMER = 3
MAX_DISTANCE_CUTOFF = 10.0

#: Aminoácidos estándar y variantes frecuentes en PDB/preparaciones locales.
AA_RESIDUES = frozenset({
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    # variantes protonadas / derivadas habituales; siguen siendo residuos
    "MSE", "SEC", "PYL", "HSD", "HSE", "HSP", "HID", "HIE", "HIP",
    "ASH", "GLH", "CYX", "CYM", "LYN", "ARN",
})

#: Residuos de ácido nucleico admitidos por el pedido.
EXPLICIT_DNA_RESIDUES = frozenset({"DA", "DC", "DG", "DT"})
RNA_RESIDUES = frozenset({"A", "C", "G", "U"})
NUCLEIC_RESIDUES = EXPLICIT_DNA_RESIDUES | RNA_RESIDUES | {"T"}

#: Letra de secuencia de cada residuo.
BASE_LETTERS = {
    "DA": "A", "DC": "C", "DG": "G", "DT": "T",
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "U",
}

PHOSPHATE_ATOMS = frozenset({
    "P", "OP1", "OP2", "OP3", "OP4", "O1P", "O2P", "O3P", "O4P",
    "PO1", "PO2", "PO3", "PO4", "PN",
})

SUGAR_ATOMS = frozenset({
    "C1'", "C2'", "C3'", "C4'", "C5'", "C6'",
    "O2'", "O3'", "O4'", "O5'", "O6'",
    # equivalentes con asterisco (PDB antiguos)
    "C1*", "C2*", "C3*", "C4*", "C5*", "C6*",
    "O2*", "O3*", "O4*", "O5*", "O6*",
})

#: Unión de átomos de base púrica y pirimidínica (incluye C5M de timidina).
BASE_ATOMS = frozenset({
    "N1", "C2", "N2", "N3", "C4", "N4", "C5", "C6", "N6", "N7", "C8",
    "N9", "O2", "O4", "O6", "C5M", "C5M1", "C7",
})

CONTACT_TYPES = ("base", "phosphate", "sugar")
CONTACT_TYPE_ORDER = {name: idx for idx, name in enumerate(CONTACT_TYPES)}

#: Campos obligatorios de ``contacts.tsv`` (en este orden) más contexto.
CONTACT_FIELDS = (
    "pdb_id",
    "protein_chain",
    "protein_resname",
    "protein_atom",
    "dna_chain",
    "dna_resname",
    "dna_atom",
    "distance",
    "contact_type",
    "pdb_path",
    "pdb_id_source",
    "protein_res_seq",
    "protein_i_code",
    "protein_atom_serial",
    "dna_res_seq",
    "dna_i_code",
    "dna_atom_serial",
    "dna_base",
    "dna_polymer",
    "kmer",
    "kmer_len",
    "kmer_complete",
    "kmer_valid",
    "kmer_orientation",
    "dna_order_index",
    "interface_signature",
    "interface_base_contacts",
    "interface_phosphate_contacts",
    "interface_sugar_contacts",
    "claim_level",
    "status",
)

INTERFACE_KMER_FIELDS = (
    "entry_type",
    "protein_resname",
    "interface_signature",
    "kmer",
    "kmer_len",
    "contact_type",
    "n_contacts",
    "n_residues",
    "n_pdb",
    "n_chains",
    "frequency",
    "claim_level",
    "status",
)

RESIDUE_PREF_FIELDS = (
    "protein_resname",
    "n_contacts",
    "n_base",
    "n_phosphate",
    "n_sugar",
    "base_fraction",
    "phosphate_fraction",
    "sugar_fraction",
    "n_contacting_residues",
    "n_pdb",
    "n_chains",
    "a_contacts",
    "c_contacts",
    "g_contacts",
    "t_contacts",
    "u_contacts",
    "top_base",
    "top_base_fraction",
    "preference",
    "claim_level",
    "status",
)

#: Línea ATOM/HETATM con residuo de ácido nucleico en las columnas 18-20.
#: Se usa solo como prefiltro rápido; el parser vuelve a comprobar el residuo.
_NUCLEIC_LINE_RE = re.compile(
    rb"(?m)^(?:ATOM  |HETATM).{11} {0,2}(?:DA|DC|DG|DT|A|C|G|T|U) "
)

_OPTIONS = (
    Option(
        "distance_cutoff", "Distancia máxima (Å)", "float",
        DEFAULT_DISTANCE_CUTOFF,
        help="Un contacto es un par de átomos proteína–ADN a distancia "
             "estrictamente menor que este corte. No es un enlace.",
        min=1.0, max=MAX_DISTANCE_CUTOFF, step=0.1, unit="Å",
    ),
    Option(
        "kmer", "Longitud del k-mer de ADN", "int", DEFAULT_KMER,
        help="Contexto de secuencia alrededor del residuo de ADN en contacto. "
             "Se rellena con N en los bordes y se marca kmer_complete=false.",
        min=1, max=7,
    ),
    Option(
        "include_rna", "Incluir cadenas de ARN", "bool", False,
        help="Por defecto solo se tabulan cadenas de ADN (DA/DC/DG/DT y "
             "A/C/G/T ambiguo). Las cadenas con U se tratan como ARN.",
    ),
    Option(
        "include_ambiguous", "Incluir A/C/G/T ambiguo", "bool", True,
        help="Cadenas con A/C/G/T pero sin DA/DC/DG/DT: se marcan "
             "dna_polymer=ambiguous_dna y no se equiparan a ADN canónico.",
    ),
    Option(
        "exclude_hydrogen", "Excluir hidrógenos", "bool", True,
        help="Los hidrógenos no aportan contactos pesados y suelen faltar en "
             "PDB experimentales.",
    ),
    Option(
        "prefilter", "Prefiltrar PDB sin ácido nucleico", "bool", True,
        help="Evita parsear archivos que no contienen ninguna línea ATOM/HETATM "
             "de ácido nucleico. No descarga ni modifica datos.",
    ),
    Option(
        "max_files", "Máximo de PDB (0 = todos)", "int", 0,
        help="Corta la lista ordenada de archivos para pruebas o corridas "
             "parciales; el resumen declara el total descubierto y el escaneado.",
        min=0, max=50000,
    ),
    Option(
        "workers", "Procesos en paralelo", "int", 1,
        help="Procesos para leer/parsear PDB. 1 es determinista y suficiente "
             "para pruebas; subirlo acelera corpus grandes.",
        min=1, max=16,
    ),
)


# ---------------------------------------------------------------------------
# Normalización y clasificación
# ---------------------------------------------------------------------------


def _norm_atom_name(name: str) -> str:
    """Normaliza el nombre de átomo (mayúsculas, ``*`` -> ``'``)."""
    return str(name or "").strip().upper().replace("*", "'")


def _norm_resname(name: str) -> str:
    return str(name or "").strip().upper()


def _as_bool(value: Any) -> bool:
    """Convierte bool o su representación TSV (``True``/``False``)."""
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    return str(value or "").strip().lower() in {
        "1", "true", "yes", "y", "t", "si", "sí",
    }


def classify_dna_atom(atom_name: str) -> str:
    """Clasifica un átomo de ácido nucleico en base/fosfato/azúcar.

    El *fallback* para átomos no reconocidos es ``base``; los PDB con bases
    modificadas no se excluyen, pero el llamador puede auditar los nombres.
    """
    name = _norm_atom_name(atom_name)
    if not name:
        return "base"
    if name in PHOSPHATE_ATOMS:
        return "phosphate"
    if name in SUGAR_ATOMS:
        return "sugar"
    if name in BASE_ATOMS:
        return "base"
    # Fallbacks conservadores por forma del nombre.
    if re.fullmatch(r"(?:OP|O[1-4]P|P[O0-9]*)", name):
        return "phosphate"
    if name.startswith("P") and len(name) <= 3:
        return "phosphate"
    if "'" in name:
        return "sugar"
    return "base"


def residue_base(resname: str) -> str:
    """Letra de secuencia de un residuo; ``N`` si no se reconoce."""
    return BASE_LETTERS.get(_norm_resname(resname), "N")


def nucleic_type(resnames: Iterable[str]) -> str:
    """Tipo de ácido nucleico de una cadena.

    - ``dna``: contiene DA/DC/DG/DT.
    - ``rna``: no contiene ADN explícito pero contiene U.
    - ``ambiguous_dna``: solo A/C/G/T, sin DA/DC/DG/DT ni U.
    - ``none``: no hay residuos de ácido nucleico.
    """
    names = {_norm_resname(r) for r in resnames if str(r).strip()}
    if names & EXPLICIT_DNA_RESIDUES:
        return "dna"
    if "U" in names:
        return "rna"
    if names & {"A", "C", "G", "T"}:
        return "ambiguous_dna"
    return "none"


def _infer_element(atom_name: str) -> str:
    name = _norm_atom_name(atom_name)
    cleaned = re.sub(r"[^A-Z]", "", name)
    return cleaned[:1] if cleaned else ""


def _is_hydrogen(element: str, atom_name: str) -> bool:
    elem = str(element or "").strip().upper()
    if elem in {"H", "D", "T"}:
        return True
    # PDB sin columna de elemento: H/HN/1H/2H...
    name = _norm_atom_name(atom_name)
    return bool(re.match(r"^(?:\d*[HDT]|H[A-Z0-9]*)$", name))


def _contact_distance(distance: float, cutoff: float) -> float:
    """Distancia para la tabla: truncada para no mostrar el corte exacto.

    Un contacto real de 3.9996 Å redondeado a 3 decimales se vería como
    ``4.000``. Para que la tabla nunca contradiga ``distancia < cutoff`` se
    trunca a 4 decimales y, si aun así alcanza el corte, se deja justo por
    debajo. La diferencia es < 1e-4 Å.
    """
    value = math.floor(float(distance) * 10000.0) / 10000.0
    if value >= cutoff:
        value = math.floor((float(cutoff) - 1e-4) * 10000.0) / 10000.0
    return round(max(0.0, value), 4)


def _dist(a: "Atom", b: "Atom") -> float:
    return math.hypot(a.x - b.x, a.y - b.y, a.z - b.z)


# ---------------------------------------------------------------------------
# Estructuras
# ---------------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class Atom:
    """Átomo PDB mínimo."""

    record: str
    serial: int
    name: str
    altloc: str
    resname: str
    chain: str
    res_seq: int
    i_code: str
    x: float
    y: float
    z: float
    element: str

    @property
    def coord(self) -> tuple[float, float, float]:
        return (self.x, self.y, self.z)


@dataclass(frozen=True, slots=True)
class ChainInfo:
    """Resumen de una cadena PDB."""

    chain: str
    resnames: tuple[str, ...]
    nucleic_type: str
    has_protein: bool
    n_atoms: int

    @property
    def has_dna(self) -> bool:
        return self.nucleic_type in {"dna", "ambiguous_dna"}

    @property
    def has_nucleic(self) -> bool:
        return self.nucleic_type != "none"


@dataclass
class PdbStructure:
    """Resultado del parser de un PDB (primer modelo)."""

    pdb_id: str
    path: str
    id_source: str
    atoms: tuple[Atom, ...]
    chains: dict[str, ChainInfo]
    warnings: tuple[str, ...] = ()


def _chain_info(chain: str, atoms: Sequence[Atom]) -> ChainInfo:
    resnames = tuple(sorted({a.resname for a in atoms}))
    ntype = nucleic_type(resnames)
    has_protein = any(a.resname in AA_RESIDUES for a in atoms)
    return ChainInfo(
        chain=chain,
        resnames=resnames,
        nucleic_type=ntype,
        has_protein=has_protein,
        n_atoms=len(atoms),
    )


def parse_pdb_text(
    text: str,
    *,
    pdb_id: str = "",
    path: str = "",
) -> PdbStructure:
    """Parsea el **primer modelo** de un PDB en texto.

    Solo conserva ``ATOM``/``HETATM`` con coordenadas válidas y un único átomo
    por identidad (cadena, residuo, nombre), de modo que las *alternate
    locations* no dupliquen contactos.
    """
    atoms: list[Atom] = []
    atoms_by_chain: dict[str, list[Atom]] = defaultdict(list)
    seen: set[tuple[str, int, str, str, str]] = set()
    header_id = ""
    malformed = 0
    seen_model = False

    for raw_line in text.splitlines():
        line = raw_line.rstrip("\r\n")
        if line.startswith("HEADER") and not header_id:
            candidate = line[62:66].strip()
            if candidate:
                header_id = candidate.upper()
            continue
        if line.startswith("MODEL"):
            if seen_model:
                break
            seen_model = True
            continue
        if line.startswith("ENDMDL") and seen_model:
            break
        record = line[:6].strip().upper()
        if record not in {"ATOM", "HETATM"}:
            continue
        if len(line) < 54:
            malformed += 1
            continue
        atom_name = _norm_atom_name(line[12:16])
        resname = _norm_resname(line[17:20])
        if not atom_name or not resname:
            continue
        chain = line[21:22].strip() or "_"
        try:
            serial = int(line[6:11].strip() or "0")
        except ValueError:
            serial = 0
        try:
            res_seq = int(line[22:26].strip())
        except ValueError:
            malformed += 1
            continue
        i_code = line[26:27].strip()
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            malformed += 1
            continue
        altloc = line[16:17].strip()
        key = (chain, res_seq, i_code, resname, atom_name)
        if key in seen:
            continue
        seen.add(key)
        element = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not element:
            element = _infer_element(atom_name)
        atom = Atom(
            record=record,
            serial=serial,
            name=atom_name,
            altloc=altloc,
            resname=resname,
            chain=chain,
            res_seq=res_seq,
            i_code=i_code,
            x=x,
            y=y,
            z=z,
            element=element,
        )
        atoms.append(atom)
        atoms_by_chain[chain].append(atom)

    resolved_id = (pdb_id or header_id or Path(path).stem or "UNKNOWN").upper()
    id_source = "header" if header_id else ("filename" if path else "input")
    chains = {
        chain: _chain_info(chain, chain_atoms)
        for chain, chain_atoms in sorted(atoms_by_chain.items())
    }
    warnings: list[str] = []
    if malformed:
        warnings.append(f"{malformed} líneas ATOM/HETATM con coordenadas inválidas")
    return PdbStructure(
        pdb_id=resolved_id,
        path=path,
        id_source=id_source,
        atoms=tuple(atoms),
        chains=chains,
        warnings=tuple(warnings),
    )


def parse_pdb(path: str | os.PathLike[str]) -> PdbStructure:
    """Lee y parsea un PDB local."""
    p = Path(path)
    text = p.read_text(encoding="utf-8", errors="replace")
    return parse_pdb_text(text, path=str(path))


# ---------------------------------------------------------------------------
# Contactos
# ---------------------------------------------------------------------------


def _ordered_dna_residues(
    atoms: Sequence[Atom],
) -> dict[str, Any]:
    """Ordena los residuos de una cadena de ADN e intenta inferir 5'→3'."""
    by_residue: dict[tuple[int, str, str], list[Atom]] = defaultdict(list)
    for atom in atoms:
        by_residue[(atom.res_seq, atom.i_code, atom.resname)].append(atom)
    residues = []
    for key, res_atoms in by_residue.items():
        names = {a.name: a for a in res_atoms}
        residues.append({"key": key, "atoms": res_atoms, "names": names})
    residues.sort(key=lambda item: (item["key"][0], item["key"][1],
                                    item["key"][2]))

    forward = 0
    reverse = 0
    for idx in range(len(residues) - 1):
        current = residues[idx]
        nxt = residues[idx + 1]
        p_next = nxt["names"].get("P")
        o3 = current["names"].get("O3'")
        o5 = current["names"].get("O5'")
        if p_next is None:
            continue
        d_o3 = _dist(o3, p_next) if o3 is not None else None
        d_o5 = _dist(o5, p_next) if o5 is not None else None
        if d_o3 is not None and d_o5 is not None:
            if d_o3 + 0.5 < d_o5 and d_o3 <= 3.0:
                forward += 1
            elif d_o5 + 0.5 < d_o3 and d_o5 <= 3.0:
                reverse += 1

    if forward > reverse and forward > 0:
        orientation = "5to3"
        orientation_label = "inferred_5to3"
        ordered = residues
    elif reverse > forward and reverse > 0:
        orientation = "3to5"
        orientation_label = "inferred_3to5_reversed"
        ordered = list(reversed(residues))
    else:
        orientation = "unknown"
        orientation_label = "file_order_unknown"
        ordered = residues

    index = {item["key"]: idx for idx, item in enumerate(ordered)}
    bases = [residue_base(item["key"][2]) for item in ordered]
    return {
        "residues": ordered,
        "index": index,
        "bases": bases,
        "orientation": orientation,
        "orientation_label": orientation_label,
        "n_residues": len(ordered),
    }


def _kmer_at(bases: Sequence[str], idx: int, k: int) -> tuple[str, bool, bool]:
    """k-mer centrado en ``idx``; ``N`` en bordes, ``valid`` si no hay N."""
    half = k // 2
    start = idx - half
    chars: list[str] = []
    complete = True
    for pos in range(start, start + k):
        if 0 <= pos < len(bases):
            chars.append(bases[pos])
        else:
            chars.append("N")
            complete = False
    kmer = "".join(chars)
    return kmer, complete, bool(complete and "N" not in kmer)


def _pair_contacts(
    protein_atoms: Sequence[Atom],
    dna_atoms: Sequence[Atom],
    cutoff: float,
) -> Iterator[tuple[int, int, float]]:
    """Genera ``(índice_proteína, índice_ADN, distancia)`` bajo ``cutoff``."""
    if _np is not None and protein_atoms and dna_atoms:
        p = _np.asarray([a.coord for a in protein_atoms], dtype=float)
        d = _np.asarray([a.coord for a in dna_atoms], dtype=float)
        cutoff2 = float(cutoff) ** 2
        block = 256
        for start in range(0, len(p), block):
            chunk = p[start:start + block]
            diff = chunk[:, None, :] - d[None, :, :]
            dist2 = _np.einsum("ijk,ijk->ij", diff, diff)
            for local_i, j in _np.argwhere(dist2 < cutoff2):
                i = start + int(local_i)
                jj = int(j)
                yield i, jj, math.sqrt(float(dist2[local_i, jj]))
        return

    cutoff2 = float(cutoff) ** 2
    for i, pa in enumerate(protein_atoms):
        for j, da in enumerate(dna_atoms):
            dx = pa.x - da.x
            if dx * dx >= cutoff2:
                continue
            dy = pa.y - da.y
            if dx * dx + dy * dy >= cutoff2:
                continue
            dz = pa.z - da.z
            dist2 = dx * dx + dy * dy + dz * dz
            if dist2 < cutoff2:
                yield i, j, math.sqrt(dist2)


def _selected_dna_chains(
    structure: PdbStructure,
    *,
    include_rna: bool,
    include_ambiguous: bool,
) -> list[str]:
    selected: list[str] = []
    for chain, info in sorted(structure.chains.items()):
        if info.nucleic_type == "dna":
            selected.append(chain)
        elif info.nucleic_type == "ambiguous_dna" and include_ambiguous:
            selected.append(chain)
        elif info.nucleic_type == "rna" and include_rna:
            selected.append(chain)
    return selected


def find_contacts(
    structure: PdbStructure,
    *,
    distance_cutoff: float = DEFAULT_DISTANCE_CUTOFF,
    kmer: int = DEFAULT_KMER,
    include_rna: bool = False,
    include_ambiguous: bool = True,
    exclude_hydrogen: bool = True,
) -> list[dict[str, Any]]:
    """Tabula contactos proteína–ADN de una estructura.

    La distancia es euclídea entre átomos y el contacto es estricto:
    ``distancia < distance_cutoff``. Cada fila incluye el contexto k-mer y la
    firma de la cadena proteica.
    """
    if distance_cutoff <= 0:
        raise ValueError("distance_cutoff debe ser > 0")
    if kmer < 1:
        raise ValueError("kmer debe ser >= 1")

    dna_chains = _selected_dna_chains(
        structure, include_rna=include_rna,
        include_ambiguous=include_ambiguous,
    )
    protein_chains = [
        chain for chain, info in sorted(structure.chains.items())
        if info.has_protein
    ]

    dna_atoms_by_chain: dict[str, list[Atom]] = {}
    protein_atoms_by_chain: dict[str, list[Atom]] = {}
    for chain, info in structure.chains.items():
        chain_atoms = [a for a in structure.atoms if a.chain == chain]
        dna_atoms_by_chain[chain] = [
            a for a in chain_atoms
            if a.resname in NUCLEIC_RESIDUES
            and (not exclude_hydrogen or not _is_hydrogen(a.element, a.name))
        ]
        protein_atoms_by_chain[chain] = [
            a for a in chain_atoms
            if a.resname in AA_RESIDUES
            and (not exclude_hydrogen or not _is_hydrogen(a.element, a.name))
        ]

    order_info = {
        chain: _ordered_dna_residues(dna_atoms_by_chain[chain])
        for chain in dna_chains
    }

    contacts: list[dict[str, Any]] = []
    for pchain in protein_chains:
        protein_atoms = protein_atoms_by_chain.get(pchain) or []
        if not protein_atoms:
            continue
        for dchain in dna_chains:
            dna_atoms = dna_atoms_by_chain.get(dchain) or []
            if not dna_atoms:
                continue
            info = order_info[dchain]
            for pi, di, dist in _pair_contacts(
                protein_atoms, dna_atoms, distance_cutoff
            ):
                patom = protein_atoms[pi]
                datom = dna_atoms[di]
                ctype = classify_dna_atom(datom.name)
                if ctype not in CONTACT_TYPES:
                    continue
                key = (datom.res_seq, datom.i_code, datom.resname)
                order_index = info["index"].get(key)
                if order_index is None:
                    continue
                kmer_text, complete, valid = _kmer_at(
                    info["bases"], order_index, kmer
                )
                contacts.append({
                    "pdb_id": structure.pdb_id,
                    "protein_chain": pchain,
                    "protein_resname": patom.resname,
                    "protein_atom": patom.name,
                    "dna_chain": dchain,
                    "dna_resname": datom.resname,
                    "dna_atom": datom.name,
                    "distance": _contact_distance(float(dist),
                                                   distance_cutoff),
                    "contact_type": ctype,
                    "pdb_path": structure.path,
                    "pdb_id_source": structure.id_source,
                    "protein_res_seq": patom.res_seq,
                    "protein_i_code": patom.i_code,
                    "protein_atom_serial": patom.serial,
                    "dna_res_seq": datom.res_seq,
                    "dna_i_code": datom.i_code,
                    "dna_atom_serial": datom.serial,
                    "dna_base": residue_base(datom.resname),
                    "dna_polymer": structure.chains[dchain].nucleic_type,
                    "kmer": kmer_text,
                    "kmer_len": kmer,
                    "kmer_complete": complete,
                    "kmer_valid": valid,
                    "kmer_orientation": info["orientation_label"],
                    "dna_order_index": order_index,
                    "interface_signature": "",
                    "interface_base_contacts": 0,
                    "interface_phosphate_contacts": 0,
                    "interface_sugar_contacts": 0,
                    "claim_level": CLAIM_LEVEL,
                    "status": STATUS_OBSERVED,
                })

    # Firma por cadena proteica: residuos en contacto + contactos por grupo.
    signatures: dict[str, tuple[str, int, int, int]] = {}
    for pchain in sorted({c["protein_chain"] for c in contacts}):
        rows = [c for c in contacts if c["protein_chain"] == pchain]
        residue_counts: Counter[str] = Counter()
        seen_residues: set[tuple[int, str, str]] = set()
        for row in rows:
            key = (row["protein_res_seq"], row["protein_i_code"],
                   row["protein_resname"])
            if key in seen_residues:
                continue
            seen_residues.add(key)
            residue_counts[row["protein_resname"]] += 1
        signature = "|".join(
            f"{res}:{count}" for res, count in sorted(residue_counts.items())
        )
        n_base = sum(1 for r in rows if r["contact_type"] == "base")
        n_phosphate = sum(1 for r in rows if r["contact_type"] == "phosphate")
        n_sugar = sum(1 for r in rows if r["contact_type"] == "sugar")
        signatures[pchain] = (signature, n_base, n_phosphate, n_sugar)

    for row in contacts:
        sig, n_base, n_phosphate, n_sugar = signatures[row["protein_chain"]]
        row["interface_signature"] = sig
        row["interface_base_contacts"] = n_base
        row["interface_phosphate_contacts"] = n_phosphate
        row["interface_sugar_contacts"] = n_sugar

    contacts.sort(key=lambda r: (
        r["pdb_path"], r["dna_chain"], r["dna_res_seq"], r["dna_i_code"],
        r["dna_atom"], r["protein_chain"], r["protein_res_seq"],
        r["protein_i_code"], r["protein_atom"],
    ))
    return contacts


# ---------------------------------------------------------------------------
# Agregados
# ---------------------------------------------------------------------------


def aggregate_interface_kmers(
    contacts: Sequence[dict[str, Any]],
    *,
    kmer_len: int = DEFAULT_KMER,
) -> list[dict[str, Any]]:
    """Diccionario firma/aminoácido → k-mer → frecuencia de contactos.

    Solo usa contactos con ``kmer_valid=true``. La frecuencia es la fracción
    de contactos de esa clave (residuo o firma) que cae en ese k-mer y tipo de
    contacto. No hay clustering ni pesos aprendidos.
    """
    stats: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    totals: Counter[tuple[str, str]] = Counter()

    for row in contacts:
        if not _as_bool(row.get("kmer_valid")):
            continue
        ctype = row["contact_type"]
        if ctype not in CONTACT_TYPES:
            continue
        kmer = row["kmer"]
        residue = row["protein_resname"]
        signature = row.get("interface_signature") or ""
        for entry_type, key in (
            ("residue", residue),
            ("chain_signature", signature),
        ):
            if not key:
                continue
            bucket = stats.setdefault(
                (entry_type, key, kmer, ctype),
                {
                    "n_contacts": 0,
                    "residues": set(),
                    "pdbs": set(),
                    "chains": set(),
                },
            )
            bucket["n_contacts"] += 1
            bucket["residues"].add((
                row["pdb_path"], row["protein_chain"],
                row["protein_res_seq"], row["protein_i_code"],
                row["protein_resname"],
            ))
            bucket["pdbs"].add(row["pdb_path"])
            bucket["chains"].add((row["pdb_path"], row["protein_chain"]))
            totals[(entry_type, key)] += 1

    rows: list[dict[str, Any]] = []
    for (entry_type, key, kmer, ctype), bucket in stats.items():
        total = totals[(entry_type, key)] or 1
        rows.append({
            "entry_type": entry_type,
            "protein_resname": key if entry_type == "residue" else "",
            "interface_signature": key if entry_type == "chain_signature" else "",
            "kmer": kmer,
            "kmer_len": kmer_len,
            "contact_type": ctype,
            "n_contacts": bucket["n_contacts"],
            "n_residues": len(bucket["residues"]),
            "n_pdb": len(bucket["pdbs"]),
            "n_chains": len(bucket["chains"]),
            "frequency": round(bucket["n_contacts"] / total, 6),
            "claim_level": CLAIM_LEVEL,
            "status": STATUS_OBSERVED,
        })
    rows.sort(key=lambda r: (
        r["entry_type"],
        r["protein_resname"] or r["interface_signature"],
        -r["n_contacts"],
        r["kmer"],
        CONTACT_TYPE_ORDER.get(r["contact_type"], 99),
    ))
    return rows


def _preference_from_counts(n_contacts: int, n_base: int, n_phosphate: int,
                            n_sugar: int) -> str:
    if n_contacts <= 0:
        return STATUS_NOT_CHECKED
    half = n_contacts / 2.0
    if n_base >= half:
        return "base_majority"
    if n_phosphate >= half:
        return "phosphate_majority"
    if n_sugar >= half:
        return "sugar_majority"
    return "mixed"


def aggregate_residue_preferences(
    contacts: Sequence[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Preferencias descriptivas por residuo proteico.

    Incluye los 20 aminoácidos estándar y cualquier variante observada. Las
    filas sin contactos quedan con ``status=not_checked``; no se inventan
    valores. ``preference`` describe el grupo de átomos del ADN mayoritario
    (base/fosfato/azúcar), **no** especificidad de secuencia.
    """
    observed_resnames = {row["protein_resname"] for row in contacts}
    residues = sorted(set(AA_RESIDUES) | observed_resnames)
    by_residue: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in contacts:
        by_residue[row["protein_resname"]].append(row)

    rows: list[dict[str, Any]] = []
    for resname in residues:
        res_rows = by_residue.get(resname, [])
        n_contacts = len(res_rows)
        n_base = sum(1 for r in res_rows if r["contact_type"] == "base")
        n_phosphate = sum(1 for r in res_rows if r["contact_type"] == "phosphate")
        n_sugar = sum(1 for r in res_rows if r["contact_type"] == "sugar")
        base_counts: Counter[str] = Counter(
            r["dna_base"] for r in res_rows
            if r["contact_type"] == "base" and r["dna_base"] in "ACGTU"
        )
        top_base = ""
        top_base_fraction = 0.0
        if n_base:
            top_base = sorted(
                base_counts.items(), key=lambda kv: (-kv[1], kv[0])
            )[0][0]
            top_base_fraction = round(base_counts[top_base] / n_base, 4)
        contacting = {
            (r["pdb_path"], r["protein_chain"], r["protein_res_seq"],
             r["protein_i_code"])
            for r in res_rows
        }
        n_pdb = len({r["pdb_path"] for r in res_rows})
        n_chains = len({(r["pdb_path"], r["protein_chain"]) for r in res_rows})
        rows.append({
            "protein_resname": resname,
            "n_contacts": n_contacts,
            "n_base": n_base,
            "n_phosphate": n_phosphate,
            "n_sugar": n_sugar,
            "base_fraction": round(n_base / n_contacts, 4) if n_contacts else 0.0,
            "phosphate_fraction": (
                round(n_phosphate / n_contacts, 4) if n_contacts else 0.0
            ),
            "sugar_fraction": (
                round(n_sugar / n_contacts, 4) if n_contacts else 0.0
            ),
            "n_contacting_residues": len(contacting),
            "n_pdb": n_pdb,
            "n_chains": n_chains,
            "a_contacts": base_counts.get("A", 0),
            "c_contacts": base_counts.get("C", 0),
            "g_contacts": base_counts.get("G", 0),
            "t_contacts": base_counts.get("T", 0),
            "u_contacts": base_counts.get("U", 0),
            "top_base": top_base,
            "top_base_fraction": top_base_fraction,
            "preference": _preference_from_counts(
                n_contacts, n_base, n_phosphate, n_sugar
            ),
            "claim_level": CLAIM_LEVEL,
            "status": STATUS_OBSERVED if n_contacts else STATUS_NOT_CHECKED,
        })
    rows.sort(key=lambda r: (-r["n_contacts"], r["protein_resname"]))
    return rows


# ---------------------------------------------------------------------------
# Lectura de archivos y ejecución
# ---------------------------------------------------------------------------


def _params(config: dict[str, Any] | None) -> dict[str, Any]:
    raw = config or {}
    return {
        option.key: option.clean(raw.get(option.key, option.default))
        for option in _OPTIONS
    }


def _relpath(path: Path, data_root: Path) -> str:
    try:
        return path.relative_to(data_root).as_posix()
    except ValueError:
        try:
            return path.relative_to(Path.cwd()).as_posix()
        except ValueError:
            return path.name


def _iter_input_paths(inputs: Any) -> Iterable[Path]:
    if inputs is None:
        return ()
    if isinstance(inputs, dict):
        values = inputs.get("paths") or inputs.get("pdb_paths") or ()
        return _iter_input_paths(values)
    if isinstance(inputs, (str, os.PathLike)):
        p = Path(inputs)
        if p.is_dir():
            return sorted(p.rglob("*.pdb"))
        return (p,)
    if isinstance(inputs, (list, tuple, set)):
        out: list[Path] = []
        for item in inputs:
            out.extend(_iter_input_paths(item))
        return out
    return ()


def discover_pdb_files(
    data_root: str | os.PathLike[str],
    inputs: Any = None,
    *,
    max_files: int = 0,
) -> tuple[list[tuple[Path, str]], int]:
    """Descubre PDB locales en orden determinista.

    Devuelve ``(archivos, total_descubierto)``; ``max_files`` solo recorta la
    lista devuelta y el total queda declarado en el resumen.
    """
    root = Path(data_root)
    if inputs is None:
        paths = sorted(root.rglob("*.pdb")) if root.exists() else []
    else:
        paths = [p for p in _iter_input_paths(inputs) if p.suffix.lower() == ".pdb"]
        paths = sorted(paths, key=lambda p: _relpath(p, root))
    deduped: dict[str, Path] = {}
    for path in paths:
        try:
            key = os.path.abspath(os.fspath(path))
        except OSError:
            key = str(path)
        deduped.setdefault(key, path)
    ordered = [deduped[k] for k in sorted(deduped)]
    total = len(ordered)
    if max_files and max_files > 0:
        ordered = ordered[:max_files]
    return [(p, _relpath(p, root)) for p in ordered], total


def _process_one(args: tuple[str, str, dict[str, Any]]) -> dict[str, Any]:
    path_str, rel, params = args
    result: dict[str, Any] = {
        "path": rel,
        "pdb_id": "",
        "id_source": "filename",
        "prefiltered": False,
        "error": None,
        "n_atoms": 0,
        "n_protein_chains": 0,
        "n_dna_chains": 0,
        "n_nucleic_chains": 0,
        "n_rna_chains": 0,
        "n_ambiguous_chains": 0,
        "contacts": [],
        "warnings": [],
    }
    try:
        raw = Path(path_str).read_bytes()
        if params.get("prefilter", True) and not _NUCLEIC_LINE_RE.search(raw):
            result["prefiltered"] = True
            return result
        text = raw.decode("utf-8", errors="replace")
        structure = parse_pdb_text(text, path=rel)
        result["pdb_id"] = structure.pdb_id
        result["id_source"] = structure.id_source
        result["n_atoms"] = len(structure.atoms)
        result["n_protein_chains"] = sum(
            1 for info in structure.chains.values() if info.has_protein
        )
        selected = _selected_dna_chains(
            structure,
            include_rna=bool(params.get("include_rna", False)),
            include_ambiguous=bool(params.get("include_ambiguous", True)),
        )
        result["n_dna_chains"] = len(selected)
        result["n_nucleic_chains"] = sum(
            1 for info in structure.chains.values() if info.has_nucleic
        )
        result["n_rna_chains"] = sum(
            1 for info in structure.chains.values()
            if info.nucleic_type == "rna"
        )
        result["n_ambiguous_chains"] = sum(
            1 for info in structure.chains.values()
            if info.nucleic_type == "ambiguous_dna"
        )
        result["warnings"] = list(structure.warnings)
        result["contacts"] = find_contacts(
            structure,
            distance_cutoff=float(params["distance_cutoff"]),
            kmer=int(params["kmer"]),
            include_rna=bool(params["include_rna"]),
            include_ambiguous=bool(params["include_ambiguous"]),
            exclude_hydrogen=bool(params["exclude_hydrogen"]),
        )
    except Exception as exc:  # noqa: BLE001 - se reporta en el resumen
        result["error"] = f"{type(exc).__name__}: {exc}"
    return result


def _process_files(
    files: Sequence[tuple[Path, str]],
    params: dict[str, Any],
    *,
    log: Any = None,
) -> list[dict[str, Any]]:
    workers = int(params.get("workers", 1) or 1)
    args = [(str(path), rel, params) for path, rel in files]
    if workers > 1 and len(args) > 1:
        try:
            with ProcessPoolExecutor(max_workers=min(workers, 16)) as pool:
                results = list(pool.map(_process_one, args, chunksize=4))
            return results
        except Exception as exc:  # pragma: no cover - fallback de entorno
            if log:
                log(f"[{MODULE_ID}] workers={workers} falló ({exc}); "
                    "se continúa secuencialmente")
    return [_process_one(arg) for arg in args]


def _write_tsv(path: Path, fields: Sequence[str],
               rows: Sequence[dict[str, Any]]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=list(fields), delimiter="\t",
            extrasaction="ignore", lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})
    return path


def _empty_summary(
    *,
    data_root: str,
    params: dict[str, Any],
    status: str = STATUS_NOT_CHECKED,
) -> dict[str, Any]:
    return {
        "module": MODULE_ID,
        "version": VERSION,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "claim_level": CLAIM_LEVEL,
        "status": status,
        "data_root": data_root,
        "parameters": dict(params),
        "counts": {},
        "contact_types": {},
        "dna_bases": {},
        "protein_residues": {},
        "top_kmers": [],
        "top_signatures": [],
        "pdb_ids_observed": [],
        "benchmark": {
            "status": BENCHMARK_STATUS,
            "reference_status": REFERENCE_STATUS,
            "gold": False,
            "note": "No hay gold de interfaces proteína–ADN. Los PDB locales "
                    "son una referencia parcial y heterogénea; no se calcula "
                    "F1 ni se declara especificidad.",
        },
        "claim": "Contacto estructural por distancia atómica; no implica "
                 "especificidad, afinidad, unión in vivo ni secuencia canónica.",
        "limits": [
            "Un contacto es un par de átomos por debajo del corte; no es un "
            "enlace químico ni una energía de unión.",
            "No se infiere especificidad, afinidad, unión in vivo ni secuencia "
            "canónica de unión.",
            "El k-mer sigue el orden de residuos del PDB; la orientación 5'→3' "
            "solo se infiere cuando O3'/O5'/P permiten votar.",
            "Cadenas A/C/G/T sin DA/DC/DG/DT se marcan ambiguous_dna; cadenas "
            "con U se tratan como ARN y solo se incluyen con include_rna=true.",
            "Los PDB locales incluyen cristalografía, AlphaFold y modelos "
            "preparados; las copias de una misma estructura se cuentan como "
            "instancias distintas.",
        ],
        "dna_residues_detected": sorted(NUCLEIC_RESIDUES),
    }


def _summarize(
    results: Sequence[dict[str, Any]],
    contacts: Sequence[dict[str, Any]],
    *,
    data_root: str,
    params: dict[str, Any],
    pdb_files_discovered: int,
) -> dict[str, Any]:
    summary = _empty_summary(
        data_root=data_root,
        params=params,
        status=STATUS_OBSERVED if contacts else STATUS_NOT_CHECKED,
    )
    parsed = [r for r in results if not r["prefiltered"] and not r["error"]]
    failed = [r for r in results if r["error"]]
    prefiltered = [r for r in results if r["prefiltered"]]
    with_nucleic = [r for r in parsed if r["n_nucleic_chains"] > 0]
    with_dna = [r for r in parsed if r["n_dna_chains"] > 0]
    with_rna = [r for r in parsed if r["n_rna_chains"] > 0]
    with_ambiguous = [r for r in parsed if r["n_ambiguous_chains"] > 0]
    with_protein_dna = [
        r for r in with_dna if r["n_protein_chains"] > 0
    ]
    with_contacts = sorted({r["path"] for r in parsed if r["contacts"]})
    interface_chains = {
        (c["pdb_path"], c["protein_chain"]) for c in contacts
    }
    signatures = {c["interface_signature"] for c in contacts
                  if c["interface_signature"]}
    unique_kmers = {c["kmer"] for c in contacts if c.get("kmer_valid")}
    contact_types = Counter(c["contact_type"] for c in contacts)
    dna_bases = Counter(c["dna_base"] for c in contacts)
    protein_residues = Counter(c["protein_resname"] for c in contacts)
    contact_residues = {
        (c["pdb_path"], c["protein_chain"], c["protein_res_seq"],
         c["protein_i_code"])
        for c in contacts
    }
    top_kmers = [
        {"kmer": kmer, "n_contacts": count}
        for kmer, count in sorted(
            Counter(c["kmer"] for c in contacts if c.get("kmer_valid")).items(),
            key=lambda kv: (-kv[1], kv[0]),
        )[:20]
    ]
    top_signatures = [
        {"interface_signature": sig, "n_contacts": count}
        for sig, count in sorted(
            Counter(c["interface_signature"] for c in contacts).items(),
            key=lambda kv: (-kv[1], kv[0]),
        )[:20]
    ]
    summary["counts"] = {
        "pdb_files_discovered": pdb_files_discovered,
        "pdb_files_scanned": len(results),
        "pdb_files_prefiltered": len(prefiltered),
        "pdb_files_parsed": len(parsed),
        "pdb_files_with_nucleic": len(with_nucleic),
        "pdb_files_with_dna": len(with_dna),
        "pdb_files_with_rna": len(with_rna),
        "pdb_files_with_ambiguous_dna": len(with_ambiguous),
        "pdb_files_without_dna": len(with_nucleic) - len(with_dna),
        "pdb_files_with_protein_dna": len(with_protein_dna),
        "pdb_files_with_contacts": len(with_contacts),
        "pdb_files_failed": len(failed),
        "nucleic_chain_instances": sum(
            r["n_nucleic_chains"] for r in parsed
        ),
        "dna_chain_instances": sum(r["n_dna_chains"] for r in parsed),
        "rna_chain_instances": sum(r["n_rna_chains"] for r in parsed),
        "ambiguous_chain_instances": sum(
            r["n_ambiguous_chains"] for r in parsed
        ),
        "protein_chain_instances_in_dna_files": sum(
            r["n_protein_chains"] for r in with_dna
        ),
        "contacts": len(contacts),
        "contacts_base": contact_types.get("base", 0),
        "contacts_phosphate": contact_types.get("phosphate", 0),
        "contacts_sugar": contact_types.get("sugar", 0),
        "contacts_complete_kmer": sum(1 for c in contacts if c["kmer_complete"]),
        "contacts_valid_kmer": sum(1 for c in contacts if c["kmer_valid"]),
        "interface_chains": len(interface_chains),
        "unique_signatures": len(signatures),
        "unique_kmers": len(unique_kmers),
        "contacting_protein_residues": len(contact_residues),
    }
    summary["contact_types"] = dict(sorted(contact_types.items()))
    summary["dna_bases"] = dict(sorted(dna_bases.items()))
    summary["protein_residues"] = dict(sorted(protein_residues.items()))
    summary["top_kmers"] = top_kmers
    summary["top_signatures"] = top_signatures
    summary["pdb_ids_observed"] = sorted({
        c["pdb_id"] for c in contacts if c["pdb_id"]
    })
    summary["files_with_contacts"] = with_contacts
    summary["numpy"] = _np is not None
    summary["errors"] = [
        {"path": r["path"], "error": r["error"]} for r in failed[:20]
    ]
    warnings: list[str] = []
    for r in parsed:
        for warning in r["warnings"]:
            warnings.append(f"{r['path']}: {warning}")
    if failed:
        warnings.append(
            f"{len(failed)} archivo(s) no se pudieron parsear; ver errors."
        )
    if not contacts:
        warnings.append(
            "No se observaron contactos proteína–ADN; status=not_checked."
        )
    summary["warnings"] = warnings[:50]
    return summary


@credit("SRC:pdb", role="estructuras PDB locales")
def run_fn(ctx: RunContext, inputs: Any = None) -> ModuleResult:
    """Construye el diccionario y escribe las cuatro salidas."""
    params = _params(ctx.config)
    data_root = Path(ctx.data_root)
    out_dir = Path(ctx.out_root) / MODULE_ID
    files, discovered = discover_pdb_files(
        data_root, inputs, max_files=int(params["max_files"])
    )
    log = ctx.log if callable(ctx.log) else None
    if log:
        log(f"[{MODULE_ID}] {len(files)} PDB a escanear "
            f"(descubiertos: {discovered}); corte={params['distance_cutoff']} Å; "
            f"k={params['kmer']}")

    results = _process_files(files, params, log=log) if files else []
    contacts = [c for r in results for c in r["contacts"]]
    summary = _summarize(
        results, contacts, data_root=str(data_root), params=params,
        pdb_files_discovered=discovered,
    )
    paths = {
        "contacts": out_dir / "contacts.tsv",
        "dictionary": out_dir / "interface_kmer_dictionary.tsv",
        "residue_preferences": out_dir / "residue_base_preferences.tsv",
        "summary": out_dir / "summary.json",
    }
    dictionary = aggregate_interface_kmers(
        contacts, kmer_len=int(params["kmer"])
    )
    preferences = aggregate_residue_preferences(contacts)
    _write_tsv(paths["contacts"], CONTACT_FIELDS, contacts)
    _write_tsv(paths["dictionary"], INTERFACE_KMER_FIELDS, dictionary)
    _write_tsv(paths["residue_preferences"], RESIDUE_PREF_FIELDS, preferences)
    summary["outputs"] = {key: str(value) for key, value in paths.items()}
    summary["output_rows"] = {
        "contacts": len(contacts),
        "dictionary": len(dictionary),
        "residue_preferences": len(preferences),
    }
    paths["summary"].write_text(
        json.dumps(summary, ensure_ascii=False, indent=2, sort_keys=True),
        encoding="utf-8",
    )

    if not files:
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error="No se encontraron archivos .pdb en data/.",
            outputs=paths, metrics=summary, warnings=summary["warnings"],
        )
    failed = summary["counts"].get("pdb_files_failed", 0)
    if failed and failed >= len(files):
        return ModuleResult(
            module=MODULE_ID, ok=False,
            error="No se pudo parsear ningún PDB; ver summary.json.",
            outputs=paths, metrics=summary, warnings=summary["warnings"],
        )
    return ModuleResult(
        module=MODULE_ID, ok=True, outputs=paths, metrics=summary,
        warnings=summary["warnings"],
    )


# ---------------------------------------------------------------------------
# Estado, autoprueba y contrato
# ---------------------------------------------------------------------------


def status_fn(data_root: Path) -> ModuleStatus:
    """Disponible si ``data/`` contiene al menos un PDB local."""
    root = Path(data_root)
    if not root.exists():
        return ModuleStatus(False, ("No existe el directorio de datos.",),
                            {"data_root": str(root), "pdb_files": 0})
    count = 0
    try:
        for _ in root.rglob("*.pdb"):
            count += 1
    except OSError as exc:
        return ModuleStatus(False, (f"No se pudo recorrer data/: {exc}",),
                            {"data_root": str(root)})
    if count == 0:
        return ModuleStatus(False, ("No hay archivos .pdb en data/.",),
                            {"data_root": str(root), "pdb_files": 0})
    return ModuleStatus(True, detail={
        "data_root": str(root),
        "pdb_files": count,
        "numpy": _np is not None,
    })


def selftest_fn() -> str:
    """Autoprueba rápida, sin red ni archivos."""
    assert classify_dna_atom("P") == "phosphate"
    assert classify_dna_atom("OP1") == "phosphate"
    assert classify_dna_atom("O5'") == "sugar"
    assert classify_dna_atom("C4'") == "sugar"
    assert classify_dna_atom("N1") == "base"
    assert classify_dna_atom("C5M") == "base"
    assert residue_base("DA") == "A"
    assert residue_base("DT") == "T"
    assert residue_base("U") == "U"
    assert nucleic_type({"DA", "DC", "DG", "DT"}) == "dna"
    assert nucleic_type({"A", "C", "G", "U"}) == "rna"
    assert nucleic_type({"A", "C", "G", "T"}) == "ambiguous_dna"

    protein = Atom("ATOM", 1, "NH1", "", "ARG", "A", 1, "",
                   0.0, 0.0, 3.0, "N")
    dna_base = Atom("ATOM", 2, "N1", "", "DA", "B", 1, "",
                    0.0, 0.0, 0.0, "N")
    dna_far = Atom("ATOM", 3, "P", "", "DA", "B", 1, "",
                   0.0, 20.0, 0.0, "P")
    structure = PdbStructure(
        pdb_id="TEST", path="test.pdb", id_source="input",
        atoms=(protein, dna_base, dna_far),
        chains={
            "A": ChainInfo("A", ("ARG",), "none", True, 1),
            "B": ChainInfo("B", ("DA",), "dna", False, 2),
        },
    )
    contacts = find_contacts(structure, distance_cutoff=4.0, kmer=1)
    assert len(contacts) == 1, contacts
    assert contacts[0]["contact_type"] == "base"
    assert contacts[0]["distance"] == 3.0
    assert contacts[0]["interface_signature"] == "ARG:1"
    assert find_contacts(structure, distance_cutoff=2.0, kmer=1) == []
    return "clasificación base/fosfato/azúcar y contacto sintético OK"


MODULE = Module(
    id=MODULE_ID,
    name="Diccionario de interfaces proteína–ADN",
    summary="Contactos atómicos <4 Å entre proteína y ADN en PDB locales; "
            "k-mers de contexto y preferencias por residuo, sin modelo.",
    order=59,
    category="estructura",
    scope="catalog",
    modes=("catalog",),
    version=VERSION,
    experimental=True,
    consumes=("structures",),
    produces=("dna_interface_contacts", "dna_interface_kmer_dictionary"),
    options=_OPTIONS,
    docs="modules/dna_interface_dictionary/README.md",
    run_label="Construir diccionario proteína–ADN",
    deliverable="dna_interface_contacts",
    run_fn=run_fn,
    selftest_fn=selftest_fn,
    status_fn=status_fn,
    estimate_fn=lambda cfg: (
        "~1–5 min para 12.5k PDB locales (solo lectura; ~30 con ácido "
        "nucleico)"
    ),
)
