#!/usr/bin/env python3
"""Construye una plantilla custom Jess/EnzyMM para GH24 (T4 lisozima, EC 3.2.1.17).

Prototipo, no produccion. No modifica el pipeline ni el benchmark: solo escribe
un fichero `.template.pdb` en `data/benchmark/structural_filters/custom_templates/gh24/`.

Metodo
------
1. Lee el PDB fuente (por defecto 102L, T4 lisozima) y verifica que la cadena y
   los residuos cataliticos existan con el tipo esperado y sin insertion codes.
2. Extrae los 3 atomos de cadena lateral que EnzyMM usa para cada residuo, segun
   `enzymm.utils.TEMPLATE_ATOM_SELECTIOM`:
       GLU -> CD, OE1, OE2
       ASP -> CG, OD1, OD2
3. Serializa cada atomo con `pyjess.TemplateAtom.dumps()` (formato ATOM de Jess:
   match_mode, atom name, residue name, chain, resSeq, x, y, z, distance weight).
4. Escribe las cabeceras REMARK que el parser de EnzyMM 0.5.0 entiende
   (`enzymm.template.Template.load`) y valida el resultado releyendolo.

Decisiones de procedencia (ver docs/CUSTOM_TEMPLATE_GH24.md)
-------------------------------------------------------------
- No se escribe `REMARK MCSA_ID`: no hay entrada M-CSA especifica de GH24 en el
  snapshot `jess_templates_20230210`. El parser acepta la ausencia (mcsa_id=None)
  pero no acepta 0 ni un id inventado (ver doc).
- `REMARK CLUSTER 1_1_1` es un cluster sintetico de un solo miembro, necesario
  para que `Template.id` no quede vacio. No es un cluster M-CSA.
- `REMARK UNIPROT_ID` se toma de la linea DBREF del PDB (no se hardcodea).
- `REMARK CUSTOM_PROVENANCE` es una linea informativa; el parser la ignora
  porque no esta en su tabla de claves.

Uso
---
    .venv/bin/python scripts/structure/build_gh24_template.py
    .venv/bin/python scripts/structure/build_gh24_template.py --print
    .venv/bin/python scripts/structure/build_gh24_template.py --force

Despues, para probarlo:

    OMP_NUM_THREADS=1 nice -n 19 .venv/bin/enzymm \\
        -i data/benchmark/structural_filters/pdb30/pos/102L.pdb \\
        -t data/benchmark/structural_filters/custom_templates/gh24 \\
        -o /tmp/gh24_102L.tsv -j 1 -v --match-small-templates

`--match-small-templates` es obligatorio: la plantilla tiene effective_size=2 y
EnzyMM descarta por defecto las plantillas con menos de 3 residuos de cadena
lateral. Sin ese flag, EnzyMM 0.5.0 falla con ZeroDivisionError (no escribe TSV).
"""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_PDB = ROOT / "data/benchmark/structural_filters/pdb30/pos/102L.pdb"
DEFAULT_OUT = (
    ROOT
    / "data/benchmark/structural_filters/custom_templates/gh24"
    / "gh24_E11-D20.102l.template.pdb"
)

# Mismos atomos que enzymm.utils.TEMPLATE_ATOM_SELECTIOM para GLU y ASP.
SIDECHAIN_ATOMS: dict[str, tuple[str, str, str]] = {
    "GLU": ("CD", "OE1", "OE2"),
    "ASP": ("CG", "OD1", "OD2"),
}
RESIDUE_ORDER = ("GLU", "ASP")

TEMPLATE_EC = "3.2.1.17"
TEMPLATE_ENZYME = "Lysozyme (E.C.3.2.1.17), T4 lysozyme"


def read_pdb_metadata(path: Path) -> dict[str, object]:
    """Extrae solo los metadatos que se copian a los REMARK (nada inventado)."""
    meta: dict[str, object] = {
        "method": None,
        "resolution": None,
        "organism": None,
        "taxid": None,
        "uniprot": {},
    }
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            record = line[:6].strip()
            if record == "EXPDTA":
                meta["method"] = line[10:].strip()
            elif record == "DBREF":
                # DBREF  102L A    1   164  UNP    P00720   LYS_BPT4 ...
                tokens = line.split()
                if len(tokens) >= 7 and tokens[5] == "UNP":
                    meta["uniprot"][tokens[2]] = tokens[6]  # type: ignore[index]
            elif record == "SOURCE":
                body = line[10:].strip().rstrip(";")
                key, _, value = body.partition(":")
                key, value = key.strip(), value.strip()
                if key == "ORGANISM_SCIENTIFIC":
                    meta["organism"] = value
                elif key == "ORGANISM_TAXID":
                    meta["taxid"] = value
            elif line.startswith("REMARK   2 RESOLUTION."):
                match = re.search(r"([0-9.]+)\s+ANGSTROM", line)
                if match:
                    meta["resolution"] = float(match.group(1))
    return meta


def extract_atoms(
    path: Path, chain: str, residues: dict[str, int]
) -> dict[str, dict[str, tuple[float, float, float]]]:
    """Devuelve {residue_name: {atom_name: (x, y, z)}} para los residuos pedidos."""
    found: dict[str, dict[str, tuple[float, float, float]]] = {
        rn: {} for rn in residues
    }
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if line[21] != chain:
                continue
            res_name = line[17:20].strip()
            if res_name not in residues:
                continue
            res_num = int(line[22:26])
            if res_num != residues[res_name]:
                continue
            if line[26].strip():
                raise ValueError(
                    f"{res_name}{res_num} tiene insertion code {line[26]!r}; "
                    "el prototipo no lo soporta"
                )
            if line[16].strip():
                raise ValueError(
                    f"{res_name}{res_num} tiene altloc {line[16]!r}; "
                    "el prototipo exige una sola conformacion"
                )
            atom_name = line[12:16].strip()
            if atom_name not in SIDECHAIN_ATOMS[res_name]:
                continue
            if atom_name in found[res_name]:
                raise ValueError(f"Atomo duplicado {res_name}{res_num} {atom_name}")
            found[res_name][atom_name] = (
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            )
    return found


def validate_atoms(
    found: dict[str, dict[str, tuple[float, float, float]]],
    residues: dict[str, int],
) -> None:
    for res_name in RESIDUE_ORDER:
        expected = SIDECHAIN_ATOMS[res_name]
        got = tuple(found[res_name])
        if got != expected:
            raise ValueError(
                f"{res_name}{residues[res_name]}: se esperaban los atomos "
                f"{expected} y se encontraron {got or 'ninguno'}"
            )


def build_template_text(
    *,
    atoms: dict[str, dict[str, tuple[float, float, float]]],
    residues: dict[str, int],
    chain: str,
    pdb_id: str,
    template_id: str,
    ec: str,
    meta: dict[str, object],
) -> str:
    import pyjess

    lines = [
        "REMARK TEMPLATE",
        "REMARK CLUSTER 1_1_1",
        "REMARK REPRESENTING 1 CATALYTIC SITE",
        f"REMARK ID {template_id}",
        f"REMARK PDB_ID {pdb_id}",
    ]
    uniprot = meta["uniprot"].get(chain)  # type: ignore[union-attr]
    if uniprot:
        lines.append(f"REMARK UNIPROT_ID {uniprot}")
    lines.append(f"REMARK EC {ec}")
    lines.append(f"REMARK ENZYME {TEMPLATE_ENZYME}")
    if meta["method"]:
        lines.append(f"REMARK EXPERIMENTAL_METHOD {str(meta['method']).title()}")
    if meta["resolution"]:
        lines.append(f"REMARK RESOLUTION {meta['resolution']}")
    if meta["organism"]:
        lines.append(f"REMARK ORGANISM_NAME {str(meta['organism']).title()}")
    if meta["taxid"]:
        lines.append(f"REMARK ORGANISM_ID {meta['taxid']}")
    lines.append(
        "REMARK CUSTOM_PROVENANCE "
        f"{pdb_id.upper()} chain {chain} Glu{residues['GLU']}/Asp{residues['ASP']}; "
        "generated by scripts/structure/build_gh24_template.py; "
        "no GH24 M-CSA entry in jess_templates_20230210"
    )

    for res_name in RESIDUE_ORDER:
        for atom_name in SIDECHAIN_ATOMS[res_name]:
            x, y, z = atoms[res_name][atom_name]
            atom = pyjess.TemplateAtom(
                chain_id=chain,
                residue_number=residues[res_name],
                x=x,
                y=y,
                z=z,
                residue_names=[res_name],
                atom_names=[atom_name],
                distance_weight=0.0,
                match_mode=0,
            )
            lines.append(atom.dumps())

    lines.append("END")
    return "\n".join(lines) + "\n"


def validate_with_enzymm(
    text: str, *, pdb_id: str, ec: str, chain: str, residues: dict[str, int]
):
    """Relee la plantilla con el parser real de EnzyMM y comprueba lo esperado."""
    from enzymm.template import Template

    template = Template.loads(text)
    problems = []
    if template.pdb_id != pdb_id:
        problems.append(f"pdb_id={template.pdb_id!r} != {pdb_id!r}")
    if template.mcsa_id is not None:
        problems.append(f"mcsa_id={template.mcsa_id!r} (se esperaba None)")
    if ec not in template.ec:
        problems.append(f"ec={template.ec!r} no contiene {ec!r}")
    if template.effective_size != 2:
        problems.append(f"effective_size={template.effective_size} != 2")
    if template.dimension != 2:
        problems.append(f"dimension={template.dimension} != 2")
    got = [(r.name, r.number, r.chain_id) for r in template.residues]
    expected = [(rn, residues[rn], chain) for rn in RESIDUE_ORDER]
    if got != expected:
        problems.append(f"residuos={got!r} != {expected!r}")
    if problems:
        raise ValueError("La plantilla no reparsea como se esperaba: " + "; ".join(problems))
    return template


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--pdb", type=Path, default=DEFAULT_PDB)
    parser.add_argument("--chain", default="A")
    parser.add_argument("--glu", type=int, default=11, dest="glu_number")
    parser.add_argument("--asp", type=int, default=20, dest="asp_number")
    parser.add_argument("--pdb-id", default=None, help="4 caracteres; por defecto el stem del PDB")
    parser.add_argument("--template-id", default=None, help="por defecto <pdb_id>_E<glu>-D<asp>")
    parser.add_argument("--ec", default=TEMPLATE_EC)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--force", action="store_true", help="sobrescribir si difiere")
    parser.add_argument("--print", action="store_true", dest="print_text", help="imprimir la plantilla")
    args = parser.parse_args(argv)

    if not args.pdb.is_file():
        parser.error(f"no existe el PDB: {args.pdb}")

    pdb_id = (args.pdb_id or args.pdb.stem).lower()
    if not re.fullmatch(r"[a-z0-9]{4}", pdb_id):
        parser.error(f"--pdb-id debe tener 4 caracteres alfanumericos, recibido {pdb_id!r}")

    residues = {"GLU": args.glu_number, "ASP": args.asp_number}
    meta = read_pdb_metadata(args.pdb)
    atoms = extract_atoms(args.pdb, args.chain, residues)
    validate_atoms(atoms, residues)

    template_id = args.template_id or f"{pdb_id}_E{args.glu_number}-D{args.asp_number}"
    text = build_template_text(
        atoms=atoms,
        residues=residues,
        chain=args.chain,
        pdb_id=pdb_id,
        template_id=template_id,
        ec=args.ec,
        meta=meta,
    )
    template = validate_with_enzymm(
        text, pdb_id=pdb_id, ec=args.ec, chain=args.chain, residues=residues
    )

    if args.print_text:
        sys.stdout.write(text)

    if args.out.exists():
        previous = args.out.read_text(encoding="utf-8")
        if previous == text:
            print(f"[unchanged] {args.out}")
        elif args.force:
            args.out.write_text(text, encoding="utf-8")
            print(f"[overwritten] {args.out}")
        else:
            parser.error(
                f"{args.out} ya existe y difiere; usa --force para sobrescribirlo"
            )
    else:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text, encoding="utf-8")
        print(f"[written] {args.out}")

    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    print(f"sha256     {digest}")
    print(f"template   id={template.id}")
    print(f"           pdb_id={template.pdb_id} ec={','.join(template.ec)} "
          f"mcsa_id={template.mcsa_id} effective_size={template.effective_size} "
          f"dimension={template.dimension}")
    for res in template.residues:
        atom_names = ",".join(a.atom_names[0] for a in res.atoms)
        print(f"           {res.name}{res.number}{res.chain_id}: {atom_names}")
    print(
        "nota       esta plantilla tiene effective_size=2: EnzyMM necesita "
        "--match-small-templates para buscarla (y no debe usarse -w sin CATH)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
