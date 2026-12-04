#!/usr/bin/env python3
"""Recursos de datos del anotador: descargas y paneles incluidos.

Uso
---
    python -m webapp.setup_data --data-root data
    python -m webapp.setup_data --data-root data --panels
    python -m webapp.setup_data --data-root data --only rhea
    python -m webapp.setup_data --data-root data --pfam
    python -m webapp.setup_data --data-root data --dry-run

Qué instala cada opción
-----------------------
``--only all`` (por defecto)
    Si no se pasa ningún flag de recurso, instala los tres recursos de red:

    - Swiss-Prot + base DIAMOND (~90 MB de descarga, ~200 MB de base):
      ``data/db/uniprot_sprot.fasta.gz`` y ``data/db/swissprot.dmnd``.
      Necesita el binario ``diamond`` (paquete ``diamond-aligner``).
    - Rhea RDF + mapeos (~90 MB): ``data/metabolism/`` y
      ``data/reactions/tsv/``.
    - Modelo Random Forest de ORCA (~37 MB): ``data/models/``.

``--only swissprot|rhea|orca``
    Solo ese recurso de red.

``--panels``
    Instala los paneles curados que ya vienen en el repositorio
    (``webapp/panels/manifest.json``, ~6 MB comprimidos, licencias CC0:
    dominios del camino C, membrana/transporte, ncRNA y rRNA). Es **offline**,
    verifica ``sha256``, es idempotente y escribe el resumen en
    ``<data_root>/panels_manifest.json``. Si ``hmmpress`` está disponible
    presiona los paneles HMMER (si no, avisa cómo instalar ``hmmer``).
    Es un flag **aditivo**: ``--panels`` sin ``--only`` instala **solo** los
    paneles (rápido, sin red); combinado con ``--only`` añade los paneles a lo
    que pida ``--only`` (p. ej. ``--only all --panels`` = recursos de red +
    paneles). También se puede combinar con ``--pfam``.

``--pfam``
    Pfam-A completo (~600 MB comprimido, ~2 GB descomprimido) en
    ``<data_root>/db/pfam/Pfam-A.hmm`` y presionado con ``hmmpress`` si está.
    Es **opcional y pesado**: los paneles incluidos ya cubren las capas que lo
    usan; solo hace falta para hmmscan contra todo Pfam.

``--dry-run``
    Muestra el plan sin descargar ni escribir nada. Aun así valida el
    ``sha256`` de los paneles locales (solo lectura). En modo prueba, si falta
    una herramienta del sistema se avisa pero no se considera fallo.

Código de salida
----------------
``0`` si todos los recursos pedidos quedaron bien (los avisos no son fallos) y
``1`` si alguno falló. Cada recurso es independiente: un fallo (por ejemplo,
que falte ``diamond`` para Swiss-Prot) no impide intentar los demás; al final
se imprime un resumen y se sugiere repetir el comando, porque los recursos ya
instalados se saltan.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Sequence

URLS = {
    "swissprot": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz",
    "rhea_rdf": "https://ftp.expasy.org/databases/rhea/rdf/rhea.rdf.gz",
    "rhea2uniprot": "https://ftp.expasy.org/databases/rhea/tsv/rhea2uniprot_sprot.tsv",
    "rhea2ec": "https://ftp.expasy.org/databases/rhea/tsv/rhea2ec.tsv",
    "pfam": "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz",
    "orca_model": "https://github.com/ZoyavanMeel/ORCA/raw/main/data/output/machine_learning/ORCA_RFC_model_1_4_0.pkl.gz",
}

#: Reintentos de red adicionales (total de intentos = NET_RETRIES + 1).
NET_RETRIES = 2
#: Espera entre reintentos, en segundos (se recorta al último valor).
RETRY_BACKOFF = (1.0, 2.0)
#: Tamaño mínimo aceptable del modelo ORCA descargado (~37 MB reales).
ORCA_MIN_BYTES = 30_000_000

PANELS_DIR = Path(__file__).resolve().parent / "panels"
PANELS_MANIFEST_NAME = "manifest.json"
PANELS_INSTALLED_NAME = "panels_manifest.json"
HMMER_INDEX_SUFFIXES = (".h3f", ".h3i", ".h3m", ".h3p")
HMMER_HINT = (
    "hmmscan necesita hmmer; instala con: bash install.sh --with-tools"
    "  (o: sudo apt install hmmer)"
)
CHUNK = 1 << 20


class SetupError(RuntimeError):
    """Fallo de un recurso concreto.

    Se captura en :func:`main` para reportarlo y seguir con los demás recursos;
    los helpers nunca llaman a ``sys.exit``.
    """


@dataclass
class ResourceResult:
    """Resultado de instalar (o planificar) un recurso."""

    name: str
    ok: bool
    detail: str = ""


# --------------------------------------------------------------------------- #
# Utilidades
# --------------------------------------------------------------------------- #
def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _human(num: int | float) -> str:
    value = float(num)
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1024 or unit == "GB":
            return f"{value:.0f} {unit}" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} GB"


def _rel(path: Path, root: Path) -> str:
    """Ruta relativa para los mensajes (cae al absoluto si no es posible)."""
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def sha256_file(path: Path) -> str:
    """sha256 de un archivo en streaming."""
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_gzip_content(path: Path) -> str:
    """sha256 del contenido descomprimido de un ``.gz``."""
    digest = hashlib.sha256()
    try:
        with gzip.open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(CHUNK), b""):
                digest.update(chunk)
    except (OSError, EOFError) as exc:
        raise SetupError(f"no se pudo leer {path}: {exc}") from exc
    return digest.hexdigest()


def _gz_matches_file(src: Path, dest: Path) -> bool:
    """True si ``dest`` es exactamente el contenido descomprimido de ``src``."""
    if not dest.exists() or dest.stat().st_size == 0:
        return False
    try:
        return sha256_gzip_content(src) == sha256_file(dest)
    except (OSError, SetupError):
        return False


def _delete(path: Path) -> None:
    try:
        path.unlink()
    except OSError:
        pass


def _progress(blocks: int, block_size: int, total: int) -> None:
    if total <= 0 or not sys.stdout.isatty():
        return
    pct = min(100, blocks * block_size * 100 // total)
    print(f"\r  {pct:3d}%", end="", flush=True)


# --------------------------------------------------------------------------- #
# Descargas
# --------------------------------------------------------------------------- #
def download(
    url: str,
    dest: Path,
    force: bool = False,
    dry_run: bool = False,
    retries: int = NET_RETRIES,
) -> bool:
    """Descarga ``url`` a ``dest`` con reintentos y escritura atómica.

    Devuelve ``True`` si descargó y ``False`` si ya existía o era ``dry_run``.
    Lanza :class:`SetupError` si se agotan los intentos o la descarga queda
    vacía. Nunca llama a ``sys.exit``.
    """
    if dest.exists() and not force:
        print(f"  ya existe: {dest}")
        return False
    if dry_run:
        print(f"  [dry-run] descargaría {url} -> {dest}")
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    attempts = max(1, retries + 1)
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        print(f"  descargando {url} (intento {attempt}/{attempts})")
        try:
            urllib.request.urlretrieve(url, str(part), reporthook=_progress)
            if not part.exists() or part.stat().st_size == 0:
                raise SetupError(f"la descarga quedó vacía: {url}")
            part.replace(dest)
            print(f"  guardado: {dest} ({_human(dest.stat().st_size)})")
            return True
        except (urllib.error.URLError, OSError, ValueError, SetupError) as exc:
            last_error = exc
            _delete(part)
            if attempt < attempts:
                delay = RETRY_BACKOFF[min(attempt - 1, len(RETRY_BACKOFF) - 1)]
                print(f"  AVISO: fallo de red ({exc}); reintentando en {delay:.0f} s…")
                time.sleep(delay)
            else:
                print(f"  AVISO: último intento fallido ({exc})")
    raise SetupError(f"no se pudo descargar {url} tras {attempts} intentos: {last_error}")


def extract_gz(src: Path, dest: Path) -> int:
    """Descomprime ``src`` en ``dest`` de forma atómica; devuelve el tamaño."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".tmp")
    try:
        with gzip.open(src, "rb") as fh_in, open(tmp, "wb") as fh_out:
            shutil.copyfileobj(fh_in, fh_out, CHUNK)
        tmp.replace(dest)
    except (OSError, EOFError) as exc:
        raise SetupError(f"no se pudo descomprimir {src}: {exc}") from exc
    finally:
        _delete(tmp)
    return dest.stat().st_size


# --------------------------------------------------------------------------- #
# Recursos de red (cada uno independiente; fallan con SetupError)
# --------------------------------------------------------------------------- #
def ensure_rhea(data_root: Path, force: bool = False, dry_run: bool = False) -> str:
    """Rhea RDF + mapeos (tres archivos independientes dentro del recurso)."""
    print("  Rhea: RDF y mapeos a UniProt/EC")
    targets = [
        (URLS["rhea_rdf"], data_root / "metabolism" / "tsv" / "rhea.rdf.gz"),
        (URLS["rhea2uniprot"], data_root / "metabolism" / "rhea2uniprot_sprot.tsv"),
        (URLS["rhea2ec"], data_root / "reactions" / "tsv" / "rhea2ec.tsv"),
    ]
    errors: list[str] = []
    for url, dest in targets:
        try:
            download(url, dest, force=force, dry_run=dry_run)
        except SetupError as exc:
            errors.append(f"{_rel(dest, data_root)}: {exc}")
    if errors:
        raise SetupError("fallaron " + str(len(errors)) + " archivo(s): " + "; ".join(errors))
    return "Rhea listo (metabolism/ y reactions/tsv/)"


def ensure_swissprot(data_root: Path, force: bool = False, dry_run: bool = False) -> str:
    """Swiss-Prot + base DIAMOND.

    Si falta ``diamond`` lanza :class:`SetupError` con el comando de arreglo
    (``main`` seguirá con los demás recursos).
    """
    db = data_root / "db" / "swissprot.dmnd"
    if db.exists() and not force:
        print(f"  ya existe: {db}")
        return f"Swiss-Prot ya estaba ({_rel(db, data_root)})"

    diamond = shutil.which("diamond")
    fix = (
        "Instálalo con: sudo apt install diamond-aligner  "
        "o: bash install.sh --with-tools"
    )
    if diamond is None:
        if dry_run:
            print(f"  AVISO: falta 'diamond'; una instalación real fallaría aquí. {fix}")
            print("  [dry-run] descargaría Swiss-Prot y crearía la base DIAMOND")
            return "planificado (falta diamond)"
        raise SetupError(
            "falta el binario 'diamond' (paquete diamond-aligner). "
            + fix
            + " . Rhea y ORCA se intentan igualmente."
        )

    gz = data_root / "db" / "uniprot_sprot.fasta.gz"
    fasta = data_root / "db" / "uniprot_sprot.fasta"
    download(URLS["swissprot"], gz, force=force, dry_run=dry_run)
    if dry_run:
        if not fasta.exists() or force:
            print(f"  [dry-run] descomprimiría {_rel(gz, data_root)} -> {_rel(fasta, data_root)}")
        print(f"  [dry-run] \"{diamond}\" makedb --in {fasta} -d {db.with_suffix('')} --quiet")
        return "planificado"
    if force or not fasta.exists():
        if not gz.exists():
            raise SetupError(f"falta {gz} y no hay FASTA descomprimido")
        print("  descomprimiendo Swiss-Prot…")
        extract_gz(gz, fasta)
    print("  creando base DIAMOND…")
    try:
        subprocess.run(
            [diamond, "makedb", "--in", str(fasta), "-d", str(db.with_suffix("")), "--quiet"],
            check=True,
        )
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SetupError(f"'diamond makedb' falló: {exc}") from exc
    if not db.exists() or db.stat().st_size == 0:
        raise SetupError(f"'diamond makedb' no generó {db}")
    return f"Swiss-Prot + DIAMOND listos ({_rel(db, data_root)}, {_human(db.stat().st_size)})"


def ensure_orca(data_root: Path, force: bool = False, dry_run: bool = False) -> str:
    """Modelo Random Forest de ORCA (~37 MB)."""
    model = data_root / "models" / "ORCA_RFC_model_1_4_0.pkl.gz"
    if model.exists() and not force:
        if model.stat().st_size >= ORCA_MIN_BYTES:
            print(f"  ya existe: {model}")
            return f"ORCA ya estaba ({_rel(model, data_root)})"
        print(f"  AVISO: {model} parece incompleto; se vuelve a descargar")
        force = True
    download(URLS["orca_model"], model, force=force, dry_run=dry_run)
    if dry_run:
        print(f"  [dry-run] comprobaría tamaño >= {ORCA_MIN_BYTES} bytes")
        return "planificado"
    if not model.exists():
        raise SetupError(f"no se descargó el modelo ORCA en {model}")
    size = model.stat().st_size
    if size < ORCA_MIN_BYTES:
        _delete(model)
        raise SetupError(f"modelo ORCA incompleto: {model} ({size} bytes < {ORCA_MIN_BYTES})")
    return f"ORCA listo ({_rel(model, data_root)}, {_human(size)})"


def ensure_pfam(pfam_dir: Path, force: bool = False, dry_run: bool = False) -> str:
    """Pfam-A completo (opcional y pesado) descargado a ``<data_root>/db/pfam``.

    ``--pfam`` es el único flag que lo pide; los paneles pequeños ya vienen
    incluidos en el repositorio. Sin ``hmmpress`` se avisa y se deja el HMM sin
    presionar (``hmmscan`` no lo usará hasta instalar ``hmmer``).
    """
    hmm = pfam_dir / "Pfam-A.hmm"
    gz = pfam_dir / "Pfam-A.hmm.gz"
    if hmm.exists() and not force:
        print(f"  ya existe: {hmm}")
        return f"Pfam ya estaba ({hmm})"

    hmmpress = shutil.which("hmmpress")
    if hmmpress is None:
        print("  AVISO: falta 'hmmpress'; Pfam se descarga pero hmmscan no podrá usarlo.")
        print("         Instálalo con: sudo apt install hmmer  o: bash install.sh --with-tools")

    download(URLS["pfam"], gz, force=force, dry_run=dry_run)
    if dry_run:
        if not hmm.exists() or force:
            print(f"  [dry-run] descomprimiría {gz} -> {hmm}")
        if hmmpress:
            print(f"  [dry-run] \"{hmmpress}\" -f {hmm}")
        return "planificado"
    if force or not hmm.exists():
        print("  descomprimiendo Pfam-A (~2 GB)…")
        extract_gz(gz, hmm)
    if hmmpress:
        print("  presionando Pfam con hmmpress…")
        try:
            subprocess.run([hmmpress, "-f", str(hmm)], check=True)
        except (OSError, subprocess.CalledProcessError) as exc:
            raise SetupError(f"'hmmpress -f {hmm}' falló: {exc}") from exc
        if not all((pfam_dir / (hmm.name + s)).exists() for s in HMMER_INDEX_SUFFIXES):
            raise SetupError(f"hmmpress no generó los índices de {hmm}")
    return f"Pfam listo ({_human(hmm.stat().st_size)})"


# --------------------------------------------------------------------------- #
# Paneles curados incluidos en el repositorio (offline)
# --------------------------------------------------------------------------- #
def _target_path(data_root: Path, relative: str) -> Path:
    """Resuelve y valida que el destino quede dentro de ``data_root``."""
    rel = Path(str(relative))
    if rel.is_absolute() or ".." in rel.parts or not rel.parts:
        raise SetupError(f"ruta de destino no permitida en el manifiesto: {relative!r}")
    root = data_root.resolve()
    target = (root / rel).resolve()
    if target != root and root not in target.parents:
        raise SetupError(f"el destino escapa de data_root: {relative!r}")
    return target


def panel_pressed(target: Path) -> bool:
    """True si los índices HMMER (``.h3f/.h3i/.h3m/.h3p``) existen."""
    return all((target.parent / (target.name + suffix)).exists()
               for suffix in HMMER_INDEX_SUFFIXES)


def _remove_hmmer_indexes(target: Path) -> None:
    for suffix in HMMER_INDEX_SUFFIXES:
        _delete(target.parent / (target.name + suffix))


def _press_hmmer(target: Path, hmmpress: str | None) -> bool:
    """Presiona un panel HMMER; ``False`` si no hay ``hmmpress`` (con aviso)."""
    if hmmpress is None:
        print(f"  AVISO: {HMMER_HINT}")
        return False
    print(f"  presionando {target.name}…")
    try:
        subprocess.run([hmmpress, "-f", str(target)], check=True)
    except (OSError, subprocess.CalledProcessError) as exc:
        raise SetupError(f"'hmmpress -f {target}' falló: {exc}") from exc
    if not panel_pressed(target):
        raise SetupError(f"hmmpress no generó los índices de {target}")
    return True


def load_panels_manifest(panels_dir: Path | None = None) -> dict[str, Any]:
    """Lee y valida ``webapp/panels/manifest.json``."""
    base = Path(panels_dir) if panels_dir is not None else PANELS_DIR
    manifest = base / PANELS_MANIFEST_NAME
    if not manifest.exists():
        raise SetupError(f"no encuentro el manifiesto de paneles: {manifest}")
    try:
        data = json.loads(manifest.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise SetupError(f"manifiesto de paneles inválido ({manifest}): {exc}") from exc
    panels = data.get("panels")
    if not isinstance(panels, list) or not panels:
        raise SetupError(f"el manifiesto {manifest} no contiene paneles")
    if data.get("schema") != 1:
        print(f"  AVISO: schema de paneles desconocido ({data.get('schema')!r}); se intenta igual")
    return data


def _load_installed_manifest(data_root: Path) -> dict[str, dict[str, Any]]:
    """Lee ``<data_root>/panels_manifest.json`` (si existe) como dict por id."""
    path = data_root / PANELS_INSTALLED_NAME
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    records: dict[str, dict[str, Any]] = {}
    for entry in data.get("panels", []) if isinstance(data.get("panels"), list) else []:
        if isinstance(entry, dict) and entry.get("id"):
            records[str(entry["id"])] = entry
    return records


def _write_installed_manifest(
    data_root: Path,
    manifest: dict[str, Any],
    records: list[dict[str, Any]],
    previous: dict[str, dict[str, Any]],
) -> Path:
    """Escribe ``<data_root>/panels_manifest.json`` de forma atómica."""
    merged = dict(previous)
    merged.update({str(record["id"]): record for record in records})
    ordered: list[dict[str, Any]] = []
    for entry in manifest.get("panels", []):
        panel_id = str(entry.get("id"))
        if panel_id in merged:
            ordered.append(merged[panel_id])
    known = {str(entry.get("id")) for entry in manifest.get("panels", [])}
    ordered.extend(record for pid, record in merged.items() if pid not in known)
    payload = {
        "schema": 1,
        "generated_at": _now(),
        "data_root": str(data_root.resolve()),
        "source_manifest": str(
            (Path(manifest.get("_source_dir") or PANELS_DIR) / PANELS_MANIFEST_NAME)
        ),
        "panels": ordered,
    }
    response = data_root / PANELS_INSTALLED_NAME
    response.parent.mkdir(parents=True, exist_ok=True)
    tmp = response.with_name(response.name + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    tmp.replace(response)
    return response


def _panel_record(
    entry: dict[str, Any],
    target: Path,
    package_sha: str,
    pressed: bool,
) -> dict[str, Any]:
    return {
        "id": str(entry.get("id")),
        "target": str(entry.get("target")),
        "source": str(entry.get("source")),
        "format": str(entry.get("format") or ""),
        "sha256": package_sha,
        "sha256_installed": sha256_file(target),
        "bytes": target.stat().st_size,
        "pressed": pressed,
        "installed_at": _now(),
        "consumers": list(entry.get("consumers") or []),
    }


def _install_one_panel(
    base: Path,
    data_root: Path,
    entry: dict[str, Any],
    previous: dict[str, Any] | None,
    hmmpress: str | None,
    force: bool,
    dry_run: bool,
) -> tuple[ResourceResult, dict[str, Any] | None]:
    """Instala (o planifica) un panel del manifiesto."""
    panel_id = str(entry.get("id") or "?")
    source = base / str(entry.get("source") or "")
    target = _target_path(data_root, str(entry.get("target") or ""))
    expected_sha = str(entry.get("sha256") or "").strip().lower()
    press = bool(entry.get("press"))
    rel_target = str(entry.get("target"))

    if not entry.get("source") or not entry.get("target"):
        raise SetupError(f"entrada incompleta en el manifiesto (id={panel_id!r})")
    if not source.exists():
        raise SetupError(f"falta el paquete local {source}")
    package_sha = sha256_file(source)
    if expected_sha and package_sha != expected_sha:
        raise SetupError(
            f"sha256 no coincide para {source.name}: esperado {expected_sha[:12]}…, "
            f"obtenido {package_sha[:12]}… (paquete corrupto o manifiesto desactualizado)"
        )
    if not expected_sha:
        print("  AVISO: el manifiesto no trae sha256 para este panel; no se puede verificar")

    skipped = False
    if target.exists() and not force:
        recorded = (previous or {}).get("sha256_installed")
        if recorded and sha256_file(target) == recorded:
            skipped = True
            print(f"  ya instalado y verificado: {_rel(target, data_root)}")
        elif _gz_matches_file(source, target):
            skipped = True
            print(f"  ya instalado (verificado contra el paquete): {_rel(target, data_root)}")
        else:
            print(f"  destino incompleto o distinto; se reinstala: {_rel(target, data_root)}")

    if dry_run:
        if skipped:
            print(f"  [dry-run] saltaría {_rel(target, data_root)} (ya instalado)")
            pressed_now = panel_pressed(target)
        else:
            print(f"  [dry-run] descomprimiría {source.name} -> {rel_target}")
            pressed_now = False
        if press:
            if hmmpress is None:
                print(f"  [dry-run] AVISO: {HMMER_HINT}")
            elif not pressed_now:
                print(f"  [dry-run] \"{hmmpress}\" -f {target}")
        detail = "ya instalado" if skipped else f"planificado -> {rel_target}"
        return ResourceResult(panel_id, True, detail), None

    if skipped:
        pressed = panel_pressed(target)
        if press and hmmpress is not None and not pressed:
            pressed = _press_hmmer(target, hmmpress)
        detail = "ya instalado" + ("; presionado" if pressed else "")
        record = dict(previous or {})
        if not record or record.get("sha256_installed") != sha256_file(target):
            record = _panel_record(entry, target, package_sha, pressed)
        else:
            record["pressed"] = pressed
        return ResourceResult(panel_id, True, detail), record

    target.parent.mkdir(parents=True, exist_ok=True)
    _remove_hmmer_indexes(target)
    size = extract_gz(source, target)
    pressed = False
    if press:
        pressed = _press_hmmer(target, hmmpress)
    print(f"  OK: {_rel(target, data_root)} ({_human(size)})")
    record = _panel_record(entry, target, package_sha, pressed)
    return ResourceResult(panel_id, True, f"instalado en {rel_target}"), record


def install_panels(
    data_root: Path,
    force: bool = False,
    dry_run: bool = False,
    panels_dir: Path | None = None,
) -> list[ResourceResult]:
    """Instala los paneles de ``webapp/panels`` en ``data_root`` (sin red).

    - Valida el ``sha256`` del paquete ``.gz`` contra ``manifest.json``.
    - Si el destino ya existe y no hay ``force``, lo verifica y lo salta.
    - Si el panel es HMMER3 y hay ``hmmpress``, lo presiona; si no, avisa.
    - Escribe ``<data_root>/panels_manifest.json`` con id, destino, sha256,
      ``pressed``, fecha de instalación y fuente.
    - Lanza :class:`SetupError` solo si el manifiesto es ilegible; los fallos de
      un panel concreto se devuelven en su :class:`ResourceResult`.
    """
    base = Path(panels_dir) if panels_dir is not None else PANELS_DIR
    manifest = load_panels_manifest(base)
    manifest.setdefault("_source_dir", str(base))
    previous = _load_installed_manifest(data_root)
    hmmpress = shutil.which("hmmpress")
    results: list[ResourceResult] = []
    records: list[dict[str, Any]] = []
    for entry in manifest["panels"]:
        panel_id = str(entry.get("id") or "?")
        print(f"\n  [{panel_id}] {entry.get('description') or entry.get('target')}")
        try:
            result, record = _install_one_panel(
                base, data_root, entry, previous.get(panel_id),
                hmmpress=hmmpress, force=force, dry_run=dry_run,
            )
        except SetupError as exc:
            print(f"  FALLO: {exc}")
            results.append(ResourceResult(panel_id, False, str(exc)))
            continue
        print(f"  {result.detail}")
        results.append(result)
        if record is not None:
            records.append(record)
    if dry_run:
        print(f"\n  [dry-run] escribiría {data_root / PANELS_INSTALLED_NAME}")
    elif records or previous:
        path = _write_installed_manifest(data_root, manifest, records, previous)
        print(f"  manifiesto: {_rel(path, data_root.parent)}")
    return results


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _panels_step(data_root: Path, force: bool, dry_run: bool) -> str:
    results = install_panels(data_root, force=force, dry_run=dry_run)
    failed = [result for result in results if not result.ok]
    if failed:
        raise SetupError(
            f"{len(failed)} de {len(results)} paneles fallaron: "
            + ", ".join(result.name for result in failed)
        )
    return f"{len(results)} paneles instalados (panels_manifest.json)"


def main(argv: Sequence[str] | None = None) -> int:
    """Punto de entrada; devuelve el código de salida (no hace ``sys.exit``)."""
    parser = argparse.ArgumentParser(
        prog="python -m webapp.setup_data",
        description=(
            "Descarga los recursos del anotador y/o instala los paneles incluidos. "
            "Cada recurso es independiente: un fallo no impide intentar los demás."
        ),
        epilog=(
            "Combinaciones (semántica explícita):\n"
            "  (sin flags)                          -> all: Swiss-Prot + Rhea + ORCA (red)\n"
            "  --only all                           -> all (red)\n"
            "  --only swissprot|rhea|orca           -> solo ese recurso (red)\n"
            "  --panels                             -> SOLO paneles (offline, rápido)\n"
            "  --only panels                        -> SOLO paneles (offline, rápido)\n"
            "  --only all --panels                  -> red + paneles\n"
            "  --pfam                               -> all + Pfam-A (~600 MB, opcional)\n"
            "  --only panels --pfam                 -> paneles + Pfam-A\n"
            "  --panels --pfam                      -> all + paneles + Pfam-A\n"
            "  --dry-run                            -> plan sin descargar ni escribir\n"
            "\n"
            "Ejemplos:\n"
            "  python -m webapp.setup_data --data-root data --panels\n"
            "  python -m webapp.setup_data --data-root data --only rhea\n"
            "  python -m webapp.setup_data --data-root data --only all --panels\n"
            "  python -m webapp.setup_data --data-root data --pfam\n"
            "  python -m webapp.setup_data --data-root data --dry-run\n"
            "\n"
            "Código de salida: 0 si todo lo pedido quedó bien, 1 si algo falló."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--data-root", required=True, type=Path,
        help="carpeta de datos del proyecto (por ejemplo: data)",
    )
    parser.add_argument(
        "--only",
        choices=["all", "swissprot", "rhea", "orca", "panels"],
        default=None,
        help=(
            "qué recurso instalar: all=Swiss-Prot+Rhea+ORCA, "
            "swissprot/rhea/orca = solo ese, panels = solo los paneles. "
            "Por defecto all, salvo que solo se pase --panels (entonces solo "
            "paneles, offline)."
        ),
    )
    parser.add_argument(
        "--panels", action="store_true",
        help=(
            "instala los paneles curados incluidos en webapp/panels "
            "(offline, ~6 MB, idempotente); sin --only es la única acción, "
            "con --only se añade a lo pedido"
        ),
    )
    parser.add_argument(
        "--pfam", action="store_true",
        help=(
            "descarga además Pfam-A completo (~600 MB comprimido, ~2 GB "
            "descomprimido) en <data-root>/db/pfam; opcional y pesado"
        ),
    )
    parser.add_argument(
        "--force", action="store_true",
        help="vuelve a descargar/instalar aunque el destino ya exista",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="muestra el plan sin descargar ni escribir nada",
    )
    args = parser.parse_args(argv)

    # Semántica de --only / --panels / --pfam:
    #   * sin flags de recurso         -> all (recursos de red)
    #   * --only X                     -> exactamente X
    #   * --panels sin --only          -> solo paneles (rápido, offline)
    #   * --pfam sin --only            -> all + Pfam
    #   * --panels/--pfam con --only   -> añaden su recurso a lo pedido
    def resolve_only() -> str:
        if args.only is not None:
            return args.only
        if args.panels and not args.pfam:
            return "panels"
        return "all"

    only = resolve_only()

    data_root: Path = args.data_root
    force: bool = args.force
    dry_run: bool = args.dry_run
    steps: list[tuple[str, Callable[[], str]]] = []

    def add_swissprot() -> str:
        return ensure_swissprot(data_root, force=force, dry_run=dry_run)

    def add_rhea() -> str:
        return ensure_rhea(data_root, force=force, dry_run=dry_run)

    def add_orca() -> str:
        return ensure_orca(data_root, force=force, dry_run=dry_run)

    def add_panels() -> str:
        return _panels_step(data_root, force=force, dry_run=dry_run)

    if only in ("all", "swissprot"):
        steps.append(("Swiss-Prot + DIAMOND", add_swissprot))
    if only in ("all", "rhea"):
        steps.append(("Rhea", add_rhea))
    if only in ("all", "orca"):
        steps.append(("Modelo ORCA", add_orca))
    if args.panels or only == "panels":
        steps.append(("Paneles incluidos (offline)", add_panels))
    if args.pfam:
        steps.append((
            "Pfam-A (opcional)",
            lambda: ensure_pfam(data_root / "db" / "pfam", force=force, dry_run=dry_run),
        ))

    print("Recursos del anotador de ADN")
    print(f"  data_root: {data_root}")
    if dry_run:
        print("  MODO PRUEBA (--dry-run): no se descarga ni se escribe nada")
    else:
        try:
            data_root.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            print(f"\nFALLO: no se pudo crear {data_root}: {exc}")
            return 1

    results: list[ResourceResult] = []
    for index, (name, step) in enumerate(steps, start=1):
        print(f"\n[{index}/{len(steps)}] {name}")
        try:
            detail = step()
        except SetupError as exc:
            print(f"  FALLO: {exc}")
            results.append(ResourceResult(name, False, str(exc)))
            continue
        except Exception as exc:  # defensa: un recurso nunca tumba a los demás
            print(f"  FALLO inesperado: {exc!r}")
            results.append(ResourceResult(name, False, repr(exc)))
            continue
        print(f"  OK: {name}")
        results.append(ResourceResult(name, True, detail))

    failures = [result for result in results if not result.ok]
    print("\nResumen de recursos")
    for result in results:
        estado = "OK   " if result.ok else "FALLO"
        print(f"  {estado} {result.name}: {result.detail}")
    if failures:
        print(
            f"\n{len(results) - len(failures)} recurso(s) correcto(s), "
            f"{len(failures)} con fallo(s)."
        )
        print(
            "Corrige la causa y repite el mismo comando: los recursos ya "
            "instalados se saltan (la instalación es idempotente)."
        )
        return 1
    print(f"\nListo: {len(results)} recurso(s) correcto(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
