"""Aceptación de términos y descarga de bases externas con licencia.

Las bases académicas no se pueden redistribuir, pero sí descargar en el equipo
del usuario. Este módulo implementa el flujo legal mínimo:

1. La GUI muestra un resumen y el enlace a los términos oficiales.
2. El usuario marca explícitamente «he leído y acepto».
3. Se guarda un **registro local** con fecha, versión del texto aceptado y hash
   (``<out_root>/licenses/acceptances.json``); si el texto cambia, hay que
   volver a aceptar.
4. Solo entonces se lanza la descarga (script/API) o se abre el portal si la
   base no ofrece descarga automatizable.

No hay credenciales ni cuentas compartidas: el registro/uso es del usuario.
"""
from __future__ import annotations

import hashlib
import json
import sys
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

PROJECT_ROOT = Path(__file__).resolve().parents[1]

SOURCE_ACCEPT_FILE = "licenses/acceptances.json"


@dataclass(frozen=True)
class Source:
    """Una base externa con condiciones de uso."""

    id: str
    name: str
    license: str
    terms_url: str
    summary: str
    script: tuple[str, ...] = ()
    portal_url: str = ""
    note: str = ""
    scope: str = ""
    downloads: str = ""

    @property
    def automated(self) -> bool:
        return bool(self.script)

    def command(self) -> tuple[str, ...]:
        """Comando a ejecutar en la terminal (o vacío si solo portal)."""
        return tuple(
            sys.executable if part == "python" else part for part in self.script)

    def text_hash(self) -> str:
        text = "|".join((self.id, self.license, self.terms_url, self.summary))
        return hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


#: Bases que requieren aceptar condiciones. Orden = orden en la GUI.
SOURCES: tuple[Source, ...] = (
    Source(
        id="regulondb",
        name="RegulonDB",
        license="Académico / no comercial",
        terms_url="https://regulondb.ccg.unam.mx/",
        summary=("Base curada de regulación de E. coli K-12. Uso académico o no "
                 "comercial; no redistribuir. Las descargas por GraphQL se "
                 "guarda en `data/regulondb/` y salen de git."),
        script=("python", "scripts/validation/regulondb_gt.py", "--fetch"),
        note="Descarga GraphQL; puede tardar varios minutos.",
        scope=("Solo E. coli K-12: gold de operones/TUs/promotores/TF para "
               "validar las capas L2/L3 y PWMs de referencia. No se aplica a "
               "una especie nueva subida por el usuario."),
        downloads=("GT de K-12 (operones, TUs, promotores, TFs y manifiesto); "
                   "no descarga la base RegulonDB completa."),
    ),
    Source(
        id="kegg",
        name="KEGG",
        license="Suscripción; sin redistribución",
        terms_url="https://www.kegg.jp/kegg/legal.html",
        summary=("Catálogo de rutas y reacciones. El acceso a la API y el uso "
                 "están sujetos a la licencia de KEGG; no se puede "
                 "redistribuir. Se guarda en `data/kegg/`."),
        script=("python", "-m", "webapp.fetch_kegg", "--data-root", "data"),
        note="Descarga el catálogo (~194 rutas).",
        scope=("Catálogo: rutas y reacciones KEGG para etiquetas, targets y "
               "metabolismo de los genomas del catálogo. No anota una especie "
               "nueva."),
        downloads=("`data/kegg/pathway_reactions.tsv` (~194 rutas + mapeo "
                   "Rhea); no descarga genomas ni la base KEGG completa."),
    ),
    Source(
        id="bsgatlas",
        name="BSGatlas (incluye DBTBS)",
        license="Abierto; cita BSGatlas",
        terms_url="https://rth.dk/resources/bsgatlas/download.php",
        summary=("Anotación integrada de B. subtilis 168 (incluye DBTBS, "
                 "SubtiWiki, BsubCyc…). Descarga GFF3 sin registro; cita el "
                 "artículo y la versión. Se guarda en `data/dbtbs/`."),
        script=("python", "scripts/validation/fetch_bsgatlas.py"),
        note="Alternativa abierta a la descarga con registro de DBTBS.",
        scope=("Solo B. subtilis 168: segunda especie curada para validar "
               "operones, TSS y terminadores. No se usa para una especie nueva."),
        downloads=("GFF3 v1.1 + genoma + GT de operones/TSS/terminadores en "
                   "`data/dbtbs/`."),
    ),
    Source(
        id="string",
        name="STRING",
        license="Acuerdo académico",
        terms_url="https://string-db.org/cgi/access.pl",
        summary=("Scores de asociación funcional por pares. El uso académico "
                 "requiere aceptar los términos de STRING; no redistribuir en "
                 "bloque. Se cachea en `data/operon_finder/`."),
        script=("python", "scripts/regulation/fetch_string.py"),
        note="Descarga por API para pares adyacentes de K-12.",
        scope=("Modelo de operones: scores de asociación funcional de pares "
               "adyacentes de K-12 como feature. No consulta una especie nueva."),
        downloads=("Scores de pares adyacentes de K-12 "
                   "(`data/operon_finder/string_scores.tsv`); no la red STRING "
                   "completa."),
    ),
    Source(
        id="prodoric",
        name="PRODORIC",
        license="Académico; consultar términos",
        terms_url="https://www.prodoric.de/",
        summary=("Matrices y sitios de unión procariotas. Uso académico; revisa "
                 "las condiciones del portal. Se guarda en "
                 "`data/regulatory/external/prodoric/`."),
        script=("python", "scripts/regulatory/01_fetch_prodoric.py"),
        scope=("Catálogo: matrices y sitios de unión de TF mapeados por "
               "taxonomía a las especies del catálogo."),
        downloads=("Matrices/sitios PRODORIC + resumen de mapeo en "
                   "`data/regulatory/external/prodoric/`; no genomas."),
    ),
    Source(
        id="dbtbs",
        name="DBTBS",
        license="Registro previo; académico",
        terms_url="https://dbtbs.hgc.jp/download.html",
        summary=("La descarga oficial exige un formulario con nombre, email, "
                 "institución y propósito. Este proyecto usa las **tablas "
                 "públicas** (`promtable.html`/`tfactable.html`) y no rellena "
                 "formularios con datos inventados. Si usas el formulario "
                 "oficial, el registro es tuyo."),
        script=("python", "scripts/validation/fetch_dbtbs_tables.py"),
        note="Tablas públicas; para el formulario oficial abre el portal.",
        portal_url="https://dbtbs.hgc.jp/",
        scope=("Solo B. subtilis: gold de operones y sitios TF para validar. "
               "El formulario oficial con registro no se automatiza; se usan "
               "sus tablas públicas."),
        downloads=("Tablas públicas `promtable.html`/`tfactable.html` en "
                   "`data/dbtbs/`; no el XML que exige registro."),
    ),
    Source(
        id="batter",
        name="BATTER-TPE",
        license="Sin licencia declarada",
        terms_url="https://github.com/lulab/BATTER",
        summary=("Modelo de terminadores. El repositorio no declara licencia: "
                 "los derechos quedan reservados. Solo se descarga en tu equipo "
                 "para uso interno; no se redistribuye. Se guarda en "
                 "`data/terminators/batter/`."),
        script=("python", "scripts/regulation/fetch_batter.py"),
        note="Descarga pesos; puede requerir torch antiguo.",
        scope=("Detector alternativo de terminadores para evaluación en K-12. "
               "No se usa por defecto en el catálogo ni en una especie nueva."),
        downloads=("Pesos BATTER-TPE en `data/terminators/batter/`; no datos "
                   "de entrenamiento completos."),
    ),
    Source(
        id="doric",
        name="DoriC",
        license="Académico; licencia no explícita",
        terms_url="http://tubic.tju.edu.cn/doric/",
        summary=("Verdad curada de oriC. Descarga manual desde el portal "
                 "(CSV/TXT); se coloca en `data/doric/`. Uso académico."),
        portal_url="http://tubic.tju.edu.cn/doric/",
        note="Sin fetcher automático: descarga manual desde el portal.",
        scope=("Ground truth de oriC para los 400 genomas del catálogo "
               "(validación/benchmark). No predice oriC de una especie nueva."),
        downloads=("Manual: CSV/TXT de DoriC desde el portal; la app solo lo "
                   "cruzará si está en `data/doric/`."),
    ),
    Source(
        id="regprecise",
        name="RegPrecise",
        license="Académico; consultar términos",
        terms_url="https://regprecise.lbl.gov/",
        summary=("Regulones curados de bacterias. Descarga manual desde el "
                 "portal; se guarda en `data/` tras revisar los términos."),
        portal_url="https://regprecise.lbl.gov/",
        note="Sin fetcher automático: descarga manual desde el portal.",
        scope=("Efectores curados de genomas de referencia/catálogo. No infiere "
               "efectores para una especie nueva."),
        downloads=("Manual: páginas `genome.jsp` (tabla derivada local); no hay "
                   "API pública."),
    ),
)

_BY_ID = {source.id: source for source in SOURCES}


def source(source_id: str) -> Source | None:
    return _BY_ID.get(str(source_id or "").strip())


def acceptances_path(out_root: str | Path) -> Path:
    return Path(out_root) / SOURCE_ACCEPT_FILE


def load_acceptances(out_root: str | Path) -> dict[str, dict[str, Any]]:
    path = acceptances_path(out_root)
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def accepted(source: Source | str, out_root: str | Path) -> bool:
    item = source if isinstance(source, Source) else globals()["source"](source)
    if item is None:
        return False
    record = load_acceptances(out_root).get(item.id)
    return bool(record and record.get("text_hash") == item.text_hash())


def record_acceptance(source: Source | str, out_root: str | Path,
                      *, user: str = "") -> dict[str, Any]:
    """Guarda la aceptación con fecha, hash del texto y términos."""
    item = source if isinstance(source, Source) else globals()["source"](source)
    if item is None:
        raise ValueError(f"fuente desconocida: {source!r}")
    records = load_acceptances(out_root)
    record = {
        "source_id": item.id,
        "name": item.name,
        "license": item.license,
        "terms_url": item.terms_url,
        "summary": item.summary,
        "text_hash": item.text_hash(),
        "accepted_at": datetime.now(timezone.utc).isoformat(),
        "user": str(user or ""),
    }
    records[item.id] = record
    path = acceptances_path(out_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(records, ensure_ascii=False, indent=2),
                   encoding="utf-8")
    tmp.replace(path)
    return record


def acceptance_rows(out_root: str | Path) -> list[dict[str, Any]]:
    records = load_acceptances(out_root)
    return [records[key] for key in sorted(records)]


def as_dict(source_value: Source) -> dict[str, Any]:
    return asdict(source_value)


__all__ = ["SOURCE_ACCEPT_FILE", "SOURCES", "Source", "acceptance_rows",
           "accepted", "acceptances_path", "as_dict", "load_acceptances",
           "record_acceptance", "source"]
