"""Catálogo de herramientas, bases de datos y servicios externos.

No ejecuta servicios web. Su función es declarar qué existe, qué está instalado,
qué está integrado y qué falta, para que la GUI y los informes no confundan
"catalogado" con "usado".
"""
from __future__ import annotations

from dataclasses import dataclass, asdict


@dataclass(frozen=True)
class ExternalService:
    key: str
    name: str
    kind: str              # tool | database | webservice | benchmark
    access: str            # local | web | api | mixed
    status: str            # installed | cataloged | not_called | unavailable
    integrated: bool
    url: str
    note: str = ""


SERVICES: tuple[ExternalService, ...] = (
    ExternalService(
        "p2rank", "P2Rank", "tool", "local", "installed", True,
        "https://github.com/rdk/p2rank",
        "F3; pockets y score. No clasifica función.",
    ),
    ExternalService(
        "foldseek", "Foldseek", "tool", "local", "installed", True,
        "https://github.com/steineggerlab/foldseek",
        "F1; homología estructural.",
    ),
    ExternalService(
        "enzymm", "EnzyMM", "tool", "local", "installed", True,
        "https://enzymm.readthedocs.io",
        "F2; matching geométrico de plantillas.",
    ),
    ExternalService(
        "folding_everywhere", "Folding Everywhere / ESMFold1 CPU", "tool",
        "local", "installed", True,
        "https://github.com/lingxusb/folding-everywhere",
        "Plegado local 50–400 aa sin GPU; pesos ESMFold1 del usuario.",
    ),
    ExternalService(
        "mcsa", "M-CSA", "database", "local", "installed", True,
        "https://www.ebi.ac.uk/thornton-srv/m-csa/",
        "Plantillas M-CSA consumidas por EnzyMM; no es una herramienta.",
    ),
    ExternalService(
        "profunc", "ProFunc", "webservice", "web", "unavailable", False,
        "https://bio.tools/profunc",
        "bio.tools mantiene la ficha, pero el endpoint EBI responde 'service retired'. No invocable.",
    ),
    ExternalService(
        "coach", "COACH", "webservice", "web", "cataloged", False,
        "https://bio.tools/coach",
        "Predicción de sitios de unión; candidato para prior ligando/cofactor.",
    ),
    ExternalService(
        "cofactor", "COFACTOR", "webservice", "web", "cataloged", False,
        "https://bio.tools/cofactor",
        "Anotación funcional por estructura; candidato para prior ligando/cofactor.",
    ),
    ExternalService(
        "allosite", "AlloSite", "webservice", "web", "cataloged", False,
        "https://mdl.shsmu.edu.cn/AST/",
        "AlloSitePro 2.0 responde 200, pero es ExtJS sin API pública; no se "
        "automatiza el envío de estructuras.",
    ),
    ExternalService(
        "allopred", "AlloPred", "webservice", "web", "unavailable", False,
        "https://github.com/jgreener64/allopred",
        "Servidor web retirado (404). Código local portado a Python 3 en "
        "tools/allopred_py3; no integrado al scoring.",
    ),
    ExternalService(
        "passer", "PASSer", "webservice", "api", "cataloged", False,
        "https://passer.smu.edu/api",
        "API documentada para prior alostérico; ejecutada por 118 sobre las "
        "estructuras con pocket catalítico. No integrada al scoring.",
    ),
    ExternalService(
        "graphsite", "GraphSite", "tool", "local", "cataloged", False,
        "https://github.com/biomed-AI/GraphSite",
        "Predicción de sitios de unión a ADN; no integrado.",
    ),
    ExternalService(
        "pocketmaster", "PocketMaster", "tool", "local", "cataloged", False,
        "https://www.nature.com/articles/s41598-026-47960-2",
        "Análisis/alineamiento de pockets; no integrado.",
    ),
    ExternalService(
        "pocketmatch", "PocketMatch", "tool", "local", "unavailable", False,
        "https://doi.org/10.1186/1471-2105-9-543",
        "Compila en 64-bit, pero segfault con Sample_pockets; no integrado.",
    ),
    ExternalService(
        "fpocket", "fpocket", "tool", "local", "installed", False,
        "https://github.com/Discngine/fpocket",
        "Instalado y con adaptador de descriptores; no conectado al scoring.",
    ),
)


def get(key: str) -> ExternalService | None:
    return next((s for s in SERVICES if s.key == key), None)


def rows() -> list[dict]:
    return [asdict(s) for s in SERVICES]


def by_status(status: str) -> list[ExternalService]:
    return [s for s in SERVICES if s.status == status]


def integrated_keys() -> set[str]:
    return {s.key for s in SERVICES if s.integrated}
