"""Estado de los predictores alostéricos web (AlloSite / AlloPred).

No envía estructuras: solo comprueba si el endpoint responde y clasifica el
tipo de acceso. Sirve para que informes y GUI distingan «catalogado» de
«ejecutable», igual que ``profunc_adapter.py``.

Hallazgos 2026-11-27 (verificación HTTP):

- AlloPred: el servidor redirige a una ruta que devuelve 404; se considera
  retirado/no operativo.
- AlloSite (AlloSitePro 2.0): el servidor responde 200, pero es una aplicación
  ExtJS con formulario web y sin API pública documentada. No se automatiza el
  envío de estructuras.
- PASSer: API documentada (``https://passer.smu.edu/api``) con carga de PDB y
  respuesta por pocket. Es la vía que usa ``118_pocket_allosteric_passer.py``.

Este módulo **no** decide función: solo disponibilidad.
"""
from __future__ import annotations

import urllib.error
import urllib.request
from dataclasses import dataclass

ALLOSITE_URL = "https://mdl.shsmu.edu.cn/AST/"
ALLOPRED_URL = "https://www.sbg.bio.ic.ac.uk/allopred/"
PASSER_API = "https://passer.smu.edu/api"

#: Estados posibles de un servicio.
STATUS = ("available_api", "web_only", "retired", "unreachable", "unknown")


@dataclass(frozen=True)
class ServiceStatus:
    service: str
    url: str
    status: str
    http_code: int | None
    detail: str = ""

    def as_dict(self) -> dict:
        return {
            "service": self.service,
            "url": self.url,
            "status": self.status,
            "http_code": self.http_code,
            "detail": self.detail,
        }


def classify_response(service: str, status_code: int | None, body: str = "",
                      error: str = "") -> ServiceStatus:
    """Clasifica una respuesta HTTP en un estado de disponibilidad (puro).

    No interpreta el HTML como instrucciones; solo busca señales de retiro
    (``404``, ``retired``, ``no longer available``).
    """
    url = {"allosite": ALLOSITE_URL, "allopred": ALLOPRED_URL,
           "passer": PASSER_API}.get(service, "")
    text = str(body or "").lower()
    if error:
        return ServiceStatus(service, url, "unreachable", status_code, error)
    if status_code == 404 or "no longer available" in text or "retired" in text:
        return ServiceStatus(service, url, "retired", status_code,
                             "endpoint retirado")
    if service == "passer" and status_code == 200:
        return ServiceStatus(service, url, "available_api", status_code,
                             "API documentada (POST /api)")
    if status_code == 200:
        if service == "allosite":
            return ServiceStatus(service, url, "web_only", status_code,
                                 "ExtJS con formulario web; sin API pública")
        return ServiceStatus(service, url, "web_only", status_code,
                             "servicio web sin API documentada")
    return ServiceStatus(service, url, "unknown", status_code, "respuesta no clasificada")


def _probe(url: str, timeout: int = 15) -> tuple[int | None, str, str]:
    request = urllib.request.Request(
        url, method="GET", headers={"User-Agent": "dna-poc/1.0 (availability check)"})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            body = response.read(4000).decode("utf-8", errors="replace")
            return int(response.status), body, ""
    except urllib.error.HTTPError as exc:
        try:
            body = exc.read(2000).decode("utf-8", errors="replace")
        except Exception:  # noqa: BLE001
            body = ""
        return int(exc.code), body, ""
    except Exception as exc:  # noqa: BLE001 - red no disponible
        return None, "", f"{type(exc).__name__}: {exc}"


def check_availability(timeout: int = 15) -> dict[str, ServiceStatus]:
    """Comprueba AlloSite, AlloPred y PASSer sin enviar estructuras."""
    out: dict[str, ServiceStatus] = {}
    for name, url in (("allosite", ALLOSITE_URL),
                      ("allopred", ALLOPRED_URL),
                      ("passer", PASSER_API)):
        code, body, error = _probe(url, timeout=timeout)
        out[name] = classify_response(name, code, body, error)
    return out


def _main() -> int:  # pragma: no cover - utilidad de línea de comandos
    import json
    print(json.dumps({k: v.as_dict() for k, v in check_availability().items()},
                     ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(_main())
