"""Adaptador mínimo para ProFunc.

ProFunc es un servicio web asíncrono (PDB + email, resultados en horas).
No se envía nada automáticamente. Este módulo solo verifica disponibilidad y
declara por qué no se puede invocar si el servicio está retirado.

Hallazgo 2026-11-27: el endpoint EBI responde 200 pero el HTML dice
"The service you have requested has been retired and is no longer available."
bio.tools mantiene la ficha, pero eso no implica endpoint operativo.
"""
from __future__ import annotations

import json
import re
import urllib.request
from dataclasses import dataclass

PROFUNC_URL = "https://www.ebi.ac.uk/thornton-srv/databases/profunc/"
BIO_TOOLS_URL = "https://bio.tools/profunc"
_RETIRED = re.compile(r"retired|no longer available", re.I)


@dataclass(frozen=True)
class Availability:
    available: bool
    status: str
    url: str
    detail: str = ""

    def as_dict(self) -> dict:
        return {
            "available": self.available,
            "status": self.status,
            "url": self.url,
            "detail": self.detail,
        }


def check_availability(timeout: int = 15) -> Availability:
    """Comprueba el endpoint. No envía estructuras ni datos."""
    try:
        req = urllib.request.Request(PROFUNC_URL, headers={"User-Agent": "DNA_TOKEN_BAC/profunc-check"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            body = r.read(200_000).decode("utf-8", "replace")
    except Exception as exc:
        return Availability(False, "unreachable", PROFUNC_URL, f"{type(exc).__name__}: {exc}")
    if _RETIRED.search(body):
        return Availability(False, "retired", PROFUNC_URL,
                            "El endpoint responde 200 pero declara servicio retirado.")
    return Availability(True, "available", PROFUNC_URL, "Endpoint responde sin aviso de retiro.")


def cannot_submit_reason() -> str:
    """Razón para no automatizar el envío."""
    a = check_availability()
    if not a.available:
        return f"ProFunc {a.status}: {a.detail}"
    return "ProFunc disponible, pero requiere PDB + email y es asíncrono; no se automatiza."


def main() -> int:
    print(json.dumps(check_availability().as_dict(), indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
