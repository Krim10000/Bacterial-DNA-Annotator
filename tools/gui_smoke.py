"""Prueba de humo de la GUI con Playwright (manual y CI).

Uso:
    pip install playwright
    playwright install chromium
    python tools/gui_smoke.py http://127.0.0.1:8501

Comprueba la GUI rediseñada (Fase 0/1):

- que la app carga y muestra la cabecera y el menú de 7 secciones,
- que el idioma cambia a inglés y chino,
- que Inicio muestra las tarjetas de tarea,
- que el wizard de Anotar renderiza,
- que la página de Estado carga,
- que la vista de Módulos (Avanzado) y el navegador demo siguen funcionando.

Guarda capturas en ``.scratch/gui_smoke/``. Si Playwright no está instalado,
termina con un mensaje claro (no es un fallo del producto).
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

try:
    from playwright.sync_api import sync_playwright
except ImportError:
    print("Falta Playwright: pip install playwright && playwright install chromium")
    raise SystemExit(0)

URL = sys.argv[1] if len(sys.argv) > 1 else "http://127.0.0.1:8501"
OUT = Path(__file__).resolve().parents[1] / ".scratch" / "gui_smoke"
OUT.mkdir(parents=True, exist_ok=True)


def _wait(page, text: str, timeout: int = 120_000) -> None:
    page.wait_for_selector(f"text={text}", timeout=timeout)


def main() -> int:
    errors: list[str] = []
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": 1500, "height": 1100})
        page.on("pageerror", lambda exc: errors.append(str(exc)))

        # 1) Inicio en español: cabecera, menú de secciones y tarjetas.
        page.goto(f"{URL}/?lang=es", wait_until="domcontentloaded")
        _wait(page, "Anotador de ADN bacteriano")
        _wait(page, "Navegación")
        for section in ("Inicio", "Empezar", "Mi genoma", "Descubrir",
                        "Resultados", "Sistema"):
            _wait(page, section, timeout=60_000)
        _wait(page, "Anotar FASTA")
        time.sleep(3)
        page.screenshot(path=str(OUT / "01_es_inicio.png"), full_page=True)

        # 2) Idioma: inglés y chino (la etiqueta del selector se traduce).
        page.goto(f"{URL}/?lang=en", wait_until="domcontentloaded")
        _wait(page, "Language")
        time.sleep(2)
        page.screenshot(path=str(OUT / "02_en.png"))
        page.goto(f"{URL}/?lang=zh", wait_until="domcontentloaded")
        _wait(page, "语言")
        time.sleep(2)
        page.screenshot(path=str(OUT / "03_zh.png"))

        # 3) Wizard de anotación (paso 1).
        page.goto(f"{URL}/?lang=es&modo=anotar", wait_until="domcontentloaded")
        _wait(page, "Origen del FASTA")
        _wait(page, "Continuar")
        page.screenshot(path=str(OUT / "04_wizard.png"), full_page=True)

        # 4) Estado de la instalación.
        page.goto(f"{URL}/?lang=es&modo=estado", wait_until="domcontentloaded")
        _wait(page, "Estado del sistema")
        _wait(page, "Diagnóstico por categoría")
        page.screenshot(path=str(OUT / "05_estado.png"), full_page=True)

        # 4b) Fase 3: catálogo, comparación y descargas unificadas.
        page.goto(f"{URL}/?lang=es&modo=catalogo", wait_until="domcontentloaded")
        _wait(page, "Explorar el catálogo")
        _wait(page, "Comparar genomas")
        page.screenshot(path=str(OUT / "08_catalogo.png"), full_page=True)
        page.goto(f"{URL}/?lang=es&modo=descargas", wait_until="domcontentloaded")
        _wait(page, "Resultados del proyecto")
        page.screenshot(path=str(OUT / "09_descargas.png"), full_page=True)
        # Los modos antiguos se redirigen a las páginas consolidadas.
        page.goto(f"{URL}/?lang=es&modo=referencias", wait_until="domcontentloaded")
        _wait(page, "Genomas de referencia")
        page.goto(f"{URL}/?lang=es&modo=reportes", wait_until="domcontentloaded")
        _wait(page, "Resultados del proyecto")

        # 5) Avanzado → Módulos (sigue existiendo, redirigido).
        page.goto(f"{URL}/?lang=es&modo=modulos", wait_until="domcontentloaded")
        _wait(page, "Estado de todos los módulos")
        page.screenshot(path=str(OUT / "06_modules.png"))

        # 6) Navegador con la demo incluida (enlace histórico ?genoma=demo).
        page.goto(f"{URL}/?modo=navegador&genoma=demo",
                  wait_until="domcontentloaded")
        page.wait_for_selector("iframe", timeout=120_000)
        time.sleep(4)
        frames = [f for f in page.frames if f.locator("[data-kind=gene]").count()]
        if frames:
            frame = frames[0]
            n = frame.locator("[data-kind=gene]").count()
            frame.locator("[data-kind=gene] rect").first.click(force=True)
            time.sleep(5)
            body = page.inner_text("body")
            page.screenshot(path=str(OUT / "07_demo_click.png"))
            print(f"demo: {n} genes; ficha={'Has hecho clic' in body}")
        else:
            errors.append("el navegador demo no dibujó genes")

        browser.close()

    if errors:
        print("ERRORES:")
        for e in errors[:10]:
            print(" -", e)
        return 1
    print(f"OK. Capturas en {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
