"""Pruebas offline de los artefactos Docker para terceros.

No necesitan daemon de Docker ni red: validan el Dockerfile, el entrypoint y el
compose que usa `docker compose up --build`. El contexto de build es la RAÍZ del
repositorio (dna_poc/), así que todas las rutas COPY deben existir aquí.

Si hay Docker disponible, el smoke test real se lanza a mano:

    docker build -f webapp/Dockerfile -t dna-annotator:test .
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
DOCKERFILE = ROOT / "webapp" / "Dockerfile"
ENTRYPOINT = ROOT / "docker" / "entrypoint.sh"
COMPOSE = ROOT / "docker-compose.yml"
VERSION_FILE = ROOT / "VERSION"

IMAGE_NAME = "bacterial-dna-annotator"


def _text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def _instructions() -> list[str]:
    """Instrucciones del Dockerfile con continuaciones ``\\`` unidas."""
    text = _text(DOCKERFILE)
    text = re.sub(r"\\\s*\n\s*", " ", text)
    return [
        line.strip()
        for line in text.splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]


def _copy_specs() -> list[tuple[list[str], str]]:
    """Devuelve [(rutas_origen, destino)] de cada instrucción COPY."""
    specs: list[tuple[list[str], str]] = []
    for line in _instructions():
        parts = line.split()
        if not parts or parts[0].upper() != "COPY":
            continue
        args = [part for part in parts[1:] if not part.startswith("--")]
        assert len(args) >= 2, f"COPY sin origen/destino: {line}"
        specs.append((args[:-1], args[-1]))
    return specs


def _copy_sources() -> set[str]:
    return {
        Path(source).as_posix().rstrip("/")
        for sources, _ in _copy_specs()
        for source in sources
    }


def _compose_service() -> dict:
    data = yaml.safe_load(_text(COMPOSE))
    assert isinstance(data, dict), "docker-compose.yml debe ser un mapping YAML"
    return data["services"]["annotator"]


def test_archivos_docker_existen() -> None:
    assert DOCKERFILE.is_file(), "falta webapp/Dockerfile"
    assert ENTRYPOINT.is_file(), "falta docker/entrypoint.sh"
    assert COMPOSE.is_file(), "falta docker-compose.yml"
    assert VERSION_FILE.is_file(), "falta VERSION"


def test_dockerfile_copia_solo_rutas_existentes() -> None:
    specs = _copy_specs()
    assert specs, "el Dockerfile no tiene ninguna instrucción COPY"
    missing = []
    for sources, _dest in specs:
        for source in sources:
            relative = source.rstrip("/")
            if not (ROOT / relative).exists():
                missing.append(relative)
    assert not missing, f"rutas COPY que no existen en el repositorio: {sorted(missing)}"


def test_dockerfile_copia_scripts_completos_y_paneles() -> None:
    sources = _copy_sources()
    # Las capas (membrane, complexes, regulation, sigma, ghost, …) llaman a sus
    # scripts por subprocess: copiar solo scripts/ghost deja la GUI a medias.
    assert "scripts" in sources, "scripts/ debe copiarse completo, no por subcarpetas"
    assert "webapp" in sources
    assert "modules" in sources
    assert (ROOT / "webapp" / "panels" / "manifest.json").is_file()
    # Los paneles incluidos viajan dentro de webapp/ (Pfam/Rfam CC0).
    assert not any(
        Path(source).as_posix().rstrip("/") == "scripts/ghost"
        for source in sources
    ), "no copies solo scripts/ghost"


def test_dockerfile_base_herramientas_y_verificaciones() -> None:
    joined = " ".join(_instructions()).lower()
    assert "from python:3.10-slim-bookworm" in joined
    apt_runs = [line for line in _instructions() if "apt-get install" in line]
    assert apt_runs, "falta la instalación de herramientas del sistema con apt"
    apt = " ".join(apt_runs).lower()
    for package in (
        "infernal",
        "hmmer",
        "diamond-aligner",
        "ncbi-blast+",
        "curl",
        "ca-certificates",
        "procps",
    ):
        assert package in apt, f"falta el paquete apt obligatorio: {package}"
    # barrnap y tRNAscan-SE se intentan de forma resiliente (pueden no existir).
    for optional in ("barrnap", "trnascan-se"):
        assert optional in apt, f"falta el intento opcional de: {optional}"
    assert "requirements-annotator.txt" in joined
    assert "pip install" in joined
    assert "compileall" in joined, "falta la verificación de build con compileall"
    assert "expose 8501" in joined
    assert "_stcore/health" in joined and "healthcheck" in joined
    assert "env dna_data_root=/app/data" in joined
    assert "dna_out_root=/app/out_fl" in joined
    assert "volume" in joined


def test_dockerfile_entrypoint_ejecutable() -> None:
    joined = " ".join(_instructions())
    assert 'ENTRYPOINT ["/usr/local/bin/dna-entrypoint"]' in joined
    assert re.search(
        r"chmod\s+\+x\s+\S*dna-entrypoint", joined
    ), "el Dockerfile debe dar permiso de ejecución al entrypoint"
    mode = ENTRYPOINT.stat().st_mode
    assert mode & 0o111, "docker/entrypoint.sh debe estar ejecutable en el repo"


def test_entrypoint_sintaxis_bash() -> None:
    bash = shutil.which("bash")
    if bash is None:  # pragma: no cover - Windows sin bash
        pytest.skip("bash no está disponible en este entorno")
    result = subprocess.run(
        [bash, "-n", str(ENTRYPOINT)], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stderr


def test_entrypoint_pasos_de_arranque() -> None:
    text = _text(ENTRYPOINT)
    assert text.startswith("#!/usr/bin/env bash")
    assert "set -euo pipefail" in text
    assert "DNA_DATA_ROOT" in text and "DNA_OUT_ROOT" in text
    assert "mkdir -p" in text
    # Paneles incluidos, instalados offline al arrancar. `--only panels` es
    # imprescindible: `--panels` a secas es aditivo en setup_data y arrastraría
    # Swiss-Prot/Rhea/ORCA (~160 MB) en cada arranque.
    assert "setup_data" in text
    assert "--panels" in text
    assert "--only panels" in text, "el arranque no debe descargar datos de red"
    # Descarga opcional de Swiss-Prot/Rhea/ORCA.
    assert "DNA_AUTO_SETUP" in text
    # Diagnóstico tolerante (puede no existir en todas las versiones).
    assert "webapp.doctor" in text
    # Arranque de la GUI.
    assert "streamlit run" in text
    assert "0.0.0.0" in text
    assert "${PORT:-8501}" in text


def test_compose_parsea_y_tag_coincide_con_version() -> None:
    service = _compose_service()
    version = _text(VERSION_FILE).strip()
    image = service["image"]
    assert ":" in image, f"la imagen debe llevar tag: {image}"
    name, tag = image.split(":", 1)
    assert name == IMAGE_NAME
    assert tag == version, f"el tag ({tag}) no coincide con VERSION ({version})"
    assert service["build"]["dockerfile"] == "webapp/Dockerfile"
    assert service["build"]["context"] == "."


def test_compose_volumenes_entorno_y_puerto() -> None:
    service = _compose_service()
    env = service["environment"]
    assert env["DNA_DATA_ROOT"] == "/app/data"
    assert env["DNA_OUT_ROOT"] == "/app/out_fl"
    assert str(env["DNA_AUTO_SETUP"]) == "0"
    volumes = set(service["volumes"])
    assert "./data:/app/data" in volumes
    assert "./out_fl:/app/out_fl" in volumes
    assert "8501:8501" in service["ports"]
    assert service["restart"] == "unless-stopped"
    assert "healthcheck" in service
    assert "_stcore/health" in " ".join(service["healthcheck"]["test"])


@pytest.mark.skipif(
    os.environ.get("DNA_TEST_DOCKER_CONFIG") != "1",
    reason="solo con DNA_TEST_DOCKER_CONFIG=1 (requiere docker compose local)",
)
def test_compose_config_si_hay_docker() -> None:  # pragma: no cover - opcional
    docker = shutil.which("docker")
    if docker is None:
        pytest.skip("docker no está disponible")
    result = subprocess.run(
        [docker, "compose", "config", "--quiet"],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
