# syntax=docker/dockerfile:1
#
# Imagen del Anotador de ADN bacteriano para terceros (Linux, macOS y Windows).
#
# El CONTEXTO DE BUILD es la RAÍZ del repositorio (dna_poc/), no webapp/:
#   docker build -f webapp/Dockerfile -t bacterial-dna-annotator:1.6.1 .
#   docker compose up --build
#
# La imagen copia el árbol de scripts COMPLETO porque muchas capas de la GUI los
# invocan por subprocess (membrane, complexes, regulation, sigma, ghost, …).
# Los datos del proyecto (catálogo, Swiss-Prot, Rhea, ORCA) y las salidas NO se
# empaquetan: se montan como volúmenes en /app/data y /app/out_fl.
FROM python:3.10-slim-bookworm

LABEL org.opencontainers.image.title="Bacterial DNA Annotator" \
      org.opencontainers.image.description="Anotador de ADN bacteriano: GUI Streamlit y capas de anotación en CPU" \
      org.opencontainers.image.licenses="GPL-3.0" \
      org.opencontainers.image.source="https://github.com/Krim10000/Bacterial-DNA-Annotator"

ENV DEBIAN_FRONTEND=noninteractive \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PYTHONUNBUFFERED=1

# Herramientas del sistema en una sola capa, con limpieza de listas apt.
#
#   infernal        -> cmsearch (ncRNA/rRNA con paneles Rfam)
#   hmmer           -> hmmscan/hmmpress (paneles Pfam de dominios y membrana)
#   diamond-aligner -> búsqueda de homología contra Swiss-Prot
#   ncbi-blast+     -> blastp (capas que lo requieren)
#   curl            -> HEALTHCHECK y descargas
#   ca-certificates -> HTTPS de pip y setup_data
#   procps          -> ps/top dentro del contenedor (diagnóstico)
#
# barrnap y tRNAscan-SE no están empaquetados en todas las bases Debian: se
# intentan por separado y, si faltan, el build NO se rompe; la app desactiva las
# capas que los necesitan.
RUN set -eux; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
        infernal \
        hmmer \
        diamond-aligner \
        ncbi-blast+ \
        curl \
        ca-certificates \
        procps; \
    for pkg in barrnap trnascan-se; do \
        if apt-get install -y --no-install-recommends "$pkg" > /dev/null 2>&1; then \
            echo "[docker] $pkg instalado"; \
        else \
            echo "[docker] AVISO: $pkg no está empaquetado en esta base; se omite (la app desactiva esa capa)"; \
        fi; \
    done; \
    rm -rf /var/lib/apt/lists/*

WORKDIR /app

# Dependencias de Python de la GUI y de las capas CPU (requirements-annotator).
# requirements.txt (pipeline completo: ViennaRNA, ESM/GPU, enzymm, pyjess) se
# copia solo como referencia; la imagen de terceros no lo instala.
COPY requirements-annotator.txt requirements.txt ./
RUN python -m pip install --no-cache-dir --upgrade pip \
 && python -m pip install --no-cache-dir -r requirements-annotator.txt

# Código y recursos. Todo queda en /app para que `webapp/app.py` calcule
# PROJECT = /app igual que en una instalación local.
COPY .streamlit/ ./.streamlit/
COPY webapp/ ./webapp/
COPY modules/ ./modules/
COPY scripts/ ./scripts/
# VERSION lo muestra el entrypoint; install.sh y pyproject.toml son marcadores
# que usa `webapp.doctor` para verificar que la raíz del proyecto está completa
# (en la imagen no se ejecuta install.sh).
COPY VERSION install.sh pyproject.toml ./
COPY docker/entrypoint.sh /usr/local/bin/dna-entrypoint

# Verificación de build: compila el bytecode (detecta errores de sintaxis/import
# rotos en la instalación) y deja el entrypoint ejecutable.
RUN chmod +x /usr/local/bin/dna-entrypoint \
 && python -m compileall -q webapp modules

# Rutas por defecto dentro del contenedor (se pueden pisar con -e).
ENV DNA_DATA_ROOT=/app/data \
    DNA_OUT_ROOT=/app/out_fl

VOLUME ["/app/data", "/app/out_fl"]

EXPOSE 8501

# Streamlit expone /_stcore/health en cuanto termina de arrancar.
HEALTHCHECK --interval=30s --timeout=5s --start-period=40s --retries=3 \
    CMD curl -fsS http://localhost:8501/_stcore/health || exit 1

# El entrypoint instala los paneles incluidos, avisa de lo que falta y arranca
# Streamlit. Si se le pasan argumentos (`docker compose run --rm annotator
# python -m webapp.doctor`), los ejecuta tal cual en lugar del arranque normal.
ENTRYPOINT ["/usr/local/bin/dna-entrypoint"]
