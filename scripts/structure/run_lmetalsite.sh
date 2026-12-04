#!/usr/bin/env bash
# Lanzador de LMetalSite local (CPU) para el proyecto DNA_TOKEN_BAC.
#
#   scripts/structure/run_lmetalsite.sh --setup            # crea/repara el entorno
#   scripts/structure/run_lmetalsite.sh --fasta x.fa --out out/
#   scripts/structure/run_lmetalsite.sh --probe            # prueba de humo (2 secuencias)
#   scripts/structure/run_lmetalsite.sh --download-model   # baja ProtT5-XL (~11,3 GB)
#   scripts/structure/run_lmetalsite.sh --bootstrap        # completo: código + entorno + pesos
#
# El entorno vive en .scratch/venvs/lmetalsite (Python 3.8 + torch 1.7.1 +
# transformers 4.17, las versiones del repo oficial). Los pesos ProtT5-XL están
# en .scratch/models/Prot-T5-XL-U50. `--bootstrap` clona el repo LMetalSite,
# crea el entorno py3.8 y descarga los pesos (avisa de ~11,3 GB).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
VENV="$ROOT/.scratch/venvs/lmetalsite"
PY38_DIR="$ROOT/.scratch/uv-python"
CACHE="$ROOT/.scratch/uv-cache"
PREDICT="$ROOT/scripts/structure/29_lmetalsite_predict.py"
WEIGHTS="$ROOT/.scratch/models/Prot-T5-XL-U50"
VENDOR="$ROOT/.scratch/vendor/lmetalsite"
MODEL_URL="https://huggingface.co/Rostlab/prot_t5_xl_uniref50"
LMETALSITE_URL="https://github.com/biomed-AI/LMetalSite"
export UV_CACHE_DIR="$CACHE" UV_PYTHON_INSTALL_DIR="$PY38_DIR"

usage() {
  sed -n '2,12p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

setup() {
  command -v uv >/dev/null || { echo "falta uv (https://docs.astral.sh/uv/)"; exit 1; }
  echo "[lmetalsite] instalando Python 3.8 en $PY38_DIR"
  uv python install 3.8 >/dev/null
  local py38
  py38="$(ls -d "$PY38_DIR"/cpython-3.8-*/bin/python3.8 2>/dev/null | head -1)"
  [ -n "$py38" ] || { echo "no encuentro python3.8 tras la instalación"; exit 1; }
  "$py38" -V
  echo "[lmetalsite] creando venv en $VENV"
  uv venv "$VENV" --python "$py38" --no-project >/dev/null
  echo "[lmetalsite] instalando dependencias (torch 1.7.1, ~740 MB la primera vez)"
  uv pip install --python "$VENV/bin/python" \
    "torch==1.7.1" "transformers==4.17.0" "tokenizers==0.11.6" \
    "numpy==1.19.5" "pandas==1.3.5" "sentencepiece==0.1.96" \
    "protobuf==3.20.3" "huggingface-hub==0.4.0" tqdm
  if [ ! -d "$WEIGHTS" ]; then
    cat >&2 <<EOF
[AVISO] faltan los pesos ProtT5-XL en $WEIGHTS
  Descárgalos de: $MODEL_URL  (~11,3 GB; ~5,3 GB de descarga)
  Código oficial:  $LMETALSITE_URL  (CC BY-NC-ND 4.0; no redistribuir)
  Guía: docs/LMETALSITE.md · o usa: $0 --download-model
EOF
  fi
  echo "[lmetalsite] entorno listo"
}

check() {
  local py="$VENV/bin/python"
  if [ ! -x "$py" ]; then
    echo "El entorno no existe. Ejecuta: $0 --setup" >&2
    exit 2
  fi
  if ! "$py" -c "import torch, transformers" 2>/dev/null; then
    echo "El entorno está roto (no importa torch/transformers). Prueba: $0 --setup" >&2
    exit 2
  fi
  [ -d "$WEIGHTS" ] || {
    echo "Faltan los pesos en $WEIGHTS" >&2
    echo "  Descarga: $MODEL_URL (~11,3 GB)" >&2
    echo "  Guía:    docs/LMETALSITE.md · o $0 --download-model" >&2
    exit 2
  }
}

download_model() {
  mkdir -p "$WEIGHTS"
  if [ -f "$WEIGHTS/pytorch_model.bin" ]; then
    echo "[lmetalsite] pesos ya presentes en $WEIGHTS"
    return 0
  fi
  if command -v huggingface-cli >/dev/null 2>&1; then
    echo "[lmetalsite] descargando ProtT5-XL en $WEIGHTS (~11,3 GB)…"
    huggingface-cli download Rostlab/prot_t5_xl_uniref50 \
      --local-dir "$WEIGHTS" || return 2
    echo "[lmetalsite] pesos listos en $WEIGHTS"
    return 0
  fi
  if command -v curl >/dev/null 2>&1; then
    echo "[lmetalsite] descargando ProtT5-XL con curl (~11,3 GB)…"
    local url="https://huggingface.co/Rostlab/prot_t5_xl_uniref50/resolve/main"
    for file in config.json spiece.model pytorch_model.bin \
                special_tokens_map.json tokenizer_config.json; do
      echo "  → $file"
      curl -L --fail --retry 3 --continue-at - \
        -o "$WEIGHTS/$file" "$url/$file" || return 2
    done
    echo "[lmetalsite] pesos listos en $WEIGHTS"
    return 0
  fi
  cat >&2 <<EOF
No encuentro huggingface-cli ni curl. Descarga ProtT5-XL desde:
  $MODEL_URL
y guarda config.json, spiece.model, pytorch_model.bin y tokenizer_config.json
en: $WEIGHTS
Código LMetalSite: $LMETALSITE_URL (CC BY-NC-ND 4.0)
Guía: docs/LMETALSITE.md
EOF
  return 2
}

bootstrap() {
  echo "[lmetalsite] bootstrap: código + entorno + pesos (~11,3 GB)"
  if [ -d "$VENDOR" ]; then
    echo "[lmetalsite] repo oficial ya presente en $VENDOR"
  else
    command -v git >/dev/null || { echo "falta git para clonar $LMETALSITE_URL"; exit 1; }
    mkdir -p "$(dirname "$VENDOR")"
    echo "[lmetalsite] clonando $LMETALSITE_URL"
    git clone --depth 1 "$LMETALSITE_URL" "$VENDOR" || exit 1
  fi
  download_model || exit 1
  setup
  check
  echo "[lmetalsite] listo. Prueba de humo (2 secuencias):"
  echo "  $0 --probe"
}

FASTA=""; OUT=""; THREADS="${LMETALSITE_THREADS:-2}"; MODE="run"
while [ $# -gt 0 ]; do
  case "$1" in
    --setup) MODE="setup"; shift ;;
    --probe) MODE="probe"; shift ;;
    --download-model) MODE="download"; shift ;;
    --bootstrap) MODE="bootstrap"; shift ;;
    --fasta) FASTA="$2"; shift 2 ;;
    --out) OUT="$2"; shift 2 ;;
    --threads) THREADS="$2"; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    *) echo "opción desconocida: $1" >&2; usage; exit 1 ;;
  esac
done

if [ "$MODE" = "setup" ]; then setup; exit 0; fi
if [ "$MODE" = "bootstrap" ]; then
  bootstrap
  exit 0
fi
if [ "$MODE" = "download" ]; then
  if [ -d "$WEIGHTS" ] && [ -f "$WEIGHTS/config.json" ]; then
    echo "[lmetalsite] pesos ya presentes en $WEIGHTS"
  else
    download_model
  fi
  exit 0
fi
check

if [ "$MODE" = "probe" ]; then
  FASTA="$ROOT/.scratch/lmetalsite_probe.fa"
  OUT="$ROOT/.scratch/lmetalsite_probe_out"
  head -4 "$ROOT/.scratch/metal_new/new45.fa" > "$FASTA" 2>/dev/null || {
    python3 - "$FASTA" <<'PY'
import sys
open(sys.argv[1],"w").write(">probe1\nMKRISTTITTTITITTGNGAGWDEQLAAVQQLLEQHAEQH\n")
PY
  }
fi

if [ -z "$FASTA" ] || [ -z "$OUT" ]; then
  echo "Faltan --fasta y/o --out (o usa --probe)" >&2
  usage; exit 1
fi

mkdir -p "$OUT"
echo "[lmetalsite] $(grep -c '^>' "$FASTA" || true) secuencias · hilos $THREADS · salida $OUT"
nice -n 10 "$VENV/bin/python" "$PREDICT" \
  --fasta "$FASTA" --out "$OUT" --threads "$THREADS"
echo "[lmetalsite] listo. Predicciones en $OUT/*_predictions.csv"
