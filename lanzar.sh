#!/usr/bin/env bash
# lanzar.sh — abre la interfaz web del proyecto con doble clic.
#
# Supone que el entorno ya está instalado con `bash install.sh` (o --full).
# Resuelve los tropiezos habituales de un primer arranque:
#   · si no hay entorno virtual, explica cómo crearlo y NO lo inventa
#   · si Streamlit no importa, intenta instalar las dependencias y si falla
#     muestra el comando exacto para arreglarlo
#   · si el puerto 8501 está ocupado, busca el siguiente libre
#   · si la app ya está corriendo, solo abre el navegador
#   · si algo falla, muestra el motivo y NO cierra la ventana
#
# No instala herramientas del sistema (apt): eso lo hace
# `bash install.sh --with-tools`.
#
# Uso:  doble clic, o `bash lanzar.sh`
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT" || { echo "No encuentro el directorio del proyecto"; read -rp "Enter para cerrar…"; exit 1; }

say() { printf '\n\033[1m%s\033[0m\n' "$*"; }
pause() { read -rp "Pulsa Enter para cerrar…" _ || true; }

open_browser() {
  local url=$1
  for cmd in xdg-open open sensible-browser x-www-browser; do
    command -v "$cmd" >/dev/null 2>&1 && { "$cmd" "$url" >/dev/null 2>&1 & return 0; }
  done
  say "Abre esta dirección en tu navegador: $url"
}

say "Anotador de ADN bacteriano"
echo "Proyecto: $ROOT"

# ---------------------------------------------------------------- intérprete
PY="$ROOT/.venv/bin/python"
REQ="$ROOT/requirements-annotator.txt"
[ -f "$REQ" ] || REQ="$ROOT/requirements.txt"

if [ ! -x "$PY" ]; then
  echo "No hay entorno virtual (.venv). Instálalo primero con:"
  echo
  echo "    bash install.sh                 # entorno + lanzador del menú"
  echo "    bash install.sh --full          # + herramientas, datos y paneles"
  echo
  echo "o, manualmente:"
  echo "    python3 -m venv .venv && .venv/bin/pip install -r \"$REQ\""
  pause
  exit 1
fi

if ! "$PY" -c "import streamlit" 2>/dev/null; then
  echo "Falta Streamlit; intentando instalar las dependencias…"
  if ! "$PY" -m pip install --quiet -r "$REQ"; then
    say "No se pudieron instalar las dependencias (¿sin red o falta pip?)."
    echo "Arréglalo con:"
    echo
    echo "    bash install.sh                 # rehace el entorno virtual"
    echo "    \"$PY\" -m pip install -r \"$REQ\""
    pause
    exit 1
  fi
  if ! "$PY" -c "import streamlit" 2>/dev/null; then
    say "Streamlit sigue sin importar."
    echo "Prueba a rehacer el entorno con 'bash install.sh' o instala a mano:"
    echo "    \"$PY\" -m pip install -r \"$REQ\""
    pause
    exit 1
  fi
fi

# -------------------------------------------------------------- puerto libre
PORT=8501
if curl -s -m 2 -o /dev/null "http://127.0.0.1:${PORT}/" 2>/dev/null; then
  say "La interfaz ya está corriendo en http://127.0.0.1:${PORT}"
  open_browser "http://127.0.0.1:${PORT}"
  exit 0
fi
for p in 8501 8502 8503 8504 8505 8506 8507 8508; do
  if ! (echo > "/dev/tcp/127.0.0.1/$p") >/dev/null 2>&1; then PORT=$p; break; fi
done

URL="http://127.0.0.1:${PORT}"
LOG="$ROOT/logs/gui.log"
mkdir -p logs

say "Arrancando en ${URL}"
"$PY" -m streamlit run webapp/app.py \
  --server.headless true --server.port "$PORT" \
  --browser.gatherUsageStats false > "$LOG" 2>&1 &
GUI_PID=$!

# esperar a que responda (máximo 40 s)
for _ in $(seq 1 40); do
  sleep 1
  if curl -s -m 1 -o /dev/null "$URL" 2>/dev/null; then
    open_browser "$URL"
    say "Listo: ${URL}   (cierra esta ventana para detener la app)"
    wait "$GUI_PID"
    exit 0
  fi
  if ! kill -0 "$GUI_PID" 2>/dev/null; then break; fi
done

echo "ERROR: la interfaz no respondió. Últimas líneas del registro:"
tail -20 "$LOG" 2>/dev/null
echo
echo "Si es la primera vez, ejecuta 'bash install.sh' para comprobar el entorno."
pause
kill "$GUI_PID" 2>/dev/null
exit 1
