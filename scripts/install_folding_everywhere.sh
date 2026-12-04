#!/usr/bin/env bash
# install_folding_everywhere.sh — ESMFold1 local en CPU (opcional).
#
#   bash scripts/install_folding_everywhere.sh --check
#   bash scripts/install_folding_everywhere.sh --yes
#   bash scripts/install_folding_everywhere.sh --binary-only
#
# Descarga el CLI `fold` (Folding Everywhere, MIT) y los pesos ESMFold1 de
# facebook/esmfold_v1 (~8,4 GB). No se redistribuyen; quedan en .scratch/.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DIR="$ROOT/.scratch/folding-everywhere"
BIN="$DIR/fold"
WEIGHTS="$DIR/weights/pytorch_model.bin"
BIN_URL="https://raw.githubusercontent.com/lingxusb/folding-everywhere/main/dist/linux-x86_64/fold"
BIN_SHA="76af7addeb3608b8644c97cad9af5a7618a455179a1839102d949d899a00f571"
W_URL="https://huggingface.co/facebook/esmfold_v1/resolve/main/pytorch_model.bin"
W_SIZE=8442062570
YES=0; CHECK=0; ONLY=""
for arg in "$@"; do
  case "$arg" in
    --yes) YES=1 ;;
    --check) CHECK=1 ;;
    --binary-only) ONLY="binary" ;;
    --weights-only) ONLY="weights" ;;
    -h|--help)
      sed -n '2,11p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "Opción desconocida: $arg" >&2; exit 1 ;;
  esac
done

if [ "$(uname -s)" != "Linux" ] || [ "$(uname -m)" != "x86_64" ]; then
  echo "Este instalador es para Linux x86_64." >&2
  echo "En macOS/Windows usa los binarios oficiales de Folding Everywhere." >&2
  exit 2
fi

size_of() { [ -f "$1" ] && stat -c '%s' "$1" 2>/dev/null || echo 0; }

check() {
  local ok=1
  if [ ! -x "$BIN" ]; then echo "❌ falta binario: $BIN"; ok=0;
  else echo "✅ binario: $BIN ($(size_of "$BIN") bytes)"; fi
  local ws; ws=$(size_of "$WEIGHTS")
  if [ "$ws" -lt $((W_SIZE * 95 / 100)) ]; then
    echo "❌ faltan pesos ESMFold1: $WEIGHTS ($ws de $W_SIZE bytes)"; ok=0
  else echo "✅ pesos: $WEIGHTS ($ws bytes)"; fi
  [ "$ok" -eq 1 ] && echo "ESMFold1 CPU listo."
  return $((1-ok))
}

if [ "$CHECK" -eq 1 ]; then check; exit $?; fi

if [ "$(size_of "$BIN")" -gt 0 ] && [ -z "$ONLY" ] || [ "$ONLY" = "weights" ]; then
  ws=$(size_of "$WEIGHTS")
  if [ "$ws" -ge $((W_SIZE * 95 / 100)) ]; then
    echo "Ya está instalado; nada que descargar."
    check; exit $?
  fi
fi

mkdir -p "$DIR/weights"
cat <<EOF
=== ESMFold1 local en CPU (Folding Everywhere) ===
  Binario: $BIN_URL (1 MB, MIT)
  Pesos:   $W_URL (~8,4 GB)
  Licencia de los pesos: Meta/ESM, condiciones incluyendo uso no comercial.
  No se redistribuyen; quedan en: $DIR
  RAM: ~8 GB · Disco: ~9 GB · CPU: varios minutos por proteína (más lento al crecer)
  Predicción computacional, no estructura experimental.
EOF
if [ "$YES" -ne 1 ]; then
  read -r -p "Escribe SI para aceptar y continuar: " answer
  [ "$answer" = "SI" ] || { echo "Cancelado."; exit 0; }
fi

if [ "$ONLY" != "weights" ]; then
  if [ ! -x "$BIN" ]; then
    echo "== binario =="
    curl -L --fail --retry 3 -o "$BIN" "$BIN_URL"
    chmod +x "$BIN"
  fi
  got=$(sha256sum "$BIN" | awk '{print $1}')
  if [ "$got" != "$BIN_SHA" ]; then
    echo "ERROR: SHA-256 del binario no coincide ($got)." >&2
    exit 1
  fi
  echo "✅ binario verificado"
fi

if [ "$ONLY" != "binary" ]; then
  echo "== pesos ESMFold1 (~8,4 GB; se reanuda si se corta) =="
  curl -L --fail --retry 5 -C - -o "$WEIGHTS" "$W_URL"
  ws=$(size_of "$WEIGHTS")
  if [ "$ws" -ne "$W_SIZE" ]; then
    echo "ERROR: tamaño de pesos inesperado ($ws != $W_SIZE)." >&2
    exit 1
  fi
  echo "✅ pesos descargados"
fi

cat > "$DIR/NOTICE.txt" <<EOF
Folding Everywhere v2 + ESMFold1 (instalación local, opcional)
Fecha: $(date -u +%Y-%m-%dT%H:%M:%SZ)
Binario: $BIN_URL
Pesos: $W_URL
Código Folding Everywhere: MIT (Bin Shao)
Pesos ESMFold1: Meta AI / ESM; condiciones propias, uso no comercial.
No redistribuir este directorio. Predicciones = hipótesis computacionales.
EOF
check
