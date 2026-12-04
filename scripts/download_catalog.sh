#!/usr/bin/env bash
# download_catalog.sh — descarga el catálogo NCBI de 400 genomas.
#
#   bash scripts/download_catalog.sh --dry-run
#   bash scripts/download_catalog.sh --yes
#
# Solo Linux (por ahora). Descarga assembly_summary + taxdump + ~400 FASTA
# (>20 GB en total) desde NCBI. No redistribuye datos de terceros: cada usuario
# los descarga en su equipo y acepta las condiciones de NCBI.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

YES=0
DRY=0
for arg in "$@"; do
  case "$arg" in
    --yes) YES=1 ;;
    --dry-run) DRY=1 ;;
    -h|--help)
      sed -n '2,12p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
      exit 0 ;;
    *) echo "Opción desconocida: $arg" >&2; exit 1 ;;
  esac
done

if [ "$(uname -s)" != "Linux" ]; then
  cat >&2 <<'EOF'
Este paso está soportado solo en Linux por ahora.
En macOS/Windows usa el contenedor de docs/INSTALL_DOCKER.md con un volumen
para data/ y ejecuta este mismo script dentro del contenedor Linux.
EOF
  exit 2
fi

FREE_GB=$(df -Pk "$ROOT" | awk 'NR==2 {print int($4/1024/1024)}')
if [ "$FREE_GB" -lt 30 ]; then
  echo "Espacio libre insuficiente: ${FREE_GB} GB; se recomiendan >=30 GB." >&2
  exit 2
fi

cat <<EOF
=== Catálogo NCBI de 400 genomas ===
  · Solo Linux (por ahora).
  · Descarga NCBI (assembly_summary, taxdump y ~400 FASTA): >20 GB.
  · Tiempo orientativo: 1-6 h según red y disco.
  · Después hay que anotar y derivar capas (la app te guía con botones).
  · Los datos quedan en data/ (fuera de git), no se redistribuyen.
  · NCBI: datos públicos; respeta sus condiciones de uso.
  · La app no envía tus datos a ningún servidor.
Espacio libre detectado: ${FREE_GB} GB.
EOF

if [ "$DRY" -eq 1 ]; then
  echo "[dry-run] .venv/bin/python scripts/data_prep/orchestrator.py"
  exit 0
fi
if [ "$YES" -ne 1 ]; then
  read -r -p "Escribe SI para continuar: " answer
  [ "$answer" = "SI" ] || { echo "Cancelado."; exit 0; }
fi

PY=".venv/bin/python"
[ -x "$PY" ] || PY="python3"
echo "== 1/2 catálogo + FASTA NCBI =="
"$PY" scripts/data_prep/orchestrator.py
cat <<'EOF'
== 2/2 siguiente paso (anotación) ==
  Abre Sistema → Estado y pulsa el botón de anotación del catálogo,
  o ejecuta:
    .venv/bin/python scripts/annotation/01_annotate_batch.py
Después: capas derivadas desde Estado → recursos externos.
EOF
