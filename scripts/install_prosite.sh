#!/usr/bin/env bash
# install_prosite.sh — PROSITE local ligero (ps_scan + prosite.dat).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DIR="${PROSITE_HOME:-$ROOT/.scratch/prosite}"
BIN_URL="https://ftp.expasy.org/databases/prosite/ps_scan/ps_scan_linux_x86_elf.tar.gz"
DAT_URL="https://ftp.expasy.org/databases/prosite/prosite.dat"
CHECK=0
for arg in "$@"; do
  case "$arg" in
    --check) CHECK=1 ;;
    --yes) : ;;
    -h|--help) sed -n '2,6p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Opción desconocida: $arg" >&2; exit 1 ;;
  esac
done
mkdir -p "$DIR/data" "$DIR/ps_scan"
check() {
  local ok=1
  [ -f "$DIR/ps_scan/ps_scan.pl" ] && echo "✅ ps_scan" || { echo "❌ ps_scan"; ok=0; }
  [ -s "$DIR/data/prosite.dat" ] && echo "✅ prosite.dat ($(du -h "$DIR/data/prosite.dat" | cut -f1))" || { echo "❌ prosite.dat"; ok=0; }
  [ "$ok" -eq 1 ] && echo "PROSITE local listo."
  return $((1-ok))
}
[ "$CHECK" -eq 1 ] && { check; exit $?; }
if [ ! -f "$DIR/ps_scan/ps_scan.pl" ]; then
  echo "== ps_scan =="
  curl -L --fail --retry 3 -o "$DIR/ps_scan.tar.gz" "$BIN_URL"
  tar -xzf "$DIR/ps_scan.tar.gz" -C "$DIR"
fi
if [ ! -s "$DIR/data/prosite.dat" ]; then
  echo "== prosite.dat (~25 MB) =="
  curl -L --fail --retry 3 -C - -o "$DIR/data/prosite.dat" "$DAT_URL"
fi
cat > "$DIR/NOTICE.txt" <<EOF
PROSITE local (instalación opcional)
Fecha: $(date -u +%Y-%m-%dT%H:%M:%SZ)
ps_scan: $BIN_URL
datos: $DAT_URL
Uso académico; revisar las condiciones de PROSITE/ExPASy.
No se redistribuye: cada usuario descarga sus datos.
EOF
check
