#!/usr/bin/env bash
# install_desktop_launcher.sh — instala el lanzador de doble clic.
#
# Crea:
#   ~/.local/share/applications/anotador-adn.desktop
#   <Escritorio>/Anotador ADN.desktop  (si existe)
#
# Uso:
#   bash scripts/install_desktop_launcher.sh
#   bash scripts/install_desktop_launcher.sh --print
#   bash scripts/install_desktop_launcher.sh --uninstall
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ICON="$ROOT/assets/icon.png"
LAUNCH="$ROOT/lanzar.sh"
APPS="$HOME/.local/share/applications"
ACTION="install"
for arg in "$@"; do
  case "$arg" in
    --print) ACTION="print" ;;
    --uninstall) ACTION="uninstall" ;;
    -h|--help) sed -n '2,12p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "Opción desconocida: $arg" >&2; exit 1 ;;
  esac
done

desktop_entry() {
  cat <<EOF
[Desktop Entry]
Type=Application
Version=1.0
Name=Anotador de ADN bacteriano
GenericName=Anotador bacteriano
Comment=Abre la interfaz web del pipeline de anotación de ADN bacteriano
Exec=/bin/bash "$LAUNCH"
TryExec=$LAUNCH
Path=$ROOT
Icon=$ICON
Terminal=true
Categories=Science;
Keywords=DNA;bacteria;anotacion;bioinformatica;genoma;
StartupNotify=true
EOF
}

[ "$ACTION" = "print" ] && { desktop_entry; exit 0; }

if [ "$ACTION" = "uninstall" ]; then
  rm -f "$APPS/anotador-adn.desktop"
  for d in "$(xdg-user-dir DESKTOP 2>/dev/null || true)" "$HOME/Desktop" "$HOME/Escritorio"; do
    [ -n "$d" ] && [ -d "$d" ] && rm -f "$d/Anotador ADN.desktop"
  done
  command -v update-desktop-database >/dev/null 2>&1 && update-desktop-database "$APPS" >/dev/null 2>&1 || true
  echo "Lanzador desinstalado."
  exit 0
fi

[ -x "$LAUNCH" ] || { echo "ERROR: falta $LAUNCH o no es ejecutable." >&2; exit 1; }
[ -f "$ICON" ] || { echo "ERROR: falta el icono $ICON." >&2; exit 1; }
mkdir -p "$APPS"
desktop_entry > "$APPS/anotador-adn.desktop"
chmod 755 "$APPS/anotador-adn.desktop"

DESKTOP="$(xdg-user-dir DESKTOP 2>/dev/null || true)"
if [ -n "$DESKTOP" ] && [ -d "$DESKTOP" ]; then
  desktop_entry > "$DESKTOP/Anotador ADN.desktop"
  chmod 755 "$DESKTOP/Anotador ADN.desktop"
  # GNOME exige marcar el .desktop como "trusted" para doble clic.
  command -v gio >/dev/null 2>&1 && \
    gio set "$DESKTOP/Anotador ADN.desktop" metadata::trusted true 2>/dev/null || true
  echo "Acceso directo: $DESKTOP/Anotador ADN.desktop"
else
  echo "No encontré carpeta de Escritorio; instalado en Aplicaciones."
fi
command -v update-desktop-database >/dev/null 2>&1 && \
  update-desktop-database "$APPS" >/dev/null 2>&1 || true
echo "Aplicación: $APPS/anotador-adn.desktop"
echo "Si el doble clic pide permiso: clic derecho → Permitir lanzar."
