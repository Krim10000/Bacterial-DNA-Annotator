#!/usr/bin/env bash
# install.sh — instalador para Ubuntu/Debian (y derivados).
#
#   bash install.sh                  # entorno Python + lanzador del menú
#   bash install.sh --with-data      # + Swiss-Prot y Rhea (~220 MB)
#   bash install.sh --with-tools     # + herramientas del sistema (apt, sudo)
#   bash install.sh --with-panels    # + paneles curados incluidos (offline)
#   bash install.sh --full           # todo: tools + data + paneles
#   bash install.sh --check          # diagnóstico (doctor), no instala nada
#   bash install.sh --dry-run        # muestra el plan, no toca el sistema
#   bash install.sh --uninstall      # quita el lanzador del menú
#   bash install.sh --no-desktop     # no crea el lanzador del menú
#
# Orden de instalación: Python >= 3.10 -> venv + pip -> herramientas (apt)
# -> datos -> paneles -> lanzador de escritorio.
#
# No usa root para Python: crea un entorno virtual dentro del proyecto. Solo
# pide sudo para las herramientas del sistema (--with-tools / --full). Cada
# paso es tolerante a fallos: se acumulan y se reportan en el resumen final.
#
# Ver docs/INSTALL.md (instalación, verificación y problemas frecuentes).
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"
VENV="$ROOT/.venv"
PY="$VENV/bin/python"
APP_DIR="${XDG_DATA_HOME:-$HOME/.local/share}/applications"
DESKTOP="$APP_DIR/anotador-adn.desktop"
ICON="$ROOT/assets/icon.svg"
BIN_DIR="$HOME/.local/bin"
LOG="$ROOT/logs/install.log"

DRY=0
WITH_DATA=0
WITH_TOOLS=0
WITH_PANELS=0
FULL=0
CHECK=0
UNINSTALL=0
NO_DESKTOP=0
LOCKED=0
HELP=0

usage() {
  cat <<'HELP'
Anotador de ADN bacteriano — instalador / Bacterial DNA annotator — installer

Uso / Usage: bash install.sh [opciones / options]

  --full            Instalación completa (recomendado): equivale a
                    --with-tools + --with-data + --with-panels
                    Full install (recommended): equals --with-tools +
                    --with-data + --with-panels
  --with-tools      Instala herramientas del sistema con apt (pide sudo):
                    trnascan-se infernal hmmer diamond-aligner barrnap
                    ncbi-blast+ fastani; las que fallen se reportan sin abortar
                    Installs system tools via apt (needs sudo); failures are
                    reported and do not abort the install
  --with-data       Descarga Swiss-Prot, Rhea y el modelo ORCA (~220 MB)
                    Downloads Swiss-Prot, Rhea and the ORCA model (~220 MB)
  --locked          Instala el entorno exacto de requirements-lock.txt
                    (reproducible; Linux/Python del proyecto)
  --with-panels     Instala los paneles curados incluidos en el repositorio
                    (offline, ~6 MB): dominios C, membrana, ncRNA y rRNA
                    Installs the bundled curated panels (offline, ~6 MB)
  --check           Solo diagnóstico: comprueba Python >= 3.10 y ejecuta
                    `python3 -m webapp.doctor`; no instala nada
                    Diagnosis only (runs webapp.doctor); installs nothing
  --dry-run         Muestra las acciones sin tocar el sistema
                    Shows the plan without changing anything
  --uninstall       Quita el lanzador del menú de aplicaciones
                    Removes the applications-menu launcher
  --no-desktop      No crea el lanzador del menú
                    Skips the desktop launcher
  -h, --help        Muestra esta ayuda / Show this help

Orden / Order:
  Python >= 3.10 -> venv + pip -> herramientas (apt) -> datos -> paneles -> lanzador

Ejemplos / Examples:
  bash install.sh --full                 # instalación completa (otra persona)
  bash install.sh --full --no-desktop    # sin lanzador de menú
  bash install.sh                        # solo entorno + lanzador
  bash install.sh --with-panels          # solo paneles (offline, rápido)
  bash install.sh --check                # ¿qué falta en esta máquina?
  bash install.sh --dry-run --full       # ver qué haría antes de instalar

Coste aproximado / Rough cost:
  venv + pip ~5 min · paneles ~6 MB (offline) · datos ~220 MB · Pfam opcional
  ~600 MB (python -m webapp.setup_data --data-root data --pfam)
HELP
}

for arg in "$@"; do
  case "$arg" in
    --dry-run) DRY=1 ;;
    --with-data) WITH_DATA=1 ;;
    --with-tools) WITH_TOOLS=1 ;;
    --with-panels) WITH_PANELS=1 ;;
    --locked) LOCKED=1 ;;
    --full) FULL=1 ;;
    --check) CHECK=1 ;;
    --uninstall) UNINSTALL=1 ;;
    --no-desktop) NO_DESKTOP=1 ;;
    -h|--help) HELP=1 ;;
    *)
      echo "ERROR: opción desconocida / unknown option: $arg (usa --help)" >&2
      exit 2
      ;;
  esac
done

if [[ $FULL -eq 1 ]]; then
  WITH_TOOLS=1
  WITH_DATA=1
  WITH_PANELS=1
fi

if [[ $HELP -eq 1 ]]; then
  usage
  exit 0
fi

# Textos ES/EN (se eligen con LANG; el instalador es bilingüe).
if [[ "${LANG:-}" == es* ]]; then
  T_TITLE="Anotador de ADN bacteriano — instalación"
  T_ROOT="Proyecto"
  T_DRY="MODO PRUEBA (--dry-run): no se modifica nada."
  T_PY="Comprobando Python…"
  T_PY_OK="Python encontrado"
  T_PY_BAD="ERROR: se necesita Python 3.10 o superior (python3 no encontrado o versión antigua)."
  T_VENV="Creando entorno virtual en .venv (solo la primera vez)…"
  T_VENV_FAIL="ERROR: no se pudo crear el entorno virtual. En Ubuntu/Debian instala el módulo con: sudo apt install python3-venv"
  T_PIP="Instalando dependencias de Python…"
  T_PIP_OK="Dependencias de Python instaladas."
  T_PIP_FAIL="ERROR: no se pudieron instalar las dependencias de Python. Revisa la salida de pip y la conexión."
  T_PIP_FALLBACK="Aviso: requirements.txt falló; probando con requirements-annotator.txt…"
  T_TOOLS="Instalando herramientas del sistema (apt; pedirá sudo)…"
  T_TOOLS_UPDATE_FAIL="No se pudo actualizar el índice de apt (apt-get update); se intenta instalar igualmente."
  T_TOOLS_MISS="Herramientas no instaladas (la app las desactivará):"
  T_TOOLS_OK="Herramientas del sistema comprobadas."
  T_TOOLS_NO_SUDO="No hay sudo disponible; no se pueden instalar las herramientas del sistema."
  T_DATA="Descargando datos: Swiss-Prot, Rhea y modelo ORCA (~220 MB)…"
  T_DATA_OK="Datos descargados (o ya presentes)."
  T_DATA_FAIL="No se pudieron descargar todos los datos; la app funcionará sin los que falten y puedes reintentar con: bash install.sh --with-data"
  T_PANELS="Instalando paneles curados incluidos (offline, ~6 MB)…"
  T_PANELS_OK="Paneles instalados."
  T_PANELS_FAIL="No se pudieron instalar todos los paneles; reintenta con: bash install.sh --with-panels"
  T_DESK="Creando lanzador en el menú de aplicaciones…"
  T_DESK_OK="Lanzador creado."
  T_UNINST="Quitando el lanzador del menú…"
  T_CHECK="Diagnóstico rápido (no se instala nada)…"
  T_CHECK_NO_DOCTOR="No encuentro webapp/doctor.py, el módulo de diagnóstico. ¿Está incompleto el repositorio? (git pull y reintenta)"
  T_CHECK_CMD="Ejecutando el diagnóstico:"
  T_DOCTOR_STATE="Estado de la instalación (webapp.doctor):"
  T_SUMMARY="Resumen de la instalación"
  T_SUMMARY_OK="Instalación completada sin fallos."
  T_SUMMARY_FAIL="La instalación terminó con fallos (ver arriba)."
  T_DONE="Listo. Abre «Anotador de ADN» en Aplicaciones o ejecuta:"
  T_RETRY="Los pasos ya completados se saltan si repites el comando (es idempotente)."
else
  T_TITLE="Bacterial DNA annotator — installation"
  T_ROOT="Project"
  T_DRY="DRY RUN (--dry-run): nothing will be changed."
  T_PY="Checking Python…"
  T_PY_OK="Python found:"
  T_PY_BAD="ERROR: Python 3.10 or newer is required (python3 not found or too old)."
  T_VENV="Creating virtual environment in .venv (first run only)…"
  T_VENV_FAIL="ERROR: could not create the virtual environment. On Ubuntu/Debian install the module with: sudo apt install python3-venv"
  T_PIP="Installing Python dependencies…"
  T_PIP_OK="Python dependencies installed."
  T_PIP_FAIL="ERROR: could not install the Python dependencies. Check pip output and your connection."
  T_PIP_FALLBACK="Note: requirements.txt failed; trying requirements-annotator.txt…"
  T_TOOLS="Installing system tools (apt; sudo will be requested)…"
  T_TOOLS_UPDATE_FAIL="Could not refresh the apt index (apt-get update); trying the installs anyway."
  T_TOOLS_MISS="Tools not installed (the app will disable them):"
  T_TOOLS_OK="System tools checked."
  T_TOOLS_NO_SUDO="No sudo available; the system tools cannot be installed."
  T_DATA="Downloading data: Swiss-Prot, Rhea and the ORCA model (~220 MB)…"
  T_DATA_OK="Data downloaded (or already present)."
  T_DATA_FAIL="Could not download all data; the app will run without the missing pieces. Retry with: bash install.sh --with-data"
  T_PANELS="Installing bundled curated panels (offline, ~6 MB)…"
  T_PANELS_OK="Panels installed."
  T_PANELS_FAIL="Could not install all panels; retry with: bash install.sh --with-panels"
  T_DESK="Creating the application-menu launcher…"
  T_DESK_OK="Launcher created."
  T_UNINST="Removing the menu launcher…"
  T_CHECK="Quick diagnosis (nothing will be installed)…"
  T_CHECK_NO_DOCTOR="Cannot find webapp/doctor.py, the diagnosis module. Is the repository incomplete? (git pull and retry)"
  T_CHECK_CMD="Running the diagnosis:"
  T_DOCTOR_STATE="Installation status (webapp.doctor):"
  T_SUMMARY="Installation summary"
  T_SUMMARY_OK="Installation finished with no failures."
  T_SUMMARY_FAIL="Installation finished with failures (see above)."
  T_DONE="Done. Open “DNA annotator” in Applications, or run:"
  T_RETRY="Steps already completed are skipped if you rerun the command (idempotent)."
fi

say() { printf '\n\033[1m%s\033[0m\n' "$*"; }
run() {
  if [[ $DRY -eq 1 ]]; then printf '  [dry-run] %s\n' "$*"; else "$@"; fi
}

FAILS=()
WARNS=()

# --------------------------------------------------------------- desinstalar
if [[ $UNINSTALL -eq 1 ]]; then
  say "$T_UNINST"
  run rm -f "$DESKTOP" "$BIN_DIR/dna-annotator"
  if [[ $DRY -eq 0 ]] && command -v update-desktop-database >/dev/null 2>&1; then
    update-desktop-database "$APP_DIR" >/dev/null 2>&1 || true
  fi
  echo "OK"
  exit 0
fi

# ------------------------------------------------------------------ Python
check_python() {
  if ! command -v python3 >/dev/null 2>&1; then
    echo "$T_PY_BAD" >&2
    return 1
  fi
  if ! python3 - <<'PY' 2>/dev/null
import sys
raise SystemExit(0 if sys.version_info >= (3, 10) else 1)
PY
  then
    echo "$T_PY_BAD" >&2
    python3 --version >&2 2>&1 || true
    return 1
  fi
  return 0
}

say "$T_PY"
check_python || exit 1
echo "$T_PY_OK $(python3 --version 2>&1)"

# ------------------------------------------------------------------- --check
# Solo diagnóstico: no crea venv, no instala pip ni herramientas ni datos.
if [[ $CHECK -eq 1 ]]; then
  say "$T_CHECK"
  if [[ ! -f "$ROOT/webapp/doctor.py" ]]; then
    echo "$T_CHECK_NO_DOCTOR" >&2
    exit 2
  fi
  CHECK_PY="python3"
  if [[ -x "$PY" ]]; then
    CHECK_PY="$PY"
  fi
  if [[ $DRY -eq 1 ]]; then
    echo "  [dry-run] $CHECK_PY -m webapp.doctor --data-root \"$ROOT/data\" --out-root \"$ROOT/out\""
    exit 0
  fi
  echo "$T_CHECK_CMD $CHECK_PY -m webapp.doctor"
  # Propaga el código de salida del diagnóstico (0 = todo bien).
  "$CHECK_PY" -m webapp.doctor --data-root "$ROOT/data" --out-root "$ROOT/out" || exit $?
  exit 0
fi

say "$T_TITLE"
echo "$T_ROOT: $ROOT"
if [[ $DRY -eq 1 ]]; then
  echo "$T_DRY"
fi

# --------------------------------------------------- 1) entorno virtual + pip
if [[ ! -x "$PY" ]]; then
  say "$T_VENV"
  if [[ $DRY -eq 1 ]]; then
    echo "  [dry-run] python3 -m venv \"$VENV\""
  else
    if ! python3 -m venv "$VENV"; then
      echo "$T_VENV_FAIL" >&2
      exit 1
    fi
    "$PY" -m pip install --quiet --upgrade pip || true
  fi
fi

say "$T_PIP"
REQ_NAME="requirements-annotator.txt"
if [[ $FULL -eq 1 ]]; then
  REQ_NAME="requirements.txt"
fi
if [[ $LOCKED -eq 1 ]]; then
  if [[ -f "$ROOT/requirements-lock.txt" ]]; then
    REQ_NAME="requirements-lock.txt"
  else
    echo "AVISO: no existe requirements-lock.txt; uso $REQ_NAME" >&2
  fi
fi
if [[ $DRY -eq 1 ]]; then
  echo "  [dry-run] \"$PY\" -m pip install --quiet --upgrade pip"
  echo "  [dry-run] \"$PY\" -m pip install --quiet -r \"$ROOT/$REQ_NAME\""
  if [[ $FULL -eq 1 ]]; then
    echo "  [dry-run] si falla, reintentaría con \"$ROOT/requirements-annotator.txt\""
  fi
else
  PIP_OK=0
  if "$PY" -m pip install --quiet -r "$ROOT/$REQ_NAME"; then
    PIP_OK=1
  elif [[ $FULL -eq 1 ]]; then
    echo "$T_PIP_FALLBACK"
    if "$PY" -m pip install --quiet -r "$ROOT/requirements-annotator.txt"; then
      PIP_OK=1
      WARNS+=("$T_PIP_FALLBACK")
    fi
  fi
  if [[ $PIP_OK -eq 1 ]]; then
    echo "$T_PIP_OK"
  else
    echo "$T_PIP_FAIL"
    FAILS+=("$T_PIP")
  fi
fi

# ------------------------------------------- 2) herramientas del sistema (apt)
if [[ $WITH_TOOLS -eq 1 ]]; then
  say "$T_TOOLS"
  PKGS=(trnascan-se infernal hmmer diamond-aligner barrnap ncbi-blast+ fastani)
  MISSING_PKGS=()
  if [[ $DRY -eq 1 ]]; then
    echo "  [dry-run] sudo apt-get update -qq"
    for pkg in "${PKGS[@]}"; do
      echo "  [dry-run] sudo apt-get install -y $pkg   # solo si falta / only if missing"
    done
  elif ! command -v sudo >/dev/null 2>&1; then
    MISSING_PKGS=("${PKGS[@]}")
    echo "$T_TOOLS_NO_SUDO"
  else
    echo "  sudo apt-get update -qq"
    if ! sudo apt-get update -qq; then
      echo "  AVISO: $T_TOOLS_UPDATE_FAIL"
      WARNS+=("$T_TOOLS_UPDATE_FAIL")
    fi
    for pkg in "${PKGS[@]}"; do
      if dpkg -s "$pkg" >/dev/null 2>&1; then
        echo "  ya instalado: $pkg"
        continue
      fi
      echo "  instalando $pkg…"
      if sudo apt-get install -y "$pkg"; then
        echo "  OK: $pkg"
      else
        MISSING_PKGS+=("$pkg")
        echo "  AVISO: no se pudo instalar $pkg (se continúa)"
      fi
    done
  fi
  if [[ ${#MISSING_PKGS[@]} -gt 0 ]]; then
    echo "$T_TOOLS_MISS ${MISSING_PKGS[*]}"
    WARNS+=("$T_TOOLS_MISS ${MISSING_PKGS[*]}")
  elif [[ $DRY -eq 0 ]]; then
    echo "$T_TOOLS_OK"
  fi
fi

# ------------------------------------------------------------- 3) datos (~220 MB)
if [[ $WITH_DATA -eq 1 ]]; then
  say "$T_DATA"
  if run "$PY" -m webapp.setup_data --data-root "$ROOT/data" --only all; then
    if [[ $DRY -eq 0 ]]; then echo "$T_DATA_OK"; fi
  else
    echo "$T_DATA_FAIL"
    FAILS+=("$T_DATA_FAIL")
  fi
fi

# ---------------------------------------------- 4) paneles incluidos (offline)
if [[ $WITH_PANELS -eq 1 ]]; then
  say "$T_PANELS"
  if run "$PY" -m webapp.setup_data --data-root "$ROOT/data" --only panels; then
    if [[ $DRY -eq 0 ]]; then echo "$T_PANELS_OK"; fi
  else
    echo "$T_PANELS_FAIL"
    FAILS+=("$T_PANELS_FAIL")
  fi
fi

# ---------------------------------------------------- 5) lanzador de escritorio
if [[ $NO_DESKTOP -eq 0 ]]; then
  say "$T_DESK"
  if [[ $DRY -eq 1 ]]; then
    echo "  [dry-run] escribir $DESKTOP"
    echo "  [dry-run] ln -sf $ROOT/lanzar.sh $BIN_DIR/dna-annotator"
  else
    mkdir -p "$APP_DIR" "$BIN_DIR" "$ROOT/logs"
    chmod +x "$ROOT/lanzar.sh" 2>/dev/null || true
    cat > "$DESKTOP" <<EOF
[Desktop Entry]
Type=Application
Version=1.0
Name=Anotador de ADN bacteriano
Name[en]=Bacterial DNA Annotator
Name[zh_CN]=细菌 DNA 注释器
Comment=Anota genomas bacterianos y busca brechas metabólicas
Comment[en]=Annotate bacterial genomes and find metabolic gaps
Comment[zh_CN]=注释细菌基因组并寻找代谢缺口
Exec=$ROOT/lanzar.sh
Path=$ROOT
Icon=$ICON
Terminal=false
Categories=Science;Education;Biology;
Keywords=DNA;genome;bioinformatics;annotation;
StartupNotify=true
EOF
    chmod +x "$DESKTOP"
    ln -sf "$ROOT/lanzar.sh" "$BIN_DIR/dna-annotator"
    if command -v update-desktop-database >/dev/null 2>&1; then
      update-desktop-database "$APP_DIR" >/dev/null 2>&1 || true
    fi
    echo "$T_DESK_OK"
  fi
fi

# ------------------------------------- 6) estado del doctor (solo si se instaló)
if [[ $DRY -eq 0 && -x "$PY" && -f "$ROOT/webapp/doctor.py" ]]; then
  say "$T_DOCTOR_STATE"
  # Los checks opcionales del doctor no deben romper una instalación correcta.
  "$PY" -m webapp.doctor --brief || true
fi

# ------------------------------------------------------- 7) resumen y salida
say "$T_SUMMARY"
if [[ ${#FAILS[@]} -eq 0 ]]; then
  echo "$T_SUMMARY_OK"
else
  echo "$T_SUMMARY_FAIL"
  for failure in "${FAILS[@]}"; do
    echo "  FALLO: $failure"
  done
fi
for warning in "${WARNS[@]:-}"; do
  [[ -n "$warning" ]] && echo "  AVISO: $warning"
done

if [[ ${#FAILS[@]} -gt 0 ]]; then
  echo "$T_RETRY"
  exit 1
fi

say "$T_DONE"
echo "  $ROOT/lanzar.sh"
echo "  http://localhost:8501"
echo
STAR_URL="https://github.com/Krim10000/Bacterial-DNA-Annotator"
echo "⭐ Si te sirvió, dale una estrella / if it helped, star the repo: $STAR_URL"
