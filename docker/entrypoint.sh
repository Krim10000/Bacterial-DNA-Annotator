#!/usr/bin/env bash
# Entrypoint de la imagen Docker del Anotador de ADN bacteriano.
#
# Orden de arranque:
#   1. Crea los directorios de datos y salidas (DNA_DATA_ROOT / DNA_OUT_ROOT).
#   2. Instala los paneles curados incluidos en la imagen (offline, ~6 MB).
#   3. Si DNA_AUTO_SETUP=1, descarga Swiss-Prot/Rhea/ORCA (~220 MB; necesita red).
#   4. Imprime un resumen de recursos presentes y de lo que falta, con comandos.
#   5. Ejecuta `python -m webapp.doctor --brief` si está disponible (informativo).
#   6. Arranca Streamlit escuchando en 0.0.0.0:${PORT:-8501}.
#
# Modo comando: si se pasan argumentos, se ejecutan en lugar del arranque normal.
# Así funcionan los comandos de verificación y mantenimiento:
#   docker compose run --rm annotator python -m webapp.doctor
#   docker compose run --rm annotator python -m webapp.setup_data --data-root /app/data
set -euo pipefail

APP_ROOT="/app"
DATA="${DNA_DATA_ROOT:-/app/data}"
OUT="${DNA_OUT_ROOT:-/app/out_fl}"
APP_PORT="${PORT:-8501}"

log()  { printf '[dna-entrypoint] %s\n' "$*" >&2; }
warn() { printf '[dna-entrypoint] AVISO: %s\n' "$*" >&2; }
have() { [[ -e "$1" ]]; }
tool() { command -v "$1" > /dev/null 2>&1; }
hr()   { printf '%s\n' '------------------------------------------------------------'; }

cd "$APP_ROOT" 2> /dev/null || warn "no se pudo entrar en $APP_ROOT"

# --- 1. Volúmenes y directorios de trabajo --------------------------------
# logs/ y out/ son los directorios por defecto que comprueba `webapp.doctor`;
# la app escribe las salidas reales en $OUT (/app/out_fl).
mkdir -p "$DATA" "$OUT" "$APP_ROOT/logs" "$APP_ROOT/out" 2> /dev/null \
    || warn "no se pudieron crear los directorios de datos/salidas (¿volumen de solo lectura?)"

# --- 2. Paneles incluidos en la imagen (offline) ---------------------------
# `--only panels` garantiza que NO se descarguen Swiss-Prot/Rhea/ORCA; el flag
# `--panels` se pasa además por compatibilidad con versiones del CLI en las que
# es la única forma de pedir los paneles. Ambos juntos son solo paneles.
install_panels() {
    log "Instalando paneles curados incluidos (Pfam/Rfam CC0) en $DATA…"
    if python -m webapp.setup_data --data-root "$DATA" --only panels --panels; then
        log "Paneles disponibles."
    else
        warn "no se pudieron instalar los paneles incluidos."
        warn "La app arranca igual, pero las capas que usan paneles quedarán desactivadas."
        warn "Comando manual: python -m webapp.setup_data --data-root \"$DATA\" --only panels"
    fi
}

# --- Modo comando (docker compose run --rm …) -----------------------------
# Los paneles ya se instalaron arriba (a stderr en modo comando) para que
# `docker compose run --rm annotator python -m webapp.doctor` vea el estado
# real de la instalación. Si el volumen es de solo lectura, solo avisa.
if [[ "$#" -gt 0 ]]; then
    # En modo comando el stdout debe quedar limpio (p. ej. doctor --json).
    install_panels 1>&2
    log "Ejecutando comando: $*"
    exec "$@"
fi

# Arranque normal: instalar los paneles antes de la app.
install_panels

# --- 3. Datos descargables (opcional, necesita red) ------------------------
if [[ "${DNA_AUTO_SETUP:-0}" == "1" ]]; then
    hr
    log "DNA_AUTO_SETUP=1: descargando Swiss-Prot, Rhea y ORCA (~220 MB)."
    warn "Esto necesita red y puede tardar varios minutos; la GUI arranca al terminar."
    if python -m webapp.setup_data --data-root "$DATA"; then
        log "Datos descargados."
    else
        warn "la descarga falló o quedó incompleta; la app arranca con lo que haya."
        warn "Reintenta con: python -m webapp.setup_data --data-root \"$DATA\""
    fi
    hr
fi

# --- 4. Resumen de recursos ----------------------------------------------
VERSION="?"
if [[ -r "$APP_ROOT/VERSION" ]]; then
    VERSION="$(< "$APP_ROOT/VERSION")"
fi

printf '\n'
hr
printf ' Anotador de ADN bacteriano %s — contenedor Docker\n' "$VERSION"
hr
printf ' Datos:   %s\n' "$DATA"
printf ' Salidas: %s\n' "$OUT"
printf '\n Paneles incluidos (offline):\n'
for panel in \
    "db/pfam/panel_focus.hmm" \
    "membrane/pfam_panel/membrane_panel.hmm" \
    "rfam_models/bac_ncRNA.cm" \
    "rfam_models/bac_rRNA.cm"; do
    if have "$DATA/$panel"; then
        printf '   [ok]    %s\n' "$panel"
    else
        printf '   [falta] %s\n' "$panel"
    fi
done

MISSING_DATA=""
printf '\n Datos descargables (Swiss-Prot, Rhea, ORCA):\n'
if have "$DATA/db/swissprot.dmnd"; then
    printf '   [ok]    db/swissprot.dmnd (DIAMOND vs Swiss-Prot)\n'
else
    printf '   [falta] db/swissprot.dmnd (homología; la app busca ORFs sin él)\n'
    MISSING_DATA="1"
fi
if have "$DATA/metabolism/rhea2uniprot_sprot.tsv"; then
    printf '   [ok]    metabolism/rhea2uniprot_sprot.tsv (Rhea)\n'
else
    printf '   [falta] metabolism/rhea2uniprot_sprot.tsv (Rhea)\n'
    MISSING_DATA="1"
fi
if have "$DATA/models/ORCA_RFC_model_1_4_0.pkl.gz"; then
    printf '   [ok]    models/ORCA_RFC_model_1_4_0.pkl.gz (ORCA)\n'
else
    printf '   [falta] models/ORCA_RFC_model_1_4_0.pkl.gz (predicción oriC; hay GC skew local)\n'
    MISSING_DATA="1"
fi
if have "$DATA/complexes/model_k12.json"; then
    printf '   [ok]    complexes/model_k12.json (modelo K-12 de complejos)\n'
else
    printf '   [info]  complexes/model_k12.json no está (opcional; se genera aparte)\n'
fi

printf '\n Herramientas del sistema:\n'
for entry in \
    "diamond:DIAMOND (homología)" \
    "hmmscan:HMMER hmmscan (paneles Pfam)" \
    "cmsearch:Infernal cmsearch (Rfam)" \
    "blastp:NCBI BLAST+ (blastp)"; do
    bin="${entry%%:*}"
    label="${entry#*:}"
    if tool "$bin"; then
        printf '   [ok]    %s\n' "$label"
    else
        printf '   [falta] %s\n' "$label"
    fi
done
for entry in \
    "tRNAscan-SE:tRNAscan-SE (tRNA)" \
    "barrnap:barrnap (rRNA, alternativa a Infernal)"; do
    bin="${entry%%:*}"
    label="${entry#*:}"
    if tool "$bin"; then
        printf '   [ok]    %s\n' "$label"
    else
        printf '   [opcional no incluida] %s\n' "$label"
    fi
done

printf '\n Recordatorio:\n'
printf '   - La GUI abre en http://localhost:%s\n' "$APP_PORT"
printf '   - Datos y resultados persisten en los volúmenes ./data y ./out_fl\n'
if [[ -n "$MISSING_DATA" ]]; then
    printf '   - Descargar datos (~220 MB, requiere red):\n'
    printf '       docker compose run --rm annotator python -m webapp.setup_data --data-root /app/data\n'
    printf '     o arrancar con DNA_AUTO_SETUP=1 (ver docs/INSTALL_DOCKER.md).\n'
fi
printf '   - Diagnóstico: docker compose run --rm annotator python -m webapp.doctor\n'
hr
printf '\n'

# --- 5. Diagnóstico tolerante ---------------------------------------------
if python -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('webapp.doctor') else 1)" > /dev/null 2>&1; then
    log "Diagnóstico del sistema (webapp.doctor --brief):"
    if ! python -m webapp.doctor --brief; then
        warn "webapp.doctor terminó con error; es informativo, la app arranca igual."
    fi
else
    log "webapp.doctor no está disponible en esta imagen; se omite el diagnóstico."
fi

# --- 6. Streamlit ---------------------------------------------------------
log "Arrancando Streamlit en 0.0.0.0:${APP_PORT}…"
exec streamlit run "$APP_ROOT/webapp/app.py" \
    --server.address 0.0.0.0 \
    --server.port "$APP_PORT" \
    --server.headless true \
    --browser.gatherUsageStats false
