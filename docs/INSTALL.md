# Instalación para terceros

> **Última modificación:** 2026-12-02
> **Para quién:** alguien que clona el repositorio por primera vez y quiere
> anotar sus propios FASTA sin ser el autor del proyecto.
> **Atajo:** si solo quieres ver si funciona, ve al [quickstart](#quickstart).

## Qué necesitas

- **Ubuntu o Debian** (probado en Ubuntu 22.04+/Debian 12). En **Windows o
  macOS** usa Docker: [`INSTALL_DOCKER.md`](INSTALL_DOCKER.md).
- **Python 3.10+** (`sudo apt install python3 python3-venv`).
- ~2 GB de disco libre y conexión a internet solo para las descargas
  opcionales de datos (~220 MB).
- No hace falta GPU ni tarjeta gráfica. Todo corre en CPU.

## Quickstart

```bash
git clone https://github.com/Krim10000/Bacterial-DNA-Annotator.git DNA_TOKEN_BAC
cd DNA_TOKEN_BAC
bash install.sh --full
```

`--full` instala, en este orden: entorno virtual + dependencias de Python →
herramientas del sistema (apt, pide sudo) → datos públicos (~220 MB) →
paneles curados incluidos (offline, ~6 MB) → lanzador en el menú de
aplicaciones. Al terminar muestra el diagnóstico de la máquina y los siguiente
pasos.

Abre la app con **Anotador de ADN** en Aplicaciones o con `./lanzar.sh`, y
entra a <http://localhost:8501>. Sube un FASTA (o pulsa «Probar con 2 genomas
de ejemplo») y revisa la tabla **Capas de este análisis**: dice qué se calculó,
qué se omitió y cómo activarlo.

### Primeros pasos en la GUI

La app abre en una **navegación de 7 secciones** (Inicio · Empezar · Mi genoma ·
Descubrir · Resultados · Avanzado · Sistema):

- **Perfil (cabecera)**: `Estudiante` simplifica la vista (sin parámetros,
  explicaciones y Hallazgos por defecto); `Investigación` muestra evidencia,
  parámetros y la sección **Avanzado** (módulos y ramas, benchmarks,
  hipótesis). Cambiarlo no altera los resultados.
- **Mi genoma (cabecera)**: genoma activo y su origen (Demo, catálogo, FASTA
  subido). El catálogo es solo lectura; "Abrir como mi genoma" es explícito.
- **Empezar → Analizar FASTA**: wizard de 3 pasos (origen → profundidad →
  progreso). Al terminar, el genoma queda como *Mi genoma* y la corrida en
  **Resultados → Mis análisis**.
- **Mi genoma**: Resumen · Navegador · **Regulación** (sigma, etiquetas,
  regulón, ciclos) · **Estructura** (pockets, metales, mecánica, 3D) ·
  Metabolismo · Composición. Los modos antiguos (`?modo=sigma`, `labels`,
  `regulatory`, `control`, `metals`) abren la subvista correspondiente.
- **Resultados**: cada análisis se lee en tres niveles —Hallazgos, Evidencia y
  Técnico/reproducible— con descargas y manifiesto.
- **Sistema → Estado**: diagnóstico completo con botones para **datos
  (Swiss-Prot/Rhea/ORCA), paneles, KEGG, Pfam completo, GO** y scripts de
  taxonomía/regulación/PWMs/complejos/AFDB (los scripts se abren en terminal).
  Incluye la **ventana de aceptación de términos** por base: resumen, enlace
  oficial, casilla «acepto» y descarga automática tras aceptar (RegulonDB,
  KEGG, BSGatlas, STRING, PRODORIC, DBTBS, BATTER); DoriC y RegPrecise abren su
  portal. La aceptación queda registrada en `out/licenses/` y los datos no se
  redistribuyen.
  Incluye el botón **🔧 Reparar paquetes y paneles**, que instala en el venv
  los paquetes Python que falten y los paneles incluidos (sin red, sin sudo).
  Para las herramientas del sistema puedes marcar «Intentar también
  herramientas del sistema (sudo -n)» o copiar los comandos si sudo pide
  contraseña. Si sudo la pide, el botón **abre una terminal** para que la
  escribas allí (la app nunca la pide ni la guarda); al terminar vuelve y pulsa
  «Volver a comprobar». Equivalente por CLI:
  `python -m webapp.repair --dry-run` y `python -m webapp.repair --yes`.
- **Modelos opcionales (LMetalSite):** si quieres metales de novo, la app
  enlaza la descarga de ProtT5-XL (~11,3 GB) en Créditos/Estado y en
  [`docs/LMETALSITE.md`](LMETALSITE.md); no se incluye ni se descarga solo.
  Atajo: botón **⬇️ Configurar LMetalSite completo (~11,3 GB)** en Estado
  (abre una terminal) o `scripts/structure/run_lmetalsite.sh --bootstrap`
  (también existe `--download-model` para solo los pesos).
- **Descubrir → Catálogo**: explora los 442 genomas del proyecto (400 del
  catálogo + 42 legacy) por nombre de genoma u organismo, filtra y compara
  2–8 genomas; "Abrir como mi genoma" cambia el contexto de forma explícita.
  La tabla id→organismo (`data/catalog/genome_ids.tsv`) se regenera con
  `python3 tools/catalog/build_id_table.py --write`. El árbol de vida y las
  rutas del catálogo están en la misma sección.
- **Resultados → Descargas**: resultados del proyecto, corridas de Mis análisis
  y salidas de módulos (con manifiestos) en una sola página.
- **Avanzado → Benchmarks / API y CLI**: solo con **Modo experto** activado en
  la barra lateral (sub-perfil de Investigación).

Los modos antiguos y los enlaces `?modo=...` siguen funcionando: se redirigen a
su nueva sección.

### Análisis de función (catálogo primero)

La página **Plegado local** comprueba automáticamente el catálogo de estructuras
AFDB/Kaggle y reutiliza función, bolsillos y metales antes de calcular nada
nuevo. Detalle: [`FUNCTION_CATALOG.md`](FUNCTION_CATALOG.md).

## PROSITE local (opcional)

```bash
bash scripts/install_prosite.sh --yes
```

Guía: [`PROSITE.md`](PROSITE.md).

## ESMFold1 local en CPU (opcional)

Si no hay GPU y quieres plegar proteínas huérfanas de 50–400 aa:

```bash
bash scripts/install_folding_everywhere.sh --check
bash scripts/install_folding_everywhere.sh --yes
```

Guía y límites: [`FOLDING_EVERYWHERE.md`](FOLDING_EVERYWHERE.md). En la GUI:
**Avanzado → 🧬 Plegado local (ESMFold1 CPU)**.

## Verifica que quedó bien

```bash
bash install.sh --check          # resumen; rc=0 si lo obligatorio está
.venv/bin/python -m webapp.doctor --brief
```

En la GUI, la sección colapsada **🩺 Estado del sistema (primera vez)** del modo
*Anotar* muestra lo mismo y permite descargar datos o instalar paneles con un
botón (nunca ejecuta `sudo` ni instala nada sin que lo pidas).

## ¿Hasta dónde llega la instalación?

Antes de instalar, decide el nivel: un FASTA individual o el catálogo completo.
Los requisitos de disco/RAM/GPU/licencias y el flujo del catálogo (Linux) están
en [`FULL_CAPACITY.md`](FULL_CAPACITY.md).

## Opciones del instalador

| comando | qué hace | tiempo / tamaño |
|---|---|---|
| `bash install.sh` | solo `.venv` + dependencias Python + lanzador | ~2–5 min |
| `bash install.sh --full` | **recomendado**: herramientas + datos + paneles + lanzador | ~10–20 min, ~300 MB en disco |
| `bash install.sh --locked --full` | entorno exacto de `requirements-lock.txt` (reproducible) | + minutos de pip |
| `bash scripts/download_catalog.sh --yes` | catálogo NCBI de 400 FASTA (solo Linux) | >20 GB, horas |
| `bash install.sh --with-tools` | herramientas del sistema por apt (pide sudo): tRNAscan-SE, Infernal, HMMER, DIAMOND, barrnap, BLAST+ | ~2–5 min |
| `bash install.sh --with-data` | Swiss-Prot + base DIAMOND, Rhea y modelo ORCA (~220 MB) | ~5–15 min según red |
| `bash install.sh --with-panels` | paneles curados incluidos (dominios C, membrana, ncRNA, rRNA); **offline** | segundos, ~6 MB |
| `bash install.sh --check` | diagnóstico sin instalar nada (ejecuta `webapp.doctor`) | segundos |
| `bash install.sh --dry-run --full` | muestra el plan sin tocar el sistema | segundos |
| `bash install.sh --uninstall` | quita el lanzador del menú | segundos |

Notas:

- Las herramientas que apt no tenga en tu distribución se **reportan y no
  abortan** la instalación; la app desactiva solo las casillas que las
  necesitan.
- Si `--full` no puede instalar `requirements.txt` completo (p. ej. compilar
  ViennaRNA), cae a `requirements-annotator.txt` y lo avisa.
- `install.sh` no toca tu Python del sistema: crea `.venv` dentro del proyecto.
- `lanzar.sh` solo arranca la app; si falta el entorno te dice que ejecutes
  `bash install.sh` (no instala nada por su cuenta).

## Qué puedes analizar nada más instalar

Con un FASTA subido y sin datos del catálogo:

| capa | qué obtienes | la app lo calcula |
|---|---|---|
| Control de calidad | contigs, tamaño, GC, % anotado, regiones sin anotar | ✅ |
| CDS + proteínas | genes llamados con pyrodigal, traducciones, GFF3 | ✅ |
| tRNA / rRNA | features y conteos | ✅ con tRNAscan-SE/barrnap (los instala `--with-tools`) |
| ORFs nuevos | candidatos en regiones sin genes, con ranking | ✅ |
| Desiertos | regiones ≥3 kb sin señales de gen | ✅ |
| Operones y promotores | putativos por reglas de distancia y cajas σ70 | ✅ (hipótesis, no experimental) |
| Función A/B/C | hit Swiss-Prot, EC, accesión | ✅ con `--with-data` + DIAMOND |
| Dominios del camino C | familias Pfam del panel curado | ✅ con `--with-tools` + `--with-panels` |
| ncRNA | familias Rfam | ✅ con Infernal + `--with-panels` |
| Membrana/transporte | proteínas de membrana y GFF | ✅ con HMMER + `--with-panels` |
| oriC | GC skew + cajas DnaA; ORCA si está el modelo | ✅ parcial / ✅ con `--with-data` |
| Metabolismo | red Rhea + brechas (+ transporte) | opcional, con `--with-data` + DIAMOND |
| GO, sigma, TF, circuitos | cadena de módulos derivados | se ejecuta; rinde de verdad con las **tablas del proyecto** |
| Informe + descargas | informe Markdown, GFF3, proteínas, candidatos, resumen JSON | ✅ |

Lo que **no** puede hacer un FASTA nuevo sin las tablas del proyecto:
taxonomía local, TSS/TTS experimentales, catálogo de 400 genomas, PWMs/GO/
lexicón, comparación con genomas del catálogo. La GUI lo dice capa por capa.
El detalle de por qué los datos no se redistribuyen está en
[`../data/README.md`](../data/README.md) y [`../DATA_NOTICE.md`](../DATA_NOTICE.md).

## Instalación manual (sin instalador)

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements-annotator.txt   # GUI + anotación

# herramientas del sistema (opcionales, la app detecta las que falten)
sudo apt install trnascan-se infernal hmmer diamond-aligner barrnap ncbi-blast+

# datos públicos (~220 MB, opcional)
.venv/bin/python -m webapp.setup_data --data-root data

# paneles curados incluidos (offline, ~6 MB)
.venv/bin/python -m webapp.setup_data --data-root data --panels

# arrancar
.venv/bin/python -m streamlit run webapp/app.py
```

Para el pipeline completo (metabolismo, estructura, capas de catálogo):
`.venv/bin/pip install -r requirements.txt` (incluye ViennaRNA y M-CSA).
El paquete también se puede instalar con `pip install -e ".[dev]"`.

## Uso

### GUI

<http://localhost:8501>. Selector de idioma en la barra lateral: español,
inglés y chino simplificado (`?lang=en`, `?lang=zh`). La sección **Módulos**
permite probar y ejecutar cada módulo; **Módulos → Ramas** planifica una cadena
completa para un genoma del proyecto.

### CLI

```bash
.venv/bin/python -m webapp.pipeline genoma.fna --outdir results/
# o, si instalaste el paquete:
dna-annotate genoma.fna --outdir results/ --threads 8
```

Salidas: GFF3, proteínas, candidatos, desiertos, informe Markdown,
`summary.json` y —si las dependencias están— brechas metabólicas y capas
derivadas. Cada módulo deja además su manifiesto en
`out/<módulo>/<genoma>/run_manifest.json`.

### Datos del catálogo (opcional)

Los modos que exploran los 400 genomas necesitan tablas que no se
redistribuyen (RegulonDB, KEGG, DoriC, STRING…). Cómo generarlas:
[`../data/README.md`](../data/README.md), [`EXTERNAL_SOURCES.md`](EXTERNAL_SOURCES.md).

### Evidencia de canales y auditorías (opcional)

Los módulos `metabolic_completeness_audit` y `autopoiesis_audit` funcionan con
lo instalado, pero sus canales de dominios/homología/bolsillos necesitan
evidencia precalculada (requiere `diamond`, `hmmsearch` y, opcionalmente,
`p2rank`):

```bash
python -m tools.metabolism.precompute_channel_evidence \
    --genomes ecoli_k12 subtilis --threads 8
python -m tools.metabolism.benchmark_candidate_recovery \
    --genomes ecoli_k12 subtilis --max-holdouts 6 --mask-environment
```

Sin esa evidencia, los canales quedan `not_checked`/`unknown` y la app lo
declara. El panel **🩺 Estado del sistema → Auditorías** muestra si falta el
mapa de dominios esperados, la evidencia por genoma o las salidas de los
módulos, y da el comando de arreglo.

## Actualizar

```bash
git pull
bash install.sh --full     # idempotente: solo instala lo que falte
```

## Problemas frecuentes

| síntoma | causa | arreglo |
|---|---|---|
| `python3 -m venv` falla | falta el paquete del sistema | `sudo apt install python3-venv` |
| Todo aparece ❌ en «Herramientas» | ejecutaste la app con el Python del sistema, no con `.venv` | usa `./lanzar.sh` o `.venv/bin/python -m streamlit run webapp/app.py` |
| `diamond: command not found` | falta DIAMOND | `bash install.sh --with-tools` |
| Faltan Swiss-Prot/Rhea | no se descargaron | `bash install.sh --with-data` |
| «Dominios/membrana no disponibles» | paneles sin instalar/presionar | `bash install.sh --with-panels` (y `hmmpress`, paquete `hmmer`) |
| tRNA/rRNA desactivados | tRNAscan-SE/barrnap no instalados | `bash install.sh --with-tools`; la app sigue funcionando sin ellos |
| No hay datos del catálogo | el repositorio no los incluye (licencias) | ver [`../data/README.md`](../data/README.md) |
| «Auditorías» en la GUI marcadas ⚠️ | falta evidencia de canales o salidas de auditoría | ejecuta `python -m tools.metabolism.precompute_channel_evidence --genomes ecoli_k12 subtilis`; para salidas, ejecuta los módulos |
| Puerto 8501 ocupado | otra app usándolo | `./lanzar.sh` busca el siguiente libre; o `--server.port 8502` |
| La app no abre el navegador | entorno sin `xdg-open` | entra a mano a `http://localhost:8501` |
| El menú no muestra la app | GNOME no confía en el `.desktop` | clic derecho → *Permitir lanzar*; o `bash install.sh` de nuevo |
| Windows/macOS | no hay instalador nativo | usa Docker: [`INSTALL_DOCKER.md`](INSTALL_DOCKER.md) |

Si nada de esto resuelve el problema, `bash install.sh --check` y
`.venv/bin/python -m webapp.doctor --json > diagnostico.json` dan un informe
completo para adjuntar a un issue.

## Límites

- La app **no** se conecta a internet salvo que actives servicios externos
  (p. ej. ESMFold por Neurosnap): tus FASTA se quedan en tu equipo.
- No se redistribuyen las bases con licencia académica; los modos de catálogo
  quedan vacíos hasta que generes esos datos.
- No convierte una hipótesis en función confirmada: cada TSV declara evidencia
  y límites.
- El paquete pip aislado no incluye `scripts/`; para el pipeline completo se
  recomienda el clon del repositorio (como en este documento).

### Accesibilidad y usabilidad

- Auditoría estática: `python3 tools/gui/a11y_audit.py --check` (0 violaciones).
- Límites y checklist manual: [`docs/ACCESSIBILITY.md`](ACCESSIBILITY.md).
- Protocolo para sesiones con estudiantes e investigadores:
  [`docs/USABILITY_TEST.md`](USABILITY_TEST.md).

## Salidas de los módulos

El mapa de entradas/salidas, la carpeta histórica `data/sigma/` y las salidas
nuevas en `out_fl/` está en [`OUTPUTS.md`](OUTPUTS.md).
