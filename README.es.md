# 🧬 Anotador de ADN bacteriano

🌐 **Español** · [English](README.md) · [中文](README.zh.md)

[![CI](https://github.com/Krim10000/Bacterial-DNA-Annotator/actions/workflows/ci.yml/badge.svg)](https://github.com/Krim10000/Bacterial-DNA-Annotator/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/Krim10000/Bacterial-DNA-Annotator)](https://github.com/Krim10000/Bacterial-DNA-Annotator/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24469732.svg)](https://doi.org/10.5281/zenodo.24469732)
[![Versión](https://img.shields.io/badge/versión-2.22.3-blue)](CHANGELOG.md)
[![Licencia](https://img.shields.io/badge/licencia-MIT-green)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%20|%203.11%20|%203.12-blue)](pyproject.toml)
[![Idiomas](https://img.shields.io/badge/idiomas-ES%20|%20EN%20|%20ZH-purple)](#-idiomas)

Anota genomas bacterianos **desde cero**, encuentra genes que nadie había
anotado, reconstruye rutas metabólicas, busca las brechas que le impiden vivir
y propone operones y promotores. Todo corre en tu computador y se maneja desde
una interfaz web.

Pensado para que lo use un estudiante de secundaria sin miedo y un
investigador con datos propios: cada resultado declara **de dónde sale**, con
qué **confianza** y qué **no** prueba.

También **audita** las rutas metabólicas paso a paso y comprueba si una célula
mantiene sus subsistemas con un medio declarado (autopoiesis), con evidencia
explícita y sin score global.

> **No necesitas GPU.** La anotación, A/B/C, dominios, membrana, complejos,
> brechas, operones y navegador funcionan en CPU. La GPU es opcional y solo se
> usa para estructura (ESMFold/AlphaFold-Multimer/Boltz) y coevolución.
> No convierte una hipótesis en función confirmada.
> Ver [`docs/CPU_GPU_LIMITS.md`](docs/CPU_GPU_LIMITS.md) · [`docs/WORK_PLAN.md`](docs/WORK_PLAN.md) · [`docs/UX_SPRINT.md`](docs/UX_SPRINT.md) · [`docs/RMSX.md`](docs/RMSX.md) · [`docs/TAXONOMY_AUTO.md](docs/TAXONOMY_AUTO.md) · [`docs/BENCHMARK_ENV.md](docs/BENCHMARK_ENV.md) · [`docs/BREACH_CLOSURE.md](docs/BREACH_CLOSURE.md) · [`docs/MOBILE_COVERAGE.md](docs/MOBILE_COVERAGE.md) · [`docs/ANNOTATION_PARITY.md](docs/ANNOTATION_PARITY.md) · [`docs/STRUCTURE_VIEWER.md`](docs/STRUCTURE_VIEWER.md) · [`docs/PACKAGING.md](docs/PACKAGING.md) · [`docs/REMOTE_HOMOLOGY.md](docs/REMOTE_HOMOLOGY.md) · [`docs/COMPLEX_HOLDOUT.md](docs/COMPLEX_HOLDOUT.md) · [`docs/OPERON_BENCHMARK.md](docs/OPERON_BENCHMARK.md) · [`docs/EXTERNAL_BENCHMARK.md](docs/EXTERNAL_BENCHMARK.md) · [`docs/BENCHMARK_LAYERS.md`](docs/BENCHMARK_LAYERS.md) · [`docs/MODEL_CLUSTERS_CALIBRATION.md`](docs/MODEL_CLUSTERS_CALIBRATION.md) · [`docs/REGULATION_AUTO.md`](docs/REGULATION_AUTO.md).

![Resultados de anotación](webapp/screenshot_v2_results.png)

## 🧭 Alcance de un vistazo

> **Autopoiesis:** una bacteria es una red de reacciones que produce sus
> propios componentes; una brecha en el límite, la información, la energía o un
> cofactor es una brecha de cierre.
> [`docs/AUTOPOIESIS.md`](docs/AUTOPOIESIS.md).
>
> **Principio:** el ADN, el ARN y las proteínas son tres idiomas; **el contexto
> es rey**. La secuencia da las palabras; el operón, la estructura y el linaje
> dan el significado. Nota completa:
> [`docs/ENFOQUE_IDIOMAS_CONTEXTO.md`](docs/ENFOQUE_IDIOMAS_CONTEXTO.md).

La idea es ir de una secuencia de ADN a la especie, sus proteínas, rutas
metabólicas, operones y bucles de regulación, siempre con evidencia y límites.

| capa | estado |
|---|---|
| Especie / taxonomía | 🟡 implementado en 10 genomas piloto |
| Genes, proteínas y ORFs no anotados | ✅ implementado |
| Función / EC / UniProt | ✅ automático (caminos A/B/C en `protein_paths.tsv`) |
| oriC (ORCA + GC skew) | ✅ automático en FASTA nuevo; DoriC opcional con accession |
| Rutas metabólicas y brechas | ✅ implementado |
| Auditoría de completitud metabólica | ✅ implementada (K-12 / B. subtilis); tipo de hueco + enzimas candidatas con ≥2 canales independientes |
| Auditoría de autopoiesis | ✅ implementada (6 subsistemas, 4 estados, sin score global; exige medio/condición) |
| Operones y promotores | 🟡 precalculado en los 400; automático por reglas en FASTA nuevo (hipótesis) |
| Membrana/transporte | ✅ automático en FASTA nuevo si HMMER + panel Pfam están instalados |
| Bucles de regulación | 🟡 parcial: candidatos/operadores; dirección/magnitud bloqueadas por GPU y experimentos |
| Complejos proteicos (CPU) | 🟡 vecindad + prior K-12 + transferencia por ortología; sin predicción cuaternaria |
| Reducción de desconocidas (400 genomas) | 🟡 parcial: filtros baratos y gating estructural; falta completar estructuras |
| Modelo de lenguaje de ADN | ⛔ experimental, no evaluado |

## 🧩 Complejos y la palabra “subunit”

Los complejos corren en CPU y **no** son un predictor de estructura cuaternaria:

- firmas curadas por vecindad (mismo contig, misma hebra, ≤300 pb);
- modelo genómico K-12 (`scripts/complexes/build_candidates.py`);
- catálogo ComplexPortal K-12 y transferencia por ortología recíproca;
- catálogo ComplexPortal por especie (`fetch_complexportal.py`), opcional.

Estados explícitos:

```text
complex_complete / complex_inferred_complete   verde / azul
complex_incomplete / complex_suspected          amarillo
complex_candidate                               amarillo
complex_ambiguous                               naranja
not_evaluated                                   gris
```

Un complejo amarillo **no cierra una brecha metabólica**. Una brecha solo se
asocia si una EC/Rhea del complejo produce exactamente ese metabolito.

### “subunit” en el hit de DIAMOND

DIAMOND no dice si una proteína es subunidad. `subunit_hint` solo indica que el
nombre del producto en Swiss-Prot contiene *subunit* o *component*:

```text
subunit_hint = named_subunit
subunit_evidence = product_name_only
```

Medición en K-12 contra el catálogo curado ComplexPortal:

| métrica | valor |
|---|---:|
| proteínas con subunit/component en el nombre | 513 |
| fuera del catálogo curado | 105 (20,5 %) |
| precisión del nombre vs catálogo | 79,5 % |
| recall del nombre vs catálogo | 55,8 % |
| subunidades curadas sin “subunit” en el nombre | 44,2 % |

El 20,5 % está **fuera del catálogo, no probado como falso**: varias son
subunidades reales que el catálogo no cubre (DNA polimerasa III, L36B
ribosómica, transportadores ABC). La tasa real de nombres falsos necesita
verdad experimental. Detalle: [`docs/SUBUNIT_NAMES.md`](docs/SUBUNIT_NAMES.md) · [`docs/COMPLEX_COVERAGE.md`](docs/COMPLEX_COVERAGE.md).

Comandos:

```bash
python scripts/complexes/transfer_orthology.py
python scripts/complexes/fetch_complexportal.py --taxid <taxid>   --functional <genoma>/functional.tsv --genes <genoma>/genes.tsv
python tools/audit_subunit_names.py
```

Transferencia, masa y perfil filogenético:
[`docs/COMPLEX_TRANSFER.md`](docs/COMPLEX_TRANSFER.md). Límites de catálogo:
[`docs/COMPLEX_CATALOGS.md`](docs/COMPLEX_CATALOGS.md) · [`docs/COMPLEX_MODEL_400.md`](docs/COMPLEX_MODEL_400.md) · [`docs/CPU_GPU_LIMITS.md`](docs/CPU_GPU_LIMITS.md) · [`docs/WORK_PLAN.md`](docs/WORK_PLAN.md) · [`docs/UX_SPRINT.md`](docs/UX_SPRINT.md) · [`docs/RMSX.md`](docs/RMSX.md) · [`docs/TAXONOMY_AUTO.md](docs/TAXONOMY_AUTO.md) · [`docs/BENCHMARK_ENV.md](docs/BENCHMARK_ENV.md) · [`docs/BREACH_CLOSURE.md](docs/BREACH_CLOSURE.md) · [`docs/MOBILE_COVERAGE.md](docs/MOBILE_COVERAGE.md) · [`docs/ANNOTATION_PARITY.md](docs/ANNOTATION_PARITY.md) · [`docs/STRUCTURE_VIEWER.md`](docs/STRUCTURE_VIEWER.md) · [`docs/PACKAGING.md](docs/PACKAGING.md) · [`docs/REMOTE_HOMOLOGY.md](docs/REMOTE_HOMOLOGY.md) · [`docs/COMPLEX_HOLDOUT.md](docs/COMPLEX_HOLDOUT.md) · [`docs/OPERON_BENCHMARK.md](docs/OPERON_BENCHMARK.md) · [`docs/EXTERNAL_BENCHMARK.md](docs/EXTERNAL_BENCHMARK.md) · [`docs/BENCHMARK_LAYERS.md`](docs/BENCHMARK_LAYERS.md) · [`docs/MODEL_CLUSTERS_CALIBRATION.md`](docs/MODEL_CLUSTERS_CALIBRATION.md) · [`docs/REGULATION_AUTO.md`](docs/REGULATION_AUTO.md).

Implementación, tasas de éxito y lecciones de oriC: [`docs/ORIC.md`](docs/ORIC.md).

Estado completo, límites de GPU y política de Kaggle:
[`docs/ROADMAP.md`](docs/ROADMAP.md).

> **v2.8.0 (2026-12-13):** **ventana de términos por base**: resumen,
> enlace oficial, casilla de aceptación y descarga automática de las
> fuentes con licencia (RegulonDB, KEGG, BSGatlas, STRING, PRODORIC,
> DBTBS, BATTER).

> **v2.7.0 (2026-12-12):** **catálogo NCBI de 400 genomas** con un botón
> (Linux), instalación reproducible `--locked`, guía de capacidad completa
> y formulario local de usabilidad.

> **v2.6.0 (2026-12-11):** botones en Estado para **todos los recursos
> externos** (Pfam, GO, scripts de taxonomía/regulación/PWMs/AFDB, datos)
> y enlaces a bases con licencia. Sin comandos que copiar.

> **v2.5.0 (2026-12-10):** **bootstrap de LMetalSite con un botón** desde
> Sistema → Estado: clona el repo, crea el entorno Python 3.8 y descarga
> ProtT5-XL (~11,3 GB) en una terminal.

> **v2.4.0 (2026-12-09):** la descarga del catálogo KEGG ya es un **botón**
> en Sistema → Estado (y una comprobación de salud); `ipython-genutils`
> queda fijado y el visor 3D deja de fallar.

> **v2.3.0 (2026-12-08):** los botones de reparación que necesitan sudo
> ahora **abren una terminal** para que escribas la contraseña allí; la app
> nunca la pide. `fastANI` se instala por apt.

> **v2.2.0 (2026-12-07):** el modelo ProtT5-XL de LMetalSite (~11,3 GB)
> ahora tiene enlaces de descarga visibles en Créditos/Estado y un flag
> `--download-model`; el modelo no se redistribuye (CC BY-NC-ND 4.0).

> **v2.1.0 (2026-12-06):** **reparación con un botón** desde *Sistema →
> Estado* (`webapp/repair.py`): instala paquetes Python y paneles que
> falten, con intento opcional `sudo -n` para herramientas del sistema.

> **v2.0.0 (2026-12-06):** Fase 4 completa el rediseño de la GUI —
> **navegador 8× más rápido** (caché de TSV + loaders vectorizados),
> auditoría de accesibilidad con 0 violaciones y protocolo de usabilidad.
> **Ningún cambio científico.**

> **v1.9.0 (2026-12-05):** Fase 3 — **catálogo con "abrir como mi genoma"**,
> comparación de 2–8 genomas, descargas unificadas y **modo experto** con
> benchmarks y API/CLI. **Ningún cambio científico.**

> **v1.8.0 (2026-12-04):** Fase 2 del rediseño de la GUI — **una página por
> pregunta**: Regulación (sigma, etiquetas, regulón, ciclos) y Estructura
> (pockets, metales, mecánica, 3D) agrupadas en subvistas, con los enlaces
> históricos `?modo=` redirigidos. **Ningún cambio científico.**

> **v1.7.0 (2026-12-03):** la GUI estrena **perfil Estudiante / Investigación**,
> un contexto único visible (Mi genoma / Catálogo), navegación por 7 secciones
> de tarea, wizard de anotación en 3 pasos, *Mis análisis* y una plantilla de
> resultado en tres niveles. **Ningún cambio científico:** ver
> [`docs/GUI_REDESIGN_2026-12.md`](docs/GUI_REDESIGN_2026-12.md).

> **v1.6.0 (2026-12-01):** refactor de arquitectura. GenomeIR es ahora la
> fuente única de nodos, aristas y circuitos; cada módulo declara un entregable
> con documentación y créditos generados; la GUI ejecuta *ramas* de módulos y
> la navegación vive en un solo registro; las salidas se guardan como
> `out/<módulo>/<genoma>/` con un `run_manifest.json` por ejecución. **Ningún
> resultado científico cambió:** ver [`docs/REFACTOR_2026-12.md`](docs/REFACTOR_2026-12.md).

## ⚡ Instalación en Ubuntu (3 pasos)

```bash
git clone https://github.com/Krim10000/Bacterial-DNA-Annotator.git DNA_TOKEN_BAC
cd DNA_TOKEN_BAC
bash install.sh --full
```

`install.sh --full` crea un entorno virtual, instala las dependencias de Python
y del sistema, descarga Swiss-Prot, Rhea y el modelo ORCA (~220 MB), instala los
paneles curados incluidos (offline, ~6 MB) y añade **«Anotador de ADN» al menú
de aplicaciones**. Después:

- abre **Anotador de ADN** desde Aplicaciones, o
- ejecuta `./lanzar.sh` (doble clic también funciona);
- si quieres el acceso directo en el Escritorio:
  `bash scripts/install_desktop_launcher.sh`;
- comprueba que todo está con `bash install.sh --check` o, dentro de la app, en
  el panel colapsado **🩺 Estado del sistema (primera vez)** del modo *Anotar*.

Opciones del instalador:

| comando | qué hace |
|---|---|
| `bash install.sh` | entorno + lanzador (sin herramientas ni datos) |
| `bash install.sh --full` | **recomendado**: herramientas + datos (~220 MB) + paneles incluidos + lanzador |
| `bash install.sh --with-tools` | + tRNAscan-SE, barrnap, HMMER, DIAMOND, BLAST+ (pide sudo) |
| `bash install.sh --with-data` | + Swiss-Prot/base DIAMOND, Rhea y modelo ORCA (~220 MB) |
| `bash install.sh --with-panels` | + paneles curados incluidos (offline, ~6 MB) |
| `bash install.sh --check` | solo diagnóstico: qué falta y cómo arreglarlo |
| `bash install.sh --dry-run` | muestra lo que haría, sin tocar nada |
| `bash install.sh --uninstall` | quita el lanzador del menú |

Guía completa, verificación y problemas frecuentes: [`docs/INSTALL.md`](docs/INSTALL.md).

¿Windows o macOS? Usa Docker: [`docs/INSTALL_DOCKER.md`](docs/INSTALL_DOCKER.md).

Actualizaciones y cómo suscribirse a las releases: [`docs/UPDATES.md`](docs/UPDATES.md).

En GNOME, la primera vez que ejecutes un `.desktop` puede que tengas que
marcarlo como de confianza (clic derecho → *Permitir lanzar*). El instalador ya
lo deja en `~/.local/share/applications`.

### Alternativa manual

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements-annotator.txt
.venv/bin/python -m streamlit run webapp/app.py
```

Abre <http://localhost:8501>.

### Demo incluida (sin descargar datos)

En **🧬 Navegador de genoma** elige el genoma **`demo`**, o pulsa
**🧬 Explorar la demo del navegador** en la pantalla de inicio. Son 150 kb de
*Chlorobaculum tepidum* anotados desde cero: genes predichos con pyrodigal y
operones agrupados por proximidad y hebra. Sirve para probar el navegador y las
fichas al hacer clic; **no** es evidencia experimental ni se usa en las
métricas del proyecto. El resto de modos necesita los datos del proyecto.

## ⏱️ Requisitos y tiempos

| | mínimo | recomendado |
|---|---|---|
| Sistema | Ubuntu 22.04/24.04, macOS o WSL | Ubuntu 24.04 |
| Python | 3.10 | 3.11 o 3.12 |
| RAM | 8 GB | 16 GB |
| Disco | 10 GB | 25 GB con todas las bases |
| CPU | 4 núcleos | 8 núcleos |
| GPU | **no hace falta** | opcional para ESMFold |
| Red | solo para la primera descarga | — |

Tiempos aproximados en un portátil de 8 núcleos sin GPU:

| paso | tiempo |
|---|---|
| Anotar un genoma de ~5 Mb | 1–3 min |
| Buscar ORFs no anotados | ~5 s por genoma |
| Red metabólica y brechas | ~2 min por genoma |
| Operones por reglas | ~8 s por genoma |
| Horquillas de terminación | 1–10 min por genoma |
| Comparar dos genomas | 1–5 min |
| ESMFold (API Neurosnap) | 1–2 min por proteína (~0,04 créditos) |
| Entrenar el modelo de ADN | horas en GPU (no hace falta para anotar) |

La app muestra esta misma tabla en **⏱️ ¿Qué necesito y cuánto tarda?**, junto
con un glosario para quien nunca oyó hablar de DIAMOND, HMMER o un operón.

## 🌐 Idiomas

La interfaz está en **español, inglés y chino simplificado**. El selector está
al principio de la barra lateral y se recuerda en el equipo. También puedes
enlazar directamente:

```
http://localhost:8501/?lang=en
http://localhost:8501/?lang=zh
```

Los **datos no se traducen**: los productos génicos, las rutas y las etiquetas
del pipeline se muestran tal como los produce la fuente. Para añadir un idioma,
copia `webapp/locales/en.json`, traduce los valores y añade el código en
`webapp/i18n.py`; `tests/test_i18n.py` comprueba que no falte ninguna clave.

## 🖥️ La interfaz

La barra lateral se agrupa por contexto, no por tipo de archivo:

| grupo | para qué |
|---|---|
| 🧬 **Anotar** | subes uno o varios FASTA y conviertes uno en la especie activa |
| 🦠 **Especie activa** | navegador, rutas metabólicas, sigma (con 3D y bolsillos), regulación, estructura y composición del genoma cargado |
| 📚 **Catálogo de genomas** | los 400 genomas precalculados; navegar no cambia la especie activa |
| 🛠️ **Herramientas** | 90 módulos, reportes e hipótesis precalculadas |
| ⚙️ **Sistema** | créditos, licencias y genomas de referencia |

### El ADN es clicable

En el navegador, cada gen, operón, promotor, horquilla y sospecha metabólica
tiene una ficha: al pulsarlo se muestra producto, coordenadas, hebra, EC,
confianza, cajas −10/−35, ΔG, genes vecinos y la interpretación de esa pista.
El detalle no sustituye la tabla: la complementa.

También puedes buscar por coordenada (`1000000-1050000`), gen (`thrA`),
producto (`proteasa`), EC o reacción (`RHEA:12345`), y compartir un enlace a
una región con `?genoma=...&contig=...&pos=...`.

### Descargas para investigación

Cada tabla tiene su botón de descarga en TSV/CSV; los informes se descargan en
Markdown y los resultados estructurados en JSON. Los GFF3 se pueden abrir en
Artemis, IGV o NCBI. En **Brechas** están las descargas de revisión, evidencia
y candidatos de mapeo; en **Completitud**, el informe de rutas esenciales.

Los archivos llevan columnas de **evidencia, confianza y estado**. No hay
resultados «confirmados» sin EC, contexto o experimento.

## 🔬 Qué calcula

```
FASTA
  ├─ CDS (pyrodigal), tRNA (tRNAscan-SE), rRNA (barrnap)
  ├─ ORFs no anotados (motor ghost) + ESM-2 opcional
  ├─ Desiertos de anotación (≥3 kb sin señales)
  ├─ Red metabólica (DIAMOND + Swiss-Prot + Rhea)
  │    └─ brechas, cierres por dominio/homología, transporte
  ├─ Auditoría de completitud: tipo de hueco + enzimas candidatas
  ├─ Operones: reglas deterministas, promotores, horquillas
  ├─ oriC (ORCA), rRNA (Infernal/Rfam), complejos proteicos
  ├─ Bolsillos, metales en bolsillos, alostería en bolsillos
  ├─ Coste de aminoácidos, clases de proteína por capas, GO y etiquetas
  ├─ Factores sigma con estructura 3D y bolsillos
  ├─ Móviles/defensa, membrana, taxonomía, cadenas
  ├─ Auditoría de autopoiesis: 6 subsistemas, 4 estados (sin score global)
  └─ Informe + GFF3 + TSV/JSON descargables
```

Cada etapa es idempotente y se puede correr por separado:

```bash
bash run_pipeline.sh doctor        # comprobar entorno
bash run_pipeline.sh components    # verdad de referencia y componentes
bash run_pipeline.sh rules         # operones por reglas (8 s)
bash run_pipeline.sh hairpins      # horquillas de terminación
bash run_pipeline.sh closure       # cierres de brecha
```

Cadena CPU de estructura (sin GPU; detalle en
[`docs/PIPELINE_CPU.md`](docs/PIPELINE_CPU.md)):

```bash
bash run_pipeline.sh sigma_kaggler          # indexa bloques ESMFold/Kaggler
bash run_pipeline.sh sigma_p2rank           # P2Rank tier A, 4 jobs, reanudable
bash run_pipeline.sh sigma_complex_scores out/afm/   # ingiere ipTM/PAE
```

Sin argumentos **no** se ejecuta todo: hay que pedir la etapa.

## 🦠 Especie activa vs catálogo

La GUI mantiene dos contextos separados:

- **Especie activa** — el genoma con el que trabajas: navegador, proteínas,
  regulación, sigma, estructura, composición y rutas metabólicas.
- **Catálogo de genomas** — los 400 genomas precalculados. Navegar por él no
  cambia la especie activa; para trabajar con uno hay que abrirlo explícitamente.

La especie activa se ve siempre con su origen (`Catálogo`, `FASTA subido` o
`Demo`). Sigma tiene su propia vista **3D y bolsillos**, y al pulsar un gen sigma
en el navegador se muestran automáticamente el monómero 3D y sus bolsillos.

## 🧩 Módulos

Hay **90 módulos autodescubiertos** en `modules/`, todos con contrato,
autoprueba y créditos. Los **25 módulos de lectura** siguientes responden una
pregunta cada uno:

- `annotation`, `rrna`, `oric`, `metabolism`, `evidence`, `protein_cost`
- `tf_candidates`, `protein_class`, `ncrna_go`, `regulation`, `labels`, `go_mf_cc`, `go_bp`
- `sigma`, `structure`, `pockets`, `pocket_metals`, `pocket_allostery`
- `complexes`, `mobile`, `ghost`, `taxonomy`, `membrane`, `targets`, `validation`
- **`metabolic_completeness_audit`**, **`autopoiesis_audit`**, **`metabolic_closure_cycle`**, **`autopoiesis_closure_workflow`** (auditorías, ciclo y flujo de un botón)

Las dos auditorías nuevas (2026-12) son módulos completos, no lectores:

- **`metabolic_completeness_audit`** — paso a paso en rutas KEGG: presente/
  ausente y tipo de hueco (`enzyme_present`, `missing_enzyme`,
  `missing_annotation`, `missing_transport`, `environment_supplied`,
  `auxotrophy_candidate`, `unknown`). Las candidatas exigen **≥2 canales de
  evidencia independientes**; son prioridades de validación, nunca "función
  demostrada". K-12: **49 `candidate` / 2.951 weak**; B. subtilis: **127 / 2.873**.
  Benchmark leave-one-out enmascarado: gen oculto en **rank 1 en 12/12 holdouts**.
- **`autopoiesis_audit`** — 6 subsistemas con 4 estados (`self_maintaining`,
  `partial`, `requires_environment`, `unknown`), **sin score único** ni veredicto
  global sin medio. K-12 20/19/3/6; B. subtilis 19/21/0/8. Créditos y
  agradecimiento a Maturana y Varela en `CREDITOS.md`.

Detalle: [`docs/METABOLIC_COMPLETENESS.md`](docs/METABOLIC_COMPLETENESS.md) ·
[`docs/AUTOPOIESIS_AUDIT.md`](docs/AUTOPOIESIS_AUDIT.md).

Los bolsillos están separados por pregunta: **`pockets`** detecta geometría,
**`pocket_metals`** clasifica evidencia de iones y **`pocket_allostery`**
clasifica el prior alostérico. No hay un mega-módulo de estructura.

Al anotar un FASTA nuevo se ejecuta primero el pipeline base y después la
**cadena de módulos derivados** en orden de dependencia:

```text
protein_cost → tf_candidates → ncrna_go → go_mf_cc → go_bp → labels → sigma
```

Un módulo no arranca si su dependencia falló; los pasos omitidos declaran el
motivo. Ver [`docs/FASTA_PIPELINE.md`](docs/FASTA_PIPELINE.md).

- Índice de módulos: [`modules/README.md`](modules/README.md)
- Benchmarks: [`benchmarks/registry.tsv`](benchmarks/registry.tsv)
- Procedencia: [`provenance/sources.tsv`](provenance/sources.tsv)
- Contrato: [`docs/MODULES.md`](docs/MODULES.md)

Cada módulo se puede probar sin GUI:

```bash
python -m modules --list
python -m modules --plan-fasta
python -m modules --selftest sigma
```

Los tres idiomas de la interfaz (español, inglés y chino) comparten el mismo
catálogo; una cadena sin traducir cae al español en vez de romper la interfaz.

## 📦 Datos: qué incluye el repositorio y qué no

Este repositorio **no redistribuye** RegulonDB, KEGG, DoriC, STRING, DBTBS ni
BATTER: tienen licencias académicas o de suscripción. Se descargan en tu equipo
con los scripts indicados y quedan fuera de git. Las bases que sí se pueden
redistribuir (Rfam, Pfam, UniProt, PDB, AlphaFold DB, Rhea, ChEBI) tampoco se
versionan por tamaño: se descargan una vez.

- Régimen completo: [`DATA_NOTICE.md`](DATA_NOTICE.md).
- Cómo regenerar cada base: [`docs/INSTALL.md`](docs/INSTALL.md) y
  [`docs/EXTERNAL_SOURCES.md`](docs/EXTERNAL_SOURCES.md).
- Datos de demostración: `webapp/samples/demo.fna` y `demo1b.fna`.

La app funciona sin datos del proyecto para **anotar un FASTA**. Los modos que
exploran los 400 genomas necesitan que esos datos estén generados o
descargados; si faltan, la app lo dice y muestra el comando.

## 🖥️ GPU

| etapa | GPU | estado en v1.0 |
|---|---|---|
| Anotación, brechas, operones, navegador | no | ✅ incluido |
| Filtros estructurales (Foldseek, P2Rank, AlphaFill) | no | ✅ incluido |
| ESMFold por Neurosnap | no (remoto) | ☁️ opcional, consume crédito |
| ESMFold local | ≥16 GB VRAM | ⛔ no incluido |
| Entrenamiento/evaluación del modelo de ADN | A10G | ⚠️ experimental, no evaluado |
| MM/GBSA, ABFE, dinámica molecular | GPU | ⛔ fuera de v1.0 |

Detalle, evidencia y costes en [`docs/GPU_STATUS.md`](docs/GPU_STATUS.md).

## 🙏 Créditos

**Autor:** Camilo Rojas Bravo — Ingeniero en Biotecnología, titulado de la Universidad de Santiago de Chile (USACH); sin afiliación institucional actual — Camilo.Rojas@usach.cl.

**Asistencia de desarrollo:** DeepSeek Harness (DSH) con el modelo DeepSeek,
**noviembre de 2026**, en revisión de código, traducción de la interfaz,
documentación, pruebas de GUI y empaquetado. Las decisiones científicas, los
datos y la validación son responsabilidad del autor.

Este proyecto se apoya en programas y bases de datos de terceros: pyrodigal,
DIAMOND, HMMER, Infernal, tRNAscan-SE, barrnap, ViennaRNA, Streamlit, Rhea,
RegulonDB, UniProt, Pfam, Rfam, Foldseek, P2Rank, AlphaFill, M-CSA, LMetalSite, MIB2, ESM-2 y
muchos más. Cada uno tiene su autoría, su cita y su licencia en la página
**Créditos**, en el registro central [`CREDITOS.md`](CREDITOS.md) y en
[`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md).

## 📄 Citación y licencia

- Cita con [`CITATION.cff`](CITATION.cff) o con
  [`AUTHORS.md`](AUTHORS.md#cómo-citar). DOI de esta versión:
  [10.5281/zenodo.24469732](https://doi.org/10.5281/zenodo.24469732).
- Código original: **MIT** ([`LICENSE`](LICENSE) y [`LICENSE-SCOPE.md`](LICENSE-SCOPE.md)).
- Dependencias: conservan su licencia. **pyrodigal, orcapy, DIAMOND,
  tRNAscan-SE y barrnap son GPL-3.0**; cualquier distribución que las empaquete
  (imagen Docker, `.deb`, servicio) debe cumplir la GPL-3.0.
- Datos: [`DATA_NOTICE.md`](DATA_NOTICE.md).

## 📁 Estructura

```
modules/           90 módulos autodescubiertos: contrato, entregable y ficha
  branches.py      ramas declarativas de módulos (orquestador de la GUI)
webapp/            interfaz Streamlit, navegación (pages.py), i18n, navegador
  locales/         es.json, en.json, zh.json (+ _source.json)
  components/      componente del genoma clicable (sin build)
  samples/         dos FASTA de demostración
  panels/          paneles Pfam/Rfam incluidos (instalación offline)
  doctor.py        diagnóstico de instalación (python -m webapp.doctor)
  onboarding.py    panel de primera vez y capas omitidas
tools/             utilidades, generadores de docs/créditos y auditorías
  modules/         docgen, sync_credits, generate_registry, audit_contract
docs/              arquitectura, contrato, layout de datos, i18n, GPU, decisiones
data/              catálogo y tablas precalculadas (solo lectura; no se publica)
out/               salidas derivadas por módulo/genoma + run_manifest.json
benchmarks/        registro de benchmarks por módulo
provenance/        registro de fuentes con IDs SRC:...
scripts/           scripts históricos por etapa (cuarentena; ver scripts/README.md)
tests/             contrato, i18n, GenomeIR, ramas y GUI
install.sh / lanzar.sh / run_pipeline.sh   instalación, arranque y pipeline
docker/            Dockerfile y entrypoint (Windows/macOS vía Docker)
```

## ⚠️ Límites conocidos

- La predicción de operones por secuencia se queda en **F1 ≈ 0.78–0.81**; dos
  métodos independientes convergen ahí.
- Las **horquillas son una pista, no una frontera**: 70 de los 375 terminadores
  curados de K-12 están dentro de su operón y ~10 % son dependientes de Rho.
- El lado **3′** de los operones está poco cubierto: los TTS cubren el 16 % de
  las fronteras frente al 61 % de los TSS.
- Los componentes curados existen solo para *E. coli* K-12; para el resto se
  predicen desde la secuencia.
- El **modelo de ADN no está evaluado** en esta versión (sin GPU). No se usa
  para anotar.
- Una brecha **no prueba** que falte una enzima: puede ser un gen no anotado,
  transporte, ruta alternativa o un falso positivo. La app lo dice en cada
  ficha.

## 🇬🇧 English summary

Bacterial genome annotator with a Streamlit GUI (Spanish, English, Simplified
Chinese), a clickable genome browser, metabolic gap analysis and downloadable
GFF3/TSV/JSON reports. It runs on CPU; no GPU is required for annotation. It
does **not** redistribute RegulonDB, KEGG, DoriC, STRING, DBTBS or BATTER data:
they are downloaded locally under their own terms. Original code is MIT;
third-party components keep their licenses (several are GPL-3.0). Author:
Camilo Rojas Bravo (Biotechnology Engineer, graduated from USACH;
currently without an institutional affiliation; Camilo.Rojas@usach.cl).
Development assistance:
DeepSeek Harness with DeepSeek, November 2026.

Benchmark frente a Prokka, Bakta, DRAM, CarveMe y otras herramientas: [`docs/BENCHMARK.md`](docs/BENCHMARK.md).

## 🤝 Soporte y colaboración

La ayuda más útil es **benchmark, datos, revisión nativa, créditos de cómputo y
código**. Ahora mismo hacen falta: benchmark contra Bakta/Prokka/DFAST,
revisión de terminología china, pruebas en macOS/WSL2, `protein_query` y
validación de operones.

**Todavía no hay enlace de donaciones**; en esta etapa valen más los créditos de
cómputo y el tiempo de revisión. Ver [`SUPPORT.md`](SUPPORT.md).

Paridad actual entre los 400 genomas y un FASTA nuevo: [`docs/PIPELINE_PARITY.md`](docs/PIPELINE_PARITY.md).

Índice de traspaso por proceso: [`docs/TRANSITION.md`](docs/TRANSITION.md).

## 🔭 Próximamente

- **Consulta de proteína**: FASTA de proteína → homólogos, dominios y función.
- **Reducción de desconocidas**: terminar los filtros sin GPU y las categorías
  amplias para los 400 genomas.
- **GPU/Kaggle**: primer filtro con ESMFold/co-folding en Kaggle; opcional,
  nunca necesario para anotar un genoma.
- **Empaquetado**: instalador macOS, guía WSL2 y PyPI.

Detalle y límites honestos: [`docs/ROADMAP.md`](docs/ROADMAP.md).

## ⭐ ¿Te sirvió?

Si este proyecto te ahorró tiempo, **dale una estrella en GitHub**:
[github.com/Krim10000/Bacterial-DNA-Annotator](https://github.com/Krim10000/Bacterial-DNA-Annotator).
No cuesta nada y ayuda a que otras personas lo encuentren.

---

Hecho en Chile, con datos y preguntas de biología reales. Si encuentras un
error, abre un *issue* con el genoma, la etapa y el comando exacto.

---

_Última modificación: 2026-12-04._
