# Historial de cambios

Formato basado en [Keep a Changelog](https://keepachangelog.com/es/1.1.0/).
Versionado [SemVer](https://semver.org/lang/es/).

## [2.22.3] — 2026-12-04

### Añadido: ventana de nuevos ciclos regulatorios / hipótesis

- El flujo añade una quinta fase: recalcula los ciclos regulatorios después
  del cierre y los compara con la corrida anterior.
- Si hay ciclos nuevos, la GUI abre una **ventana** con la tabla y deja un
  panel persistente con descarga TSV; también muestra ciclos cambiados.
- Si no había una corrida anterior, muestra los ciclos **detectados**, no una
  comparación.
- Los ciclos son **hipótesis topológicas**: no son lazos demostrados ni
  incorporan candidatas plegadas como aristas de la red.
- La barra de progreso pasa a cinco pasos (red, auditoría, autopoiesis,
  cierre y ciclos regulatorios).
- **P2Rank** se ejecuta sobre cada PDB plegado (opción `analyze_pockets`),
  guarda bolsillos/score y los muestra en el informe y en
  `closure_candidates.tsv`. Un bolsillo no asigna función.
- **Diagrama de autopoiesis** en la GUI: cajas verdes para componentes
  presentes/demostrados, amarillas para parciales, naranjas para dependencia
  del medio y rojas para ausencia no demostrada; agrupadas por subsistema.
- **Hallazgos del plegado**: cada candidata muestra el cambio
  `rojo→amarillo` cuando el plegado/caracterización aporta posible función o
  bolsillos, con producto/accesión, P2Rank y descarga TSV
  (`closure_fold_changes.tsv`). Un amarillo no es función demostrada.

## [2.22.2] — 2026-12-04

### Añadido: progreso en vivo del flujo automático en la GUI

- La página **Mi genoma → 🦠 Autopoiesis y cierre** muestra una lista de los
  cuatro pasos (red, auditoría, autopoiesis y cierre), una barra de avance y
  el paso actual mientras se ejecuta.
- Las auditorías reutilizadas u omitidas también actualizan el paso; el cierre
  registra la etapa 2 y cada pliegue (`pliegue i/n`).
- Sin cambios en las reglas científicas ni en el formato del informe.

## [2.22.1] — 2026-12-04

### Corregido: el flujo automático no dependía de una red precalculada

- Si falta `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` y existe
  `data/regulation/<genoma>/genes.tsv`, el flujo ejecuta automáticamente
  `metabolic_edges` antes de la auditoría. Antes fallaba pidiendo una tabla
  que el usuario no sabía cómo generar.
- Para genomas del catálogo sin `proteins.faa`, el ciclo de cierre usa
  `data/annotations/<genoma>.faa.gz` para longitudes y plegado; ya no avisa
  falsamente de que no hay proteínas.
- Si la red queda **vacía** (el genoma no tiene EC/accesiones con reacción
  Rhea), el flujo se detiene con un mensaje accionable en lugar de encadenar
  una auditoría y un cierre sin sentido.
- Mapea los `gene_id` de la auditoría a las proteínas reales del FASTA del
  catálogo mediante coordenadas GFF/`locus_tag`; la etapa 2 ya encuentra las
  secuencias y puede plegar aunque los identificadores no coincidan.
- El informe distingue «plegado desactivado», «ESMFold no disponible» y
  «ESMFold disponible pero sin candidatas plegables»; la GUI muestra el
  estado del backend.
- Corrige el error `'NoneType' object has no attribute 'is_file'` cuando el
  genoma no tiene proteínas locales.
- Añade fases `metabolic_edges` y pruebas de regresión para la red automática,
  la red vacía y las secuencias comprimidas.

## [2.22.0] — 2026-12-04

### Añadido (acumulado desde la v1.1.3 publicada)

- **Auditoría de completitud metabólica**: clasifica cada paso de ruta y sus
  vacíos (`missing_enzyme`, `missing_annotation`, `missing_transport`,
  `environment_supplied`, `auxotrophy_candidate`, `unknown`) sin inventar
  enzimas.
- **Auditoría de autopoiesis**: 6 subsistemas con 4 estados, sin score global
  y dependiente de un medio declarado.
- **Ciclo de cierre metabólico**: etapa 1 de vacíos/candidatas, etapa 2 de
  plegado/caracterización local opt-in y etapa 3 de recomendaciones con
  tamaño de referencia y sospecha; nunca declara un cierre experimental.
- **`autopoiesis_closure_workflow`**: un solo botón ejecuta auditorías,
  ciclo de cierre, plegado si ESMFold está instalado y genera un informe
  único; degrada sin backend y se puede reanudar.
- **89 módulos** autodescubiertos con contrato, autoprueba y créditos.
- GUI, catálogo de funciones, plegado local, cofolding y visor 3D endurecidos
  en las versiones 2.x intermedias, además de las bases con licencia
  gestionadas mediante aceptación y portal (sin redistribución).

### Corregido: visor 3D en negro

- `py3Dmol` cargaba `3Dmol.js` desde un CDN externo; sin acceso a ese CDN el
  iframe quedaba negro.
- Se empaquetó **3Dmol.js 3.0.0** en `webapp/vendor/3Dmol-min.js` y el visor lo
  inyecta inline antes del cargador de py3Dmol. Ya no depende de red.
- `structure_viewer` usa `components.html` con el HTML local tanto para el
  visor normal como para el interactivo.
- Licencia BSD-3-Clause incluida en `webapp/vendor/3Dmol-LICENSE.txt`.
- Verificado con Chrome headless: el PDB se dibuja correctamente.
## [2.21.0] — 2026-12-30

### Añadido

- Lanzador de escritorio `.desktop`: `Anotador ADN.desktop` e instalador
  `scripts/install_desktop_launcher.sh`.
- Icono `assets/icon.png` y entrada en Aplicaciones/Escritorio, con
  `metadata::trusted` para doble clic en GNOME.
- Pruebas de validación del `.desktop` y del instalador.
## [2.20.0] — 2026-12-29

### Corregido: trabajos pesados en paralelo

Se confirmó que podían quedar **dos análisis simultáneos**: en los logs hay
trabajos lanzados a las 12:56 y 12:58 que se solaparon. No existía candado
global y la GUI permitía iniciar otro mientras el anterior seguía vivo.

- **Candado global** `out_fl/.heavy_job.lock`: un solo trabajo pesado
  (análisis, plegado o convergencia) a la vez. Si hay uno vivo, la GUI muestra
  el aviso y rechaza el segundo. Locks con PID muerto se limpian.
- **Workers por defecto = 1** (serie). Antes eran 2 y la GUI permitía 8.
- **LMetalSite se fuerza a 1 worker** (antes hasta 2).
- El plegado ESMFold1 sigue siendo serial por RAM.
- La GUI avisa si se eligen workers >1 y muestra el trabajo pesado activo.
- `cancel` libera el candado.
## [2.19.1] — 2026-12-28

### Corregido

- Tabla de proteínas: la columna **estructura** ya no dice “no plegada” mientras
  la cola está plegando. Ahora distingue `catálogo` (estructura reutilizable) de
  `sin estructura` (habrá que plegarla).
- Columna **función** pasa de “sí/no” a `anotada`/`sin anotar`.
- Consola: “plegado previo” pasa a “fase de plegado” y
  “plegando estructura [i/n]”, para no confundirlo con un plegado ya terminado.
- Se aclara que la tabla es una foto del catálogo, no un progreso en vivo; el
  progreso está en la consola inferior.
## [2.19.0] — 2026-12-27

### Añadido

- Consulta **bajo demanda de mecanismos M-CSA** desde la GUI
  (`webapp/mcsa_mechanism.py`, API oficial, caché `out_fl/mcsa_cache/`):
  texto del mecanismo, pasos, compuestos, rating, referencias y número de
  mecanismos detallados.
- Panel M-CSA en el cruce EnzyMM × bolsillos y en candidatos de convergencia.
- F2 EnzyMM, F3 P2Rank y F5 sitios activos se ejecutan automáticamente en un
  modelo local aunque no haya base Foldseek (corregido en 2.18.1; ver abajo).

### Aclarado

- M-CSA no es “mecanismo completo” para todas las entradas: ~1.003 entradas,
  ~734 con mecanismo detallado. Las demás solo tienen sitio catalítico.
- Un hit geométrico de EnzyMM no demuestra que la proteína use el mecanismo
  curado de la plantilla.
## [2.18.1] — 2026-12-26

### Corregido

- `structural_b` ya no exige una base Foldseek para evaluar un modelo local:
  con estructura disponible ejecuta **F2 EnzyMM, F3 P2Rank y F5 sitios
  activos** en modo local. F1 Foldseek queda `not_evaluated` sin base y F4
  AlphaFill no se consulta sin API.
- Estado nuevo `evaluated_local_partial`, con limitaciones explícitas.
- Aplicado también a estructuras encontradas en el catálogo consolidado para
  un FASTA subido.
## [2.18.0] — 2026-12-25

Convergencia en GUI, visor corregido y orden de datos.

### Añadido

- **`webapp/convergence.py`** (módulo formal) y sección GUI
  **Convergencia catalítica del catálogo** en Plegado local:
  botón, consola auto-refrescable, resumen y tabla de candidatos.
- Salidas nuevas en `out_fl/convergence/`; ya no se escribe el análisis nuevo en
  `data/sigma/`.
- **`docs/OUTPUTS.md`**: mapa de entradas/salidas y aclaración de que
  `data/sigma/` es una carpeta histórica que mezcla sigma y estructura.
- Visor de hipótesis estructurales: resuelve PDBs con rutas `/tmp` caducadas
  usando AFDB local/catálogo y muestra el origen real (AFDB/ESMFold-Kaggle).
- `structural_b` resuelve estructuras del catálogo consolidado para FASTA
  subidos, no solo `afdb25k`.
- Créditos de **PROSITE** en GUI, `CREDITOS.md` y
  `THIRD_PARTY_LICENSES.md`; doctor con la comprobación PROSITE.

### Cambiado

- La convergencia deja de ser solo CLI y se puede lanzar desde la GUI.
- El estado de instalación cubre PROSITE, fpocket y Folding Everywhere;
  AlphaFill sigue siendo API/solo accesión, no una instalación local.

### Limitaciones

- La convergencia sigue siendo una hipótesis geométrica; falta validación
  estructural/literatura y PDBe-KB/EzCatDB.
- Los filtros F1–F5 de un FASTA subido no se ejecutan solos sin base Foldseek
  local; sí se detecta y anota la estructura catalogada.
## [2.17.0] — 2026-12-24

Convergencia catalítica en el catálogo y cruce transversal.

### Añadido

- `scripts/structure/convergence_scan.py`: agrupa los hits de EnzyMM por
  plantilla M-CSA/EC, calcula identidad de secuencia entre estructuras y marca
  candidatos de convergencia cuando comparten plantilla con identidad baja.
  Salidas: `out_fl/convergence/convergence_candidates.tsv` y
  `convergence_summary.json` (no en `data/sigma`).
- Cruce de cada hit con P2Rank/fpocket y roles/cofactores M-CSA empaquetados en
  EnzyMM, con plantillas compartidas entre proteínas del lote.
- `Hallazgos interesantes` en la consola del lote (convergencia potencial,
  hits dentro de bolsillo) y documentación de auditoría.

### Estado de la corrida real

- 2.436 PDB escaneados por EnzyMM; 321 con hits; 176 grupos plantilla/EC.
- 2.713 accesiones con bolsillos; 2.712 con cruce catálisis-bolsillo.
- **7 candidatos** con identidad de secuencia <0,35 (p. ej. plantilla 255/EC
  1.1.1.x en 38 estructuras, 6 pares de baja identidad). Son hipótesis de
  convergencia, no funciones confirmadas.

### Pendiente

- Revisión manual/literatura de los candidatos; identidad de secuencia no
  distingue homología remota de convergencia por sí sola.
- PDBe-KB/EzCatDB siguen sin integrar; requieren mapeo por alineamiento.
- GUI para lanzar el escaneo global: de momento por CLI; el lote por especie
  ya muestra los hallazgos de sus proteínas.
## [2.16.0] — 2026-12-23

Herramientas estructurales nuevas y cruce EnzyMM × bolsillos.

### Añadido

- **fpocket** como herramienta seleccionable del lote (ya instalado; salida con
  bolsillos, volumen, druggability y residuos).
- **PROSITE local** opcional: `scripts/install_prosite.sh` descarga `ps_scan` y
  `prosite.dat` (~25 MB); herramienta `prosite` en el selector; doctor y guía
  [`PROSITE.md`](../PROSITE.md).
- **AlphaFill** como herramienta de reutilización solo si hay accesión
  UniProt/AFDB; no analiza un PDB arbitrario y lo indica si falta accesión.
- **Cruce EnzyMM × P2Rank/fpocket** para cada pliegue nuevo:
  - residuos catalíticos vs residuos del bolsillo;
  - solapamiento/fracción y fuerza;
  - roles y cofactores M-CSA empaquetados en EnzyMM.
- **Plantillas M-CSA compartidas** entre proteínas distintas del lote:
  tabla/`Hallazgos interesantes` con la advertencia de convergencia catalítica,
  no función confirmada.
- Auditoría [`docs/STRUCTURE_ANALYSIS_AUDIT.md`](docs/STRUCTURE_ANALYSIS_AUDIT.md): qué
  módulos cruzan información y cómo se presenta al usuario.

### Cambiado

- El lote de pliegues nuevos ya no muestra tablas aisladas: resume cruces y
  hallazgos compartidos en la consola.
- 17 cadenas nuevas traducidas EN/ZH.

### Pendiente

- PDBe-KB/EzCatDB requieren mapeo por alineamiento y datos/API; no integrados.
- InterProScan completo (~15 GB) no se instala; PROSITE local cubre motivos.
- M-CSA mecanístico completo (pasos de reacción) sigue pendiente; sí se usan
  roles/cofactores.
## [2.15.1] — 2026-12-22

### Corregido

- Con **Plegar las que no tengan estructura catalogada** (antes «las que
  falten»), la cola ahora consulta el **catálogo antes de plegar**:
  - si la secuencia ya tiene estructura AFDB/ESMFold-Kaggle, se reutiliza y
    **no se pliega**;
  - solo las que no tienen estructura pasan por ESMFold1;
  - la consola muestra `catálogo [i/n] … estructura reutilizada; no se pliega`.
- Se aclaró la etiqueta y la ayuda: el plegado previo es solo para lo que no
  está catalogado, no para todo lo seleccionado.
## [2.15.0] — 2026-12-21

Análisis por lotes: herramientas × proteínas con un solo botón.

### Añadido

- **Selección múltiple de herramientas**: bolsillos (P2Rank), sitios activos
  (EnzyMM/M-CSA), metales (LMetalSite) y función (Swiss-Prot + Pfam). El
  usuario marca 1–4 y pulsa **un solo botón** para todas las proteínas
  seleccionadas.
- **Workers configurables** (1–8): P2Rank/EnzyMM/función paralelizan;
  LMetalSite se limita a 2 y el plegado previo es serial por RAM.
- **Plegar primero las que falten** (opt-in) para que las herramientas
  estructurales tengan PDB; si no se marca, se omiten con aviso.
- **Cola de análisis en segundo plano** (`analysis_jobs.py` +
  `scripts/analyze_batch.py`) con consola auto-refrescable, log, barra de
  progreso, detener y resumen; no bloquea la GUI.
- Benchmarks de plegado: longitud y tiempo real en
  `out_fl/fold_benchmarks.tsv`, mostrados en **Rendimiento medido del equipo**.
- La consola de plegado se actualiza sola cada 2 s y al terminar permite
  elegir una plegada para analizarla con el mismo flujo de herramientas.
- 27 cadenas nuevas traducidas EN/ZH.

### Cambiado

- Se eliminaron los cuatro botones post-plegado: ahora es una multiselección
  de herramientas + un botón.
- `analysis_jobs` escribe spec/resultados, y el registro/benchmark van al
  `out_fl` del proyecto (no a la carpeta de resultados de la cola).

### Limitaciones

- El plegado previo es serial y puede tardar horas; LMetalSite es lento.
- Los análisis siguen siendo predicciones/hipótesis, no validación
  experimental.
## [2.14.0] — 2026-12-20

Benchmark de plegado, consola auto-refrescable y acciones post-plegado.

### Añadido

- **Benchmark local** `out_fl/fold_benchmarks.tsv`: cada plegado guarda
  longitud, segundos, minutos, segundos/aa, pLDDT, fuente y si fue caché.
  La página muestra **Rendimiento medido del equipo**, mediana s/aa y
  estimación para 100 aa.
- **Consola auto-refrescable**: se actualiza sola cada 2 s mientras la cola
  está viva y al terminar muestra el resumen; el botón **Actualizar consola**
  recarga de inmediato.
- **Panel ¿Qué analizar ahora?** tras plegar, con botones separados:
  - 🧩 Bolsillos (P2Rank)
  - ⚗️ Sitios activos (EnzyMM/M-CSA)
  - 🪙 Iones metálicos (LMetalSite)
  - 🧬 Función (Swiss-Prot + Pfam)
- `run_enzymm()` en `function_catalog` para escanear un PDB nuevo contra
  plantillas M-CSA; resultados con limitaciones explícitas.
- La cola terminada permite elegir una proteína plegada y analizarla con los
  mismos cuatro botones.
- 29 cadenas nuevas traducidas EN/ZH.

### Cambiado

- Se eliminó el fragmento de refresco que no actualizaba de forma fiable; la
  consola usa refresco explícito con estado en disco.
- El benchmark de la cola se escribe en `out_fl/fold_benchmarks.tsv`, junto al
  de los plegados manuales.

### Limitaciones

- P2Rank/EnzyMM/LMetalSite son predicciones geométricas o de secuencia; no
  confirman función, sustrato ni mecanismo.
- LMetalSite puede tardar minutos y se ejecuta solo al pulsar su botón.
## [2.13.0] — 2026-12-19

Registro persistente de análisis y opción de forzar.

### Añadido

- **Registro persistente** en `out_fl/function_catalog/analysis_registry.json`:
  por hash de secuencia guarda `analyzed_at`, genoma, proteína, match,
  accesión, producto, fuente y si fue forzado.
- Columna **Último análisis** en la tabla de proteínas.
- Al pulsar **Analizar seleccionadas**, las secuencias ya registradas se
  **omiten** y la consola lo indica; solo se ejecuta lo nuevo o lo que tenga
  el check **Forzar análisis aunque ya esté registrado**.
- APIs `last_analysis`, `record_analysis`, `sequence_hash` en
  `function_catalog`, con tests de persistencia y regresión de la GUI.
- 4 cadenas nuevas traducidas EN/ZH.

### Cambiado

- El resultado del lote incluye estado «analizado ahora» / «ya analizado» y la
  fecha del último análisis; al forzar se actualiza la fecha.

### Limitaciones

- El registro guarda el **último** análisis por secuencia; no es un histórico
  ilimitado de todas las repeticiones.
- El registro es local (`out_fl/`), no se comparte entre equipos.
## [2.12.1] — 2026-12-18

### Corregido

- Botón **Usar rango recomendado 50–200** del flujo por especie: escribía en
  `st.session_state["fe_min_len"]`/`fe_max_len` después de instanciar los
  `number_input`, lo que lanzaba `StreamlitWidgetAlreadyInstantiatedError`.
  Ahora usa `on_click`, que se ejecuta antes de crear los widgets.
- Test de regresión que pulsa el botón y comprueba que la página no falla y que
  el rango vuelve a 50/200.
## [2.12.0] — 2026-12-18

Consola visible para analizar y plegar proteínas seleccionadas.

### Añadido

- **Consola de análisis** en vivo al pulsar Analizar seleccionadas: progreso
  por proteína, log acumulado y resultado; un fallo no corta el lote.
- **Cola de plegado en segundo plano** con `webapp/fold_jobs.py`:
  - `scripts/fold_batch.py` se lanza con `Popen`, escribe log y `job.json`;
  - la GUI muestra **consola, barra de progreso, estado y resumen**;
  - refresco automático cada 2 s con `st.fragment`, botón de refresco y
    **Detener cola**;
  - el proceso sigue aunque cambies de página o recargues.
- El trabajo se persiste en `out_fl/folding_queue/` (`latest.json`, log,
  `batch_summary.json`), así que la consola se recupera al volver.
- 16 cadenas nuevas traducidas EN/ZH.

### Cambiado

- El botón de plegar seleccionadas ya no abre una terminal: ejecuta la cola
  en segundo plano y muestra la consola dentro de la app.
- Tests de la cola: progreso desde log, estados, job persistente y ejecución
  con un script falso.

### Limitaciones

- La cola es secuencial; 400 aa puede tardar horas.
- El refresco automático usa fragmentos de Streamlit; en versiones antiguas
  queda el botón **Actualizar consola**.
## [2.11.0] — 2026-12-17

Proteínas por especie y plegado en cola desde la GUI.

### Añadido

- **Especie activa** en Avanzado → Plegado local: selector de especie, lista de
  proteínas con longitud, producto, función (sí/no), estado de plegado y
  accesión de catálogo.
- **Filtros**: estado (todas / no plegadas / no identificadas / ambas) y rango
  de longitud con **50–200 aa por defecto** (recomendado para CPU interactiva),
  botón para volver al rango recomendado y máximo 400 aa.
- **Selección múltiple** de proteínas y acciones:
  - **Analizar seleccionadas**: lookup de catálogo + función por secuencia
    (máximo 25 por lote, con aviso).
  - **Plegar seleccionadas en cola**: genera FASTA, abre terminal con
    `scripts/fold_batch.py`, reutiliza caché y no bloquea la GUI.
- `function_catalog.species_proteins()`: API formal para listar proteínas de
  una especie con estado `folded`/`identified`.
- 28 cadenas nuevas traducidas EN/ZH.

### Cambiado

- El plegado manual de una secuencia sigue disponible debajo del flujo por
  especie; el catálogo se consulta automáticamente en ambos casos.
- Recomendación explícita: 50–200 aa interactivo, hasta 400 aa en cola.

### Limitaciones

- “Plegada” = secuencia exacta en el catálogo de estructuras; no implica
  función resuelta.
- La cola se ejecuta en terminal y es secuencial; 400 aa puede tardar horas.
## [2.10.0] — 2026-12-16

Análisis de función con catálogo primero y reutilización de metales/bolsillos.

### Añadido

- **`webapp/function_catalog.py`**: módulo formal con índice rápido de las
  **2.120 estructuras** AFDB/ESMFold-Kaggle, lookup exacto por hash, reutilización
  de función, bolsillos P2Rank y metales curados/LMetalSite.
- **Comprobación automática del catálogo** en la página de plegado local:
  al pegar una secuencia o tras plegar, muestra claramente `✅ Encontrado` con
  accesión/estructura/evidencia, o `❌ No encontrado` y las opciones bajo
  demanda.
- **Análisis bajo demanda**: homólogo Swiss-Prot, función por secuencia
  (DIAMOND + Pfam) y estructura nueva (P2Rank + LMetalSite opt-in), siempre con
  etiquetas `curado`/`predicho` y sin recalcular lo que ya está catalogado.
- El índice solo recorre estructuras catalogadas (~5 s y 2.120 filas), no los
  1,35 M de proteínas de todos los proteomas; evita bloquear la GUI.
- `docs/FUNCTION_CATALOG.md` con arquitectura, tablas reutilizadas, límites y
  CLI (`python -m webapp.function_catalog --build-index`).
- 37 cadenas nuevas traducidas EN/ZH.

### Cambiado

- La página de plegado muestra el resultado del catálogo antes de sugerir
  análisis nuevos; el usuario ve si hay información oficial/Kaggle.
- Los metales de estructuras tipo Kaggle se reutilizan con su procedencia
  (MetalPDB/BioLiP/UniProt/LMetalSite), sin volver a predecirlos.

### Limitaciones

- El índice cubre proteínas con estructura catalogada; el resto cae a
  homología/función por secuencia.
- LMetalSite se ejecuta solo si el usuario lo pide (CC BY-NC-ND, minutos).
- P2Rank/LMetalSite/M-CSA son predicciones, no evidencia experimental.
## [2.9.0] — 2026-12-15

ESMFold1 local en CPU integrado en la GUI, con análisis de aminoácidos.

### Añadido

- **Avanzado → 🧬 Plegado local (ESMFold1 CPU)**: pliega proteínas de 50–400 aa
  sin GPU ni PyTorch mediante **Folding Everywhere** (binario Rust) y los pesos
  ESMFold1, y muestra pLDDT, pTM, pLDDT por residuo, descarga de PDB y visor 3D.
- **Análisis local de aminoácidos** (sin red): longitud, masa, pI, GRAVY,
  aromaticidad, índice de inestabilidad, carga a pH 7, composición e
  hidrofobicidad Kyte-Doolittle; se puede usar sin instalar el plegador.
- Instalación desde la propia página (términos + botón que abre terminal) y
  script `scripts/install_folding_everywhere.sh` con `--check`, `--yes`,
  `--binary-only`, `--weights-only`, SHA-256 del binario y reanudación de pesos.
- Doctor: comprobación opcional `tool.folding_everywhere`; créditos de
  Folding Everywhere/ESMFold1 en la GUI, `CREDITOS.md` y
  `THIRD_PARTY_LICENSES.md`; guía `docs/FOLDING_EVERYWHERE.md`.
- Caché local en `out_fl/esmfold_cpu/<hash>/`; límite duro 400 aa, aviso
  obligatorio >200 aa.

### Rendimiento medido

- 98 aa: 12 min 46 s, 7,6 GB de RAM pico, pLDDT 57,8, pTM 0,338 (4 núcleos).
- 400 aa: horas y riesgo de RAM; no interactivo.

### Limitaciones

- Instalador Linux x86_64; macOS/Windows usan binarios oficiales.
- ESMFold1, no ESMFold2 (30 GB de pesos/25 GB RAM no compensan en 50–400 aa).
- Pesos ESMFold1 de Meta con condiciones no comerciales; no se redistribuyen.
## [2.8.2] — 2026-12-14

Corrección del ejecutor de ramas para genomas de referencia.

### Corregido

- `modules/executor.py` busca también el FASTA en
  `data/reference_genomes/<id>/<id>_genomic.fna.gz`: las ramas de un genoma de
  referencia (p. ej. `ctrachomatis`) ya no omiten `annotation`, `rrna`, `oric` ni
  `ghost` por «sin FASTA».
- `membrane` y `complexes` declaran disponibilidad **por genoma**
  (`genome_status_fn`): si falta su tabla precalculada, la rama los marca
  **skipped con motivo y cómo generarlos**, en vez de error.
- `membrane` acepta tanto `data/membrane/<g>.tsv` (piloto) como
  `data/membrane/full/<g>.tsv` (lote del catálogo).

### Añadido

- Tests: FASTA de referencia, omisión por `genome_status_fn`, rutas
  `membrane/full` y complejos por genoma.
## [2.8.1] — 2026-12-13

Claridad de alcance en la aceptación de términos.

### Añadido

- Cada base muestra en la ventana **«Uso en el proyecto»** y **«Qué descarga»**:
  RegulonDB (K-12), BSGatlas/DBTBS (B. subtilis), STRING (modelo K-12), KEGG/
  PRODORIC/RegPrecise (catálogo), BATTER (evaluación K-12), DoriC (ground truth
  del catálogo).
- Aviso explícito de que **el catálogo de 400 genomas no se descarga ahí** y de
  que estas bases **no se usan para anotar una especie nueva** subida por el
  usuario.
- Tablas de alcance en `docs/FULL_CAPACITY.md` y `docs/EXTERNAL_SOURCES.md`.

### Cambiado

- Tests de licencias exigen `scope`/`downloads` no vacíos para las 9 fuentes.
- 3 cadenas nuevas traducidas EN/ZH.
## [2.8.0] — 2026-12-13

Aceptación de términos y descarga automática de bases con licencia.

### Añadido

- `webapp/licenses.py`: registro de **9 bases** (RegulonDB, KEGG, BSGatlas,
  STRING, PRODORIC, DBTBS, BATTER, DoriC, RegPrecise) con licencia, enlace
  oficial, resumen, comando de descarga o portal.
- **Ventana modal de términos** en Sistema → Estado: resumen, enlace a los
  términos reales, casilla «he leído y acepto» y botón **Acepto y descargar**.
  La aceptación se guarda en `out/licenses/acceptances.json` con fecha, URL y
  hash del texto; si el texto cambia, hay que volver a aceptar.
- Descarga automática tras aceptar:
  - RegulonDB (`--fetch`, GraphQL), KEGG, BSGatlas, STRING, PRODORIC,
    DBTBS (tablas públicas) y BATTER (pesos, sin licencia declarada).
  - DoriC y RegPrecise: aceptación + botón al portal (no hay fetcher).
- El botón de Estado para KEGG pasa por la misma ventana de términos.
- `docs/EXTERNAL_SOURCES.md`/`FULL_CAPACITY.md`/`DATA_NOTICE.md` explican el
  flujo y el registro.

### Cambiado

- `streamlit>=1.40` (necesario para `st.dialog`), con mensaje de actualización
  si la versión es antigua.
- 12 cadenas nuevas traducidas EN/ZH.

### Limitaciones

- El checkbox registra **tu** aceptación; no sustituye un registro/credencial
  que la fuente exija (p. ej. el formulario de DBTBS). En DBTBS se usan tablas
  públicas legítimas y se enlaza el formulario oficial.
- No se redistribuyen los datos; quedan en `data/` y `out/licenses/`.
## [2.7.0] — 2026-12-12

Terceros a plena capacidad: catálogo con botón, lock reproducible, requisitos
explícitos y registro de usabilidad.

### Añadido

- **Botón de catálogo NCBI** en Sistema → Estado: descarga los 400 FASTA
  (>20 GB) con `scripts/download_catalog.sh`, aviso de **solo Linux**, licencias
  y tiempo; se abre en terminal con confirmación. Comprobaciones nuevas en el
  doctor: `data.catalog` (400 FASTA) y `data.annotations` (batch ab initio),
  con su botón de reparación.
- **`scripts/download_catalog.sh`** portable y reanudable (usa
  `data_prep/orchestrator.py`), con `--dry-run`/`--yes`, comprobación de disco
  y bloqueo en macOS/Windows.
- **`requirements-lock.txt`** generado por `tools/lock_requirements.py`
  (cierre de dependencias instalado, 144 líneas exactas) y `install.sh
  --locked` para instalaciones reproducibles.
- **`docs/FULL_CAPACITY.md`**: requisitos de disco/RAM/GPU/tiempo, flujo del
  catálogo, cómo se obtienen las bases con licencia y límites (Linux-only,
  no redistribución, monousuario).
- **Sistema → Usabilidad**: formulario local para ejecutar el protocolo
  (tareas E1–E3/I1–I4, SUS, tiempos, errores y comentarios) que guarda
  `out/usability/*.json` y exporta CSV; no envía nada a ningún servidor.
- `config.yaml` con `project_root: .` y `scripts/lib/io.py` lo resuelve de
  forma portable (antes traía la ruta absoluta del autor, bloqueante para
  terceros).

### Cambiado

- El doctor pasa a 63 comprobaciones (catálogo, anotación, Pfam, etc.);
  sus etiquetas y categorías ya se muestran en EN/ZH.
- README/INSTALL enlazan los requisitos de capacidad completa.
- Tests nuevos: lock/catálogo/config portable, formulario de usabilidad y
  fixture del doctor.

### Limitaciones

- El catálogo se construye **solo en Linux** (Docker con volumen en
  Windows/macOS); la anotación y capas derivadas siguen siendo pasos largos.
- Las bases con licencia no se redistribuyen ni se automatizan sin
  credenciales; la app enlaza los portales.
- La usabilidad con personas sigue pendiente de ejecutar sesiones reales.
## [2.6.0] — 2026-12-11

Botones para **todo lo que no está en el repositorio**, no solo LMetalSite.

### Añadido

- **Sistema → Estado** convierte en botón cada recurso externo que falte:
  - **Pfam-A completo (~600 MB)** — nueva comprobación `data.pfam`; abre una
    terminal con `setup_data --pfam`.
  - **GO (`go.obo`)** — descarga directa con `urllib` (con directorio creado).
  - **Taxonomía, regulación, PWMs, modelo de complejos y caché AlphaFold DB** —
    botón que abre una terminal y ejecuta el script correspondiente.
  - **Swiss-Prot / Rhea / ORCA** — botón por fila además del botón global de
    datos.
  - **KEGG, paneles y LMetalSite** ya tenían botón.
- **Bases externas con licencia o registro** (RegulonDB, DBTBS, BSGatlas,
  STRING, DoriC, PRODORIC, RegPrecise, KEGG, InterPro/Pfam, NCBI Datasets):
  botones de enlace directo al portal, con aviso de que no se descargan ni
  redistribuyen desde la app.
- Ningún recurso pendiente queda solo como comando: o botón de descarga, o
  botón que abre terminal, o enlace al portal con licencia.

### Cambiado

- `action_for_check` reconoce `curl`, `setup_data --only …`, `--pfam` y scripts
  `bash`/`python`; los scripts se ejecutan en terminal para ver el progreso.
- El doctor pasa a 55 comprobaciones (incluye Pfam).
- Tests: acciones para GO/Pfam/scripts, terminal simulada y enlaces de
  licencias.

### Limitaciones

- Las bases con licencia (RegulonDB, KEGG, STRING…) no se pueden descargar
  automáticamente: el botón abre el portal y el usuario acepta sus términos.
- El catálogo de 400 genomas (>20 GB) sigue siendo un flujo de scripts de
  preparación, no un único botón, por tamaño y licencias.
## [2.5.0] — 2026-12-10

Configuración de LMetalSite en **un solo paso** desde la GUI.

### Añadido

- `scripts/structure/run_lmetalsite.sh --bootstrap`: clona el repo oficial de
  LMetalSite (si falta), descarga los pesos ProtT5-XL con `huggingface-cli` o
  `curl` (~11,3 GB, con reanudación), crea el entorno Python 3.8 + torch 1.7 y
  verifica los prerrequisitos. `--download-model` sigue disponible.
- **Sistema → Estado → Modelo opcional: LMetalSite** tiene el botón
  **⬇️ Configurar LMetalSite completo (~11,3 GB)** con confirmación: abre una
  terminal con el bootstrap para que se vea el progreso (la app no bloquea ni
  pide contraseña). Si no hay escritorio, muestra el comando completo.
- `docs/LMETALSITE.md` y `INSTALL.md` documentan el flujo en un comando.

### Corregido

- La sección de modelo de la GUI ya no promete solo los pesos: incluye código,
  entorno y pesos; el check del doctor sigue exigiendo los tres.
- `curl` como alternativa si no hay `huggingface-cli`.

### Limitaciones

- Sigue siendo ~11,3 GB y requiere red, `git` y `uv`; el modelo no se
  redistribuye (CC BY-NC-ND 4.0).
- La descarga corre en una terminal, no dentro del proceso Streamlit.
## [2.4.0] — 2026-12-09

Catálogo KEGG desde la GUI y visor 3D sin `ModuleNotFoundError`.

### Añadido

- **Sistema → Estado → Datos y paneles** incluye el botón
  **⬇️ Descargar catálogo KEGG (~194 rutas)**, que ejecuta
  `webapp.fetch_kegg` con el intérprete y el directorio correctos (sin
  `cd`/`source`/`python` a mano). El doctor incorpora la comprobación
  `data.kegg`, así que el catálogo ya aparece en el menú de salud y tiene su
  botón de reparación por fila si falta.
- `webapp.repair` reconoce el arreglo de KEGG y lo ejecuta como descarga
  (`--data-root` correcto, sin redirecciones de terminal).
- Dependencia **`ipython-genutils==0.2.0`** en `requirements.txt`,
  `requirements-annotator.txt` y `webapp/requirements.txt`: era la causa del
  `ModuleNotFoundError: No module named 'ipython_genutils'` al abrir
  **Estructura → Modelo 3D** (`stmol` → `ipywidgets`).
- El doctor comprueba `stmol` e `ipython_genutils` como opcionales; si faltan,
  aparecen con su botón de reparación (pip).
- El visor 3D captura el fallo de dependencias y muestra el comando de
  reparación en vez de romper la página.

### Corregido

- Comandos de descarga KEGG en docs (`webapp/README.md`, `docs/INSTALL.en.md`,
  docstring) con `cd dna_poc` y `.venv/bin/python` para evitar el
  `ModuleNotFoundError: No module named 'webapp'` al ejecutar desde `~`.
- `fastANI` se instala por apt y los arreglos no automatizables muestran
  enlace/terminal, como en v2.3.0.

### Limitaciones

- La descarga KEGG usa la API pública (requiere red) y es de uso académico.
- `ipython_genutils` es una dependencia antigua de `ipywidgets` 7.x; se fija
  para reproducibilidad.
## [2.3.0] — 2026-12-08

Reparación con contraseña de sudo **sin fallar**: se abre una terminal.

### Corregido

- Los botones **🔧 Reparar** de herramientas del sistema (p. ej. `fastANI`) ya
  no fallan con «sudo pide contraseña»: si `sudo -n` no está permitido, la app
  **abre una terminal** (`gnome-terminal`, `konsole`, `x-terminal-emulator`,
  `xfce4-terminal`, `xterm`…) con el comando y **sudo pide la contraseña al
  usuario allí**. La terminal queda abierta al terminar y recuerda volver a
  «Volver a comprobar».
- Si no hay emulador de terminal o la app corre sin escritorio, se explica y
  se muestra el comando completo (antes se imprimía mutilado, sin `sudo`).
- El comando lanzado en la terminal quita `-n` de sudo; `sudo -n` se usa solo
  como atajo cuando no hace falta contraseña.

### Añadido

- `webapp.repair.terminal_command` / `open_in_terminal` y detección de
  terminal (`TERMINAL_CANDIDATES`), con tests que simulan la apertura y no
  ejecutan `sudo` real.
- `fastANI` añadido a `install.sh --with-tools` y el arreglo del doctor pasa
  a `sudo apt install fastani`.

### Limitaciones

- Abrir la terminal requiere sesión gráfica (`DISPLAY`/`WAYLAND_DISPLAY`); en
  servidores remotos/SSH se muestra el comando para copiar.
- La app nunca teclea ni almacena la contraseña: la escribe el usuario en la
  terminal.
## [2.2.0] — 2026-12-07

Enlaces de descarga del modelo **LMetalSite / ProtT5-XL**.

### Añadido

- **Créditos → LMetalSite** muestra la descarga del modelo:
  [`Rostlab/prot_t5_xl_uniref50`](https://huggingface.co/Rostlab/prot_t5_xl_uniref50)
  (~11,3 GB), el repo oficial y la guía; aviso de que no se redistribuye
  (CC BY-NC-ND 4.0).
- **Sistema → Estado** incluye una comprobación opcional `model.lmetalsite` y,
  si faltan código/entorno/pesos, enlaces clicables a la descarga, un botón
  **⬇️ Descargar ProtT5-XL con el script** (con confirmación por ~11,3 GB) y
  el enlace a `docs/LMETALSITE.md`.
- **Reparación fila a fila** en Estado: la tabla ya no muestra una columna
  «Arreglo» con comandos; cada comprobación no-ok tiene su botón **🔧 Reparar**
  (pip, apt con `sudo -n`, paneles) o **🌐 Abrir descarga** (foldseek/p2rank).
  `fastANI` pasa a instalarse por apt y se añadió a `install.sh --with-tools`.
- `docs/LMETALSITE.md`: sección **Descarga del modelo** con enlaces y comandos
  (`git clone` del repo, `huggingface-cli download` de ProtT5).
- `scripts/structure/run_lmetalsite.sh --download-model`: descarga guiada de
  ProtT5-XL (si existe `huggingface-cli`); `--setup` ahora imprime la URL si
  faltan los pesos en vez de solo avisar.
- `CREDITOS.md`: nota con los dos enlaces y la licencia.

### Cambiado

- El doctor pasa de 50 a 51 comprobaciones (una opcional de modelo).
- i18n de las cadenas nuevas (enlaces, avisos y botón de descarga).

### Limitaciones

- La descarga (~11,3 GB) no es automática: requiere `--download-model` explícito
  o hacerlo a mano; la app no la lanza sola.
- El modelo no se puede redistribuir; el repositorio solo publica el enlace.

## [2.1.0] — 2026-12-06

Botón de **reparación automática** en Sistema → Estado.

### Añadido

- `webapp/repair.py` y `python -m webapp.repair`: convierte el diagnóstico del
  doctor en un plan seguro **sin sudo** (paquetes Python que falten + paneles
  incluidos) y lo ejecuta con timeout, salida acotada y resultado JSON.
  `--dry-run`, `--include-optional`, `--include-heavy` (ESM-2/torch) y
  `--tools` (intenta `sudo -n` para apt solo si no pide contraseña).
- Página **Sistema → Estado**: botón **🔧 Reparar paquetes y paneles** que
  lanza el reparador, muestra qué va a instalar y el resultado; casilla para
  intentar también las herramientas del sistema con `sudo -n`. Ya no hace falta
  copiar comandos para los paquetes Python.
- Tests `tests/test_repair.py`: plan pip/paneles, exclusión de opcionales y
  ESM-2 pesado, parsing de apt, ejecución sin `shell=True`, nunca ejecuta
  `sudo` manual desde la app y botón presente en Estado.

### Cambiado

- `status_view` distingue reparación automática (pip/paneles) de herramientas
  del sistema (sudo/terminal) y actualiza el texto de ambas.
- i18n de las cadenas nuevas.

### Limitaciones

- `sudo` nunca se ejecuta pidiendo contraseña: si el sistema la exige, el botón
  muestra el comando para la terminal.
- La descarga de datos (~220 MB) sigue siendo un botón aparte con confirmación.

## [2.0.0] — 2026-12-06

Fase 4 y cierre del rediseño de la GUI: rendimiento del navegador,
accesibilidad y protocolo de usabilidad. No cambia la ciencia.

### Rendimiento del navegador

- `webapp/data_cache.py`: caché de proceso por `(ruta, mtime, tamaño)` para
  TSV/JSON (con `memo()` para derivados). Evita reparsear los datos en cada
  rerun de Streamlit.
- Navegador con `load_tables` medido: **18,5 s → 2,0 s en frío y ~54 ms por
  rerun** en K-12. Los loaders GO se agregaron con `groupby` vectorizado (sin
  `iterrows`) y los índices de sigma usan `to_dict` en lugar de `iterrows`.
- Herramienta `tools/perf/browser_bench.py` para medir frío/caliente por genoma.
- Pruebas: `tests/test_data_cache.py`, `tests/test_browser_perf.py`.

### Accesibilidad

- Auditoría estática `tools/gui/a11y_audit.py` (`--check`): detecta
  `st.image` sin alt/caption, raíces SVG sin `role="img"` + nombre accesible +
  `<title>` y botones solo de emoji. Estado: **0 violaciones** en 120 ficheros.
- Correcciones: SVG raíz del navegador con `role`, `aria-label`, `<title>` y
  `<desc>`; árbol taxonómico, PAE, estructura de ARN e infografías de control
  con nombre accesible; caption de figura + equivalente tabular en el
  navegador; descargas con etiqueta textual («⬇️ run.json», «⬇️ informe»).
- `docs/ACCESSIBILITY.md` (WCAG 2.2 AA aplicable, límites honestos de
  Streamlit, checklist manual) y `tests/test_accessibility.py`.

### Usabilidad

- `docs/USABILITY_TEST.md`: protocolo con 5 estudiantes + 5 investigadores,
  tareas E1–E3/I1–I4, éxito/tiempo/errores/SUS, consentimiento y plantilla de
  resultados.
- `tests/test_usability.py`: cuatro tareas automatizadas con AppTest (demo
  desde Inicio, wizard en un clic, abrir genoma del catálogo, Benchmarks en
  modo experto).

### Cambiado

- Los loaders GO del navegador devuelven las mismas columnas (`mf`, `cc`,
  `n_mf`, `n_cc`, `sources`; `bp`, `n_bp`, `sources`) con agregación
  equivalente y mucho más rápida.
- Versión **2.0.0**: el rediseño por fases queda completo.

### Limitaciones

- Las sesiones de usabilidad con personas aún no se han ejecutado; el
  protocolo está listo.
- El clic directo en genes del SVG no es accesible por teclado; se ofrece la
  tabla equivalente y los botones «Ver en el dibujo».
- `st.dataframe` y el chrome de Streamlit tienen límites de accesibilidad
  documentados en `docs/ACCESSIBILITY.md`.

## [1.9.1] — 2026-12-05

Corrección de la Fase 3: tabla canónica **id → organismo** del catálogo.

### Añadido

- `tools/catalog/build_id_table.py` genera
  `data/catalog/genome_ids.tsv` (442 filas: 400 del catálogo + 42 genomas de
  referencia) con `genome, kind, accession, organism, strain, phylum,
  size_mb, gc, lifestyle, source`. `--check` detecta tablas desactualizadas y
  `--json` resume la cobertura.
- `webapp/catalog.py::genome_metadata()` lee la tabla (o la deriva al vuelo de
  `reference_genomes.json` + `curation/organism_curation.tsv` si falta).
  `genome_metrics()` expone organismo, cepa, filo, tamaño, GC, estilo de vida
  y accesión; la búsqueda del catálogo acepta nombre de organismo.
- La vista de catálogo muestra **Organismo · Filo · Tamaño · GC**, busca por
  organismo y los selectores muestran `genoma · organismo`.

### Cambiado

- `tests/test_catalog_ids.py`: cubre el generador, la cobertura real
  (442/442 con organismo, 400 con filo), la tabla actual y la derivación sin
  tabla.
- i18n de las cuatro cadenas nuevas.

### Limitaciones

- Los 42 genomas de referencia no tienen filo en la fuente
  `reference_genomes.json`; la celda queda vacía (no se inventa).
- La tabla es datos generados (`data/**` está ignorado por git): se regenera
  con el comando de arriba tras restaurar/crear los datos del catálogo.

## [1.9.0] — 2026-12-05

Fase 3 del rediseño de la GUI: catálogo, descargas unificadas y modo experto
visible. No cambia la ciencia ni los módulos existentes.

### Añadido

- **Catálogo** (`webapp/catalog.py`, `catalog_view.py`) en Descubrir, con
  subvistas **Explorar** (búsqueda, filtros, métricas por genoma y tabla),
  **Comparar** (2–8 genomas, tabla, gráfico y TSV) y **Genomas de referencia**.
  Acciones explícitas: "Abrir como mi genoma" (cambia el contexto), "Añadir a
  comparación" y "Ver árbol de vida".
- **Descargas** (`webapp/downloads_view.py`) en Resultados: resultados del
  proyecto, corridas de Mis análisis y salidas de módulos con manifiestos, en
  una sola página; descargas por archivo y resumen de tamaño.
- **Modo experto visible**: páginas **Benchmarks** (`benchmarks_view.py`) y
  **API y CLI** (`api_view.py`) bajo Avanzado, visibles solo con el toggle de
  modo experto (sub-perfil de Investigación). Benchmarks lee
  `benchmarks/registry.tsv`; API/CLI documenta comandos, manifiesto y contrato.
- Redirecciones: `?modo=references` → Catálogo/Referencia y
  `?modo=reports` → Descargas/Proyecto; los enlaces antiguos siguen vivos.

### Cambiado

- Descubrir queda en 3 páginas (Catálogo · Árbol · Rutas) y Resultados en 2
  (Mis análisis · Descargas); Avanzado muestra Módulos/Hipótesis y, en modo
  experto, Benchmarks/API.
- El toggle de modo experto ahora filtra la navegación y protege las páginas
  expertas (si se entra por URL sin el modo, ofrece activarlo).
- i18n de las cadenas nuevas (catálogo, descargas, benchmarks/API).

### Limitaciones

- La Fase 4 (rendimiento del navegador, accesibilidad, pruebas de usabilidad)
  sigue pendiente.
- El catálogo usa los ids internos del proyecto (no el nombre de organismo):
  no hay tabla de mapeo id→organismo para los 442 genomas (400 del catálogo + 42 legacy).
- El árbol de vida sigue siendo el de los 400 + colocación de FASTA por k-mers;
  no se añadió filogenia nueva.

## [1.8.0] — 2026-12-04

Fase 2 del rediseño de la GUI: una página por pregunta. No cambia la ciencia ni
los módulos existentes.

### Añadido

- **Regulación** (`webapp/section_regulation.py`): una sola página con
  subvistas Sigma y promotores · Sigma 3D · Etiquetas funcionales · Regulón y
  motivos · Ciclos regulatorios. Antes eran cuatro modos separados.
- **Estructura** (`webapp/section_structure.py`): pockets, metales, modelo
  mecánico y modelo 3D en subvistas; absorbe el antiguo modo Metales.
- **Redirecciones de la Fase 2**: `?modo=sigma`, `labels`, `regulatory`,
  `control` abren Regulación con su subvista; `?modo=metals` abre Estructura
  con metales. Los enlaces históricos siguen funcionando.
- Navegación de **Mi genoma** reducida a seis páginas y menú con una sola
  entrada para Regulación/Estructura; los modos antiguos quedan ocultos.
- Pruebas nuevas: `tests/test_section_pages.py` y escenarios AppTest de
  redirección/subvista en `tests/test_gui_navigation.py`.

### Cambiado

- **`app.py` eliminó el bloque de anotación legado y el `render_result` viejo**
  (≈750 líneas inalcanzables): el resultado vive en `result_view.py` desde la
  v1.7.0.
- `modules/branches.py` y `pages.PAGE_BRANCHES` asocian las ramas de sigma,
  regulación y ciclos a la pantalla única `regulacion`.
- `app.py` concentra solo navegación y despacho; las páginas consolidadas
  viven en módulos propios.

### Corregido

- Enlaces rotos a `modules/autopoiesis_audit` y `metabolic_completeness_audit`
  (módulos registrados mecánicamente en esta versión) y su deuda de artefactos
  declarada en `modules/artifacts.py`.
- i18n: 28 cadenas nuevas traducidas (subvistas, módulos nuevos y mensajes de
  contexto); cobertura en/zh 100%.

### Limitaciones

- La Fase 3 (catálogo/comparar con "abrir como mi genoma", descargas
  unificadas) y la Fase 4 (rendimiento, accesibilidad, usabilidad) siguen
  pendientes.
- El metabolismo conserva su página actual (`render_pathways`); la
  consolidación de una página por pregunta se aplicó a Regulación y
  Estructura, y el catálogo de rutas queda en Descubrir.
- El diagnóstico interno de `doctor.py` sigue en español (documentado).

## [1.7.0] — 2026-12-03

Rediseño de la GUI (Fase 0/1): dos audiencias, un contexto único y una
plantilla de resultado. No cambia la ciencia ni los módulos.

### Añadido

- **Perfil Estudiante / Investigación** en la cabecera (persistido): cambia
  densidad, vocabulario y controles por defecto, nunca los resultados. La
  sección *Avanzado* queda oculta para estudiantes.
- **Shell único**: cabecera con contexto (Mi genoma/Catálogo, origen y cambio),
  perfil, idioma, estado del doctor y ayuda; navegación por 7 secciones de
  tarea (Inicio · Empezar · Mi genoma · Descubrir · Resultados · Avanzado ·
  Sistema) derivada de `webapp/pages.py`.
- **Inicio** con tarjetas por perfil, continuar análisis y estado de primera
  vez; **Resumen de Mi genoma** con métricas y accesos.
- **Wizard de Analizar FASTA** en 3 pasos: origen → profundidad (presets
  guiados/completos o capas+parámetros) → progreso; el FASTA subido pasa a ser
  "Mi genoma" con su staging persistido en `out/genomas/`.
- **Mis análisis** (`out/runs/`): corridas persistidas con informe, manifiesto,
  estado, reabrir y descargar; `run.json` schema 1.
- **Plantilla única de resultado** Hallazgos → Evidencia → Técnico, con
  subvistas ligeras en lugar de 11 pestañas, textos de "qué NO prueba" y
  "cómo activar" cada capa omitida.
- **Página de Estado** completa (doctor, descarga de datos/paneles, comandos
  sudo en texto) y redirección de los 17 modos históricos y `?modo=`.

### Cambiado

- `app.py` deja de ser el coordinador de navegación: la cabecera, el contexto
  y el menú viven en `webapp/shell.py`, `webapp/persona.py`,
  `webapp/context.py` y `webapp/pages.py`.
- Las vistas de especie usan la raíz de datos del contexto (permite navegar un
  FASTA subido); las de catálogo siguen usando los datos del proyecto.
- Documentación del rediseño y diagramas en `docs/GUI_REDESIGN_2026-12.md` y
  `docs/diagrams/gui_*`.

### Limitaciones

- La Fase 2 (consolidar Regulación/Estructura/Metabolismo en una página) y la
  Fase 3 (catálogo/comparar) siguen pendientes.
- El bloque de anotación anterior en `app.py` queda inalcanzable como legado;
  se eliminará en la Fase 2.
- Los textos de `webapp/doctor.py` siguen en español (documentado en I18N).

## [1.6.1] — 2026-12-02

Instalación y primera ejecución pensadas para terceros. No cambia la ciencia.

### Añadido

- **Paneles curados incluidos** (`webapp/panels/`, ~6 MB, Pfam/Rfam CC0):
  dominios del camino C, membrana/transporte y ncRNA/rRNA. `setup_data --panels`
  los instala sin red, así que `install.sh --full` no necesita descargar
  Pfam-A (~600 MB) ni Rfam.cm (~315 MB).
- **`python -m webapp.doctor`**: diagnóstico de Python, paquetes, binarios,
  datos, paneles y permisos, con motivo y comando de arreglo por fila
  (`--json`, `--brief`, `--strict`).
- **`install.sh --check`**: ejecuta ese diagnóstico sin instalar nada.
- **GUI de primera vez**: panel de estado del sistema con botones para
  descargar datos e instalar paneles, y tabla de capas omitidas (con motivo)
  en el resultado de cada FASTA.
- **Docker completo**: la imagen copia los scripts que las capas necesitan,
  instala los paneles al arrancar y documenta qué falta (tRNAscan-SE/barrnap)
  y cómo descargar Swiss-Prot/Rhea dentro del contenedor.
- `docs/INSTALL.md` reescrito con quickstart, tabla de flags, verificación y
  problemas frecuentes; Docker y datos actualizados.

### Corregido

- `install.sh --with-data` ya no falla en una máquina limpia: las herramientas
  se instalan **antes** que los datos y `setup_data` sigue con el resto de
  recursos si falta DIAMOND (antes abortaba sin descargar Rhea ni ORCA).
- `install.sh --full` instala de verdad herramientas, datos y paneles (antes
  solo cambiaba el fichero de requirements).
- `setup_data --pfam` escribe en `data_root/db/pfam` (antes, en `./db/pfam`
  relativo al directorio actual).
- `setup_data` reintenta descargas y devuelve código de salida con resumen de
  fallos en vez de abortar a la primera.

## [1.6.0] — 2026-12-01

Refactoring de orden y contrato: no cambia evidencia, umbrales, estados ni
conclusiones científicas. Ver [`docs/REFACTOR_2026-12.md`](docs/REFACTOR_2026-12.md).

### Añadido

- **GenomeIR como fuente única**: `ir_circuits.tsv` deja de tener la columna
  `edges` vacía; cada circuito resuelve sus aristas contra `ir_edges.tsv` y las
  tablas de su fuente. Adaptadores documentados por fuente
  (`modules/genome_ir/adapters.py`) y consumidores (GUI de ciclos regulatorios,
  catálogo de hipótesis y benchmark) leen el IR con reserva a las tablas legacy.
- **Contrato de módulo completo**: `Module.deliverable`, `consumes`/`produces`
  declarados en todos los módulos y documentación generada automáticamente en
  cada `modules/<id>/README.md` (`tools/modules/docgen.py`).
- **Créditos por módulo**: decorador `@credit` (`modules/credits.py`),
  `docs/CREDITS_MODULES.md` generado y sección por módulo en la GUI de créditos.
- **Orquestador por ramas** (`modules/branches.py`) con plan/ejecución sobre el
  DAG, visible en la GUI de módulos y usado por `webapp/module_pipeline.py`;
  registro de páginas (`webapp/pages.py`) coherente con la navegación.
- **Layout de datos y salidas**: `out/<módulo>/<genoma>/` + `run_manifest.json`
  por ejecución (`modules/store.py`), `docs/DATA_LAYOUT.md`,
  `docs/REPO_LAYOUT.md` y auditoría `tools/audit_data_layout.py`.
- **i18n**: catálogo ampliado (contrato de módulos y todas las vistas),
  estados técnicos traducidos (`webapp/status_i18n.py`), placeholders de
  Streamlit en español y `docs/I18N.md`.
- **Cuarentena de módulos**: `docs/MODULE_QUARANTINE.md` y
  `modules/registry.py` dejan de registrar helpers como `broken:*`.

### Cambiado

- `modules/registry.py` solo descubre paquetes con `module.py`; los helpers no
  son módulos.
- La versión se sincroniza en `VERSION`, `pyproject.toml`, `webapp/__init__.py`
  y `CITATION.cff` (antes decían 1.1.4, 1.5.0 y 1.5.0).
- Los scripts de la raíz de `dna_poc/` quedan documentados como legado
  (`docs/REPO_LAYOUT.md`); `orchestrator.py` es un shim deprecado.

### Corregido

- Textos ingleses crudos en la interfaz en español (`assigned`, `ambiguous`,
  `choose option`).
- `ir_circuits.edges` vacío en K-12 y B. subtilis.
- Inconsistencia de versión entre manifiestos.

## [1.5.0] — 2026-11-28

### Añadido

- **27 módulos**: `gap_context`, `control_loops` y la vista de lazos de control.
- Capa de **autopoiesis**: priorización de brechas por límite, información,
  energía y cofactor; hotspots y rutas de cierre.
- **control_loops**: esquema de nodos/aristas, 7 casos K-12, sospecha
  fuerte/débil/incompleto, validación contra RegulonDB GT y frases con evidencia.
- **Visualizaciones**: mapa espacial, sigma × ruta, proximidad de sigma,
  lazos, aristas e infografía lúdica ADN → sigma → TF → ruta.
- **Evidencia externa**: DeepTFactor (trusted), PredicTF (untrusted), GapMind,
  gapseq, Operon-mapper Docker/cache; comparador ours/external/union/verdict.
- **PWM CRP/FNR/Fur**: 82 candidatos; validación K-12 134/227.
- **P2Rank**: 555 estructuras, 433 con pocket, 999 pockets.
- **Operones**: 442/442 genomas con `operon_genes.tsv`; benchmark K-12 F1 0.808.
- Créditos y procedencia para GapMind (GPL-3.0), gapseq (GPL-3.0) y
  Operon-mapper.

### Cambiado

- `Lazos de control` es una sección propia de **Regulación**, no una pestaña
  oculta ni una entrada del árbol.
- La etiqueta de un modo ya no cae por defecto en “Árbol de vida”.
- Las herramientas externas se tratan como `external_candidate`, nunca gold.

### Limitaciones

- No hay gold de brechas por metabolito: no se reporta F1 de brechas.
- GapMind/gapseq se comparan por mapeo EC/Rhea; 0 coincidencias en el genoma
  de prueba.
- Operon-mapper web no procesa; solo Docker/cache.
- DOOR/Abasy/GATE/GeConT/reaCTS no están disponibles.
- `Prediction=TRUE` no se considera cierre.

## [1.1.4] — 2026-11-27

### Añadido

- **24 módulos pequeños**, con fichas y benchmarks: `rrna`, `oric`, `pockets`,
  `pocket_metals`, `pocket_allostery`, `complexes`, `evidence`, `protein_cost`
  y `protein_class`.
- `benchmarks/registry.tsv` y `benchmarks/README.md`: cada módulo declara su
  benchmark o su ausencia de gold (`partial`, `no_gold`, `descriptive`).
- `provenance/sources.tsv`: 35 fuentes con IDs `SRC:...`, tipo, DOI, licencia y
  módulo; contrato en `provenance/README.md`.
- `tools/catalog/`: catálogo SQLite derivado para consultas rápidas.
- `tools/benchmarks/check_benchmarks.py`, `tools/provenance/check_sources.py`
  y `tools/catalog/build_catalog.py`.
- `docs/MODULE_AUDIT.md`: qué pipelines de ~400 especies son módulo y cuáles no.
- `docs/TOOLS_FOR_GOAL.md`: herramientas priorizadas para metabolismo,
  cinética, regulación y estructura.
- Interfaz ES/EN/ZH completa: las 1.618 cadenas visibles tienen traducción en
  inglés y chino; los tres README de GitHub describen la especie activa, los
  24 módulos, la cadena derivada, los benchmarks y la procedencia.

### Cambiado

- La literatura sigma y de bolsillos se movió a `literatura/` con nombres
  auto-explicativos; las referencias se actualizaron.
- 23 documentos sigma históricos se archivaron en `docs/archivo/sigma/`.
- Los 379 documentos del proyecto declaran fecha de última modificación.
- La GUI acepta estructuras PDB/mmCIF para el módulo `pockets`.

### Corregido

- Enlaces internos rotos por los movimientos de literatura y archivo.
- Créditos centralizados en `CREDITOS.md` y por módulo.

## [Unreleased]

### Cambiado

- `README.md` ahora es el README **en inglés** para la portada internacional de
  GitHub; el español vive en `README.es.md` y el chino en `README.zh.md`.
  Los tres tienen selector de idioma y el mismo contenido.


- `docker-compose.yml`, `.dockerignore` y `docs/INSTALL_DOCKER.md` para usar la
  app en Windows/macOS/Linux sin instalar Python.
- Imagen Docker corregida: copia `modules/`, monta `data/` y `out_fl/`, y usa
  Debian bookworm.


- `docs/UPDATES.md`: cómo suscribirse a releases, comparar versiones y
  actualizar una instalación.
- Enlaces a actualizaciones en los tres README.

### Corregido

- Numeración duplicada de la sección **Genomas** en la portada.

## [1.1.3] — 2026-11-23

### Añadido

- DOI de Zenodo: [10.5281/zenodo.24469732](https://doi.org/10.5281/zenodo.24469732).
- `README.zh.md`: README completo en chino simplificado, junto a ES/EN.
- `.zenodo.json` y `docs/ZENODO.md` para emitir el DOI de Zenodo.
- `README.zh.md` y selector de idioma ES/EN/ZH en los tres README.

## [1.1.2] — 2026-11-23

### Corregido

- Afiliación del autor precisada: **Ingeniero en Biotecnología, titulado de la
  Universidad de Santiago de Chile (USACH); sin afiliación institucional
  actual**. Se actualizaron README, CITATION, AUTHORS, paper, créditos de la
  GUI y citación descargable.

## [1.1.1] — 2026-11-23

### Corregido

- Afiliación del autor: **ex estudiante** de la Universidad de Santiago de Chile
  (USACH), **sin afiliación institucional actual**. Se actualizaron README,
  CITATION, LICENSE, AUTHORS, paper, créditos de la GUI y notas de release.

## [1.1.0] — 2026-11-23

### Añadido

- `structure` y `ghost` ya ejecutan desde la GUI: resumen estructural y motor
  de ORFs sobre FASTA, respectivamente.
- Documentación en inglés: `docs/MODULES.en.md`, `docs/ARCHITECTURE.en.md`.
- `paper.md` y `paper.bib` para una posible submission a JOSS.
- `docs/PRESENTATION.md` con pitch, charla de 5 minutos y textos para redes.
- Plantillas de issue/PR y `assets/social_preview.png`.
- Badges de CI y release en el README.

## [1.0.0] — 2026-11-22

Primera versión pensada para publicarse y para que la use alguien que no
conoce el proyecto.

### Añadido

- **Arquitectura de módulos autodescubiertos** (`modules/`): cada módulo declara
  sus opciones, estado, tiempo, autoprueba y ejecución. La vista **🧩 Módulos**
  se construye sola; añadir un módulo no requiere editar `app.py`. Incluye CLI
  (`python -m modules --list`, `--describe`, `--selftest`) y pruebas por módulo.
  Regulación, móviles, membrana, taxonomía, targets y validación ejecutan un
  **resumen verificable** de datos ya calculados (no fingen recalcular).
- **Interfaz en español, inglés y chino simplificado**, con selector en la
  barra lateral y enlaces `?lang=es|en|zh`. Traducciones completas (996 cadenas), con pruebas que fallan si falta una clave o se rompe un
  placeholder.
- **Demo incluida**: 150 kb de *Chlorobaculum tepidum* anotados desde cero
  (`webapp/demo/`), para que el navegador y las fichas funcionen en un clon
  recién descargado sin datos restringidos.
- **Navegador de genoma clicable**: al pulsar un gen, operón, promotor,
  horquilla o sospecha metabólica se abre una ficha con producto, coordenadas,
  hebra, EC, confianza, cajas −10/−35, ΔG o genes vecinos. Incluye respaldo por
  URL si el navegador no procesa el valor del componente.
- **Instalador para Ubuntu** (`install.sh`) con lanzador en el menú de
  aplicaciones, icono propio, opciones `--with-data`, `--with-tools`, `--full`,
  `--dry-run` y `--uninstall`.
- **Panel de requisitos, tiempos y glosario** para estudiantes: qué es DIAMOND,
  HMMER, Rhea o una brecha, y cuánto tarda cada paso.
- **Créditos de autoría**: Camilo Rojas Bravo (ex estudiante USACH, sin afiliación actual) y declaración explícita
  de la asistencia de DeepSeek Harness con DeepSeek (noviembre de 2026).
- **Licencias y datos**: `LICENSE` (MIT), `THIRD_PARTY_LICENSES.md`,
  `DATA_NOTICE.md`, `NOTICE` y textos GPL-3.0/Apache-2.0.
- **Documentación de GPU**: `docs/GPU_STATUS.md` con las etapas bloqueadas,
  la evidencia y cómo continuar en una máquina con GPU.
- **Arquitectura y orden de scripts**: `docs/ARCHITECTURE.md` y
  `scripts/README.md` con índice por etapa, tiempos, GPU y estado.
- **Pruebas y CI**: pruebas de i18n, SVG, imports, instalador y anotación real;
  CI en Python 3.10/3.11/3.12 y arranque de la GUI.
- **Empaquetado 1.0.0**: `pyproject.toml` con datos de paquete (locales y
  componente), `MANIFEST.in` y `CITATION.cff`.

### Reorganización de scripts

- `scripts/` pasó de 27 a 17 carpetas por dominio: `data_prep`, `annotation`,
  `metabolism`, `regulation`, `structure`, `evidence`, `validation`, `ghost`,
  `allostery`, `taxonomy`, `membrane`, `mobile`, `targets`,
  `interpretability`, `oric`, `lib` y `tests`.
- `12_operon_finder`, `13_tss_tts` y `10_chains` se fusionaron en
  `regulation`; se actualizaron los 11 `sys.path` que los consumían.
- 23 movimientos/fusiones, 127 elementos movidos y 548 referencias reescritas.
- Se corrigieron rutas que el plan no detectaba: `webapp/annotator.py` al
  paquete `ghost`, rutas partidas `ROOT / "scripts" / "<carpeta>"` y dos
  `ANNOTATOR` que apuntaban a archivos inexistentes.
- El ML custom (`07_ml`, `08_eval` y scripts de la raíz) quedó fuera de la
  reorganización de v1.0.

### Corregido

- Las flechas de los desplegables mostraban la ligadura `keyboard_arrow_right`
  o `B8` cuando la fuente de iconos no cargaba; ahora son CSS puro.
- `_save_ui` ya no borra el idioma al guardar la vista o el genoma.
- El instalador y el lanzador detectan el puerto libre y no cierran la ventana
  ante un error.
- Se retiró `cobra` de los requisitos: no se usaba y añadía una dependencia
  LGPL innecesaria.
- Se corrigió la afirmación del `ROADMAP` sobre el modelo (97,3 M de parámetros
  y 25 épocas): los pesos reales son 11–14 M y 9–10 épocas, y no está evaluado.

### Cambiado

- README reescrito para tres públicos: estudiante, investigador y quien va a
  publicar el repositorio.
- Los scripts de legado (`scripts_orginales/`, `_review/`) quedan fuera de la
  versión publicada; se conservan en el archivo local.
- Los datos de terceros no se redistribuyen; se descargan con scripts.

### Limitaciones conocidas

- El modelo de ADN es experimental y no está evaluado (sin GPU).
- ESMFold local no está incluido; se ofrece la API de Neurosnap.
- Las predicciones de operones tienen F1 ≈ 0,78–0,81.
- La cobertura de TTS es baja (16 % de las fronteras).
- La app necesita datos locales para los modos que exploran los 400 genomas.

