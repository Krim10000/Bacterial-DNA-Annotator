# Propuesta de rediseño de la GUI: dos audiencias, un solo motor

> **Última modificación:** 2026-12-02
> **Qué es este documento:** una propuesta de arquitectura de información y de
> interfaz para que el Anotador lo pueda usar **un estudiante de enseñanza
> media** y **un investigador** sin que ninguno se pierda, sin duplicar la
> ciencia y sin reescribir el pipeline.
> **Complementa:** [`GUI_UX_PLAN.md`](GUI_UX_PLAN.md) (que ya fijó la frontera
> especie activa / catálogo y el rendimiento de la ficha de proteína). Esta
> propuesta añade lo que faltaba: **la dimensión de audiencia** y una **capa de
> navegación y resultados común**.
> **Diagramas:** [`diagrams/gui_*.dot`](diagrams/) y sus `.png`/`.svg`.
> **Estado:** Fases 0–4 **implementadas** (v2.4.0, 2026-12-09). Rediseño
> completo + reparación con terminal, modelos y catálogo KEGG desde la GUI. Ver [§16](#16-estado-de-implementación-fase-0--fase-1-v170),
> [§17](#17-fase-2-implementada-v180), [§18](#18-fase-3-implementada-v190) y
> [§19](#19-fase-4-implementada-v200).

## TL;DR

La GUI no está rota por falta de funciones: está rota porque **todo está al
mismo nivel**. Hay 17 modos, 5 grupos de menú y 30 vistas que compiten; el
mismo concepto científico aparece en 3–5 sitios; y el resultado de un análisis
es una pared de 11 pestañas y 115 tablas sin una respuesta clara arriba.

La propuesta es **tres palancas**:

1. **Perfil de audiencia** (Estudiante / Investigación) en la cabecera. No es
   una segunda app: es la misma app con distinta densidad, vocabulario y
   controles por defecto. La persona experta siempre puede abrir la evidencia y
   el modo técnico.
2. **Un contexto único y visible** (Mi genoma / Catálogo), igual que el idioma:
   se elige una vez arriba y todas las pantallas lo respetan. El catálogo no
   cambia la especie activa sin una acción explícita.
3. **Navegación por preguntas y una plantilla única de resultado**:
   7 secciones por tarea, y cada análisis termina en el mismo formato de tres
   niveles: **Hallazgos → Evidencia → Técnico**. Se acaban las 11 pestañas
   ad hoc.

Resultado esperado: un estudiante llega del FASTA a conclusiones comprensibles
en menos de 10 minutos; un investigador llega del FASTA a evidencia exportable
y reproducible en dos clics. El motor científico no cambia.

## 1. Diagnóstico con evidencia

| Métrica (2026-12-02) | Valor | Qué significa |
|---|---:|---|
| Modos de navegación | **17** | compiten entre sí; no hay un "por dónde empiezo" |
| Grupos del menú | **5** | mezclan funciones, audiencia y tipo de dato |
| Vistas con `render()` | **30** | muchas también tienen selector de genoma propio |
| Líneas en `webapp/` | **46.039** | de ellas `app.py` 2.890 y `browser.py` 4.089 |
| Pestañas en la página de resultado de Anotar | **11** | genes, desiertos, brechas, descargas, features, estructura… |
| Pestañas en otras vistas | 8 (navegador), 7 (control), 4 (estructura), 3 (regulación) | el patrón "pestañas infinitas" se repite |
| Tablas (`st.dataframe`) | **115** | el usuario recibe tablas antes que respuestas |
| Expanders | **74** | información escondida pero no jerarquizada |
| Botones de descarga | **78** | descargas dispersas, sin un lugar canónico |
| Referencias al selector de genoma | **35** | el contexto se repite y se puede desincronizar |
| Grupos de opciones en la barra lateral de Anotar | **4** | herramientas + opciones + metabolismo + parámetros juntos |

### 1.1 El mapa de hoy

![Mapa de la navegación actual](diagrams/gui_current_nav.png)

### 1.2 La mezcla: el mismo concepto en varios sitios

![Conceptos duplicados en la GUI actual](diagrams/gui_current_duplication.png)

### 1.3 Los ocho problemas concretos

1. **No hay separación por audiencia.** Un estudiante recibe la misma jerga
   (`claim_level`, `strong_suspicion`), los mismos parámetros (13 opciones) y
   las mismas tablas crudas que un investigador. El glosario existe, pero hay
   que ir a buscarlo.
2. **17 modos compiten.** El menú agrupa por "dónde vive el código" (explorar,
   catálogo, herramientas) y no por "qué quiere hacer el usuario".
3. **El mismo dominio se parte en 3–5 pantallas.** Regulación está en Sigma,
   Etiquetas, Regulación, Ciclos y en el resultado de Anotar. Estructura está en
   Estructura, Metales, Sigma-3D, Hipótesis y Anotar. Metabolismo está en
   Anotar, Metabolismo y Rutas metabólicas.
4. **El contexto (mi genoma / catálogo / demo) no es visible ni consistente.**
   Hay 35 referencias al genoma repartidas; el genoma subido por FASTA no queda
   como "mi genoma" navegable después de anotarlo.
5. **El resultado no responde una pregunta.** Al terminar, el usuario ve 11
   pestañas; no hay un bloque de "esto es lo que encontramos, esto es lo que NO
   prueba, y este es el siguiente paso".
6. **La barra lateral mezcla herramientas con decisiones científicas.**
   "Herramientas disponibles" (estado del sistema), "Opciones de anotación",
   "Metabolismo opcional" y "Parámetros" conviven con la acción principal.
7. **No hay continuidad.** Cada rerun pierde el hilo; no existe "mis análisis"
   con estados, manifiestos y resultados reutilizables; las descargas están
   esparcidas.
8. **La capa experta contamina la navegación.** Módulos, ramas, benchmarks,
   hipótesis y el diccionario de módulos aparecen al mismo nivel que "anotar mi
   genoma", que es lo que hará el 80 % de los usuarios el 90 % del tiempo.

## 2. Principios de diseño

1. **Respuesta primero.** Ninguna pantalla termina en tablas: termina en 3–5
   hallazgos y "qué NO prueba"; la evidencia está debajo.
2. **Una pregunta = una página.** La navegación se organiza por tarea
   científica, no por módulo del pipeline.
3. **Un contexto único.** "Mi genoma" (subido/demo/catálogo abierto) frente a
   "Catálogo" (solo lectura). Siempre visible; cambiar de contexto es una
   acción explícita.
4. **El perfil cambia la presentación, no la ciencia.** Mismos módulos, mismos
   umbrales, mismos estados, mismos archivos; cambia qué se muestra por defecto
   y con qué palabras.
5. **Divulgación progresiva con retorno.** El estudiante no ve parámetros por
   defecto, pero puede abrir "evidencia". El investigador abre evidencia por
   defecto, pero puede activar el modo narrado.
6. **Una sola plantilla de resultado.** Todo análisis (anotar, regular,
   metabolismo, estructura, comparar) usa el mismo esqueleto de tres niveles.
7. **Honestidad visible.** Cada bloque declara límites y piezas faltantes; los
   estados "no disponible" siempre llevan motivo y cómo activarlo.
8. **Nada de acciones falsas.** Si falta un dato o una herramienta, el botón no
   finge; muestra el comando de instalación.
9. **URLs compartibles y modos históricos intactos.** `?modo=` sigue
   redirigiendo; se añaden `?contexto=`, `?tarea=`, `?vista=`, `?run=`.
10. **Trilingüe y accesible.** ES/EN/ZH al mismo nivel; nada se distingue solo
    por color; textos con nivel de lectura claro.

## 3. Personas (las dos audiencias)

### 3.1 Perfil Estudiante (16–18 años, con guía docente)

- **Objetivo:** entender qué es un genoma bacteriano, ver de dónde salen los
  genes, formular una hipótesis sencilla y entregar un informe.
- **Punto de partida:** no tiene datos ni sabe qué es DIAMOND; probablemente
  use la demo incluida.
- **Necesita:** cero parámetros, lenguaje llano, analogías, una narrativa de
  "esto encontramos y esto no podemos concluir", exportar un informe.
- **No debe ver por defecto:** módulos/ramas, benchmarks, TSV crudos, scores
  internos sin explicación, parámetros de capas.
- **Éxito:** en ≤ 10 minutos obtiene un resultado comprensible y responde
  "¿qué genes tiene?, ¿qué podría regular?, ¿qué no puedo concluir?".

### 3.2 Perfil Investigación (doctorado / investigador/a)

- **Objetivo:** analizar genomas propios (uno o en lote), comparar, auditar
  evidencia, reutilizar el resultado y citarlo.
- **Necesita:** elección de capas y parámetros, procedencia por fila, estados y
  claims, manifiestos, export TSV/JSON/GFF, CLI equivalente, benchmarks,
  comparación con el catálogo, historial de corridas.
- **No debe sufrir:** narrativa infantil forzada (puede minimizarla), pero
  nunca pierde acceso a la evidencia.
- **Éxito:** el mismo resultado se reproduce por GUI y por CLI; toda tabla
  tiene procedencia; exportar + manifiesto ≤ 2 clics.

### 3.3 Modo experto (dentro de Investigación)

Un tercer nivel de divulgación, no un tercer perfil público: "modo experto"
muestra la sección **Avanzado** (módulos, ramas, benchmarks, hipótesis) y el
orquestador por ramas. Se activa en la configuración del perfil y queda
persistido como el idioma.

### 3.4 Flujos comparados

![Flujo del estudiante](diagrams/gui_flow_estudiante.png)

![Flujo de investigación](diagrams/gui_flow_investigacion.png)

Mismo motor: `Analizar` ejecuta la misma cadena; lo que cambia es el preset
(`guiado` vs `personalizado`), el nivel de resultado abierto y los controles
visibles.

## 4. Nueva arquitectura de información

![Arquitectura de información propuesta](diagrams/gui_target_ia.png)

### 4.1 Shell global (siempre visible)

```text
┌────────────────────────────────────────────────────────────────────────────────────┐
│ 🧬 Anotador   [🦠 Mi genoma ▾]   [🎓 Estudiante] [🌐 ES] [🩺 Estado] [❓ Ayuda]  │
├───────────────┬────────────────────────────────────────────────────────────────────┤
│ Inicio        │                                                                    │
│ ───────────   │   Aquí va la tarea activa.                                          │
│ 1 Empezar     │   Cabecera de página: título + subtítulo + contexto + acciones.     │
│ 2 Mi genoma   │                                                                    │
│ 3 Descubrir   │                                                                    │
│ 4 Resultados  │                                                                    │
│ 5 Avanzado*   │                                                                    │
│ 6 Sistema     │                                                                    │
└───────────────┴────────────────────────────────────────────────────────────────────┘
   * solo visible con perfil Investigación + modo experto
```

Reglas del shell:

- El **contexto** es un chip con origen (`Catálogo`, `FASTA subido`, `Demo`) y
  un desplegable "cambiar". Si no hay contexto, se muestra `[Abrir un genoma]`.
- El **perfil** y el **idioma** se comportan igual: se eligen una vez, persisten
  y afectan a todas las páginas.
- **Estado** (doctor) y **Ayuda** son iconos globales, no secciones escondidas.
- La navegación no depende de la página: no hay dos sidebars distintas.

### 4.2 Secciones y páginas

| Sección | Páginas | Audiencia | Qué responde |
|---|---|---|---|
| **Inicio** | Inicio | ambas | ¿qué hago?, ¿continúo?, ¿qué me falta? |
| **1 Empezar** | Analizar FASTA · Analizar lote | ambas | quiero anotar mi genoma |
| **2 Mi genoma** | Resumen · Genes y proteínas · Regulación · Metabolismo · Estructura · Composición | ambas | ¿qué tiene y qué hace mi genoma? |
| **3 Descubrir** | Catálogo · Comparar · Árbol y origen | ambas (investigación por defecto) | ¿cómo se compara con otros? |
| **4 Resultados** | Mis análisis · Descargas | ambas | ¿dónde están mis resultados? |
| **5 Avanzado** | Módulos y ramas · Benchmarks · Hipótesis | investigación/experto | control fino y validación |
| **6 Sistema** | Estado · Ayuda y glosario · Créditos | ambas | ¿qué falta?, ¿qué significa?, ¿a quién cito? |

**Cada página declara su ámbito** (ya existe en `webapp/pages.py`: `species`,
`catalog`, `none`) y, a partir de ahora, también su **sección**, **audiencia**
mínima y **tarea**. La navegación se deriva de ese registro; no se escribe a
mano en `app.py`.

### 4.3 Qué pasa con los 17 modos actuales (nada se pierde)

| Modo actual | Nuevo lugar |
|---|---|
| `annotate` | **Empezar → Analizar FASTA** (wizard) |
| `browser` | **Mi genoma → Genes y proteínas** |
| `sigma` | **Mi genoma → Regulación** (subvista sigma) |
| `labels` | **Mi genoma → Genes y proteínas** (subvista etiquetas) |
| `regulatory` | **Mi genoma → Regulación** (subvista regulón) |
| `control` | **Mi genoma → Regulación** (subvista circuitos) |
| `metabolism` | **Mi genoma → Metabolismo** |
| `structure` | **Mi genoma → Estructura** |
| `metals` | **Mi genoma → Estructura** (subvista metales) |
| `composition` | **Mi genoma → Composición** |
| `tree` | **Descubrir → Árbol y origen** |
| `pathways` | **Descubrir → Catálogo** + **Mi genoma → Metabolismo** (rutas comparadas) |
| `references` | **Descubrir → Árbol y origen** (referencias) |
| `modules` | **Avanzado → Módulos y ramas** |
| `reports` | **Resultados → Descargas** |
| `hypotheses` | **Avanzado → Hipótesis estructurales** |
| `credits` | **Sistema → Créditos** |
| *(nuevo)* | **Sistema → Estado / primera vez**, **Resultados → Mis análisis** |
| *(nuevo)* | **Mi genoma → Resumen** (página de entrada del contexto) |

Las URLs antiguas (`?modo=modulos`, `?modo=lazos`, etc.) se mantienen como
alias y redirigen a la nueva ubicación; los enlaces compartidos no se rompen.

### 4.4 El contexto, explícito

```text
[🦠 Mi genoma ▾]
├── Escherichia coli K-12   · Catálogo   (abrir)
├── demo                     · Demo      (abrir)
├── mi_cepa.fna              · FASTA subido (abrir)   ← requiere guardar el staging
└── Abrir otro genoma del catálogo…

[📚 Catálogo]  (modo de solo lectura; no cambia "Mi genoma")
```

Regla dura: **navegar el catálogo nunca cambia el contexto**; "Abrir como mi
genoma" es un botón explícito. El anotar un FASTA **sí** crea/actualiza "Mi
genoma" (con `origin = FASTA subido`) y sus resultados quedan en Mis análisis.

## 5. Flujo "Empezar → Analizar FASTA" (mismo wizard para ambos perfiles)

```text
PASO 1 · ¿Qué quieres analizar?
  ( ) Un genoma     → subir FASTA / arrastrar
  ( ) Varios genomas→ lote
  (•) Probar con la demo incluida
  [Continuar]

PASO 2 · ¿Con cuánta profundidad?
  Perfil Estudiante:
    (•) Análisis guiado (recomendado)   rápida, muestra lo esencial
    ( ) Análisis completo               más lento, más capas
  Perfil Investigación:
    [x] CDS  [x] tRNA  [x] rRNA  [ ] ESM  [x] funcional  [x] dominios
    [x] membrana  [x] regulación  [ ] metabolismo
    ⚙ Parámetros avanzados (13)   [Preset: rápido | completo | personalizado]
  [Analizar]

PASO 3 · Progreso
  ✅ Anotación (CDS/tRNA/rRNA)   ✅ Regulación   ⏳ Metabolismo
  [Ver detalle técnico]        (colapsado; disponible si lo pide)
```

Al terminar, el wizard **no muestra la pared de tablas**: muestra la
`Plantilla de resultado` (sección 6) y tres acciones: "ver genes", "ver
regulación", "descargar informe".

## 6. La plantilla única de resultado

![Plantilla única de resultado](diagrams/gui_result_template.png)

### 6.1 Estructura

```text
┌─────────────────────────────────────────────────────────────────────────────┐
│ 🧬 mi_cepa.fna · anotación completa · hace 3 min · ✅ 12 capas ok · ⚠ 2 omitidas │
├─────────────────────────────────────────────────────────────────────────────┤
│  NIVEL 1 · HALLAZGOS                                                        │
│  • 4.211 genes codificantes en 5,1 Mb (88 % del genoma anotado)             │
│  • 2 posibles lazos de control (LacI/lac, TrpR/trp) — sospecha fuerte       │
│  • 3 brechas metabólicas: 2 con homólogo lejano, 1 sin candidato            │
│  ⚠ Qué NO prueba: no confirma unión, no cierra un lazo, no es experimental  │
│  [¿Qué significa?] [¿Qué puedo concluir?]                                   │
├─────────────────────────────────────────────────────────────────────────────┤
│  NIVEL 2 · EVIDENCIA                                                        │
│  [Genes] [Regulación] [Metabolismo] [Estructura]     ← subvistas de la tarea │
│  tabla con búsqueda, filtros y columnas de procedencia:                     │
│  claim_level · status · source_id · evidencia · confianza                   │
├─────────────────────────────────────────────────────────────────────────────┤
│  NIVEL 3 · TÉCNICO Y REPRODUCIBLE                                           │
│  opciones usadas · versiones · run_manifest.json · capas omitidas y motivo  │
│  [Descargar TSV] [GFF3] [JSON] [Copiar comando CLI equivalente]             │
└─────────────────────────────────────────────────────────────────────────────┘
```

### 6.2 Reglas de la plantilla

- **Nivel 1** abierto en perfil Estudiante; en Investigación está disponible en
  una pestaña/expander ("resumen narrado") pero no ocupa la primera pantalla.
- **Nivel 2** abierto por defecto en Investigación; en Estudiante se abre desde
  "Ver evidencia". Nunca usa más de 4 subvistas; para contenido pesado
  (3D, tablas grandes) se usa `segmented_control` y carga diferida, no `st.tabs`.
- **Nivel 3** siempre disponible al final, colapsado: es el contrato de
  reproducibilidad. Reutiliza lo que ya existe (`run_manifest.json`, `metrics`,
  `outputs`, comandos CLI documentados).
- Toda tabla del Nivel 2 tiene: búsqueda, filtros, paginación, orden, y
  columnas de procedencia; toda métrica tiene definición y límite.
- Los estados "no disponible" llevan **motivo + cómo activarlo** (la tabla de
  capas del doctor ya lo calcula).
- El botón de descarga global vive en la cabecera del resultado; no hay uno
  distinto por pestaña.

### 6.3 Ejemplo: mismo resultado, dos lecturas (lac)

**Estudiante**
> Encontramos el operón *lac* con su gen *lacZ*, el regulador *LacI* y la
> molécula *alolactosa*. Todo encaja con el modelo clásico del lactosa: cuando
> hay lactosa, *LacI* deja de reprimir. **Pero esto es una hipótesis fuerte, no
> una demostración**; no hemos visto la unión en un experimento.

**Investigación**
> Circuito `control:lac`, `status=signed_loop_candidate`,
> `suspicion=strong_suspicion`, 7 aristas resueltas (557 en el IR de K-12),
> evidencia RegulonDB (SOS/LexA 1984), efertor alolactosa, claim level
> `signed_loop_candidate`. `run_manifest.json` con opciones, versiones y
> descargas TSV/IR. [Comparar con benchmark 49] [Ver procedencia por arista]

## 7. Sistema de diseño y consistencia visual

### 7.1 Componentes compartidos (todos reutilizables)

| Componente | Dónde aparece | Regla |
|---|---|---|
| `ContextChip` | shell | siempre visible; origen con icono+texto |
| `PersonaToggle` | shell | persiste; nunca oculta evidencia |
| `PageHeader` | todas | título + subtítulo (1 frase) + ámbito + acciones |
| `TaskCard` | Inicio | 1 pregunta, 1 botón, 1 frase de qué obtendrás |
| `ResultHeader` | resultados | contexto, corrida, estado, confianza, tiempo |
| `FindingList` | Nivel 1 | máximo 5 hallazgos, cada uno con "qué NO prueba" |
| `EvidenceTable` | Nivel 2 | búsqueda/filtros/paginación/procedencia/export |
| `StatusBadge` | tablas y fichas | icono + texto + color (nunca solo color) |
| `LayerStatus` | resultados y estado | capa, estado, motivo, "cómo activarla" |
| `RunCard` | Mis análisis | estado, tiempo, capas, manifiesto, reabrir/exportar |
| `DownloadBar` | resultados | export del contexto, no por pestaña |
| `GlossaryTip` | todo texto técnico | término → definición de una línea |
| `EmptyState` | páginas | por qué está vacío y qué hacer (no "no hay datos") |
| `JobProgress` | análisis largos | estado por capas + log colapsado + cancelar |
| `FixedActionBar` | wizard | acción principal siempre a la vista |

### 7.2 Reglas de interacción

- Máximo **4 subvistas** visibles por página; el resto es contenido dentro de
  una subvista, no otra fila de pestañas.
- Nada de expanders anidados.
- Los formularios largos se agrupan por decisión (qué, cuánta profundidad, con
  qué parámetros) y lo avanzado va detrás de "Avanzado".
- Toda acción destructiva o cara (reanotar, descargar 160 MB) pide confirmación
  con coste/tiempo visible.
- Errores con causa y acción ("Falta DIAMOND; `bash install.sh --with-tools`").
- Rendimiento: el navegador y las tablas grandes cargan bajo demanda; nada
  bloquea el primer render.

### 7.3 Lenguaje

- Términos técnicos con `GlossaryTip`; el glosario completo en **Sistema**.
- El estado interno (`claim_level`, `strong_suspicion`) no se traduce: se
  acompaña de una etiqueta legible y una explicación de una línea.
- Prohibido "closed/cerrado" para `strong_suspicion`; se mantiene la regla del
  proyecto.
- Microcopy de resultados: primero "esto encontramos", luego "esto significa",
  luego "esto NO prueba".

## 8. Estado, URLs y corridas ("Mis análisis")

![Modelo de estado y URLs](diagrams/gui_state_model.png)

### 8.1 Estado único

```python
AppState = {
  "perfil": "estudiante" | "investigacion",
  "modo_experto": bool,
  "idioma": "es" | "en" | "zh",
  "contexto": {
      "tipo": "mi_genoma" | "catalogo",
      "genoma": str | None,
      "origen": "catalogo" | "subida" | "demo",
      "run_id": str | None,
  },
  "ruta": {"seccion": str, "tarea": str, "vista": str, "run": str | None},
  "filtros_catalogo": {...},
}
```

`app.py` deja de tener 35 referencias sueltas al genoma: el shell resuelve el
contexto y cada página lo recibe.

### 8.2 URLs

```text
?contexto=mi_genoma:mi_cepa.fna&tarea=regulacion&vista=evidencia&run=...
?contexto=catalogo&vista=comparar&filtro=escherichia
?modo=modulos          → redirige a Avanzado → Módulos y ramas
?modo=lazos            → redirige a Mi genoma → Regulación
```

### 8.3 Corridas (`runs/`)

Un análisis deja de ser un objeto de sesión: se persiste como una corrida.

```text
runs/<run_id>/
  run.json          # estado, perfil, opciones, versión, duración
  manifest.json     # el run_manifest.json del módulo/pipeline
  outputs/          # enlaces a out/<módulo>/<genoma>/ (no copia)
  log.txt           # log de capas
```

Esto habilita: continuar tras un corte, reabrir un resultado, comparar dos
corridas, exportar sin recalcular y "Mis análisis". También resuelve la deuda
actual de que la subida por FASTA no se convierta en genoma navegable: la
corrida guarda su staging y lo declara como "Mi genoma (FASTA subido)".

## 9. Impacto técnico (sin tocar la ciencia)

| Pieza | Acción | Riesgo |
|---|---|---|
| `webapp/pages.py` | añadir a `Page`: `section`, `task`, `audience`, `level`; navegación derivada | bajo |
| `webapp/shell.py` *(nuevo)* | header, contexto, perfil, idioma, estado, menú de 7 secciones | bajo |
| `webapp/persona.py` *(nuevo)* | estado del perfil, presets guiado/completo, etiquetas | bajo |
| `webapp/result_template.py` *(nuevo)* | plantilla N1/N2/N3 reutilizable | medio |
| `webapp/runs.py` *(nuevo)* | registro de corridas persistido | medio |
| `webapp/app.py` | queda como bootstrap + router: delega en shell/páginas | medio (2890 líneas → ~300) |
| `webapp/onboarding.py` | se integra en Inicio y Sistema (ya existe) | bajo |
| `webapp/browser.py`, `*_view.py` | se mueven detrás de tareas; se dividen por subvista | medio |
| `webapp/module_ui.py` | pasa a Avanzado (perfil investigación) | bajo |
| `webapp/locales/*.json` | nuevas cadenas: nav, perfiles, plantilla, estados | bajo (el flujo i18n ya existe) |
| `tests/test_gui_navigation.py` *(nuevo)* | AppTest: navegación, contexto, perfiles, redirecciones | bajo |

**No se toca:** módulos científicos, branches/executor, DBs, umbrales, claims,
`out/`, `data/`. Los modos antiguos se mantienen como adaptadores de
redirección durante la migración.

## 10. Roadmap incremental

![Roadmap por fases](diagrams/gui_roadmap.png)

| Fase | Entregable | Esfuerzo | Criterio de cierre |
|---|---|---|---|
| **0 · Shell y navegación** | header con contexto+perfil, menú de 7 secciones, Inicio, redirecciones `?modo=` | 2–3 días | AppTest: 17 modos viejos llegan a su destino; contexto visible en todas las páginas |
| **1 · Empezar + Resultados** | wizard de 3 pasos con preset por perfil, plantilla N1/N2/N3 en Anotar, Mis análisis, la subida pasa a contexto | 1 semana | Estudiante: demo→conclusiones ≤10 min; investigador: resultado→manifest ≤2 clics |
| **2 · Consolidar dominios** | Regulación = sigma+etiquetas+regulación+ciclos; Estructura = pockets+metales+3D+alostería; Metabolismo = red+brechas+rutas de especie | 1–2 semanas | 0 duplicados por dominio; ≤4 subvistas por página; tests migrados |
| **3 · Descubrir y avanzado** | catálogo "abrir como mi genoma", comparar, árbol/origen; Avanzado con módulos/ramas, benchmarks, hipótesis; descargas unificadas | 1 semana | 0 selectores de genoma fuera del shell; descargas por contexto |
| **4 · Calidad** | rendimiento del navegador, accesibilidad, i18n 100 %, pruebas de usabilidad | continuo | SUS ≥80 por perfil; tiempos objetivo; 0 regresiones |

**Quick win inmediato (Fase 0):** reordenar el menú y añadir la cabecera de
contexto + perfil sin mover una sola función científica. Es lo que más cambia
la percepción del desorden con el menor riesgo.

## 11. Criterios de aceptación medibles

**Globales**

1. La navegación tiene ≤ 7 secciones y ≤ 4 subvistas por página.
2. El contexto (Mi genoma/Catálogo y origen) está visible en el 100 % de las
   páginas que usan datos.
3. No existe ningún selector de genoma fuera del shell (0 de 35 actuales).
4. Toda página declara en su registro: sección, tarea, ámbito y audiencia.
5. Los 17 modos antiguos y sus URLs siguen funcionando por redirección.
6. El 100 % de los resultados usa la plantilla de 3 niveles.
7. i18n es/en/zh 100 % para toda cadena nueva.
8. Tests AppTest de navegación, contexto y perfiles en verde; `test_i18n`,
   `test_pages` y `test_app_integration` siguen verdes.

**Perfil Estudiante**

9. Desde la demo hasta "3 conclusiones" ≤ 10 minutos, sin ver parámetros.
10. Cada hallazgo declara "qué NO prueba" y ofrece un siguiente paso.
11. Informe exportable en 1 clic desde el resultado.
12. En una prueba con 5 estudiantes, ≥ 80 % completa la tarea sin ayuda.

**Perfil Investigación**

13. Mismo resultado reproducible por GUI y CLI; manifiesto descargable.
14. Todas las tablas con procedencia por fila y export TSV.
15. Comparar dos corridas y ver diferencias (opciones, capas, resultados).
16. En una prueba con 3 investigadores, ≥ 80 % encuentra evidencia y exporta
    sin ayuda.

## 12. Riesgos y mitigaciones

| Riesgo | Mitigación |
|---|---|
| Streamlit re-ejecuta toda la página | estado en `session_state`/`st.query_params`; `segmented_control` para paneles pesados; carga diferida |
| Migración rompe enlaces compartidos | tabla de alias + tests de redirección desde el primer día |
| Duplicar lógica entre perfiles | un solo motor y una plantilla; el perfil solo elige preset y nivel visible |
| El estudiante queda "capado" | evidencia y modo técnico accesibles con un clic; nunca se oculta información |
| El investigador recibe narrativa forzada | puede colapsar Nivel 1 y fijar evidencia por defecto |
| Coste de 2 audiencias = 2 apps | una sola app con un registro de páginas extendido; prohibido forkear la GUI |
| Rendimiento del navegador (4089 líneas) | **Resuelto en v2.0.0**: caché TSV + GO vectorizado (18,5 s → 2,0 s/rerun ~54 ms); ver §19 |
| Cambios en `app.py` gigante | retirar responsabilidades en orden: shell, plantilla, runs, páginas; no un big bang |

## 13. Qué NO se hará

- No se añadirán módulos nuevos ni se tocarán umbrales, estados o claims.
- No se crearán dos aplicaciones separadas ni dos pipelines.
- No se eliminarán los modos/URLs antiguos sin una fase de redirección.
- No se esconderá la evidencia al perfil investigador ni se "infantilizará" el
  resultado del estudiante con conclusiones falsas.
- No se usará color como único indicador ni se traducirán valores internos
  (`claim_level`, ids) sin conservar el original.

## 14. Anexo: diagramas y cómo regenerarlos

```bash
cd docs/diagrams
for f in gui_*.dot; do
  dot -Tpng -Gdpi=150 "$f" -o "${f%.dot}.png"
  dot -Tsvg "$f" -o "${f%.dot}.svg"
done
```

| Diagrama | Qué muestra |
|---|---|
| `gui_current_nav` | 17 modos y 5 grupos actuales |
| `gui_current_duplication` | conceptos repetidos en varias páginas |
| `gui_target_ia` | arquitectura objetivo de 7 secciones |
| `gui_flow_estudiante` / `gui_flow_investigacion` | recorridos por audiencia |
| `gui_result_template` | plantilla única de resultado (3 niveles) |
| `gui_state_model` | estado, URLs, corridas y catálogo |
| `gui_roadmap` | fases 0–4 |

## 15. Decisiones tomadas (2026-12-03)

Las tres decisiones se resolvieron como se recomendaba y ya están en el
código:

1. **Perfil persistido** en `.cache/ui_config.json`, como el idioma
   (`webapp/persona.py`).
2. **Modo experto como sub-perfil de Investigación** (oculto para
   estudiantes); la sección *Avanzado* solo existe para investigación.
3. **"Mis análisis" persiste en disco** en `out/runs/<id>/run.json`
   (`webapp/runs.py`), con informe y manifiesto; se puede reabrir y borrar.

Decisión de la Fase 2 (resuelta en v1.8.0): Regulación y Estructura se
consolidaron en una página por pregunta; Metabolismo conserva su página y el
catálogo de rutas sigue en Descubrir. Ver §17.

## 16. Estado de implementación (Fase 0 + Fase 1, v1.7.0)

Implementado el 2026-12-03. No se tocó la ciencia ni los módulos.

| Pieza | Archivo | Estado |
|---|---|---|
| Perfil persistido | `webapp/persona.py` | ✅ |
| Contexto único (Mi genoma/Catálogo, origen, URL) | `webapp/context.py` | ✅ |
| Shell: cabecera + perfil + idioma + estado + ayuda | `webapp/shell.py` | ✅ |
| Secciones por tarea y audiencia | `webapp/pages.py` | ✅ |
| Inicio y Resumen de Mi genoma | `webapp/home.py` | ✅ |
| Wizard Analizar FASTA (3 pasos) | `webapp/annotate_wizard.py` | ✅ |
| Mis análisis (`out/runs/`, run.json) | `webapp/runs.py`, `runs_view.py` | ✅ |
| Página Estado (doctor) | `webapp/status_view.py` | ✅ |
| Plantilla Hallazgos→Evidencia→Técnico | `webapp/result_view.py` | ✅ |
| Redirección de los 17 modos y `?modo=` | `app.py` + `pages.py` | ✅ |
| i18n es/en/zh de la GUI nueva | `webapp/locales/` | ✅ |

Comportamiento actual:

- La cabecera muestra **Mi genoma** (demo, catálogo o FASTA subido) con su
  origen; el perfil **Estudiante/Investigación** está persistido y la sección
  **Avanzado** solo aparece en investigación.
- **Analizar FASTA** es un wizard de 3 pasos; el genoma subido pasa a ser
  "Mi genoma" con su staging en `out/genomas/`, y la corrida queda en
  **Mis análisis**.
- El resultado se lee en **tres niveles**; el estudiante ve Hallazgos y abre
  Evidencia, el investigador ve Evidencia y tiene el resumen narrado.
- **Estado** concentra el doctor y las descargas de datos/paneles.

Pruebas: `tests/test_persona.py`, `test_context.py`, `test_pages.py`,
`test_shell.py`, `test_result_view.py`, `test_runs.py`,
`test_annotate_wizard.py`, `test_home.py`, `test_gui_navigation.py`
(AppTest de Inicio, perfil, páginas nuevas y navegación).

Deuda de la siguiente fase:

1. ~~**Fase 2**: consolidar Regulación/Estructura/Metabolismo y eliminar el
   bloque legado.~~ **Hecho en v1.8.0** (ver §17).
2. **Fase 3**: catálogo con "abrir como mi genoma", comparar y árbol/origen;
   descargas unificadas; modo experto visible.
3. ~~**Fase 4**: rendimiento del navegador, accesibilidad y pruebas de
   usabilidad.~~ **Hecho en v2.0.0** (ver §19).

## 17. Fase 2 implementada (v1.8.0)

**Una página por pregunta**, sin tocar la ciencia.

| Antes | Ahora | Archivo |
|---|---|---|
| Sigma · Etiquetas · Regulón · Ciclos (4 modos) | **Regulación** con 5 subvistas (sigma, sigma 3D, etiquetas, regulón, ciclos) | `webapp/section_regulation.py` |
| Estructura (4 pestañas) + Metales (modo aparte) | **Estructura** con 4 subvistas (pockets, metales, mecánico, 3D) | `webapp/section_structure.py` |
| Diagrama de navegación con 17 entradas | 6 páginas en Mi genoma y una entrada por dominio | `webapp/pages.py` |

Redirecciones: `?modo=sigma|labels|regulatory|control` abren Regulación en la
subvista correcta y `?modo=metals` abre Estructura en metales; la URL se
reescribe al modo canónico. Las ramas de `modules/branches.py` (sigma,
regulación, ciclos) apuntan a la pantalla única `regulacion`.

También se eliminó de `app.py` el bloque de anotación legado y el
`render_result` antiguo (~750 líneas inalcanzables desde la v1.7.0); el
resultado se renderiza solo con `result_view.py`.

Verificación: `tests/test_section_pages.py`, escenarios de redirección/subvista
en `tests/test_gui_navigation.py`, y menú/ramas en `tests/test_pages.py`,
`tests/test_menu_nav.py` y `tests/test_branches.py`.

### Decisión resuelta

La pregunta abierta de §15 queda resuelta: **sí** se consolidan Regulación,
Estructura y Metabolismo en páginas por pregunta. Metabolismo conserva su
página actual (red/brechas de la especie) y el catálogo de rutas sigue en
Descubrir; una fusión más agresiva se evalúa en la Fase 3 tras las pruebas de
usabilidad.

### Deuda de la Fase 2

1. La página de Metabolismo aún es la vista de rutas existente, no una página
   nueva con subvistas propias; el catálogo comparado queda en Descubrir.
2. Los módulos externos `autopoiesis_audit` y `metabolic_completeness_audit`
   aparecieron durante esta fase: se registraron READMEs/registro/artefactos y
   su deuda de artefactos está declarada, pero no se revisó su ciencia.

## 18. Fase 3 implementada (v1.9.0)

**Catálogo, descargas y modo experto.**

| Pieza | Archivos | Estado |
|---|---|---|
| Catálogo explorable (400 del catálogo + 42 legacy) | `webapp/catalog.py`, `catalog_view.py` | ✅ |
| Comparar 2–8 genomas (tabla, gráfico, TSV) | `catalog_view.py` (subvista) | ✅ |
| Genomas de referencia dentro del catálogo | `catalog_view.py` → `reference_genomes.render` | ✅ |
| Abrir como mi genoma / añadir a comparación | `catalog_view.py` + `context.open_catalog_genome` | ✅ |
| Descargas unificadas (proyecto, corridas, módulos) | `webapp/downloads_view.py` | ✅ |
| Benchmarks (solo modo experto) | `webapp/benchmarks_view.py` | ✅ |
| API y CLI (solo modo experto) | `webapp/api_view.py` | ✅ |
| Redirección `references` → Catálogo/Referencia | `pages.LEGACY_REDIRECTS` | ✅ |
| Redirección `reports` → Descargas/Proyecto | `pages.LEGACY_REDIRECTS` | ✅ |

Decisiones de alcance:

- El catálogo trabaja con los **ids internos del proyecto** (`data/regulation/<id>`),
  porque no existe una tabla de mapeo id→organismo para los 442 genomas (400 del catálogo + 42 legacy). La
  comparación usa genes/operones/genes en operones/sigma/etiquetas disponibles;
  no inventa métricas.
- El **árbol de vida** es el existente (400 genomas + colocación de FASTA por
  k-mers); el catálogo enlaza a él, no añade filogenia nueva.
- El **modo experto** es un sub-perfil de Investigación: añade Benchmarks y
  API/CLI a Avanzado y protege esas páginas si se entra por URL sin activarlo.
- **Descargas** no duplica el ZIP de `downloads_ui`: lo delega y añade corridas
  y salidas de módulos con sus manifiestos.

### Deuda de la Fase 3

1. Fase 4: rendimiento del navegador, accesibilidad y pruebas de usabilidad.
2. ~~Falta tabla id→organismo~~ **Resuelto en v1.9.1**:
   `data/catalog/genome_ids.tsv` (400 catálogo + 42 referencia) y
   `tools/catalog/build_id_table.py`; el catálogo muestra organismo/filo y
   busca por nombre de organismo. Los 42 de referencia no tienen filo en la
   fuente y la celda queda vacía (no se inventa).
3. `downloads_view` escanea `out_root` en cada rerun; cachear si el directorio
   crece.

## 19. Fase 4 implementada (v2.0.0)

**Rendimiento, accesibilidad y usabilidad.**

| Pieza | Archivos | Estado |
|---|---|---|
| Caché de TSV/JSON por mtime | `webapp/data_cache.py` | ✅ |
| Navegador: GO vectorizado, índices sigma sin `iterrows` | `webapp/browser.py` | ✅ |
| Benchmark de carga frío/caliente | `tools/perf/browser_bench.py` | ✅ |
| Auditoría estática de accesibilidad | `tools/gui/a11y_audit.py` | ✅ 0 violaciones |
| SVG accesibles (navegador, árbol, PAE, ARN, control) | `webapp/*.py` | ✅ |
| Guía y límites de accesibilidad | `docs/ACCESSIBILITY.md` | ✅ |
| Protocolo de usabilidad E1–E3 / I1–I4 | `docs/USABILITY_TEST.md` | ✅ |
| Tareas automatizadas de usabilidad | `tests/test_usability.py` | ✅ |
| Reparador de instalación desde la GUI | `webapp/repair.py` + botón en Estado | ✅ v2.1.0 |

Medición real en K-12 (`tools/perf/browser_bench.py --genome ecoli_k12`):

| Momento | Antes | Después |
|---|---|---|
| Primera carga (frío) | 18,5 s | ~2,0 s |
| Rerun de Streamlit | 18,5 s | ~54 ms |

La mejora viene de no reparsear TSV en cada interacción y de agregar GO/sigma
con `groupby`/`to_dict` en lugar de `iterrows`. No se tocaron datos ni
resultados.

### Deuda de la Fase 4

1. Las sesiones con estudiantes e investigadores **aún no se han realizado**;
   el protocolo y la plantilla están listos para hacerlas y comparar versiones.
2. El clic directo en genes del SVG no es accesible por teclado; se mitiga con
   la tabla equivalente y los botones «Ver en el dibujo».
3. Persisten límites de Streamlit (foco, `file_uploader`, `st.dataframe`
   virtualizado) documentados en `docs/ACCESSIBILITY.md`.

### v2.1.0 — Reparación desde la GUI

El diagnóstico ya no se queda en «copia este comando»: **Sistema → Estado**
tiene el botón **🔧 Reparar paquetes y paneles**, que ejecuta
`python -m webapp.repair` (pip en el venv actual + paneles incluidos, sin red
ni sudo) y muestra el resultado. La casilla *Intentar también herramientas del
sistema* usa `sudo -n`: si pide contraseña, el resultado trae el comando para
la terminal. La descarga de datos grandes sigue siendo un botón aparte con
confirmación.

## 20. Modelos opcionales: enlace de descarga visible (v2.2.0)

LMetalSite necesita **ProtT5-XL-UniRef50 (~11,3 GB)**, que no se redistribuye
(CC BY-NC-ND 4.0). Antes la app solo enlazaba el repo y el paper; ahora:

- **Créditos → LMetalSite** incluye la descarga del modelo en Hugging Face, la
  guía de ProtTrans y el aviso de licencia.
- **Sistema → Estado** tiene la comprobación opcional `model.lmetalsite`; si
  falta, muestra enlaces clicables y el botón **Configurar LMetalSite completo**
  con confirmación: abre una terminal y ejecuta `run_lmetalsite.sh --bootstrap`
  (código + entorno + pesos ~11,3 GB), con la guía `docs/LMETALSITE.md`.
- La tabla de diagnóstico ya **no muestra comandos de arreglo**: cada fila
  no-ok tiene su botón **🔧 Reparar** (pip/apt/paneles) o **🌐 Abrir descarga**
  (foldseek/p2rank). `fastANI` se instala por apt y está incluido en
  `install.sh --with-tools`.
- **Sudo sin fallar (v2.3.0):** si `sudo -n` no está permitido, el botón
  **abre una terminal** (`gnome-terminal`, `konsole`, `x-terminal-emulator`,
  `xfce4-terminal`, `xterm`…) para que el usuario escriba allí su contraseña.
  La terminal queda abierta al terminar; la app nunca pide ni guarda la
  contraseña.
- **`scripts/structure/run_lmetalsite.sh --download-model`** descarga los pesos
  con `huggingface-cli` (solo con ese flag); `--setup` imprime la URL si faltan.
- La descarga **nunca es automática**: son ~11,3 GB y el modelo no se puede
  redistribuir.

### v2.4.0 — KEGG desde la GUI y visor 3D

- **Sistema → Estado → Datos y paneles** tiene el botón
  **⬇️ Descargar catálogo KEGG (~194 rutas)**, y el doctor incluye
  `data.kegg` (con botón de reparación por fila si falta). Ya no hace falta
  `cd`/`source .venv/bin/activate`/`python -m …` a mano.
- El **Modelo 3D** dejó de fallar con `ModuleNotFoundError: ipython_genutils`:
  se añadió `ipython-genutils==0.2.0` a los tres archivos de requirements y el
  doctor comprueba `stmol` e `ipython_genutils` con botón de reparación. El
  visor captura el error y muestra el comando si faltara.

### v2.6.0 — Botones para todo lo que no está en el repo

**Sistema → Estado** convierte cada recurso ausente en una acción:

| Recurso | Botón / acción |
|---|---|
| Pfam-A completo (~600 MB) | terminal con `setup_data --pfam` |
| GO `go.obo` | descarga directa en la app |
| Taxonomía, regulación, PWMs, complejos, AlphaFold DB | terminal con el script correspondiente |
| Swiss-Prot / Rhea / ORCA | terminal por recurso o botón global de datos (~220 MB) |
| KEGG, paneles, LMetalSite | como en v2.5.0 |

Además, una sección de **bases externas con licencia o registro** (RegulonDB,
DBTBS, BSGatlas, STRING, DoriC, PRODORIC, RegPrecise, KEGG, InterPro/Pfam,
NCBI Datasets) con botones que abren su portal: la app no las descarga ni
redistribuye. El catálogo de 400 genomas (>20 GB) sigue siendo un flujo de
scripts de preparación por tamaño/licencias, no un botón único.

### v2.7.0 — Terceros y capacidad completa

- **Sistema → Estado → Catálogo NCBI** descarga los 400 FASTA (>20 GB) con un
  botón, avisando de **solo Linux**, tiempo, disco y licencias; se ejecuta en
  terminal y el doctor incluye `data.catalog`/`data.annotations`.
- **Sistema → Usabilidad** permite ejecutar el protocolo E1–E3/I1–I4, el SUS y
  guardar la sesión en local (`out/usability/*.json` + CSV).
- `requirements-lock.txt` + `install.sh --locked` y
  [`docs/FULL_CAPACITY.md`](FULL_CAPACITY.md) explicitan los requisitos de
  disco/RAM/GPU/licencias y qué sigue pendiente.

### v2.9.0 — Plegado local ESMFold1 CPU

**Avanzado → 🧬 Plegado local (ESMFold1 CPU)** integra Folding Everywhere:
instalación con términos aceptados, plegado de 50–400 aa, pLDDT/pTM, PDB y
visor 3D, más un **análisis local de aminoácidos** que funciona sin instalar el
plegador. Límite interactivo recomendado: 50–200 aa; >200 exige confirmación y
400 puede tardar horas. Doctor, créditos, script de instalación y guía
[`FOLDING_EVERYWHERE.md`](FOLDING_EVERYWHERE.md).

### v2.10.0 — Función con catálogo primero

La página de plegado local consulta automáticamente las estructuras
AFDB/ESMFold-Kaggle y reutiliza función, bolsillos y metales curados antes de
ejecutar nada nuevo. Si no hay coincidencia, ofrece homólogo Swiss-Prot,
función por secuencia (DIAMOND + Pfam) y análisis de la estructura nueva
(P2Rank + LMetalSite opt-in). Guía: [`FUNCTION_CATALOG.md`](FUNCTION_CATALOG.md).

### v2.11.0 — Proteínas por especie y cola de plegado

En **Avanzado → Plegado local** se elige la especie activa, se listan sus
proteínas con estado plegada/identificada y filtros de tamaño (50–200 aa por
defecto), se seleccionan varias y se lanzan **Analizar** o **Plegar en cola**
(terminal, secuencial, con caché). Complementa el flujo de secuencia suelta y
la comprobación catálogo-primero.

### v2.12.0 — Consola de análisis y plegado

Analizar seleccionadas muestra progreso/log en vivo. Plegar seleccionadas lanza
una cola en segundo plano (`fold_jobs.py` + `scripts/fold_batch.py`) con
consola, barra de progreso, refresco automático, resumen y botón Detener; el
trabajo persiste en `out_fl/folding_queue/`.

### v2.13.0 — Registro de análisis

La tabla de proteínas muestra **Último análisis**; los análisis ya registrados
se omiten salvo que se marque **Forzar análisis**. El registro se guarda en
`out_fl/function_catalog/analysis_registry.json` con fecha UTC y resultado.

### v2.14.0 — Benchmark y acciones post-plegado

Cada plegado guarda longitud/tiempo en `out_fl/fold_benchmarks.tsv` y la GUI
muestra el rendimiento del equipo. La consola de cola se actualiza sola y al
terminar ofrece **¿Qué analizar ahora?** con botones de bolsillos (P2Rank),
sitios activos (EnzyMM/M-CSA), metales (LMetalSite) y función (Swiss-Prot +
Pfam).

### v2.15.0 — Herramientas × proteínas en un botón

Selección múltiple de herramientas (bolsillos, sitios activos, metales,
función), workers 1–8, plegado previo opt-in y un único botón para lanzar la
matriz herramientas × proteínas en una cola con consola auto-refrescable.
