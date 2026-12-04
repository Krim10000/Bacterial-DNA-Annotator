# Plan de experiencia de usuario (GUI)

> **Última modificación:** 2026-11-27
> **Propuesta integrada (2026-12):** la dimensión de audiencia
> (estudiante / investigación), la navegación por tareas y la plantilla de
> resultado están en [`GUI_REDESIGN_2026-12.md`](GUI_REDESIGN_2026-12.md).
> **Objetivo:** que el usuario sepa siempre **qué especie está mirando**, qué es
> catálogo y qué es su análisis, y que pueda ver estructura 3D y bolsillos al
> seleccionar una proteína sin que el navegador se vuelva lento.
> **Estado:** Fase 1 implementada. Fase 2 parcial: 3D y bolsillos ya se cargan
> bajo demanda en la ficha; falta el índice por accesión y el panel con
> `segmented_control`. Fases 3–4 pendientes.

## 1. Diagnóstico de la GUI actual

Problemas concretos:

1. **Especie activa y catálogo comparten el mismo espacio mental.**
   El selector de especie está en la barra lateral, pero el menú mezcla
   “Explorar genoma” (que usa la especie activa) con “Catálogo” (que usa los
   400). El usuario no ve una frontera clara.
2. **Sigma absorbe cosas que no son sigma.**
   La pestaña `sigma` contiene:
   - `Sigma y promotores`;
   - `Pockets (P2Rank)`;
   - `Modelo mecánico`;
   - `Modelo 3D`;
   - `Sigma pockets`;
   - `Coste de aminoácidos`.

   Eso mezcla tres dominios: regulación, estructura y composición del proteoma.
3. **El coste de aminoácidos es de la bacteria, no de sigma.**
   Debe estar en una vista de **Composición/Genoma**, no en sigma.
4. **3D y pockets no se abren desde la proteína.**
   El `gene_card` muestra 3D, pero no bolsillos filtrados por proteína, y el 3D
   se carga al abrir la ficha. En un genoma grande eso hace que el navegador
   “cargue lento”.
5. **Módulos está en Catálogo, pero varios módulos necesitan la especie activa.**
   El usuario no sabe si un módulo usa la especie o los 400.
6. **No hay un estado de “especie activa” visible arriba.**
   Solo hay un `selectbox` lateral; al cambiar de vista se pierde el contexto.
7. **El flujo de subida no “abre” la especie.**
   Se anota, pero no queda claro que el resultado pasa a ser la especie activa
   ni qué módulos se ejecutaron.

## 2. Principios

1. **Un contexto, una especie.** Solo hay una especie activa. El catálogo es un
   explorador, no un segundo contexto activo.
2. **El contexto se ve siempre.** Cabecera persistente con especie, origen y
   botón “Cambiar”.
3. **Catálogo no cambia la especie.** Para usarlo hay un botón explícito
   “Abrir como especie activa”.
4. **Progressive disclosure.** La ficha de proteína carga resumen y secuencia;
   3D y pockets solo cuando el usuario los pide.
5. **Cada vista declara su ámbito.** “Especie activa” o “Catálogo”, nunca
   ambos.
6. **Sin acciones falsas.** Si un módulo necesita datos que no existen, se
   muestra como `no disponible` con motivo.
7. **URLs estables.** `?especie=...&vista=...&proteina=...` para compartir.
8. **Rendimiento percibido.** Esqueletos, caché y carga diferida; nunca
   bloquear la ficha por un PDB.

## 3. Arquitectura de información

### Cabecera persistente

```text
┌──────────────────────────────────────────────────────────────────────┐
│ 🧬 Anotador bacteriano   [🦠 E. coli K-12  · Catálogo ▾]  [Anotar]  │
│                          [Cambiar especie] [Cerrar]                 │
└──────────────────────────────────────────────────────────────────────┘
```

La cabecera aparece en **todas** las vistas de especie. En catálogo cambia a:

```text
[📚 Catálogo de genomas · 400]  [Volver a especie activa]
```

### Menú lateral

```text
ESPECIE ACTIVA
  🏠 Resumen
  🧬 Genoma (navegador)
  🧪 Proteínas
  🧩 Regulación
  🧪 Sigma y promotores
  🗺️ Metabolismo
  🕳️ Estructura (pockets, 3D, metales, alostería)
  ⚖️ Composición (coste de aminoácidos, GC, tamaño)

CATÁLOGO
  📚 Genomas (400)
  🧪 Rutas comparadas
  📊 Benchmarks

HERRAMIENTAS
  🧩 Módulos
  📥 Reportes
  🔬 Hipótesis

SISTEMA
  🙏 Créditos
  🧬 Genomas de referencia
```

Reglas:

- “Especie activa” solo se muestra si hay una especie cargada.
- “Catálogo” no tiene selector de especie.
- “Módulos” usa la especie activa; si un módulo es de catálogo, lo dice.
- “Rutas comparadas” es catálogo; “Metabolismo” es especie activa.

## 4. Especie activa vs catálogo

| Concepto | Especie activa | Catálogo |
|---|---|---|
| Qué es | un genoma cargado | los 400 genomas precalculados |
| Cambia con | subir FASTA o “Abrir como especie activa” | filtros/búsqueda |
| Afecta a | navegador, sigma, metabolismo, estructura, composición | rutas comparadas, benchmarks |
| Selector | cabecera | tabla del catálogo |
| Persistencia | `?especie=` | `?catalogo=` |
| Acción explícita | “Cerrar especie” | “Abrir como especie activa” |

Estados de origen:

```text
🟢 Catálogo      (genoma de los 400)
🔵 FASTA subido  (anotado en esta sesión)
🟡 Demo          (solo si no hay datos)
```

## 5. Flujo “Anotar FASTA”

```text
[Anotar FASTA]
  → subir archivo
  → opciones (CDS/tRNA/rRNA/ORF/metabolismo)
  → progreso por capas
  → resumen: genes, CDS, tRNA, rRNA, cobertura
  → [Abrir como especie activa]  [Descargar GFF/proteínas]
```

Al terminar:

- la especie activa pasa a ser el FASTA subido (con badge `FASTA subido`);
- se muestra un aviso: “Pipeline base ejecutado; módulos derivados requieren
  datos adicionales” con enlace a `--plan-fasta`;
- no se mezcla con el catálogo.

## 6. Navegador y ficha de proteína

### Selección

- Clic en un gen → panel de detalle (derecha o página completa).
- La selección se guarda en `?proteina=`.
- Estado vacío: “Selecciona un gen en la pista”.

### Ficha con carga diferida

```text
┌─────────────────────────────────────────────────────────────┐
│ 🧬 dnaA · dnaA · NC_000913.3:1.234.567-1.235.800           │
│ [Resumen] [Secuencia] [Estructura 3D] [Bolsillos] [Evidencia]│
├─────────────────────────────────────────────────────────────┤
│ Resumen: producto, GO, A/B/C, confianza, operón, sigma...   │
└─────────────────────────────────────────────────────────────┘
```

- `Resumen` y `Secuencia` son inmediatos.
- `Estructura 3D` solo se renderiza al seleccionar ese panel.
- `Bolsillos` consulta el índice por accesión y muestra:
  - tabla de pockets;
  - botón “Ver en 3D”;
  - tipo (catálisis/metal/alostería) si existe;
  - `no disponible` con motivo si no hay estructura.
- `Evidencia` muestra fuente, `source_id`, confianza y validación.

### Rendimiento

- No leer PDB al abrir la ficha.
- Cachear bytes de PDB por ruta+mtime.
- Índice SQLite/DuckDB por `accession` para pockets.
- No usar `st.tabs` para paneles pesados: usar `segmented_control`/radio y
  renderizar solo el activo.
- Mostrar esqueleto mientras carga el 3D.
- Limitar la tabla de proteínas (paginación) y no cargar los 400 genomas al
  inicio.

## 7. Sigma

`Sigma y promotores` es una vista **de especie activa**, no de catálogo.

Contenido:

- inventario de factores sigma de la especie;
- promotores por operón con evidencia;
- filtros por confianza;
- enlace a la ficha del operón/gen;
- benchmark de sigma visible;
- subvista **“Sigma: 3D y bolsillos”** con el monómero del factor sigma y sus
  pockets P2Rank (filtrados por la especie activa).

No contiene pockets generales ni coste de aminoácidos.

## 8. Composición (coste de aminoácidos)

Nueva vista de especie activa:

- mapa longitud × coste del proteoma;
- tabla por proteína;
- pequeñas-caras vs grandes-baratas;
- desconocidas vs anotadas;
- fuente: Akashi & Gojobori 2002;
- no es sigma, no es regulación.

## 9. Estructura de especie

Vista de especie activa con:

- cobertura de estructuras (PDB/AFDB/ESMFold/Kaggle);
- pockets por proteína;
- metales (curado/predicho);
- alostería (prior/consenso);
- enlaces a la ficha de proteína;
- límites: bolsillo ≠ función.

## 10. Catálogo

- Tabla paginada de los 400 con búsqueda, filo, cobertura y origen.
- Filtros persistentes en `?catalogo=`.
- Selección de fila → panel de resumen.
- Botón **“Abrir como especie activa”**.
- Nunca cambia la especie activa por el simple hecho de navegar.

## 11. Módulos

- Catálogo de operaciones, no de genomas.
- Cada tarjeta muestra:
  - qué pregunta responde;
  - si usa especie activa, catálogo o datos del proyecto;
  - estado, benchmark y motivo de no disponibilidad.
- No hay selector de genoma dentro de Módulos: usa la cabecera.

## 12. Estado y URLs

```python
active_species = {
    "id": "GCF_...",
    "label": "Escherichia coli K-12",
    "origin": "catalog|upload|demo",
    "data_root": "...",
    "out_root": "...",
}
protein_selection = {"genome": "...", "protein_id": "..."}
catalog_filters = {"search": "...", "phylum": "...", "page": 1}
```

URLs:

```text
?especie=GCF_...&vista=navegador&proteina=b0001
?catalogo=search=escherichia&page=2
```

## 13. Accesibilidad e i18n

- Etiquetas ES/EN/ZH en `webapp/textos.py` y locales.
- No usar solo color para origen (badge + texto).
- Navegación por teclado en el menú.
- Mensajes de error con causa y acción.

## 14. Plan por fases

### Fase 1 — separación de contextos (implementada)

- Renombrar grupos: “Especie activa” y “Catálogo de genomas”.
- Mover `protein_cost` a “Composición”.
- Mover pockets/3D/mecánico a “Estructura”.
- Dejar `sigma` con sigma, promotores y sus pockets 3D.
- Cabecera persistente con especie y origen.
- Cambiar `protein_cost` de categoría `metabolismo` a `genómica`.
- Mover `123_protein_cost_stats.py` de `scripts/sigma/` a `scripts/genome/`.

### Fase 2 — ficha de proteína (parcial)

- Panel de detalle con `segmented_control`.
- Carga diferida de 3D/pockets.
- Índice de pockets por accesión.
- Cache de PDB.

### Fase 3 — catálogo y URLs

- Tabla paginada.
- `?especie=`, `?catalogo=`, `?proteina=`.
- “Abrir como especie activa”.

### Fase 4 — rendimiento

- SQLite/DuckDB para pockets y proteínas.
- Precarga solo de resumen.
- Pruebas de tiempo.

## 15. Criterios de aceptación

1. La especie activa se ve en todas las vistas de especie.
2. El catálogo no cambia la especie sin una acción explícita.
3. Sigma muestra sigma, sus promotores y sus pockets 3D; no muestra pockets
   generales ni coste.
4. Coste está en Composición.
5. Un clic en proteína abre la ficha sin cargar 3D.
6. 3D y pockets se cargan solo al pedirlos.
7. La ficha responde < 0,5 s sin 3D; 3D < 3 s con caché.
8. Cada módulo declara si usa especie activa o catálogo.
9. URLs reproducen especie/vista/proteína.
10. Pruebas de navegación y de estado.

## 16. Archivos a tocar

```text
webapp/app.py              menú, cabecera, despacho, URLs
webapp/textos.py           etiquetas ES/EN/ZH
webapp/gene_card.py        ficha con paneles y carga diferida
webapp/browser.py          selección de proteína y detalle
webapp/pockets_view.py     filtro por accesión + overlay
webapp/protein_cost_view.py nueva vista de composición
webapp/module_ui.py        contexto de especie activa
webapp/locales/*.json      traducciones
tests/test_gui_navigation.py  nuevos tests
```

## 17. Riesgos

- Streamlit reevalúa toda la página: la carga diferida debe usar estado y
  `segmented_control`, no `st.tabs` pesados.
- El catálogo de 400 no debe cargarse al inicio.
- Un PDB grande puede bloquear el render; usar visor bajo demanda.
- Cambiar `?especie=` no debe disparar reanotación.
- No romper enlaces históricos `?modo=`.
