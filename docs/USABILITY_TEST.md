# Pruebas de usabilidad de la GUI

**Objetivo:** validar que las dos audiencias (estudiante de enseñanza media e
investigación) completan tareas reales sin perderse, y detectar fricciones
antes de una release. No sustituye a las pruebas automáticas: las
complementa.

## Participantes

- **5 estudiantes** (16–18 años) sin formación en bioinformática.
- **5 investigadores** (doctorado/estudiantes de posgrado) con experiencia en
  genómica bacteriana.
- Reclutamiento voluntario, consentimiento informado, sin datos personales en
  las grabaciones; se puede abandonar en cualquier momento.

## Tareas (guion)

Cada participante recibe el mismo escenario neutro («explora esta app y haz
estas tareas pensando en voz alta»), sin explicar la interfaz.

| ID | Perfil | Tarea | Éxito |
|---|---|---|---|
| E1 | Estudiante | Abrir la demo y decir cuántos genes tiene el genoma. | Llega a Resumen con métricas en ≤3 clics. |
| E2 | Estudiante | Anotar un FASTA de ejemplo y explicar en una frase qué NO prueba el resultado. | Completa el wizard y encuentra el aviso de límites. |
| E3 | Estudiante | Encontrar la definición de «operón» y «brecha metabólica». | Abre la ayuda/glosario en ≤2 clics. |
| I1 | Investigación | Anotar un FASTA y llegar a la evidencia de regulación. | Hallazgos → Evidencia → Regulación en ≤4 clics. |
| I2 | Investigación | Abrir un genoma del catálogo como «Mi genoma» y compararlo con otro. | Cambia el contexto de forma explícita y compara 2 genomas. |
| I3 | Investigación | Descargar el informe de una corrida y su `run.json`. | Ambas descargas desde «Mis análisis»/«Descargas». |
| I4 | Investigación | Activar el modo experto y encontrar el benchmark de un módulo. | Benchmarks filtrado por módulo en ≤3 clics. |

## Métricas

- **Éxito** (sí/no) y **tiempo** hasta completar (sin límite; máximo 8 min).
- **Errores** (clics en el sitio equivocado, abandonos, preguntas al moderador).
- **SUS** (System Usability Scale, 10 ítems, 0–100; objetivo ≥ 75).
- **Preguntas abiertas:** qué esperaba encontrar, qué le sobró, qué faltó.
- **Accesibilidad:** registrar si usó teclado, zoom o lector de pantalla.

## Guion del moderador

1. «No hay respuestas incorrectas; nos interesa qué esperabas encontrar.»
2. Dar la tarea y **no** señalar la solución; si se bloquea >2 min, pista
   mínima («mira la cabecera / el menú lateral»).
3. Al terminar: SUS + 3 preguntas abiertas.
4. Anotar versión (`VERSION`), navegador, tamaño de pantalla e idioma.

## Automatizado hoy (v2.0.0)

- `tests/test_usability.py` recorre con AppTest cuatro tareas equivalentes:
  demo desde Inicio, wizard desde la navegación, abrir un genoma del catálogo
  y llegar a Benchmarks en modo experto.
- `tests/test_gui_navigation.py` cubre navegación, perfiles, redirecciones y
  páginas nuevas.
- Las sesiones con personas **aún no se han realizado**; este documento es el
  protocolo para hacerlas y comparar versiones.

## Plantilla de resultados

| Versión | Perfil | n | Éxito E1–E3/I1–I4 | Tiempo mediano | SUS | Incidencias principales |
|---|---|---|---|---|---|---|
| v2.0.0 | — | 0 | — | — | — | pendiente de sesiones |

## Criterios de salida

- Éxito ≥ 80 % en tareas críticas (E2, I1, I3).
- SUS ≥ 75 y sin incidencias de severidad alta abiertas.
- 0 violaciones en `tools/gui/a11y_audit.py --check`.

---

_Última modificación: 2026-12-01._
