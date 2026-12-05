# Ciclo de cierre metabólico: de la red a las proteínas que faltan

> **Módulo:** [`metabolic_closure_cycle`](../modules/metabolic_closure_cycle/README.md)
> **Etapa anterior:** [`metabolic_completeness_audit`](../modules/metabolic_completeness_audit/README.md) · [`METABOLIC_COMPLETENESS.md`](METABOLIC_COMPLETENESS.md)
> **Contexto:** [`AUTOPOIESIS_AUDIT.md`](AUTOPOIESIS_AUDIT.md) · [`BREACH_CLOSURE.md`](BREACH_CLOSURE.md)

## 1. La idea

La auditoría metabólica responde «qué pasos no están en la red anotada y por
qué». Este módulo responde otra pregunta: **¿qué hacemos ahora con esos
vacíos?** Sin convertirlos en falsos cierres.

La red se reconstruye desde las bases oficiales del proyecto: catálogo KEGG,
Rhea/EC, red anotada del genoma y tablas de medio/transporte. Sobre ella se
distingue:

```text
paso ya presente en la red           → no falta proteína
paso de transporte o del medio       → dependencia del entorno, no enzima
hueco de anotación/mapeo             → problema de anotación
excepción curada                     → no se busca enzima
missing_enzyme                       → posible proteína no caracterizada
unknown                              → no comprobado; no se inventa
```

Solo los `missing_enzyme` se cruzan con proteínas no descritas. Una proteína
puede ser una **candidata prioritaria**, pero nunca se llama «enzima
demostrada».

## 2. Las tres etapas

### Etapa 1 — lo que ya sabemos

- Se carga la auditoría (`pathway_completeness.tsv`,
  `missing_enzyme_candidates.tsv`, `review_priority.tsv`).
- Se cruzan los huecos con las candidatas ya priorizadas.
- Se lee el catálogo de funciones/estructuras ya calculado
  (`out_fl/function_catalog/analysis_registry.json`).
- Se asigna una sospecha **débil/moderada/fuerte** según los canales
  declarados (contexto, secuencia, dominios, homología, estructura, EC
  parcial). No es una probabilidad.

Resultado: un mapa de la red con los vacíos explicados por el entorno y una
lista corta de proteínas candidatas que merecen revisión.

### Etapa 2 — plegar y caracterizar (opt-in)

Si el usuario activa `allow_fold` y ESMFold local está instalado:

1. se seleccionan candidatas **sin analizar** dentro del rango de tamaño del
   backend local (50–400 aa en esta instalación);
2. se pliegan y se caracterizan con catálogo/DIAMOND/Pfam;
3. se repite la evaluación (`fold_rounds`).

Si `analyze_pockets=true` y `p2rank` está instalado, la etapa 2 también predice
bolsillos sobre cada PDB y los publica como evidencia geométrica; un bolsillo
no asigna función ni cierra la ruta.

La etapa 2 **no modifica la red** y no convierte un hueco en cerrado. Si no hay
backend, el informe dice que no se ejecutó y que la decisión queda pendiente.

### Etapa 3 — qué hacer con lo que queda

Cuando la etapa 2 se agota (o no se puede ejecutar), el sistema entrega una
recomendación por hueco:

- enzima que falta (EC/Rhea) y acceso/ tamaño de referencia si está en
  `refs.tsv` + UniProt;
- proteína candidata, longitud y sospecha;
- si se puede plegar en local o no, y por qué;
- acción recomendada:
  - plegar y caracterizar localmente (con prioridad alta/media);
  - **no** recomendar plegado local por tamaño (demasiado corta/larga);
  - revisar contexto/dominios si la sospecha es débil;
  - buscar homólogos o validar experimentalmente si no hay candidata.

Ejemplo de la frase que produce el informe:

```text
Faltan las enzimas EC 5.4.2.4 y 2.7.1.146.
Para 5.4.2.4 la referencia mide 300 aa y la candidata NP_416949.1 mide 278 aa
(sospecha débil); para 2.7.1.146 la candidata NP_415292.2 mide 753 aa, fuera
del rango del ESMFold local (50–400 aa).
No recomiendo plegar la segunda en local: usa estructura/homología externa o
validación experimental. Ninguna es una enzima demostrada.
```

## 3. Integración con autopoiesis

El módulo puede leer `out/autopoiesis_audit/<genoma>/autopoiesis_summary.tsv` y
mostrar los subsistemas afectados como contexto. **No convierte un hueco
metabólico en un veredicto de autopoiesis**: la dependencia del medio es parte
de la condición, no una prueba de que el organismo no se mantenga.

## 4. Límites

- `missing_enzyme` = sin evidencia en la red anotada; no prueba ausencia.
- `candidate`/sospecha = prioridad de validación, no función.
- Plegar no demuestra catálisis ni cierra una ruta.
- `unknown` no se convierte en `missing_enzyme`.
- La etapa 2 es local y opt-in; no descarga nada ni envía secuencias.
- La etapa 3 no sustituye un experimento de actividad, complementación,
  transporte medido o estructura con bioquímica.

## 5. Reproducción

```bash
# 1) auditoría para el genoma
python -m modules --selftest metabolic_completeness_audit
# (desde la GUI o con el ejecutor de módulos)

# 2) ciclo de cierre (sin plegado)
python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext
m = get("metabolic_closure_cycle")
r = m.run(RunContext(Path("data"), Path("out"), m.config({}), log=print),
          "ecoli_k12")
print(r.ok, r.metrics)
PY
```

Salidas en `out/metabolic_closure_cycle/<genoma>/`.

---

_Última modificación: 2026-12-04._
