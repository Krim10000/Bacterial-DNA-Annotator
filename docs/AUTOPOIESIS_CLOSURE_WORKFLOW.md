# Autopoiesis y cierre automático: un botón, tres etapas

> **Módulo:** [`autopoiesis_closure_workflow`](../modules/autopoiesis_closure_workflow/README.md)
> **Piezas:** [`autopoiesis_audit`](../modules/autopoiesis_audit/README.md) · [`metabolic_completeness_audit`](../modules/metabolic_completeness_audit/README.md) · [`metabolic_closure_cycle`](../modules/metabolic_closure_cycle/README.md)

## Para qué existe

Una persona ocupada no debería tener que saber qué auditoría lanzar primero,
dónde quedó el cierre ni si ESMFold está instalado. El flujo automático:

1. comprueba datos mínimos;
2. ejecuta las auditorías que falten;
3. ejecuta el ciclo de cierre;
4. si el backend local existe, pliega y caracteriza candidatas;
5. entrega un informe y prioridades, o un aviso accionable si falta algo.

No sustituye a los módulos: los orquesta. La decisión científica sigue siendo
la misma: **candidata ≠ función demostrada**, y **ningún informe cierra una
ruta**.

## Etapas

```text
Etapa 1  auditoría de completitud + autopoiesis
         └─ red, vacíos por medio/transporte/anotación/enzima/unknown
Etapa 2  ciclo de cierre
         ├─ prioriza proteínas no descritas
         ├─ si ESMFold local: pliega y caracteriza en rondas
         └─ si no: sigue sin plegado, con aviso
Etapa 3  recomendaciones
         ├─ enzima que falta (EC/Rhea)
         ├─ tamaño de referencia si está disponible
         ├─ candidata, longitud y sospecha débil/moderada/fuerte
         └─ plegar / no plegar localmente / buscar homólogo o validar
```

## Comportamiento automático

- Reutiliza auditorías y plegados existentes; `force_audits` permite recargar.
- `auto_fold=true` por defecto: si ESMFold no está, no falla, solo degrada.
- `max_folds` (20) y `fold_rounds` (2) evitan ejecuciones eternas.
- `max_minutes` (30) es un presupuesto orientativo y queda declarado.
- `state.json` guarda fases/salidas para una siguiente ejecución.
- Las salidas quedan en `out/autopoiesis_closure_workflow/<genoma>/`.

## Qué NO hace

- No modifica la red, no añade enzimas, no “cierra” reacciones.
- No descarga datos con licencia: eso sigue en **Sistema → Estado**.
- No inventa tamaños ni secuencias si faltan.
- No declara autopoiesis global: la auditoría es por subsistema y con medio.

## Cómo usarlo

En la GUI: **Mi genoma → 🦠 Autopoiesis y cierre**, un botón.
También como módulo:

```bash
python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext
m = get("autopoiesis_closure_workflow")
r = m.run(RunContext(Path("data"), Path("out"), m.config({}), log=print),
          "ecoli_k12")
print(r.ok, r.metrics)
print(r.outputs["report"])
PY
```

Sin ESMFold el flujo sigue y devuelve recomendaciones; con ESMFold instala el
backend (`Sistema → Estado` o el instalador) y el mismo botón ejecuta la etapa
2.

## Límites

- `missing_enzyme` = sin evidencia en la red anotada; no prueba ausencia.
- Plegar no demuestra catálisis.
- La autopoiesis depende del medio/condición y no es un veredicto global.
- Un resultado parcial o sin backend no es un fracaso del flujo: es un estado
  declarado con la siguiente acción recomendada.

---

_Última modificación: 2026-12-04._
