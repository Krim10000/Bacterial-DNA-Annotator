# Autopoiesis y cierre automático: un botón, tres etapas

> **Módulo:** [`autopoiesis_closure_workflow`](../modules/autopoiesis_closure_workflow/README.md)
> **Piezas:** [`autopoiesis_audit`](../modules/autopoiesis_audit/README.md) · [`metabolic_completeness_audit`](../modules/metabolic_completeness_audit/README.md) · [`metabolic_closure_cycle`](../modules/metabolic_closure_cycle/README.md)

## Para qué existe

Una persona ocupada no debería tener que saber qué auditoría lanzar primero,
dónde quedó el cierre ni si ESMFold está instalado. El flujo automático:

1. comprueba datos mínimos y construye la red metabólica si falta (con
   `metabolic_edges`) y hay genes anotados;
2. ejecuta las auditorías que falten;
3. ejecuta el ciclo de cierre;
4. si el backend local existe, pliega y caracteriza candidatas;
5. recalcula ciclos regulatorios y avisa de los nuevos (hipótesis
   topológicas);
6. entrega un informe y prioridades, o un aviso accionable si falta algo.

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

- Construye `reaction_metabolite.tsv` automáticamente si falta y hay
  `genes.tsv`; si no hay genes, pide anotar el genoma. Si la red resulta
  vacía (0 aristas), se detiene y recomienda revisar la anotación funcional.
- Reutiliza auditorías y plegados existentes; `force_audits` permite recargar.
- Para genomas del catálogo usa `data/annotations/<genoma>.faa.gz` si no hay
  `proteins.faa` de especie, y mapea los `gene_id` por coordenadas GFF o
  `locus_tag` cuando la cabecera del FASTA usa accesiones.
- La GUI muestra el estado de ESMFold local y **progreso en vivo**: pasos 1–5
  y cada pliegue de la etapa 2. El informe separa «desactivado», «no
  disponible» y «sin candidatas plegables» para no confundir al usuario.
- Al final se abre una **ventana de ciclos nuevos** (si los hay) y queda un
  panel persistente con tabla y TSV. Son hipótesis topológicas; no incorporan
  candidatas plegadas como aristas.
- Si se pliega, **P2Rank** analiza cada PDB y añade bolsillos/score a la
  evidencia de las candidatas (`closure_candidates.tsv`). Un bolsillo no es
  función ni cierre.
- La sección de autopoiesis se muestra como **diagrama de cajas** por
  subsistema: verde presente, amarillo parcial, naranja dependencia del medio,
  rojo ausencia no demostrada.
- Cada ronda de plegado muestra una tabla de **hallazgos**: candidata, cambio
  rojo→amarillo, posible función, accesión y bolsillos P2Rank.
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
