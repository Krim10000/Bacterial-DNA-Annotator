# Incidente: “pocket_pipeline bloqueado por ProDy”

> **Fecha:** 2026-11-29
> **Estado:** resuelto · **Impacto:** falso bloqueo de `pocket_pipeline`
> **Causa:** intérprete distinto (system `python3` vs `.venv`)

## Síntoma

`pocket_pipeline` aparecía como:

```text
available = False
reason: Faltan herramientas: ProDy (AlloPred, 119).
```

Pero `119_pocket_allosteric_allopred.py` y `prody` sí estaban instalados en el
`.venv`.

## Causa raíz

`119` importa:

```python
from prody import ANM, parsePDB, sliceModel
```

El `status()` de `pocket_pipeline` comprueba `importlib.util.find_spec("prody")`
con **el intérprete que ejecuta el proceso**.

El agente comprobó con:

```bash
python3 -c "import prody"   # python3 del sistema, sin prody
```

y el módulo se ejecutó con ese mismo intérprete. En el `.venv`:

```bash
.venv/bin/python -c "import prody"
# prody 2.6.1 OK
```

Por eso el mismo módulo aparecía disponible en un entorno y bloqueado en otro.

## Evidencia

```text
.venv/bin/python -c "import prody"  → 2.6.1
.venv/bin/python -m modules --describe pocket_pipeline
  available = True
  missing.tools = []
```

`p2rank` y `fpocket` también estaban presentes.

## Corrección

- La app y los módulos deben ejecutarse con `.venv/bin/python`.
- `status()` no se toca: comprobar el intérprete actual es correcto.
- Se añadió `tools/check_environment.py` para mostrar:
  - `sys.executable`
  - `sys.prefix`
  - rutas de `p2rank`/`fpocket`
  - disponibilidad de `prody`, `numpy`, `scipy`
  - aviso si no se usa `.venv/bin/python`

## Prevención

1. Ejecutar:

```bash
.venv/bin/streamlit run webapp/app.py
.venv/bin/python -m modules --describe pocket_pipeline
.venv/bin/python tools/check_environment.py
```

2. No usar `python3` a secas para diagnosticar módulos.
3. En tests/CI, fijar el intérprete:

```bash
.venv/bin/python -m pytest ...
```

4. Regla: **el entorno que comprueba es el entorno que ejecuta**.

## Qué no era

No era:

- falta de ProDy en el proyecto;
- falta de AlloPred;
- falta de tablas base;
- un fallo de `pocket_pipeline`.

Sí era:

```text
diagnóstico con un intérprete distinto al de ejecución
```

---

_Última modificación: 2026-11-29._
