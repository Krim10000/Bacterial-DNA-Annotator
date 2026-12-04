# Módulos aislados (cuarentena)

> **Última modificación:** 2026-12-01
> **Qué es este archivo:** la lista de paquetes de `modules/` que existen en el
> repositorio pero **no forman parte del contrato** hasta que se reparen.
> **Código:** `modules/registry.py` (`QUARANTINED`).

## Regla

Un paquete en cuarentena:

- no se importa (`discover()` lo ignora);
- no aparece en la GUI, en el DAG ni en `MODULE_REGISTRY.json`;
- no se registra como `broken:*` (un módulo roto no debe contaminar el grafo);
- no se borra sin autorización; se documenta aquí el motivo y la condición de
  salida.

## Aislados

| Paquete | Motivo | Condición para volver |
|---|---|---|
| `modules/dna_loop_discovery/` | en construcción: la carpeta existe pero no tiene `module.py`, así que no cumple el contrato. | Añadir `module.py` que exporte `MODULE`, `selftest_fn` y una salida declarada en el registro de artefactos. |

## Cómo sacar un paquete de cuarentena

1. Completar el contrato (`module.py`, `README.md`, `consumes`/`produces`).
2. Registrarlo en `modules/artifacts.py` si produce un artefacto nuevo.
3. Quitarlo de `QUARANTINED` en `modules/registry.py`.
4. Correr `python -m pytest tests/test_modules.py tests/test_module_dag.py`
   y `python tools/modules/generate_registry.py --write`.
