# control_loops en los 401 genomas

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿el módulo funciona fuera de K-12?
> **Respuesta:** sí, pero solo con aristas que tienen evidencia. No inventa
> lazos donde faltan sitio, efector o cierre.

## 1. Ejecución

```bash
python scripts/sigma/110_control_loops_all.py
```

Criterio de entrada:

```text
operons.tsv
+ sigma_promoters.tsv
+ regulon.json
```

## 2. Resultado

```text
genomas:              401
con aristas:          401
con aristas TF:       376
con lazos:              1  (K-12; 2 lazos firmados)
incompletos:            5  (K-12)
frases:             1.519
validación GT:       109 apoyadas / 42 no
tiempo:             105,6 s
```

## 3. Lectura

- **401/401** producen alguna arista `sigma → operón`.
- **376/401** tienen al menos una arista `TF → operón` en `regulon.json`.
- Solo K-12 tiene **casos curados** que cierran un lazo.
- Fuera de K-12 no hay casos curados; se generan frases de una arista, no lazos.
- La mayoría de genomas no tiene efector/sitio para cerrar un lazo metabólico.

## 4. Qué NO significa

- No significa que no existan lazos en esos 400.
- Significa que **no hay evidencia superpuesta** en las tablas actuales.
- Una arista `motif` no demuestra un sitio funcional.
- Una arista `documented` en K-12 no se extrapola a otro genoma.

## 5. Salida

```text
data/sigma/control/_all/control_loops_summary.tsv
data/sigma/control/_all/control_loops_summary.json
```

Por genoma, el módulo escribe el grafo completo en la GUI; el batch escribe
solo el resumen para no inflar disco.

## 6. Visualización

Recomendaciones: [`CONTROL_LOOPS_VISUALS.md`](CONTROL_LOOPS_VISUALS.md).

## 7. Siguiente

1. Ampliar sitios PWM para los TF con evidencia.
2. Añadir efectores curados fuera de K-12.
3. Revisar los 25 genomas sin aristas TF.
4. No convertir una arista aislada en lazo.
