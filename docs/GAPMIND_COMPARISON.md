# GapMind contra nuestras brechas

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿GapMind cierra nuestras brechas?
> **Respuesta:** no se puede afirmar con las tablas actuales.

## 1. Ejecución

GapMind se ejecutó sobre:

```text
GCF_000006985.1_ASM698v1
```

Resultado:

```text
209 pasos
 18 rutas
```

## 2. Nuestro lado

```text
brechas en el genoma: 9
```

## 3. Mapeo implementado

Se puede mapear:

```text
GapMind step → EC (gaps/aa/*.steps) → Rhea → ChEBI → brecha
```

Script:

```bash
python scripts/validation/118_gapmind_gap_map.py \
  --genome GCF_000006985.1_ASM698v1 \
  --gapmind-dir .scratch/external/PaperBLAST/tmp/G1
```

Resultado:

```text
209 pasos
  0 coincidencias con las 9 brechas del genoma
```

No es F1. Es coincidencia por metabolito.

## 4. Por qué no hay comparación directa

GapMind trabaja por:

```text
pathway / step / locus
```

Nuestras brechas trabajan por:

```text
metabolito / reacción / ChEBI
```

Falta el mapeo:

```text
GapMind step → Rhea/EC → metabolito
```

No se inventó.

## 4. Qué sí se puede comparar

- rutas con todos los pasos de alta confianza;
- rutas con pasos medios/bajos;
- candidatos por locus;
- solapamiento de genes candidatos con nuestras reacciones.

## 5. Qué no

- F1 de brechas;
- cierre de ruta;
- “GapMind encontró el gen, por tanto la brecha está cerrada”.

## 6. Fuente

GapMind/PaperBLAST, GPL-3.0, Price et al. 2020.
Ver [`GAPMIND_INTEGRATION.md`](GAPMIND_INTEGRATION.md).
