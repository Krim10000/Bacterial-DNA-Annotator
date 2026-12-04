# Set negativo de metales (ausencia de evidencia)

Versión metal_negative_v1_2026-11-27 · 2187 estructuras.

> **No es un negativo demostrado**: es ausencia de metal curado, de metal AlphaFill y de palabra clave. `strict` exige además identidad posicional.

## Tamaños

| nivel | estructuras |
|---|---:|
| `strict` | 9 |
| `clean` | 2059 |
| `broad` | 2 |

## Exclusiones

| motivo | estructuras |
|---|---:|
| metal curado | 49 |
| palabra clave de metal en la descripción | 34 |
| metal AlphaFill | 22 |
| metal AlphaFill; palabra clave de metal en la descripción | 1 |
| metal curado; metal AlphaFill; palabra clave de metal en la descripción | 1 |
| metal curado; palabra clave de metal en la descripción | 10 |

## `strict` (identidad posicional)

```text
O51073 P0ADU9 P26834 P39357 P64543 Q5KWV8 Q6APL9 Q7U6V8 Q8XIK5
```

## Límites

1. La ausencia de anotación no prueba que la proteína no una metales.
2. El filtro de palabra clave usa la descripción UniProt (que puede ser un homólogo, no la secuencia modelada).
3. AlphaFill no cubre todas las estructuras; su ausencia no es negativa.
4. `clean` y `broad` no exigen identidad posicional: sirven para priorizar, no para validar residuo a residuo.

---

_Última modificación: 2026-11-27._


## Uso en validación (2026-11-27)

Los 9 `strict` se usaron junto a `P77539` (positivo posicional) en LMetalSite:

- `P77539`: **7/7** residuos Zn curados (recall 100 %, precisión 87,5 %).
- Negativos: **2/9** estructuras con algún sitio (Q7U6V8, Q8XIK5); **4/64**
  pockets (6,2 %).

Es la única comparación residuo a residuo válida que tenemos; el n es pequeño.
