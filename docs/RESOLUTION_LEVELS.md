# Niveles de resolución

## Alcance

Esta herramienta trabaja con:

- secuencia;
- estructura predicha;
- genómica;
- filogenia;
- contexto.

No hace validación experimental.

## Escala

| nivel | nombre | criterio |
|---|---|---|
| R0 | sin resolver | sin familia ni estructura |
| R1 | familia resuelta | secuencia + estructura + taxonomía |
| R2 | estructura/contexto resuelto | fold, bolsillos, vecindad, HGT |
| R3 | función apoyada | múltiples evidencias computacionales |

**No existe R4 en esta herramienta.**  
La validación experimental queda fuera de alcance.

## Columnas obligatorias

Toda familia debe declarar:

```text
official_db_status
experimental_data
resolution_level
resolution_warning
```

### official_db_status

- `uncharacterized`
- `annotated_homolog`
- `no_hit`
- `unknown`

### experimental_data

- `none`
- `available`
- `unknown`

### resolution_warning

Texto fijo cuando no hay caracterización oficial ni datos experimentales:

```text
Sin caracterización funcional oficial; sin datos experimentales asociados.
```

## O07609

| campo | valor |
|---|---|
| official_db_status | `uncharacterized` |
| experimental_data | `none` |
| resolution_level | `R2` |
| resolution_warning | Sin caracterización funcional oficial; sin datos experimentales asociados. |

## Regla

> **R3 no es una validación experimental. Es la máxima confianza computacional.**

## Publicar sin datos experimentales

Sí, como:

- caracterización estructural;
- historia evolutiva;
- familia conservada;
- hipótesis funcional.

No como:

- enzima confirmada;
- función fisiológica confirmada.

## Frase correcta

> **O07609 está resuelto como familia y estructura (R2), con una hipótesis funcional computacional (R3). No tiene caracterización oficial ni datos experimentales asociados.**

---

_Última modificación: 2026-11-26._
