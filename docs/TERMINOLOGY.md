# Terminología: proteínas, sitios y ciclos

> **Última modificación:** 2026-11-29
> **Motivo:** evitar confusiones entre una proteína reguladora, su sitio de
> ADN y un ciclo regulatorio.

## 1. Proteína vs sitio

| Término correcto | Qué es | No confundir con |
|---|---|---|
| **Proteína TF candidata** | proteína con dominio de unión a ADN | un sitio de unión |
| **Represor** | proteína TF que disminuye la transcripción | un operador de ADN |
| **Activador** | proteína TF que aumenta la transcripción | un sitio activador |
| **TFBS** | sitio de ADN donde se une un TF | la proteína TF |
| **Operador** | sitio de ADN de un represor | el represor |
| **Promotor sigma-dependiente** | región de ADN reconocida por la holoenzima RNAP–sigma | la proteína sigma sola |
| **Factor sigma** | subunidad de la RNAP | un ARN o un sitio de ADN |
| **Sitio de unión a sigma** | elemento promotor -35/-10 o -24/-12 | factor sigma |

## 2. Ciclo regulatorio vs loop de ADN

| Término | Qué es |
|---|---|
| **Ciclo regulatorio** | retroalimentación TF→gen→TF, aunque no haya contacto físico |
| **Loop de ADN** | contacto físico entre dos regiones del ADN, p. ej. LacI O1–O2 |
| **Lazo de control** | ambiguo: evitar en documentación técnica |
| **Regulón** | conjunto de dianas de un TF |
| **Arista TF→operón** | relación reguladora propuesta |

`control_loops` usa **ciclo regulatorio**, no loop de ADN.

## 3. Nombres de módulos

| id | Nombre visible |
|---|---|
| `tf_candidates` | Proteínas reguladoras candidatas (TF) |
| `sigma` | Factores sigma y promotores |
| `sigma_general` | Promotores sigma y sitios TF |
| `regulon` | Aristas TF→operón |
| `control_loops` | Ciclos regulatorios (no loops de ADN) |

Los ids se mantienen por compatibilidad; el nombre visible cambia.

## 4. Regla

```text
Una proteína no es un sitio.
Un sitio no es una proteína.
Un ciclo regulatorio no es un loop de ADN.
Un factor sigma no es un ARN.
```
