# Puntuación de evidencia suave

> **Última modificación:** 2026-11-30
> **Estado:** crítica al score ponderado actual.

## 1. Lo que está mal

`soft_evidence_consensus` usa pesos fijos:

```text
transporte 0.20
motivo 0.20
ligando 0.20
prior 0.25
signo 0.15
```

Eso es un **placeholder heurístico**, no una probabilidad ni una calibración.

Problemas:

```text
los pesos no salen de un benchmark
no miden sensibilidad/especificidad
compensan canales débiles con canales fuertes
no exigen alineación direccional
```

## 2. Modelo correcto

```text
prior_odds = P(lazo) / (1 - P(lazo))

LR_i = P(evidencia_i | lazo) / P(evidencia_i | no lazo)

posterior_odds = prior_odds × Π LR_i
```

Si no hay LR calibrados:

```text
no inventar LR
usar gates cualitativos:
  >=2 canales independientes
  sin conflicto
  misma dirección
  cobertura mínima
```

## 3. Alineación

La evidencia debe apuntar en la misma dirección:

```text
TrpR:
  target -
  efector +
  ciclo -

AraC:
  target +
  efector +
  ciclo +
```

Si dos canales se contradicen:

```text
no sumar
marcar conflict
bajar a insufficient
```

La alineación no es un bonus arbitrario: es una condición.

## 4. Regla actual corregida

```text
soft_score:
  no es probabilidad
  no cierra
  solo ordena candidatos

claim:
  supported_candidate
  insufficient
```

`supported_candidate` exige:

```text
>=2 canales independientes
sin conflict
alineación direccional
```

## 5. Qué falta

```text
calibrar LR con gold/benchmark
o quedarse en gates cualitativos
```

Mientras no haya calibración:

```text
no llamar probabilidad
no llamar cierre
no usar la suma como evidencia biológica
```
