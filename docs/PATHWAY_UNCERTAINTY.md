# Rutas con incertidumbre: del booleano al estado de creencia

> **Crítica correcta:** la tabla anterior era una **notación perfecta**.
> `ON/OFF` limpio, lógica exacta, señal conocida. La biología real no viene así.
>
> **Propuesta:** no anotar “la ruta está ON”, sino **una distribución de estado
> con evidencia, huecos y conflictos**.

---

## 1. Tres tipos de incertidumbre

| Tipo | Ejemplo | Cómo se representa |
|---|---|---|
| **Epistémica** | no sé si hay lactosa | `observed=unknown`, `belief=low` |
| **Biológica/condicional** | hay lactosa pero poco flujo | distribución, no booleano |
| **De modelo** | no sé si CRP y LacI se combinan así | lógica `noisy_AND`/`noisy_OR` |
| **De medición** | ChIP débil | `confidence=medium`, `source` |

No se colapsan en un número único. Se guardan por separado.

---

## 2. Variables, no hechos

Cada nodo tiene:

```json
{
  "type": "tf",
  "observed": "unknown",
  "belief": "medium",
  "source": "site_cases",
  "note": "sitio curado; ocupación no medida"
}
```

`observed` puede ser:

- `yes`, `no`;
- `unknown`;
- `conflict`;
- `not_available`.

`belief` es cualitativo: `low`, `medium`, `high`, `unknown`.

---

## 3. Aristas con fuerza, no flechas

```json
{
  "from": "allolactose",
  "to": "laci_bound",
  "relation": "releases",
  "sign": "-",
  "belief": "medium",
  "source": "textbook_regulondb"
}
```

Una arista no es “verdad”; es **evidencia de una relación**, con fuente y
fuerza.

---

## 4. Lógica ruidosa

En vez de:

```text
ON = CRP AND NOT LacI
```

se usa:

```text
P(on) = P(CRP_active) × (1 − P(LacI_bound)) × P(sigma70)
```

o una `noisy_OR` si hay varias entradas alternativas.

No es una fórmula sagrada: es un **modelo provisional** que se puede calibrar
con datos. Si no hay datos, se marca `not_calibrated`.

---

## 5. Lactosa con incertidumbre

Ejemplo:

| Variable | Observado | Belief | Qué falta |
|---|---|---|---|
| `lactose_present` | unknown | low | condición experimental |
| `lacY` | yes | high | expresión |
| `lacZ_active` | unknown | low | flujo basal |
| `allolactose` | unknown | low | depende de LacZ |
| `LacI_bound` | unknown | medium | ocupación |
| `CRP_active` | unknown | low | cAMP/glucosa |
| `sigma70` | yes | high | — |

Estado:

```text
off      0.55
on       0.10
partial  0.15
unknown  0.20
```

**No dice “está apagada”.** Dice: “con la evidencia actual, lo más probable es
`off`, pero `unknown` pesa 0.20 y `on` no se puede descartar”.

Y los números son **ilustrativos**, no calibrados; el esquema está en
[`lactose_uncertain.json`](../data/sigma/pathways/lactose_uncertain.json).

---

## 6. Conflictos

Si el regulón dice “activador” y el PWM sugiere “represor”:

```json
"conflicts": [
  {
    "variable": "crp_role",
    "values": ["activator", "repressor"],
    "sources": ["TF-RISet", "PWM_scan"],
    "resolution": "keep_both"
  }
]
```

No se promedia. Se conserva el conflicto y se baja la confianza.

---

## 7. Qué cambia en el set

| Antes | Ahora |
|---|---|
| `default_state=off` | `prior: {off: 0.55, on: 0.15, partial: 0.15, unknown: 0.15}` |
| `logic=AND` | `noisy_AND` con parámetros |
| `sensor=LacI` | `LacI` con presencia/ocupación inciertas |
| `evidence` string | evidencia por variable/arista |
| `status=curated` | `status=curated_not_calibrated` |

El set no se vuelve “más blando”: se vuelve **más honesto**.

---

## 8. Cómo se usa en el cruce

1. No filtrar por `state=on`; filtrar por `P(on) > umbral`.
2. No descartar por `unknown`; reportar `missing`.
3. Si falta el sensor, el estado no es `off`: es `unknown`.
4. Si hay conflicto, no elegir: marcar y pedir evidencia.
5. Si la señal no está medida, no inventar condición.

---

## 9. Límite

Este esquema **no crea probabilidades calibradas**. Sin datos, las
distribuciones son priors cualitativos. La calibración real necesita:

- expresión/perturbación;
- concentraciones de metabolitos;
- ocupación de TF;
- un gold negativo.

Mientras tanto, el valor está en **no fingir certeza**.

---

## 10. Frase

**La notación perfecta dice “ON”. La notación con incertidumbre dice “creo que
está off, con esta evidencia, estos huecos y este conflicto”. La segunda es menos
elegante y mucho más útil.**

---

_Última modificación: 2026-11-26._
