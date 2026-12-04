# Validación K-12 de control_loops contra RegulonDB

> **Última modificación:** 2026-11-28
> **Qué es:** contraste de las aristas TF→operón con RegulonDB GT.
> **No es:** validación experimental ni precisión de los 400.

## Resultado global

```text
aristas TF→operón evaluadas: 227
apoyadas por RegulonDB GT:   134
no encontradas en GT:         93

documented: 93/93 apoyadas
motif:      41/134 apoyadas
```

Las 42 no encontradas se explican por:

```text
IHF arquitectónico, no listado como regulador de TU: 30
motivo PWM no incluido en la TU curada:              61
operón/genes no mapeados a GT:                        2
```

No se eliminan: quedan como `motif` y se reportan como no validadas.

### Por qué no están en GT

- RegulonDB GT es **curado**, no exhaustivo: no incluye todos los sitios
  condicionales ni todos los motivos PWM.
- IHF es arquitectónico: no siempre aparece como regulador en la lista de TU.
- Un motivo puede ser un falso positivo o depender de contexto no curado.
- Algunos operones no mapean 1:1 con una TU/promotor de GT.

## Casos narrados

| Caso | TF | Operón | GT | Resultado |
|---|---|---|---|---|
| lac | LacI | lacZYA | sí | lazo firmado |
| lac | CRP | lacZYA | sí | lazo firmado |
| trp | TrpR | trpLEDCBA | sí | lazo firmado |
| sos | LexA | sulA | sí | incompleto |
| fur | Fur | fepA | sí | incompleto |
| crp_glucose | CRP | galETKM | sí | incompleto |
| fnr_anaerobiosis | FNR | narGHJI | sí | incompleto |
| fur_regulon | Fur | 85 operones | sí | incompleto |

## Qué significa “apoyada”

Que el par TF→operón aparece en una unidad de transcripción de RegulonDB con
ese TF. No significa que el sitio esté mapeado, ni que el signo sea correcto,
ni que el lazo se cierre.

## Salida

```text
control_loops/<genoma>/control_validation.tsv
control_loops/<genoma>/control_summary.json
```

Script/módulo: [`modules/control_loops`](../modules/control_loops/README.md).
