# Retractación del benchmark 30+30

## Motivo

La auditoría de etiquetas encontró un error de diseño:

- los 30 "no enzima" no son sigma factors;
- son ORFs de 32–61 aa;
- 26/30 coinciden con pequeños ORFs del pipeline;
- no son negativos curados;
- el tamaño está completamente desbalanceado.

Además, los 30 positivos son solo 14 proteínas UniProt:

- 9 mioglobinas;
- 6 lisozimas T4;
- 1 constructo Fgr sin dominio catalítico.

## Consecuencia

Las métricas publicadas antes:

```text
F3 precision 0,879; recall 0,967
```

**no son válidas** para calibrar el clasificador.

El rendimiento alto de P2Rank se explica en parte por:

- negativos de 32–61 aa;
- 26/30 negativos sin bolsillo;
- positivos grandes;
- sesgo de tamaño.

## Qué queda

- `labels30.tsv`: NO usar para calibrar.
- `metrics30.tsv`: histórico, no usar.
- Venn/Jaccard: históricos, no conclusión.
- `CALIBRATION_FAILURE_ANALYSIS`: revisar; parte de los "subcasos" era artefacto del set.

## Auditoría

`labels_audited.tsv`:

- 20 positivos utilizables;
- 30 negativos ambiguos (ORFs pequeños);
- 10 excluir.

## Recomendación

No calibrar hasta tener:

- negativos curados;
- emparejados por longitud;
- sin redundancia de positivos;
- con clases diversas;
- idealmente sigma reales, transportadores, ribosomales y estructurales.

## Regla

> **El benchmark 30+30 se retracta. No se usa para calibrar ni para ajustar la GUI.**

---

_Última modificación: 2026-11-26._
