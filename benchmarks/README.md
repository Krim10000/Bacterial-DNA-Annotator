# Benchmarks por módulo

> **Última modificación:** 2026-11-27
> **Qué es:** el registro de qué benchmark tiene cada módulo, con qué dato,
> qué métrica y qué valor. Si un módulo no tiene gold, se declara `no_gold`;
> no se inventa una métrica.
> **Registro machine-readable:** [`registry.tsv`](registry.tsv).

## Por qué

Un módulo sin benchmark es una hipótesis sin kontrola. Pero no todos los
módulos pueden tener el mismo tipo de benchmark:

- un predictor de operones se mide contra RegulonDB;
- un detector geométrico de bolsillos no tiene “verdad” biológica;
- un descriptor de coste no es un predictor, es descriptivo;
- un módulo de resumen no predice: valida contrato y cobertura.

## Estados

| Estado | Significado |
|---|---|
| `validated` | hay gold independiente y una métrica de acierto |
| `partial` | hay gold/proxy, pero con sesgo, cobertura limitada o no independiente |
| `no_gold` | no hay verdad biológica; solo se puede medir contrato, cobertura o acuerdo entre métodos |
| `descriptive` | no es un predictor; describe una propiedad y se contrasta con hipótesis |
| `not_applicable` | el módulo no produce una predicción evaluable |

`partial` no es aprobado: es un benchmark con límites declarados. Un `F1`
contra RegulonDB no demuestra generalización a una especie nueva.

## Regla para añadir un benchmark

1. Declara el **dataset** y si es gold independiente.
2. Declara la **métrica** (F1, recall, MAE, acuerdo, cobertura).
3. Declara el **valor** y la **fecha** en el documento fuente.
4. Si no hay gold, escribe `no_gold` y qué se puede medir en su lugar.
5. No uses el mismo dato para entrenar y evaluar.
6. No presentes un `partial` como `validated`.

## Cómo se comprueba

```bash
python tools/benchmarks/check_benchmarks.py --strict
```

Comprueba que cada módulo tenga una fila, que el estado sea válido, que la
fuente exista y que la ficha del módulo tenga una sección `## Benchmark`.

## Benchmarks que faltan por hacer

- `pockets`: acuerdo P2Rank/fpocket y cobertura de sitios curados.
- `pocket_metals`: gold bacteriano de iones; hoy solo hay BioMetAll y 1 caso
  curado con join posicional.
- `pocket_allostery`: gold alostérico bacteriano; hoy es prior.
- `protein_class`: benchmark por genoma/filo, no piloto 12+12.
- `protein_cost`: contraste con expresión/essentialidad, no solo longitud.
- `ncrna_go`, `go_mf_cc`, `go_bp`: gold experimental por término.
