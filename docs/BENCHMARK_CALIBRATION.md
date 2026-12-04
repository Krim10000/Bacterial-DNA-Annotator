> **RETRACTADO:** el benchmark 30+30 no es válido. Ver `CALIBRATION_RETRACTION.md`.

# Calibración de filtros estructurales

## Estado

No hay calibración todavía.

Motivo:

- faltan etiquetas positivas/negativas;
- el benchmark actual tiene ~10 casos;
- no se puede estimar precisión/recall con eso.

## Qué se preparó

- plantilla de etiquetas;
- arnés de evaluación;
- métricas por filtro y combinación.

## Etiquetas

`data/benchmark/structural_filters/labels_template.tsv`

```text
pdb	label	label_source	notes
```

- `1`: enzima conocida;
- `0`: no enzima conocida.

## Arnés

```bash
python scripts/structure/benchmark_filters.py \
  --labels data/benchmark/structural_filters/labels.tsv \
  --filters data/benchmark/structural_filters/filters.tsv \
  --out data/benchmark/structural_filters/metrics.tsv
```

## Mínimo

- 100 positivos;
- 100 negativos.

Con menos de 30 por clase el script avisa y no debe usarse para calibrar.

## Qué mide

- TP/FP/TN/FN;
- precision;
- recall;
- F1;
- F1–F5 individual y ≥2 filtros.

## Qué no mide

- función;
- sustrato;
- especificidad de reacción.

## Regla

> **Sin etiquetas no hay calibración. La confianza actual es heurística.**

## Intento 2026-11-26

Se construyó:

- 40 enzimas PDB con EC;
- 40 no enzimas (sigma factors);
- subconjunto 30 + 30;
- etiquetas y PDBs locales.

Se intentó:

- Foldseek F1;
- EnzyMM/M-CSA F2;
- P2Rank F3.

Resultado:

- la CPU estaba saturada por otros procesos;
- F1 no terminó el prefilter;
- F2 no terminó la carga de plantillas;
- F3 se detuvo tras 101M/102L;
- **no hay métricas**.

No se reporta calibración.

## Para reintentar

```bash
python scripts/structure/benchmark_filters.py \
  --labels data/benchmark/structural_filters/labels30.tsv \
  --filters data/benchmark/structural_filters/filters30.tsv \
  --out data/benchmark/structural_filters/metrics30.tsv
```

Requiere generar `filters30.tsv` con F1–F5.

## Estado

`confidence` sigue siendo heurística.

## Calibración débil

Se corrió contra 180 positivos y 206 negativos derivados de anotación.

Resultado:

- F2 precision 0,830; recall 0,406;
- F3 precision 0,494; recall 0,983;
- F4 precision 0,549; recall 0,972;
- F1 precision 0,466; recall 1,000.

No es calibración experimental. Ver `CALIBRATION_WEAK_LABELS.md`.

## Monitor automático

Script:

```bash
nice -n 19 .venv/bin/python scripts/structure/monitor_calibration.py \
  --max-load-per-core 0.75 --samples 10 --interval 60
```

Espera 10 muestras consecutivas de carga baja y luego ejecuta:

```bash
python scripts/structure/run_benchmark_filters.py
```

Salidas:

```text
data/benchmark/structural_filters/monitor_status.json
data/benchmark/structural_filters/monitor.log
data/benchmark/structural_filters/filters30.tsv
data/benchmark/structural_filters/metrics30.tsv
```

## Resultado 30+30

- F1 precision 0,571; recall 0,667.
- F2 precision 0,714; recall 0,167.
- F3 precision 0,879; recall 0,967.
- ≥2 filtros precision 0,840; recall 0,700.

Ver `CALIBRATION_BENCHMARK30.md`.

No es calibración global: negativos = sigma factors.

## Venn y solapamientos

Ver `CALIBRATION_VENN.md` y `figures/venn_filters.png`.

Resumen:

- F3: 29 TP, 4 FP;
- F2: 5 TP, 2 FP;
- F1: 20 TP, 15 FP;
- F2 no aporta TP único.

---

_Última modificación: 2026-11-26._
