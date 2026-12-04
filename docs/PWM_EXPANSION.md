# Expansión PWM de CRP, FNR y Fur

> **Última modificación:** 2026-11-28
> **Qué hace:** escanea PWMs de RegulonDB sobre los promotores de operones.
> **Qué no hace:** no sustituye RegulonDB GT ni una probabilidad calibrada.

## 1. Implementación

Script:

```bash
python scripts/sigma/111_pwm_scan.py --tf CRP FNR Fur --percentile 99
```

- secuencia: `data/test_ecoli.gbff`;
- ventana: 200 pb río arriba del primer gen;
- PWM: `data/regulondb/gt/tf_pwms.tsv`;
- umbral: percentil 99 de los scores de cada TF;
- salida: `data/sigma/ecoli_k12/pwm_edges.tsv`.

## 2. Resultado

```text
82 aristas PWM
  CRP 27
  FNR 28
  Fur 27
```

Ejemplo:

```text
Fur → fepA   score 18.03   sitio ATATATTGATAATATTATTGATAACTATTTGCATTTGCA
```

## 3. Integración

`control_loops` lee `pwm_edges.tsv` y añade la arista solo si no existe una
arista TF→operón previa:

```text
status:  motif
source:  RegulonDB PWM
sign:    CRP +, FNR +, Fur -
```

No sobrescribe `documented` ni `validated`.

## 4. Validación

Global:

```text
227 aristas TF→operón
134 apoyadas por RegulonDB GT
 93 no encontradas
```

Por estado:

```text
documented  93/93
motif       41/134
```

Las 93 no encontradas incluyen 61 motivos PWM no curados, 30 IHF
arquitectónicos y 2 problemas de mapeo.

## 5. Límite

- El umbral p99 es una elección de sensibilidad, no una probabilidad.
- Un score alto no demuestra sitio funcional.
- El PWM es de RegulonDB/K-12; no se extrapola a los 400.
- No se eliminaron candidatos no GT; quedan como `motif`.

## 6. Fuente

RegulonDB PWM, ya en [CREDITOS.md](../CREDITOS.md) y
[provenance/sources.tsv](../provenance/sources.tsv). No es una fuente nueva.
