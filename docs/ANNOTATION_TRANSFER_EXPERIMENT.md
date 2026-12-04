# Experimento: anotación documentada y transferencia

> **Última modificación:** 2026-12-01

## Objetivo

Medir si la anotación documentada de TF de K-12 puede mejorar las hipótesis de
lazos en B. subtilis sin usar nombres como prueba.

## Transferencia

```bash
python tools/regulation/transfer_tf_annotation.py \
  --reference ecoli_k12 --target subtilis
```

Resultado:

```text
90 anotaciones
 3 ortólogo 1:1 (identidad >= 50 %, cobertura >= 0,6)
35 DBD exacto (solo rol: repressor/activator/dual)
52 familia/DBD (solo rol)
```

La familia no transfiere efector específico.

## Catálogo B. subtilis

Con `functional_prior` local:

```text
90 hipótesis
25 role_suspected
13 multi_evidence
30 candidate
23 topology_partial
```

Sin `functional_prior` local, usando solo transferencia:

```text
90 hipótesis
0 role_suspected
30 candidate
43 topology_partial
13 multi_evidence
```

## Lectura

```text
la anotación local de B. subtilis es mejor que la transferencia
la transferencia por familia no reemplaza la anotación local
la transferencia DBD añade rol a 5 ciclos
```

## PWM de otras especies

Se cargaron PWMs PRODORIC de otros genomas como reserva:

```text
K-12: 105 TF con PWM (antes 98)
B. subtilis: 60 TF con PWM
```

No se ganaron asignaciones exactas:

```text
K-12: 2/5
B. sub: 1/5
```

No se bajaron umbrales.

## Conclusión

```text
documentado local: útil
ortólogo 1:1: escaso
familia/DBD: solo rol, no efector
PWM de otra especie: no basta sola
```

El cuello sigue siendo:

```text
motivo de novo → TF concreto
```

## Reproducir

```bash
python tools/regulation/transfer_tf_annotation.py
python tools/regulation/loop_hypothesis_catalog.py \
  --genome subtilis --include-motif-gaps --write
```

## Créditos

Proteomas, DIAMOND y anotaciones locales; ver [`CREDITOS.md`](../CREDITOS.md).
