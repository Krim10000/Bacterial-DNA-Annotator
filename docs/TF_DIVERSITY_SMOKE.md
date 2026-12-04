# Prueba de diversidad: 8 filos, sin gold

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿el clasificador corre en especies diversas sin romperse?
> **Respuesta:** sí corre; **no se puede medir FP/FN** porque no hay gold para
> esos filos.

## 1. Genomas

| Genoma | Filo | Proteínas | Candidatos |
|---|---|---:|---:|
| GCF_000020525.1 | Bacteroidota | 2.819 | 49 |
| GCF_032050975.1 | Nitrospirota | 4.167 | 81 |
| GCF_000185805.1 | Aquificota | 1.833 | 23 |
| GCF_023921165.1 | Bacteroidota | 2.200 | 64 |
| GCF_009688965.1 | Desulfobacterota | 6.643 | 297 |
| GCF_014701235.1 | Nitrospirota | 2.413 | 73 |
| GCF_030623445.1 | Gemmatimonadota | 2.936 | 74 |
| GCF_000006685.1 | Chlamydiota | 902 | 6 |

Todos:

```text
family_calibrated = false
family_action = not_calibrated
```

La regla por familia **no se aplica** fuera de Pseudomonadota/Bacillota.
Se conserva el baseline y los componentes no-TF.

## 2. Componentes

En los 8 genomas se clasificaron:

```text
enzyme, transporter, ribosomal, chaperone, flagellar,
sporulation, mobile, toxin_antitoxin, architectural,
sigma_regulator, septation, other
```

Ejemplo Bacteroidota (2.819 proteínas):

```text
other 1.977 · enzyme 641 · transporter 88 · ribosomal 65
chaperone 21 · sporulation 10 · mobile 9 · flagellar 2
```

## 3. Qué prueba y qué no

**Prueba:**

- el módulo no depende de un genoma modelo;
- no se cae en filos lejanos;
- los componentes se clasifican;
- la calibración por filo bloquea `family_rescue` cuando no hay gold.

**No prueba:**

- precisión;
- recall;
- ausencia de falsos positivos;
- ausencia de falsos negativos.

Sin gold no se puede afirmar “0 FP / 0 FN”.

## 4. Regla de honestidad

```text
en filos calibrados: precision/recall medidos
en filos no calibrados: baseline + not_calibrated
en todos: unknown y review_required son salidas válidas
```

## 5. Reproducir

```bash
python scripts/regulatory/07_batch_tf_candidates.py --limit 8 --workers 2
```

o ejecutar `tf_candidates` sobre cada GCF desde la GUI.
