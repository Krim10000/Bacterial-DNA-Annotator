# Iteración 2: localización, motivo y multietiqueta

> **Fecha:** 2026-11-25 · **Alcance:** K-12 y *B. subtilis* con gold curado.
>
> **Decisión:** no se cambia el núcleo del clasificador todavía. Se documentan
> tres mejoras parciales y una condición: σ38 necesita un PWM específico de
> *B. subtilis*.

---

## 1. Localización (capa 1)

Se barrieron 4 ventanas × 3 fondos × 2 genomas.

| Configuración | Capa 1 macro | Top-1 macro | Top-3 macro |
|---|---:|---:|---:|
| `-80/+20` genómico (baseline) | 45,2 % | 50,9 % | 87,9 % |
| `-60/+20` genómico | 48,5 % | 51,6 % | 89,7 % |
| **`-60/+20` flancos locales** | **53,3 %** | 51,2 % | 88,4 % |
| `-80/+20` flancos | 53,3 % | 48,1 % | 87,0 % |
| `-120/+20` flancos | 55,8 % | 44,3 % | 83,8 % |

**Lectura:** `-60/+20` con flancos locales sube capa 1 **+8,1 pp**, pero la
asignación top-1 solo **+0,3 pp**. No es una mejora del clasificador; es una
mejor medida de la señal. La alternativa conservadora `-60/+20` genómico sube
top-1 +0,7 pp y top-3 +1,9 pp.

**Decisión:** se documenta; no se cambia el default de `50_eval_layers.py` para
no romper la comparabilidad. El flag `--up 60` está disponible.

Detalle: [`SIGMA_LOCALIZATION.md`](SIGMA_LOCALIZATION.md).

---

## 2. Motivo σ54 y σ38 (capa 2)

- **Recorte al core 6/7/8:** no mejora. En σ54 el único ΔAUC positivo
  (`joint_k8`, +0,006) baja el recall de 28,3 % a 16,2 % y empeora la
  transferencia. En σ38 ninguna variante supera al PWM completo en K-12.
- **Umbrales z/p calibrados en K-12:** no transfieren. En σ54 el umbral óptimo
  deja **0 TP** en *B. subtilis*.
- **Regla útil solo para σ54:** `margen ≥ 0,5` **y** `dist_to_start ≤ 30`.
  - K-12: P 0,533 / R 0,242 / F1 0,333 (vs top-1 F1 0,233).
  - *B. subtilis*: P 0,158 / R 0,273 / F1 0,200 (19 predicciones, 3 TP).
  - Es un candidato, no una verdad establecida.
- **σ38:** la AUC del PWM de *E. coli* en *B. subtilis* es **0,276 < 0,5**.
  El score está anticorrelacionado con SigB. No se arregla con umbrales:
  hace falta un PWM específico de *B. subtilis*.

**Decisión:** no se cambia el núcleo. La regla σ54 queda documentada como
`refined_confidence` opcional; σ38 no se toca hasta tener PWM propio.

Detalle: [`SIGMA_MOTIF_CALIBRATION.md`](SIGMA_MOTIF_CALIBRATION.md).

---

## 3. Multietiqueta

K-12, gold de 3.189 TSS (3.065 single / 124 multi):

| Métrica | Valor |
|---|---:|
| `top1_any` | 57,0 % |
| `top3_any` | 90,2 % |
| `top3_all` | 88,9 % |
| Multi: `top1_any` | 66,1 % |
| Multi: `top3_any` | **97,6 %** |
| Multi: `top3_all` | **62,9 %** |
| Multi: `top3` incompletos | 46 TSS |
| Multi: `top6_all` | **100 %** |

**Lectura:** top-3 es un buen conjunto de revisión: cubre algún sigma en 97,6 %
de los TSS multi, pero solo todos en 62,9 %. Para cobertura exhaustiva hace
falta top-6 o revisión explícita de los 46 TSS incompletos.

**Decisión:** se entrega `sigma_candidates.tsv` top-3; no reemplaza el top-1 de
`sigma_promoters.tsv`. El refinamiento σ54/σ38 se marca aparte y **no** cambia
el sigma.

Detalle: `SIGMA_MULTILABEL.md`.

---

## 4. Qué se integra y qué no

| Cambio | Estado |
|---|---|
| `70_local_background.py` | Documentado; no cambia default |
| `72_motif_calibration.py` | Documentado; no cambia PWM |
| `74_multilabel.py` | Nuevo; salida top-k y evaluación |
| Regla σ54 `margen + distancia` | Opcional en `refined_confidence` |
| Recorte de PWM | **No** |
| Umbrales z/p globales | **No** |
| σ38 con PWM de *E. coli* en Subtilis | **No**; bloqueado por PWM |
| Cambio de núcleo/GUI | **No** en esta iteración |

---

## 5. Próxima condición

Para que σ38 sea evaluable en *B. subtilis* hace falta un PWM de SigB
(DBTBS/SubtiCyc/BSGatlas). Sin eso, cualquier mejora de umbral es sobreajuste a
un score invertido. Para σ54, la regla de dos features debe probarse en un gold
independiente más grande antes de activarla por defecto.

---

## 6. Frase final

**La iteración 2 no encontró una mejora grande y honesta del clasificador:
encontró que la capa 1 mejora midiendo mejor, que σ54 se puede filtrar con
margen + distancia, que σ38 está bloqueado por un PWM ajeno y que top-3 es un
buen conjunto de revisión pero no cubre todos los TSS multi.**

---

_Última modificación: 2026-11-26._
