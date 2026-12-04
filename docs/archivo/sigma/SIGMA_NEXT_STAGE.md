# Siguiente etapa: módulos sigma y candidatos

> **Punto de partida:** set Sigma v1.0 cerrado
> (`SIGMA_SET.md`).
>
> **Idea:** la red sigma→operón ya existe. Lo que falta es convertirla en
> **módulos funcionales** y **candidatos revisables**, no seguir ajustando el
> top-1 sobre el mismo gold.

---

## 1. Por qué esta etapa

La evaluación mostró:

- top-1 K-12 57,0 % vs mayoría 62,6 %;
- 124 TSS multi-sigma; top-3 cubre todos solo en 62,9 %;
- σ38 bloqueado por PWM ajeno;
- gold sin negativos.

Seguir cambiando umbrales sería overfitting. La red sigma→operón, en cambio,
todavía no se explotó para responder:

- ¿qué módulos funcionales controla cada sigma?
- ¿qué operones comparten sigma y TF?
- ¿qué módulos son coherentes con la biología conocida?
- ¿qué candidatos merecen TSS/RNA-seq/reportero?

---

## 2. Productos de la etapa

| Producto | Contenido | Estado |
|---|---|---|
| `sigma_modules.tsv` | sigma + término funcional + operones/genes + confianza | **construido** |
| `sigma_modules_report.md` | módulos top, coherencia, límites | **construido** |
| `sigma_regulon_all.tsv` | red sigma→operón→TF | ya existe |
| `sigma_candidates.tsv` | top-k por TSS/operón | ya existe |
| `sigma_case_benchmark.tsv` | etiquetas de mecanismo 1–6 | pendiente de curación |
| `sigma_candidates.tsv` | top de módulos/casos para experimento | **construido** |
| `validation_dossier.tsv` | 10 casos con control y experimento | **construido** |
| `experimental_plan.tsv` | 5 casos con promotor y primers | **construido** |

---

## 2.1 Resultado inicial de módulos

| Ámbito | Operones seleccionados | Módulos | FDR ≤ 0,05 |
|---|---:|---:|---:|
| K-12 core | 365 | 51 | **0** |
| K-12 all | 2.366 | 190 | 0 |
| B. subtilis gold | 1.138 | 160 | **4** |
| Global `--all` | 73.202 | 1.081 | **12** |

K-12 **no alcanza FDR**: 51 módulos, 0 q≤0,05 y 4 nominales. Se reporta como
ausencia de evidencia con este diseño, no como ausencia de biología. En global
sí hay 12 módulos FDR (σ70 transcripción/ribosoma, σ28 flagelo, σ32 chaperonas),
pero muchos son señales housekeeping y no específicas.

Detalle y límites: [`SIGMA_MODULES.md`](SIGMA_MODULES.md).

---

## 3. Work packages

### WP1 — Módulos funcionales

- Agrupar operones por `sigma` + término funcional normalizado
  (producto/EC/RHEA/palabra clave).
- Calcular:
  - n operones/genes;
  - sigma y confianza;
  - cobertura de genomas;
  - TF overlap;
  - enriquecimiento vs fondo del genoma, con FDR.
- No inventar rutas: si no hay término, `not_available`.

**Gate:** un módulo se reporta si tiene ≥3 operones y ≥2 genomas, o si es un
caso único pero con `sospecha_fuerte`. Si no, queda como `candidate_singleton`.

### WP2 — Cruce con TF/regulón

- Unir `sigma_modules.tsv` con `sigma_regulon.tsv` y `regulon.json`.
- Reportar:
  - módulos con TF overlap;
  - sigma y TF sobre el mismo operón;
  - operones sin TF conocido.
- No inferir dirección TF; solo presencia.

### WP3 — Mecanismos (solo si hay etiquetas)

- Construir `case_benchmark.tsv` con casos 1–6:
  - activador clase I/II;
  - MerR;
  - represor estérico;
  - looping;
  - anti-activación.
- Sin etiquetas no se reporta accuracy por caso.
- Los detectores son hipótesis, no confirmaciones.

### WP4 — Candidatos experimentales

- Priorizar:
  - `sospecha_fuerte` con módulo coherente;
  - sigma poco frecuente;
  - operón con función desconocida;
  - TSS multi-sigma.
- Salida: top 20–50 con coordenadas, evidencia y experimento sugerido
  (TSS mapping, 5′ RACE, RNA-seq, reportero).

---

## 4. Primer sprint

1. Correr módulos en K-12 y Subtilis.
2. Revisar 3–5 módulos por sigma.
3. Cruzar con TF regulón.
4. Escribir `SIGMA_MODULES.md` con números reales.
5. Elegir 10 candidatos para validación.

**Entregable:** `sigma_modules.tsv` + `sigma_modules_report.md` + lista de 10
candidatos.

---

## 5. Lo que NO se hace en esta etapa

- No cambiar el núcleo de sigma.
- No recalibrar umbrales sobre el mismo gold.
- No declarar mecanismos sin etiquetas.
- No usar rutas como clasificador principal.
- No mezclar gold parcial con K-12/Subtilis.
- No llamar `confirmed` a un módulo.

---

## 6. Criterios de aceptación

- [ ] Cada módulo tiene sigma, término, operones, genes, confianza y evidencia.
- [ ] Los módulos sin término se reportan como `not_available`.
- [ ] El enriquecimiento usa fondo del genoma y FDR.
- [ ] El cruce con TF no inventa dirección.
- [ ] Los candidatos experimentales tienen coordenadas y justificación.
- [ ] El informe declara límites y casos no resueltos.

---

## 7. Frase

**La etapa 3 no busca “mejorar el accuracy”: busca convertir la red sigma→operón
en módulos funcionales y candidatos experimentales, manteniendo la misma regla:
hipótesis con evidencia, nunca confirmación sin experimento.**

---

_Última modificación: 2026-11-26._
