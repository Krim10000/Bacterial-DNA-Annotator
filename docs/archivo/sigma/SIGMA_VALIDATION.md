# Dossier de validación sigma

> **Qué es:** 10 candidatos curados para revisar o medir. No son funciones
> confirmadas; son hipótesis con coordenadas, evidencia, control y experimento
> sugerido.
>
> **Salida:** `validation_dossier.tsv`
> y `validation_dossier.md`.

---

## 1. Criterios de selección

No se eligió solo por score. Se combinaron:

- módulo con `confidence_tier=alta/media`;
- tamaño manejable (2–11 operones);
- coherencia funcional;
- TF overlap cuando existe;
- controles positivos conocidos;
- al menos un caso por sigma relevante;
- exclusiones: σ70 housekeeping gigante, EC dudoso, módulos >30 operones.

---

## 2. Los 10 candidatos

| # | Rol | Genoma | Sigma | Término | Operones | Experimento |
|---:|---|---|---|---|---:|---|
| 1 | control positivo | K-12 | σ32 | chaperone | 3 | TSS/5′RACE + reportero `dnaKJ/groSL/htpG` |
| 2 | control positivo | K-12 | σ28 | flagellar | 2 | TSS/5′RACE + reportero `flgBCDEFGHIJKL` |
| 3 | candidato nuevo | K-12 | σ38 | oxidative stress | 3 | RNA-seq ΔrpoS + reportero `sodB/katE/ccp` |
| 4 | candidato nuevo | K-12 | σ54 | phosphorus | 3 | RNA-seq ΔrpoN + reportero `ppk-ppx/wecA-wzzE` |
| 5 | candidato nuevo | K-12 | σ32 | metabolism | 6 | RNA-seq ΔrpoH/ΔtrpR + reportero `trpLEDCBA` |
| 6 | control TF | K-12 | σ70 | dna repair | 2 | RNA-seq ΔlexA + reportero `recAX/uvrB` |
| 7 | candidato nuevo | K-12 | σ32 | virulence | 2 | RNA-seq ΔrpoH + reportero `ydhQ/yafX-ykfI` |
| 8 | control positivo | Subtilis | σ28 | flagellar | 11 | TSS/5′RACE + reportero flagelar |
| 9 | candidato nuevo | Subtilis | σ54 | EC 1.8.1.4 | 2 | RNA-seq ΔsigL + reportero `bkdB/acoABC` |
| 10 | candidato nuevo | Subtilis | σ38 | oxidative stress | 3 | RNA-seq ΔsigB + reportero `sodA/katX/katE` |

---

## 3. Controles

| Control | Para qué |
|---|---|
| σ32/chaperonas | Control positivo del ensayo en K-12 |
| σ28/flagelo | Control positivo en K-12 y Subtilis |
| σ70/LexA | Control de TF overlap, no de especificidad σ70 |
| Δsigma | Demuestra dependencia del factor |
| WT sin mutante | Control de expresión basal |
| Gen/operón no regulado | Control negativo del reportero |

Sin control negativo no se puede interpretar un reportero.

---

## 4. Lectura esperada

- **Control positivo:** el reportero cambia al mutar el sigma y el TSS coincide.
- **Candidato nuevo:** el reportero cambia en Δsigma, pero puede haber
  regulación combinada con TF; se reporta como hipótesis.
- **Control TF:** el reportero cambia en ΔTF, pero no prueba que σ70 sea el
  factor directo.

---

## 5. Límites

- K-12: módulos nominales, **0 FDR**.
- Subtilis: gold auxiliar, no regulón de predicción.
- σ38 en Subtilis usa PWM de *E. coli*; el módulo es nominal.
- Coordenadas resueltas desde `operons.tsv`/`gt_operons.tsv`; la marca es el
  operón, no un TSS medido.
- `examples` está truncado a 3 operones.
- No hay validación experimental todavía.

---

## 6. Reproducir

```bash
python scripts/sigma/83_build_validation_dossier.py --all
```

Salidas:

```text
data/sigma/validation/validation_dossier.tsv
data/sigma/validation/validation_dossier.md
data/sigma/validation/validation_dossier.json
```

---

## 7. Frase

**El dossier no dice “esto es verdad”: dice “estos 10 casos tienen suficiente
evidencia y contexto para gastar un experimento, con control positivo, control
negativo y lectura clara”.**

---

_Última modificación: 2026-11-26._
