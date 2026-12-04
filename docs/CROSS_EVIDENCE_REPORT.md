# Cruce de evidencia estructural + contexto

> **Qué es:** cruce de `protein_evidence`/`sigma_protein_evidence` con
> `protein_context_evidence`/`sigma_context_evidence`.
>
> **No asigna función.** Reporta dónde hay pocket + contexto y dónde solo hay
> una de las dos capas.

---

## 1. Proteínas

| Estado | n |
|---|---:|
| `pocket_context` | **2.187** |
| `context_only` | **249** |
| `pocket_only` | 0 |
| `no_data` | 0 |
| **Total** | **2.436** |

Por tier dentro de `pocket_context`:

| Tier | n |
|---|---:|
| A | **1.120** |
| B | **661** |
| C | **406** |

pLDDT local del mejor pocket:

| Clase | n |
|---|---:|
| high | **1.658** |
| medium | 247 |
| low | 282 |

Proteínas con ligando/template: **26**.

## 2. Sigma

| Estado | n |
|---|---:|
| `pocket_context` | **2.790** |
| `context_only` | **3.203** |
| `pocket_only` | 0 |
| `no_data` | 0 |
| **Total** | **5.993** |

Dentro de `pocket_context`:

| Métrica | n |
|---|---:|
| Contables | **1.439** |
| No contables | 1.351 |
| Con partner | **926** |
| Con partner + promotor | **926** |
| Contables + partner | **541** |
| Contables + pLDDT high | **945** |

## 3. Ejemplos de sigma con pocket + contexto

| Genoma | Sigma | Tipo | Score | pLDDT | HMMER | Promotor | Partner |
|---|---|---|---:|---|---|---|---|
| GCF_000007985.2 | sigB | sigmaB | 0,70 | high | Sigma70 r1/r2/r3/r4 | sigma70:medium | chaperone |
| GCF_000008725.1 | sigL | sigma54 | 3,13 | high | Sigma70_r4 | sigma70:medium | other |
| GCF_000010985.1 | sigA | sigma70 | 10,70 | high | no_hit | sigma70:low | chaperone,other |

## 4. Ejemplos de proteína con pocket + contexto + ligando

| Accesión | Tier | Score | pLDDT | Ligando |
|---|---|---:|---|---|
| L0T864 | A | 28,75 | high | MG/NI/PAE/POA/ZN |
| O05220 | A | 7,14 | high | FMN/BLA/HBA/HQE/NA |
| O34662 | B | 13,76 | high | PUT/SFG/TAR |
| O35045 | A | 51,11 | high | ETF/MN/NAI/NI/ZN |

## 5. Lectura

- Casi todas las proteínas tienen contexto de operón; **no es evidencia
  independiente**.
- El valor está en **pocket + promotor + partner + ligando**.
- `sigma_context_cross.tsv` responde “qué sigma tiene pocket y contexto”, no
  “qué sigma regula qué promotor”.
- `promoter_sigma` es una hipótesis PWM, no un promotor validado.

## 6. Límites

- No hay complejo sigma–ADN en este dataset; la literatura sí tiene ejemplos.
- No hay prueba de que el pocket sea funcional.
- Los 26 ligandos son template a nivel proteína.
- La mayoría de los blancos no tienen partner.
- No usar este cruce como etiqueta GO/EC.

## 7. Frase

**2.187 proteínas y 2.790 sigma tienen pocket + contexto; 926 sigma tienen
partner + promotor. Eso prioriza, no confirma. El siguiente paso es usar estas
features en el clasificador y validar los complejos en GPU.**

---

_Última modificación: 2026-11-27._
