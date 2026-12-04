# Candidatos sigma para revisión y validación

> **Qué es:** un ranking de módulos sigma–función para revisar o llevar a
> experimento. **No** es una lista de funciones confirmadas.
>
> **Base:** `data/sigma/modules/<genoma>/sigma_modules.tsv` (scope `core`:
> `sospecha_fuerte`/`sospecha_media`) y `82_select_candidates.py`.

---

## 1. Cómo se prioriza

Score 0–100:

| Señal | Puntos |
|---|---:|
| `confidence_tier=alta` | +35 |
| `confidence_tier=media` | +25 |
| `enrich_direction=enriched_fdr` | +30 |
| `enrich_direction=enriched_nominal` | +18 |
| 2–6 operones | +15 |
| 7–12 operones | +8 |
| 13–30 operones | +2 |
| TF overlap >0 | +8 |
| Soporte en >1 genoma | +5 |
| `mean_confidence` | hasta +7 |

Penalizaciones:

- `sigma70` housekeeping: −10.
- Módulos >30 operones: se excluyen del ranking experimental.
- `sigma70` con >10 operones: se excluye.

No se usa el gold para rankear; el ranking es sobre módulos, no sobre TSS.

---

## 2. K-12: top 10

| # | Sigma | Término | Operones | Tier | TF | Experimento sugerido |
|---:|---|---|---:|---|---|---|
| 1 | σ32 | chaperone | 3 | alta | — | TSS/5′RACE + reportero |
| 2 | σ32 | EC 3.6.4.10 | 2 | alta | — | TSS/5′RACE + reportero |
| 3 | σ28 | amino acid | 4 | media | — | Reportero + EMSA |
| 4 | σ32 | virulence | 2 | media | — | Reportero + EMSA |
| 5 | σ70 | virulence | 2 | alta | IHF | RNA-seq σ70/IHF + reportero |
| 6 | σ32 | metabolism | 6 | media | TrpR | RNA-seq σ32/TrpR |
| 7 | σ32 | phosphorus | 2 | media | TrpR | RNA-seq σ32/TrpR |
| 8 | σ38 | oxidative stress | 3 | media | FNR | RNA-seq σ38/FNR |
| 9 | σ54 | phosphorus | 3 | media | IHF | RNA-seq σ54/IHF |
| 10 | σ54 | transcription | 5 | media | IHF | RNA-seq σ54/IHF |

**Lectura:** σ32/chaperonas es el candidato más coherente (DnaK/GroEL/HtpG),
pero **K-12 no alcanza FDR**; es nominal. El EC 3.6.4.10 viene de la anotación
de entrada y es dudoso para DnaK/HtpG; no se corrige aquí.

## 3. B. subtilis: top 10

| # | Sigma | Término | Operones | Tier | Experimento |
|---:|---|---|---:|---|---|
| 1 | σ28 | methyl-accepting chemotaxis protein | 3 | alta | TSS/5′RACE + reportero |
| 2 | σ54 | EC 1.8.1.4 | 2 | alta | TSS/5′RACE + reportero |
| 3 | σ28 | flagellar | 11 | alta | TSS/5′RACE + reportero |
| 4 | σ38 | EC 1.11.1.6 | 2 | alta | TSS/5′RACE + reportero |
| 5 | σ38 | oxidative stress | 3 | alta | TSS/5′RACE + reportero |
| 6 | σ54 | amino acid | 2 | alta | TSS/5′RACE + reportero |
| 7 | σ54 | lipid | 2 | alta | TSS/5′RACE + reportero |
| 8 | σ28 | membrane | 2 | alta | Reportero |
| 9 | σ28 | metabolism | 3 | alta | Reportero |
| 10 | σ28 | protease | 2 | alta | Reportero |

**Lectura:** σ28/flagelo y σ54/EC 1.8.1.4 son los más defendibles. σ70
transcripción (214 operones) se excluye del ranking experimental por tamaño y
housekeeping, aunque aparezca en la tabla de módulos.

## 4. Cómo usar la lista

1. Elegir 5–10 candidatos, no 15.
2. Verificar el operón ancla y sus genes en `sigma_promoters.tsv`.
3. Confirmar que el módulo no sea housekeeping.
4. Diseñar el experimento:
   - TSS mapping/5′RACE para el promotor;
   - reportero para la regulación;
   - RNA-seq en mutante de sigma/TF;
   - EMSA si hay proteína.
5. Registrar el resultado como `hypothesis` hasta el experimento.

## 5. Límites

- K-12: 0 módulos FDR; los candidatos son nominales.
- Subtilis: gold auxiliar, no regulón de predicción.
- `examples` está truncado a 3 operones.
- EC/RHEA/producto se heredan; no se re-anotan.
- No hay validación experimental.
- La selección no reemplaza el benchmark por capas.

## 6. Reproducir

```bash
python scripts/sigma/82_select_candidates.py --genome ecoli_k12 --top 15
python scripts/sigma/82_select_candidates.py --genome subtilis --top 15
python scripts/sigma/82_select_candidates.py --all --top 15
```

Salidas:

```text
data/sigma/candidates/<genoma>/sigma_candidates.tsv
data/sigma/candidates/<genoma>/sigma_candidates.md
data/sigma/candidates/sigma_candidates_all.tsv
```

---

_Última modificación: 2026-11-26._
