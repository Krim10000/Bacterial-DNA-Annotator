# pLDDT local por pocket

> **Qué es:** pLDDT medio/mín/máx de los residuos que P2Rank asigna a cada
> pocket, leído del B-factor del PDB.
>
> **Para qué:** no juzgar un pocket por el tier global del modelo. Un modelo C
> puede tener un pocket localmente bien definido.

---

## 1. Resultado

| Clase local | Pockets |
|---|---:|
| `high` (≥0,80) | **4.880** |
| `medium` (0,70–0,80) | **769** |
| `low` (<0,70) | **1.089** |
| **Total** | **6.738** |

## 2. Tier global vs pLDDT local

| Tier | high | medium | low |
|---|---:|---:|---:|
| A | 3.269 | 126 | 35 |
| B | 1.358 | 387 | 207 |
| C | **253** | **256** | 847 |

**Lectura:** hay **253 pockets C con pLDDT local alto** y 256 medios. No son
“C = basura”; son C con una región local mejor.

---

## 3. Regla

```text
tier A/B/C = confianza global del modelo
local_plddt = confianza de los residuos del pocket
```

Un pocket `C + local_high` puede ser una hipótesis acotada; un `A + local_low`
no debe usarse para residuo fino.

---

## 4. Qué no significa

- local pLDDT alto ≠ función;
- local pLDDT alto ≠ ligando;
- local pLDDT alto ≠ sitio catalítico;
- local pLDDT alto ≠ validación.

Solo dice que la geometría local es más confiable.

---

## 5. Uso

```bash
python scripts/sigma/108_local_plddt.py
```

Salidas:

```text
data/sigma/structures/pocket_local_plddt.tsv
data/sigma/structures/pocket_local_plddt_summary.json
```

Columnas: `accession, tier, pocket_rank, score, n_residues, n_found,
local_plddt_mean/min/max, local_class, status`.

Integración con el diccionario y la GUI: `docs/POCKET_LOCAL_JOIN.md`
(`109_join_local_plddt.py` escribe `pocket_candidates_enriched.tsv`).

---

## 6. Límites

- Usa CA (o primer átomo) del PDB.
- B-factor ESMFold viene en escala 0–1; se clasifica con 0,80/0,70.
- No distingue residuo catalítico.
- No hay ligando ni UniProt.
- No corrige el modelo; solo lo describe.

---

## 7. Frase

**El pLDDT local separa “modelo global C” de “pocket local confiable”. Hay 253
pockets C con pLDDT local alto; eso no los convierte en función, pero sí en
candidatos acotados. Un A con pocket local bajo tampoco es oro.**

---

_Última modificación: 2026-11-26._
