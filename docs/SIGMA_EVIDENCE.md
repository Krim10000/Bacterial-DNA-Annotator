# Evidencia de sigma: pLDDT local y HMMER

> **Qué agrega:** pLDDT de los residuos del pocket de sigma y dominios HMMER
> (Sigma70_r1_2/r2/r3/r4) por accesión. No asigna función ni promotor.

---

## 1. Cobertura

| Métrica | Valor |
|---|---:|
| Sigma factors | 5.993 |
| Accesiones únicas | 211 |
| Accesiones con AFDB/P2Rank | 209 |
| Accesiones con pockets | 163 |
| Pockets | 7.895 |
| Sigma genes con pocket | 2.790 |
| Sigma contables con pocket | 1.439/2.135 |

Las 46 accesiones restantes no generaron pockets P2Rank.

## 2. pLDDT local

| Clase | Pockets |
|---|---:|
| high | **6.076** |
| medium | 1.468 |
| low | 351 |
| not_available | 0 |
| **Total** | **7.895** |

## 3. HMMER

Panel: `data/db/pfam/panel_regulation.hmm`.

| Dominio | Accesiones |
|---|---:|
| `Sigma70_r4` | 230 |
| `Sigma70_r3` | 185 |
| `Sigma70_r2` | 137 |
| `Sigma70_r1_2` | 87 |
| `no_hit` | 28 |

- 135/163 accesiones con al menos un dominio.
- 28 sin hit en este panel.
- El panel **no contiene Sigma54**; `no_hit` no significa “no es sigma”.

## 4. Salidas

```text
data/sigma/structures/sigma_pockets_enriched.tsv
data/sigma/structures/sigma_hmmer_domains.tsv
data/sigma/structures/sigma_afdb_sequences.faa
data/sigma/structures/sigma_evidence_summary.json
```

## 5. Límites

- pLDDT es de AFDB, no experimental.
- HMMER es panel reducido, no Pfam completo.
- No hay promotor ni complejo sigma–ADN en este dataset; la literatura sí tiene ejemplos.
- No hay función asignada.
- `no_hit` no descarta sigma.

## 6. Frase

**7.895 pockets sigma tienen pLDDT local: 6.076 high, 1.468 medium, 351 low.
HMMER confirma dominios Sigma70 en 135/163 accesiones; 28 quedan sin hit en el
panel reducido, no fuera de la familia.**

---

_Última modificación: 2026-11-27._
