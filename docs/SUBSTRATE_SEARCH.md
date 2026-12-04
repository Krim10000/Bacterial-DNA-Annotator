# Sustratos candidatos: motor general (`substrate_search`)

**Versión:** 2026-11-29. **Estado:** motor + adaptador M16; resto stubs.

## Qué es

Un **enrutador de adaptadores**, no un predictor universal.

```text
candidato → tarjeta 144 → EC/familia → adaptador → benchmark → hipótesis
```

Si no hay adaptador implementado o benchmark, se bloquea.

## Adaptadores

| Adaptador | Tipo | Estado | Benchmark |
|---|---|---|---|
| `protease/m16` | péptido | implementado | `limited` |
| `protease/m13` | péptido | implementado | `limited` |
| `protease/m20` | péptido C-terminal | implementado | `limited` |
| `protease/s1` | péptido | implementado | `limited` |
| `protease/unknown` | péptido | bloqueado | none |
| `small_molecule` | metabolito/cofactor | implementado | `coverage` |
| `glycan` | glicano | stub | none |
| `nucleic_acid` | ADN/ARN | stub | none |
| `lipid` | lípido | stub | none |

## Benchmark por grupo (M16)

Datos: MEROPS M16, 177 sitios completos.
GroupKFold por sustrato; negativos barajados; LFO por familia.

| Fold | n pos | ROC-AUC | PR-AUC | Precision | Recall | F1 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 29 | 0,729 | 0,345 | 0,259 | 0,483 | 0,337 |
| 2 | 42 | 0,696 | 0,259 | 0,244 | 0,238 | 0,241 |
| 3 | 37 | 0,738 | 0,350 | 0,571 | 0,216 | 0,314 |
| 4 | 32 | 0,722 | 0,310 | 0,471 | 0,250 | 0,327 |
| 5 | 37 | 0,653 | 0,324 | 0,226 | 0,378 | 0,283 |

LFO por familia:

| Familia | n | ROC-AUC | PR-AUC |
|---|---:|---:|---:|
| M16.001 | 18 | 0,628 | 0,173 |
| M16.002 | 69 | 0,580 | 0,126 |
| M16.003 | 84 | 0,503 | 0,089 |
| M16.005 | 6 | 0,533 | 0,107 |

Lectura: el adaptador M16 es **limited**, no `ready`. Generaliza
moderadamente entre sustratos, pero **no entre subfamilias**.

## Benchmark M13

Datos: MEROPS M13, 298 sitios; 206 completos P4–P4′.

| Fold | n pos | ROC-AUC | PR-AUC |
|---|---:|---:|---:|
| 1 | 51 | 0,697 | 0,189 |
| 2 | 33 | 0,625 | 0,146 |
| 3 | 35 | 0,663 | 0,174 |
| 4 | 50 | 0,603 | 0,197 |
| 5 | 37 | 0,695 | 0,216 |

LFO por familia: M13.001 0,634; M13.002 0,697; M13.003 0,568;
M13.004 0,568; M13.008 0,810; M13.009 0,806; M13.011 **0,481**;
M13.012 0,916; M13.014 0,773.

Lectura: M13 es **limited**; M13.011 no generaliza. No es `ready`.

## Benchmark S1

Datos: MEROPS S1, subconjunto de 40 miembros con sustratos; **3302 sitios**
P2–P2′. No es todo S1; es un subconjunto con datos.

| Fold | n pos | ROC-AUC | PR-AUC |
|---|---:|---:|---:|
| 1 | 660 | 0,836 | 0,429 |
| 2 | 660 | 0,769 | 0,318 |
| 3 | 661 | 0,820 | 0,383 |
| 4 | 661 | 0,831 | 0,392 |
| 5 | 660 | 0,813 | 0,345 |

LFO por familia: S01.001 0,575; S01.010 0,539; S01.047 0,808; S01.021 0,824.
Lectura: S1 `limited`; hay subfamilias que no generalizan. No es `ready`.

## M20 C-terminal

M20 son carboxipeptidasas; **no se modelan con P4–P4′**. El adaptador usa
P2–P1–P1′ del extremo C:

- 78 sitios M20, 12 familias.
- Modelo: `data/reference/merops_m20_cterm_model.json`.
- Escaneo: últimos 3 residuos de cada proteína.
- Orientación P1=penúltimo, P1′=terminal; **pendiente de validación**.

| Fold | n pos | ROC-AUC | PR-AUC |
|---|---:|---:|---:|
| 1 | 15 | 0,764 | 0,838 |
| 2 | 18 | 0,687 | 0,710 |
| 3 | 16 | 0,520 | 0,596 |
| 4 | 14 | 0,753 | 0,725 |
| 5 | 15 | 0,687 | 0,705 |

LFO: M20.003 0,521; M20.010 **0,369**; M20.013 0,781.

Es **`limited`**, con n pequeño y orientación P1/P1′ pendiente de validación.
No se presenta como P4–P4′ ni como `ready`.

## Small molecule

- EC → Rhea → sustratos ChEBI → SMILES.
- Compatibilidad heurística con el pocket: hidrofobicidad, carga y tamaño.
- No hace docking ni afirma reacción.
- Benchmark: **cobertura de lookup** por clase EC, no accuracy.

Cobertura local: 6.244 ECs; la mayoría de clases 1/2/3.1/3.5 tienen reacción,
sustrato y SMILES. Es una capa de recuperación, no un predictor.

## Contrato de salida

Todas las rutas implementadas escriben:

```text
result.json       estado, adaptador, benchmark, experimental, warnings
hypotheses.tsv    accession, pocket_rank, adapter, substrate_type,
                  substrate_id, evidence, score, tier, source
```

Las rutas bloqueadas escriben `result.json` con `status=blocked`,
`blocked_reason` y `hypotheses.tsv` vacío.

## Salida

```text
substrate_search/<acc>_p<rank>/
  card.json
  substrate_search_summary.json
  substrate_scan/... (141/142)
```

## Nombres

- Motor visible: **Sustratos candidatos**.
- Adaptador: **Sustratos candidatos de proteasas**.
- Subadaptador actual: **M16**.
- No usar “descubrir cualquier sustrato”.

## Límite

M16, M13, S1, M20-C-terminal y small_molecule están implementados. Los demás adaptadores requieren modelo,
universo de sustrato y benchmark propios.

---

_Última modificación: 2026-11-29._
