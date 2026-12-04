# Cruce pocket × residuos catalíticos (y el estado de alostería)

> **Pregunta:** ¿los pockets del proyecto son sitios alostéricos o tienen
> capacidad enzimática?
>
> **Respuesta corta:** la capacidad enzimática se puede cruzar y ya está cruzada
> a nivel de pocket: **386 de 12.371 pockets (3,12 %) contienen al menos un
> residuo catalítico de plantilla M-CSA** (209 con solapamiento fuerte). La
> alostería **no** se puede asignar: no hay predictor de sitio alostérico en el
> pipeline y las aproximaciones intentadas dieron resultado negativo.

Implementación: `scripts/sigma/117_pocket_catalytic_cross.py`
Pruebas: `tests/test_pocket_catalytic_cross.py` (13 passed)

---

## 1. Qué se cruzó

| Pieza | Fuente | Qué aporta |
|---|---|---|
| Pockets | `data/sigma/structures/pocket_candidates_enriched.tsv` | 12.371 pockets P2Rank, 2.187 estructuras |
| Residuos catalíticos | `data/sigma/structures/pocket_enzymm/enzymm.tsv` | barrido EnzyMM 0.5.0 / PyJess 0.10.1 sobre 2.436 PDB, plantillas M-CSA |
| Tipo de cavidad | `webapp/pocket_type_rules.classify_pocket` | `catalytic` / `unknown` |

El barrido EnzyMM se ejecutó sobre los 2.436 PDB locales
(`data/sigma/structures/pdb/`). **314 estructuras** tienen al menos un hit de
plantilla; el resto se barrió sin plantilla M-CSA (`no_hits`).

```bash
.venv/bin/enzymm -l data/sigma/structures/pocket_enzymm/query_pdbs.list \
  -o data/sigma/structures/pocket_enzymm/enzymm.tsv -j 6
python scripts/sigma/117_pocket_catalytic_cross.py
```

> El barrido se hizo sobre `data/sigma/structures/pdb/`, el archivo que usan las
> tablas de pockets (verificado: 100 % de residuos presentes y 0 discrepancias de
> nombre). **No** se reutilizaron las cachés antiguas de FIVE_FILTERS, que
> apuntan a copias en `/tmp`: mezclar versiones de PDB produciría residuos que no
> corresponden. Por eso algunos hits de cachés antiguas no reaparecen aquí; el
> cruce es autoconsistente dentro de este barrido.

---

## 2. Cómo se cruza

1. `matched_residues` de EnzyMM viene como `HIS_A_202,ASP_A_48,...`
   (`resname_cadena_número`). Se normaliza a `(cadena, número)`.
2. Los residuos del pocket P2Rank vienen como `A_202 A_48 ...`
   (`cadena_número`). Se normaliza igual.
3. El solapamiento es la **intersección exacta** de pares `(cadena, número)`.
   No hay alineamiento: se asume que EnzyMM, P2Rank y el PDB comparten
   numeración.
4. Por cada hit que toca el pocket se atribuyen su EC y su plantilla. El pocket
   es `catalytic` si la intersección no es vacía.
5. `evidence_strength` (heurística, **no calibrada**):
   - `strong`: ≥3 residuos y `predicted_correct=True`;
   - `medium`: ≥2 residuos, o ≥3 sin `predicted_correct`;
   - `weak`: 1 residuo.

### Control de numeración

Se validó el supuesto en dos niveles:

1. **Los 12.371 pockets**: todos sus residuos `(cadena, número)` existen como
   `ATOM` en el PDB local. 0 pockets con residuos ausentes.
2. **Los 1.061 residuos solapados**: el nombre de residuo que reporta EnzyMM
   coincide con el del PDB en **los 1.061** (0 discrepancias).

Caso `O32133` (*B. subtilis* YunD, "uncharacterized metallophosphoesterase"):

```text
matched EnzyMM:  HIS_A_14, ASP_A_48, ASN_A_81, HIS_A_202   (3.1.3.x, rmsd 0.18-0.40)
PDB O32133.pdb:  A14 HIS · A48 ASP · A81 ASN · A202 HIS
```

Los nombres de residuo coinciden en las cuatro posiciones: el cruce no está
desplazado. Además el EC de la plantilla (fosfodiesterasa) coincide con la
anotación de la proteína.

---

## 3. Resultados

| Clase | Pockets | % |
|---|---:|---:|
| `catalytic` (solapa M-CSA) | **386** | 3,12 % |
| `unknown` (sin solapamiento) | 11.985 | 96,88 % |

| Fuerza | Pockets |
|---|---:|
| strong | 209 |
| medium | 84 |
| weak | 93 |

| Tier | Pockets catalíticos |
|---|---:|
| A | 275 |
| B | 88 |
| C | 23 |

- Estructuras barridas: 2.436 · con hit: 314 · pockets en estructuras con hit: 2.020.
- Pockets con ligando (nivel proteína): 147 → **22 catalíticos**.
- Solapamiento máximo: 8 residuos; media global 0,086 residuos/pocket.
- EC más frecuentes en pockets catalíticos: `1.1.1.1` (58), `1.1.1.36` (44),
  `1.1.1.30` (42), `1.1.1.252` (39), `1.3.1.-` (39).

### Ejemplos con control biológico

| Accesión | Descripción | Pocket | Solape | EC | Fuerza |
|---|---|---:|---:|---|---|
| O32133 | metallophosphoesterase YunD | 1 | 4/26 | 3.1.3.16;3.1.3.2;3.1.3.5;3.6.1.45 | strong |
| O25685 | metallophosphoesterase HP_1044 | 1 | 6/46 | 3.1.3.16;3.1.3.2;3.1.3.5;3.6.1.45 | strong |
| Q5HNJ7 | peptidasa SERP1271 | 1 | 8/18 | 3.4.11.18;3.4.11.9;3.4.13.9 | strong |
| P0AAW3 | YbhP *E. coli* | 1 | 6/19 | 3.1.11.2;3.1.21.1;4.2.99.18 | strong |

En los cuatro el pocket top-1 es el que solapa la plantilla: la señal no está
repartida al azar entre los pockets de la estructura.

---

## 4. Qué **no** dice este cruce

1. **No confirma reacción, sustrato ni función.** Es un solapamiento con una
   plantilla geométrica de residuos catalíticos.
2. **Un residuo compartido puede ser coincidencia.** His/Asp/Cys abundan;
   `weak` (93 pockets) es exactamente eso: un solo residuo.
3. **`no_hits` no significa "no es enzima".** EnzyMM solo cubre familias con
   plantilla en M-CSA (10.351 pockets en estructuras sin plantilla).
4. **El ligando es a nivel de proteína.** Un pocket catalítico con ligando
   AlphaFill no implica que ese ligando esté en ese pocket.
5. **No evalúa alostería.** Ver sección 5.

---

## 5. Alostería: no hay evidencia que cruzar

No existe etiqueta de sitio alostérico en el proyecto:

| Pieza | Estado | Consecuencia |
|---|---|---|
| AlloSite / AlloPred / ALLO | `cataloged`, no instalados (`webapp/external_services.py`) | no se ejecutan |
| `pocket_patch.json` (ANM bisagra) | 7 TFs, **1** con `pasa=true` (FrmR) | deformación del parche, no predicción de sitio |
| `pocket_specificity.json` | 13 casos, top-1 0,31 vs 0,25 azar | no separa el pocket correcto |
| Dirección/magnitud del efector | cerrada en v1.0 (`docs/ALOSTERIA_V1_CIERRE.md`) | 1/6 y 2/6 signos correctos |
| Gating de cavidad | control positivo inválido | descartado |

Por tanto: **0 pockets llevan etiqueta alostérica**, y ningún cruce de los
datos actuales puede producirla. Un pocket `catalytic` puede ser además
alostérico; esta tabla no lo demuestra ni lo descarta.

Para reabrir esa parte haría falta, en orden de coste: (a) AlloSite/AlloPred
sobre las estructuras ya presentes; (b) validar contra sitios alostéricos
curados (ASBench/ASD); (c) solo entonces un clasificador multi-evidencia.

---

## 6. Salidas

```text
data/sigma/structures/pocket_catalytic_cross.tsv          # 12.371 filas (una por pocket)
data/sigma/structures/pocket_catalytic_candidates.tsv     # 386 catalíticos, ordenados
data/sigma/structures/pocket_catalytic_cross_summary.json
data/sigma/structures/pocket_catalytic_cross_report.md
data/sigma/structures/pocket_enzymm/enzymm.tsv            # barrido EnzyMM (2.436 PDB)
```

Columnas clave: `n_pocket_residues` y `residues` (lista completa del pocket,
necesaria para cruces geométricos posteriores), `catalytic_overlap`,
`overlap_frac`, `catalytic_residues`, `catalytic_ecs`, `catalytic_templates`,
`best_rmsd`, `predicted_correct`, `pocket_type`, `evidence_strength`,
`type_confidence`, `enzymm_status`, `local_class`, `ligand`.

---

## 7. Reglas de consumo

- Filtrar por `catalytic_overlap >= 3` para revisión seria; `weak` es ruido
  probable.
- No usar `pocket_type=catalytic` como EC de la proteína: el EC de la proteína
  sigue viniendo de F2/UniProt.
- `type_confidence` es confianza del **tipo**, no de la función.
- Conservar `catalytic_templates` y `best_rmsd` como procedencia.
- Cruzar con `local_class`: un solapamiento en `low` pLDDT local no es
  interpretable (regla ya usada en `docs/STRUCTURAL_PIPELINE_STATUS.md`).

---

## 8. Capa siguiente: alostería

`docs/POCKET_ALLOSTERIC.md` documenta el prior alostérico (PASSer y AlloPred
local) y `scripts/sigma/120_allosteric_consensus.py` cruza ambos métodos. Un
pocket `catalytic` puede ser además alostérico; este cruce no lo evalúa.

---

_Última modificación: 2026-11-27._
