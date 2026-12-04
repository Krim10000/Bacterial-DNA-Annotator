# Criterio de identidad estructura ↔ secuencia ↔ UniProt (v1)

> **Fecha:** 2026-11-27. **Versión del criterio:** `identity_v1_2026-11-27`.
> **Implementación:** `scripts/sigma/125_structure_identity.py`.
> **Salida nueva:** `data/sigma/structures/structure_identity.tsv` +
> `structure_identity_summary.json`.
>
> **Regla de oro:** esta capa **no borra, no renombra y no sobrescribe** nada.
> Añade dos claves y permisos de join; las tablas anteriores siguen existiendo y
> siguen siendo válidas por estructura.

---

## 1. Qué se asumía antes

El catálogo (`kaggler_catalog.tsv`) asigna a cada PDB una accesión UniProt, y el
código posterior asumía:

```text
residuo 14 del PDB  ==  posición 14 de la proteína UniProt
```

Ese supuesto está escrito en `docs/POCKET_DICTIONARY.md` ("mapeo posicional") y
sostiene los cruces con UniProt, MetalPDB, BioLiP y features. **Es el supuesto
que falla.**

---

## 2. Qué se encontró

### 2.1 La estructura sí es correcta para la secuencia que se plegó

Los sets de Kaggler (`AUTO_20MIN_SETS/AUTO_20MIN/set_*.tsv`) traen la secuencia
que se plegó (`sequence`) junto a `uniprot`, `genome`, `protein_id` y `length`.
Comparando el PDB con esa secuencia:

| Comprobación | Resultado |
|---|---|
| Estructuras con secuencia Kaggler local | 1.658 de 2.187 |
| PDB == secuencia Kaggler (exacta) | **1.658 / 1.658** |
| `origin` del catálogo | `self_folded_kaggle` en **2.436/2.436** |
| PDB != secuencia Kaggler | **0** |

Ejemplos (secuencia completa, no solo longitud):

```text
A0A059WYP6  PDB 406 aa == Kaggler 406 aa   (UniProt 388 aa, identidad 0,204)
O32133      PDB 460 aa == Kaggler 460 aa   (UniProt 462 aa, identidad 0,413)
P77539      PDB 358 aa == Kaggler 358 aa   (UniProt 358 aa, identidad 0,955)
```

### 2.2 La accesión es una anotación por homología

El PDB es el modelo del **ORF genómico** (`protein_id`); la columna `uniprot` es
el **homólogo anotado**. Por eso la identidad PDB↔UniProt es baja:

| Métrica | Valor |
|---|---:|
| Identidad mediana PDB↔UniProt | 0,337 |
| ≥ 0,95 | 12 |
| ≥ 0,90 | 49 |
| ≥ 0,70 | 198 |
| ≥ 0,50 | 490 |
| Longitud PDB == UniProt | 151 (6,9 %) |
| Diferencia de longitud mediana | 13 aa |

No es un offset: **todos** los modelos empiezan en el residuo 1. Es un problema
de identidad, no de numeración.

---

## 3. El criterio nuevo

### 3.1 Dos claves, no una

| Clave | Qué identifica | Uso |
|---|---|---|
| `sequence_id` (= `protein_id`) | la secuencia realmente modelada (ORF) | identidad de la estructura, pockets, predicciones |
| `accession` (= `uniprot`) | el homólogo anotado | anotación funcional **con identidad**; nunca posición directa |

### 3.2 Clases y permisos

| Clase | Condición | Join posicional | Transferencia por homología | Join curado |
|---|---|---|---|---|
| `positional` | identidad ≥ 0,95 **y** cobertura ≥ 0,90 | **sí** | no hace falta | **sí** |
| `homology` | identidad ≥ 0,30 **y** cobertura ≥ 0,50 | no | **sí, marcada `predicted`** | no |
| `none` | identidad < 0,30 o cobertura < 0,50 | no | no | no |
| `mismatch` | PDB ≠ secuencia Kaggler | no | no | no |
| `unknown` | falta identidad | no | no | no |

Definiciones:

- `identity`: identidad del alineamiento global PDB↔UniProt (bloques exactos,
  método `difflib`; es una **cota inferior**).
- `coverage`: `n_mapped / uniprot_len`; fracción de la proteína UniProt cubierta
  por el alineamiento.
- `kaggler_exact`: PDB == secuencia Kaggler, cuando está disponible.

### 3.3 Por qué estos umbrales

- **0,95 / 0,90** para posición: por debajo, un residuo del PDB puede
  corresponder a otra posición de UniProt; un join posicional sería una
  invención. Es el mismo orden de exigencia que un mapeo PDB↔UniProt por SIFTS.
- **0,30 / 0,50** para homología: permite transferir anotación **solo** como
  hipótesis (`predicted`), nunca como curado. Por debajo, ni eso.
- Los umbrales son deliberadamente conservadores; un remapeo con
  DIAMOND/MMseqs puede subir la identidad real y mover casos de `homology` a
  `positional` en una versión v2 del criterio (nuevo archivo, no se sobrescribe
  v1).

---

## 4. Resultado sobre el set actual

`structure_identity.tsv` (2.187 estructuras con pocket):

| Clase | n | % |
|---|---:|---:|
| `positional` | **10** | 0,46 % |
| `homology` | **463** | 21,2 % |
| `none` | **1.714** | 78,4 % |
| `mismatch` | 0 | 0 % |
| `unknown` | 0 | 0 % |

- 1.658 tienen secuencia Kaggler local y **todas** coinciden exactamente.
- 529 no tienen la secuencia Kaggler en los sets locales: su `kaggler_exact`
  queda vacío; se clasifican por identidad/cobertura frente a UniProt.
- Los 10 `positional`: O51073, P0ADU9, P26834, P39357, P64543, P77539, Q5KWV8,
  Q6APL9, Q7U6V8, Q8XIK5. Dos de ellos (Q6APL9, Q8XIK5) no tienen secuencia
  Kaggler local, pero su identidad/cobertura las hace posicionales.
- `P0C0K2` (identidad 0,976) y `P15893` (0,955) tienen identidad alta pero
  cobertura 0,17–0,19: solo un fragmento alinea, así que quedan `none`. **La
  identidad sola no basta; la cobertura es la que evita un join posicional
  falso.**

---

## 5. Qué significa para cada capa existente

| Artefacto | Estado tras el criterio |
|---|---|
| `pocket_catalytic_cross.tsv` | **Válido por estructura**: EnzyMM usa el PDB, no UniProt. La accesión es una etiqueta de homología. |
| `pocket_allosteric_prior.tsv` (PASSer) | **Válido por estructura**: PASSer usa el PDB. |
| `pocket_allosteric_allopred.tsv` (AlloPred) | **Válido por estructura**: AlloPred usa el PDB. |
| `allosteric_consensus.tsv` | **Válido por estructura**; la identidad de la proteína es la del ORF. |
| `pocket_metal_curated.tsv` | **Solo `P77539` es join posicional válido**. Los demás ceros son dato faltante, no negativos. Se conserva la tabla con esta advertencia. |
| `metal_reference.tsv` | **Datos válidos**; su uso posicional queda limitado a `positional`. |
| `local_uniprot_map.tsv` | **Se conserva** como fuente de identidad; no se sobrescribe. |

Nada se borra: la tabla nueva es un **overlay** que los consumidores deben
unir por `accession`. Las conclusiones anteriores se leen con la etiqueta
"estructura del ORF X, anotada por homología como UniProt Y".

---

## 6. Cómo se usa en el pipeline v2

```python
import csv

def yes(value):
    return str(value).strip().lower() in ("true", "1", "yes")

with open("data/sigma/structures/structure_identity.tsv") as fh:
    ident = {r["accession"]: r for r in csv.DictReader(fh, delimiter="\t")}

if yes(ident[acc]["curated_join_allowed"]):
    usar MetalPDB/BioLiP/UniProt posicional
elif yes(ident[acc]["homology_transfer_allowed"]):
    transferir por alineamiento, evidence_level="predicted"
else:
    solo métodos estructurales (BioMetAll, P2Rank, fpocket, PASSer, AlloPred)
```

Reglas:

1. **Ningún join posicional** si `positional_join_allowed=False`.
2. **Ninguna evidencia curada** se etiqueta `tier A` si la identidad no es
   posicional.
3. La transferencia por homología siempre lleva `evidence_level=predicted` y la
   identidad en `notes`.
4. El `evidence_tier` de `docs/POCKET_PIPELINE_V2.md` se calcula **después** de
   este filtro.

---

## 7. Qué NO cambia

- No se borran estructuras, pockets, tablas ni docs.
- No se renombran accesiones.
- No se re-plegaron proteínas.
- No se declaran negativos los cruces vacíos: se marcan como `not_usable` o
  `unknown` según la clase.
- No se usa la GPU.

---

## 8. Siguiente paso (v2 del criterio)

1. Remapear las 2.187 secuencias de ORF contra UniProt/RefSeq con
   DIAMOND/MMseqs (CPU). Esto dará una identidad de alineamiento real, no la
   cota inferior de `difflib`.
2. Si el mejor hit tiene identidad alta y el ORF no tiene UniProt propio,
   decidir si el target es el ORF o el homólogo.
3. Para los que necesiten anotación posicional UniProt: descargar el modelo
   AFDB del UniProt correcto (sin GPU) o re-plegar solo ese subconjunto.
4. Escribir `structure_identity_v2.tsv` con `criterion_version=identity_v2_*`;
   **no sobrescribir v1**.

---

## 9. Reproducir

```bash
python scripts/sigma/125_structure_identity.py --selftest
python scripts/sigma/125_structure_identity.py
cat data/sigma/structures/structure_identity_summary.json
```

El script solo escribe `structure_identity.tsv` y su JSON; no toca tablas
existentes.

---

_Última modificación: 2026-11-27._
