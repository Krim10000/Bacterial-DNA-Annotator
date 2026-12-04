# Procedencia y confianza

## Regla

Cada dato debe declarar:

```text
¿viene de base de datos?
¿viene de predicción?
¿qué herramienta?
¿con qué confianza?
```

## Columnas

### db_evidence_sources

Fuentes oficiales o curadas:

```text
UniProt
RefSeq
PDB
Pfam
M-CSA
```

### predicted_evidence_sources

Herramientas computacionales:

```text
ESMFold
Foldseek
P2Rank
EnzyMM/M-CSA
AlphaFill
docking
```

### provenance_class

```text
database
prediction
mixed
unknown
```

### structure_origin

```text
AFDB
ESMFold
PDB_experimental
none
```

### structure_confidence

| valor | criterio |
|---|---|
| high | pLDDT ≥0,80 y pTM ≥0,70 |
| medium | pLDDT ≥0,70 y pTM ≥0,50 |
| low | por debajo |
| unknown | sin dato |

### annotation_confidence

| valor | criterio |
|---|---|
| high | función curada y experimental |
| medium | homología fuerte + dominio |
| low | uncharacterized / homología remota |
| unknown | sin anotación |

### overall_confidence

| valor | criterio |
|---|---|
| high | estructura high + ≥2 evidencias predichas + contexto |
| medium | estructura high/medium + ≥1 evidencia |
| low | estructura low o evidencia única |
| unknown | sin datos |

### confidence_rationale

Texto corto:

```text
pLDDT 0,87; pTM 0,95; P2Rank 23; M-CSA 5; sin datos experimentales.
```

## Aviso

```text
La estructura es un modelo computacional, no una estructura experimental.
Las herramientas predicen, no confirman función.
```

## O07609

| campo | valor |
|---|---|
| db_evidence_sources | UniProt;RefSeq |
| predicted_evidence_sources | ESMFold;Foldseek;P2Rank;EnzyMM/M-CSA |
| provenance_class | mixed |
| structure_origin | ESMFold |
| structure_confidence | high |
| annotation_confidence | low |
| overall_confidence | medium |
| confidence_rationale | pLDDT 0,866; pTM 0,954; P2Rank 23; M-CSA 5; sin datos experimentales. |

## Regla final

> **El usuario debe poder ver qué es dato oficial, qué es predicción y qué confianza tiene cada cosa.**

---

_Última modificación: 2026-11-26._
