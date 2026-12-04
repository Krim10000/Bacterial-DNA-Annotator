# v4 — etiquetas iniciales de tipo de pocket

Script:

```text
scripts/structure/30_pocket_type_labels.py
```

Fuente:

```text
EnzyMM matched_residues
P2Rank pockets
pocket_type_rules
```

## Resultado

```text
pockets P2Rank: 938
catalytic_candidate: 59
unknown: 879
```

De los 59:

```text
52 en enzimas
7 en negativos
45 PDBs distintos
```

## Interpretación

`catalytic_candidate` significa:

> el pocket P2Rank solapa residuos que EnzyMM alineó a una plantilla M-CSA.

No significa:

- que la enzima sea correcta;
- que el sitio sea catalítico;
- que la plantilla sea de la misma EC;
- que el negativo no tenga un sitio parecido.

Los 7 negativos con candidato catalítico son falsos positivos geométricos/plantilla,
no validación.

## Límite actual

- No hay etiquetas `dna_binding`.
- No hay etiquetas `effector`.
- No hay etiquetas `interface`.
- M-CSA solo cubre 34/100 EC exactas.
- EnzyMM solo tiene hit en 47/200 PDBs.

## Uso

- priorizar pockets para revisión;
- features para el futuro modelo de tipo;
- no usar como gold de calibración.

## Próximo

1. Añadir contactos ADN para PDB con ADN.
2. Añadir ligandos/efectores de `data/allostery`.
3. Añadir residuos de represores del otro agente.
4. Entrenar/evaluar solo cuando haya etiquetas positivas y negativas de cada tipo.

## Auditoría de los 59 catalíticos

```text
52 en enzimas: 48 AFDB + 4 PDB
 7 en negativos: 4 PDBs
```

Negativos con candidato catalítico:

```text
A0A0H2ZI93.pdb: 3 pockets
A0A0H2UMY0.pdb: 2 pockets
A0A2Z4HQ03.pdb: 1 pocket (score 36,49)
A0A0D5YL73.pdb: 1 pocket
```

Son falsos positivos geométricos/plantilla; no validación.

## ADN

Solo `10BE.pdb` tiene ácidos nucleicos, y son ARN (A/C/G/U), no ADN.
Los otros 7 PDB no tienen ADN.

No hay etiquetas `dna_binding` en v4.

---

_Última modificación: 2026-11-27._
