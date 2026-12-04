# Pockets en K-12: estado real

> **Última modificación:** 2026-11-29
> **Pregunta:** ¿se corrió la herramienta de pockets sobre las proteínas de K-12?

## Respuesta

**No sobre todo el proteoma.** El catálogo de pockets no incluía K-12.

Antes:

```text
data/structures/afdb/subtilis     154
data/structures/afdb/paeruginosa  401
data/sigma/structures/            2.187 estructuras / 343 genomas del proyecto
K-12                              0 estructuras en el catálogo
```

Por eso `effector_structure` en K-12 daba:

```text
298 TF
298 not_checked
```

No era ausencia de bolsillos: era ausencia de estructuras/pockets de K-12.

## Lo que sí se corrió ahora

Se obtuvieron 7 modelos AlphaFold DB v6 de TFs de K-12:

```text
P03023  LacI
P0A9B1  Fur
P0A9E7  FNR
P00579  RpoD
P13445  RpoS
P0ACK0  CRP
A7ZVT5  TrpR
```

Se ejecutó `pockets` (P2Rank + fpocket):

```text
estructuras: 7
P2Rank pockets: 20
fpocket pockets: 164
```

Detalle P2Rank por accesión:

```text
P00579  4
P03023  2
P0A9B1  3
P0A9E7  6
P0ACK0  3
P13445  2
A7ZVT5  0
```

Salida:

```text
results/pockets_k12/pockets/pockets.tsv
results/pockets_k12/pockets/pockets_summary.json
```

## Lo que NO está hecho

- No se corrieron las ~4.500 proteínas de K-12.
- Esos 7 modelos no están integrados en el catálogo
  `data/sigma/structures/`.
- `effector_structure` sigue sin leerlos.
- No hay predicción de metal curado para esos pockets.
- Por tanto, `effector_structure` K-12 sigue en `not_checked`.

## Para completar K-12

1. Descargar/plegar el proteoma completo.
2. Correr P2Rank/fpocket sobre todas las estructuras.
3. Generar `pocket_candidates_enriched`.
4. Cruzar identidad estructura↔UniProt.
5. Ejecutar metal/BioMetAll/LMetalSite/AlphaFill.
6. Integrar en el catálogo.
7. Recién entonces `effector_structure` puede usarlos.

## Regla

```text
pocket geométrico ≠ metal unido
estructura AFDB ≠ estructura experimental
no hay estructuras K-12 en catálogo ≠ no hay pockets en K-12
```
