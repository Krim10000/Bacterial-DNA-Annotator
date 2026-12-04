# Pipeline de decisión para O07609

![Pipeline](O07609_PIPELINE_TB.png)

## Estado actual

| rama | resultado | estado |
|---|---|---|
| Genoma | 1 contig; 4,17 Mb; GC 72,75% | validado |
| Gen O07609 | GC 70,63%; similar al genoma | sin señal de isla atípica |
| Contaminación | no obvia; un solo contig | no descartada |
| HGT | 100% Pelodictyon; sintenía distinta | candidato fuerte |
| Familia | 80 homólogos / 48 genomas | definida |
| Copias | 26:1, 14:2, 6:3, 2:4 | baja/media |
| Árbol | 81 secuencias; 14 filos | Chlorobiota/Cyanobacteriota |
| Estructura | Rossmann/NAD(P) | compatible |
| Bolsillos | P1 15,3; P2 9,2 | P2 más conservado |
| Función | cofactor + sustrato | hipótesis |

## Rama 1: genoma y contaminación

Pregunta:

> ¿El gen está realmente en Rubrivirga o es un contaminante?

Evidencia:

- un solo contig;
- gen GC 70,63% vs genoma 72,75%;
- marcadores validados;
- no hay señal obvia de isla atípica.

Interpretación:

- **contaminación no obvia**;
- no se puede descartar sin reads/CheckM/ANI;
- si se confirma contaminación: retirar el gen y analizar el donante.

## Rama 2: HGT vs ortología

Pregunta:

> ¿100% de identidad con Pelodictyon es herencia vertical o transferencia?

Evidencia:

- 100% identidad con Pelodictyon;
- vecindad en Rubrivirga: HPPD/dioxigenasa/acetil-CoA;
- vecindad en Pelodictyon: glicosiltransferasa/NamZ/transportador/CpdR;
- **sintenía distinta**;
- el query cae dentro de Chlorobiota en el árbol.

Interpretación:

- **HGT candidato fuerte**;
- si la sintenía fuera igual: ortología vertical;
- HGT exige analizar donante/receptor, islas móviles y árbol de especies.

## Rama 3: familia y copias

Pregunta:

> ¿Está repetida o es rara?

Resultado:

- 80 homólogos en 48 genomas (≥30% id);
- 26 genomas con 1 copia;
- 14 con 2;
- 6 con 3;
- 2 con 4.

Interpretación:

- familia de **copia única/baja**, con duplicaciones locales;
- no es una expansión masiva;
- los filos dominantes son Cyanobacteriota y Chlorobiota.

## Rama 4: evolución

Pregunta:

> ¿El árbol sigue la taxonomía?

Resultado:

- clados claros de Cyanobacteriota y Chlorobiota;
- duplicaciones dentro de géneros;
- Rhodothermota polifilético;
- query dentro de Chlorobiota.

Interpretación:

- familia antigua y amplia;
- hay herencia vertical + duplicaciones + HGT;
- NJ es exploratorio, no árbol de especies.

## Rama 5: estructura y bolsillos

Pregunta:

> ¿Qué química sugiere la estructura?

Evidencia:

- fold Rossmann/NAD(P);
- Pocket 1: 15,3; glycine-rich; probable cofactor;
- Pocket 2: 9,2; más hidrofóbico; probable sustrato;
- conservación:
  - P1: G15 0,99; G18 0,90; R40 0,96;
  - P2: K139 0,95; P162 0,94; L165 0,84; R190 0,82.

Interpretación:

- **P2 más conservado** que P1;
- P1 compatible con NAD(P)/FAD;
- P2 candidato a sustrato;
- no confirma epimerasa ni flavina reductasa.

## Rama 6: función

Hipótesis:

> enzima soluble con cofactor, probable Rossmann/NAD(P), sustrato en P2.

No confirmado:

- reacción;
- sustrato;
- si es epimerasa;
- oligómero.

## Salidas

```text
genome_qc.tsv
synteny.tsv
family80_meta.tsv
family80_tree.nwk
family80_tree.png
phyla.png
copy_number.png
pockets.png
pocket_conservation.tsv
CASE_O07609.md
```

## Cómo seguir interpretando

| si... | entonces... |
|---|---|
| QC falla | contaminación; retirar |
| sintenía igual | ortología vertical |
| sintenía distinta + 100% | HGT |
| P2 conservado | sustrato |
| P1 conservado | cofactor |
| ambos conservados | enzima con cofactor y sustrato |
| ninguno conservado | familia divergente |
| actividad in vitro | candidato funcional |
| sin actividad | proteína huérfana |

## Grant

Este pipeline produce evidencia preliminar suficiente para un **piloto**:

1. QC y HGT;
2. familia y árbol;
3. estructura y bolsillos;
4. hipótesis enzimática;
5. plan experimental.

No suficiente para un grant grande hasta resolver contaminación/HGT y demostrar actividad.

## Regla

> **Cada rama produce una salida y una decisión. No se avanza a función sin resolver genoma, HGT y conservación de bolsillo.**

---

_Última modificación: 2026-11-26._
