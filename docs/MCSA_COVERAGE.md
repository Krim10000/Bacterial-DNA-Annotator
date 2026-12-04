> **RETRACTADO:** el benchmark 30+30 no es válido; los "no enzima" eran ORFs de 32–61 aa, no sigma. Ver `CALIBRATION_RETRACTION.md`. La cobertura de positivos sigue siendo informativa, pero no calibra.

# Cobertura M-CSA / EnzyMM — benchmark 30+30

Fecha: 2026-11-26
Alcance: medición de cobertura sobre una corrida existente. **No se ejecutó EnzyMM ni se descargaron plantillas.**

## Entradas

- `data/benchmark/structural_filters/labels30.tsv` (30 enzimas, 30 no enzimas)
- `data/benchmark/structural_filters/filters30.tsv` (`f2_enzymm`)
- `data/benchmark/structural_filters/run30/enzymm/enzymm.tsv` (EnzyMM 0.5.0 / PyJess 0.10.1)
- `data/benchmark/structural_filters/run30/enzymm/query_pdbs.list` (60 PDB)

Salida: `data/benchmark/structural_filters/mcsa_coverage.tsv`.

## Definiciones

- **hit EnzyMM**: el PDB aparece al menos una vez como `query_id` en `enzymm.tsv` (≥1 plantilla M-CSA compatible).
- **no_template**: el PDB fue consultado pero no aparece en `enzymm.tsv`; no hay plantilla M-CSA compatible con su geometría catalítica.
- **f2_enzymm**: valor del filtro F2 en `filters30.tsv`. En esta corrida coincide con `hit` en **60/60** PDB, así que no hay dos definiciones distintas de F2.
- **predicted_correct**: las 32 filas de hit tienen `predicted_correct=True`; no hay una variante "estricta" que cambie el conteo.

Un hit es una **hipótesis geométrica de plantilla**, no una función confirmada.

## Resultados globales

| clase | n | con hit | sin hit | cobertura |
|---|---:|---:|---:|---:|
| enzima (label=1) | 30 | 5 | 25 | **16,7 %** |
| no enzima (label=0) | 30 | 2 | 28 | 6,7 % (tasa de hit, no cobertura) |
| total | 60 | 7 | 53 | — |

- Positivos con hit: **5/30**.
- Positivos sin hit: **25/30**.
- Negativos con hit: **2/30**.
- Negativos sin hit: **28/30**.
- `no_template`: **53/60 (88,3 %)**; 25 positivos y 28 negativos.
- Precisión de F2: 5/7 = 71,4 %; recall = cobertura = 16,7 %; F1 ≈ 0,270.
- Especificidad aparente: 28/30 = 93,3 %.

La cobertura de M-CSA en este piloto es **baja**: F2 no ve 25 de 30 enzimas.

## PDB con hit

| PDB | clase | hits | mejor plantilla | M-CSA | EC | RMSD (Å) | residuos del mejor match |
|---|---|---|---:|---|---|---:|---|
| 10AX | enzima | 3 | 4gh1 | 881 | 2.4.2.29 | 0,242 | Cys |
| 10BV | enzima | 12 | 1vz3 | 901 | 3.4.21.26 | 0,184 | Ser-His-Asp |
| 10DJ | enzima | 2 | 3tm0 | 640 | 2.7.1.95 | 0,384 | Asn/Asp/Asp |
| 10EI | enzima | 8 | 1f8d | 828 | 3.2.1.18 | 0,143 | Glu/Tyr/Arg |
| 10EM | enzima | 4 | 1f8d | 828 | 3.2.1.18 | 0,152 | Glu/Tyr/Arg |
| C0H3Q2 | **no enzima** | 2 | 3rfa | 938 | 2.1.1.192 | 0,241 | Cys (además 4gep/398/1.8.1.2, RMSD 0,612) |
| O32110 | **no enzima** | 1 | 4xb6 | 949 | 4.7.1.1 | 0,667 | Cys4 |

"Mejor" = menor RMSD entre las filas del PDB.

## Positivos sin hit (25)

Enzimas que M-CSA **no cubre** con la librería actual:

| pdb | pdb | pdb | pdb | pdb |
|---|---|---|---|---|
| 101M | 102L | 102M | 103L | 103M |
| 104L | 104M | 105M | 106M | 107L |
| 107M | 108L | 108M | 109L | 109M |
| 10AF | 10BE | 10BW | 10BY | 10BZ |
| 10DC | 10DT | 10EO | 10EP | 10EQ |

Todos están en `no_template`. No se interpretan como no enzimas.

## Negativos con hit (2)

| PDB | plantilla | M-CSA | EC | RMSD (Å) | lectura |
|---|---|---|---:|---:|---|
| C0H3Q2 | 3rfa (y 4gep) | 938 (y 398) | 2.1.1.192 (y 1.8.1.2) | 0,241 (0,612) | falso positivo geométrico probable: sigma factor con motivo Cys; el match es solo de Cys |
| O32110 | 4xb6 | 949 | 4.7.1.1 | 0,667 | falso positivo geométrico probable: sigma factor con motivo Cys4 |

Ambos son sigma factors con motivos ricos en cisteína y las plantillas matcheadas son motivos Cys/metálicos. El RMSD bajo **no** implica función compartida.

## `no_template` no es negativo

`no_template` significa "M-CSA no tiene una plantilla compatible con esta geometría", no "esta proteína no es enzima". Puede deberse a:

- familia ausente o poco representada en M-CSA;
- divergencia estructural del sitio catalítico;
- constructo/truncamiento (p. ej. 10DT es un constructo Fgr sin dominio catalítico completo);
- cofactor o metal ausente en el modelo;
- alcance de una sola cadena;
- umbrales geométricos de EnzyMM.

Regla operativa: **`no_template` = "no cubierto / sin resolver"**, nunca `label=0` ni evidencia de ausencia. En un score de candidatos debe aportar 0 evidencia, no evidencia negativa.

## Recomendaciones

1. Usar F2 solo como **evidencia positiva** (precisión 71 % en este set). No usarlo como filtro de exclusión ni para declarar no-enzima.
2. Reportar `no_template` como "sin cobertura M-CSA", no como "sin función".
3. No priorizar solo con F2: pierde 25/30 enzimas. Combinar con F3/P2Rank (recall 96,7 % en este mismo set) y F1.
4. Tratar los hits en negativos (C0H3Q2, O32110) como FP geométricos de motivos Cys; antes de promover un hit, exigir coherencia de EC, `completeness` y revisión manual.
5. No prometer cobertura total: M-CSA es una librería finita y este piloto ya muestra 83 % de enzimas no cubiertas.
6. Si se necesita más cobertura, ampliar el catálogo de plantillas o mapear por UniProt/EC además de geometría; validar antes de cambiar umbrales.
7. Replicar en un benchmark estratificado (≥100+100, negativos con motivos Cys/Zn) antes de generalizar.

## Limitaciones

- Piloto 30+30 retractado; los negativos eran ORFs pequeños, no sigma; no representan transportadores, reguladores, ribosomales ni membranas.
- Una cadena por PDB; F4/F5 no evaluados.
- No se aplicó umbral adicional de RMSD/e-value: `hit` = cualquier fila. Las 32 filas ya tienen `predicted_correct=True`.
- Los números provienen de una única corrida EnzyMM (0.5.0 / PyJess 0.10.1); no se re-ejecutó.
- El benchmark mide detección geométrica, no función, sustrato ni especificidad de reacción.

## Archivos

- `data/benchmark/structural_filters/mcsa_coverage.tsv` — tabla por PDB.
- `docs/MCSA_COVERAGE.md` — este informe.

---

_Última modificación: 2026-11-26._
