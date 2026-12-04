# Lazos de control: casos, aprendizaje y otras especies

> **Última modificación:** 2026-11-29
> **Estado:** K-12 con 4 ciclos topológicos/incompletos; sin gold universal.

## 1. Los 7 casos de K-12

| Caso | TF | Efecto | Estado actual |
|---|---|---|---|
| lac | LacI | alolactosa | lazo físico O1/O2/O3; no ciclo metabólico |
| trp | TrpR | triptófano | `feedback_metabolic` topológico; signo desconocido |
| SOS | LexA | RecA*/ADN dañado | condición, no metabolito |
| Fur | Fur | Fe²⁺ | sensing de metal |
| CRP-glucosa | CRP | cAMP | `incomplete`: HPRT no produce cAMP |
| FNR-anaerobiosis | FNR | O₂/Fe-S | `redox_sensing`, falta condición→gen |
| Fur-regulón | Fur | Fe²⁺ | múltiples dianas |

## 2. Correcciones aplicadas al grafo

- `reaction→metabolite` desde Rhea **products**, no desde una tabla reducida.
- Fuente global de metabolito: cualquier gen del genoma, no solo el operón diana.
- Transporte/import cuando hay tabla; si no, `not_checked`.
- Tipos nuevos: `feedback_metabolic`, `sensing_transport`, `redox_sensing`,
  `sensing_environment`, `incomplete`.
- Un ciclo con estructura completa pero signo desconocido es
  `topological_candidate`, no `incomplete`.

## 3. Resultado K-12

```text
nodos:                9.647
aristas:             10.221
reaction→metabolite:   3.219
transport→metabolite:     44
ciclos simples:            3
feedback_metabolic:        1
sensing_transport:         1
redox_sensing:             1
incompletos:               1
```

Casos:

```text
TrpR
  TrpR → trpLEDCBA → TrpA/TrpB (4.2.1.20) → L-tryptophan → TrpR
  status = topological_candidate; signo = unknown

AraC
  AraC → araBAD → AraB (2.7.1.16)
  arabinosa entra por araFGH/araE
  status = incomplete; falta transporte/condición

FNR
  O₂ → FNR → ndh
  status = redox_sensing/incomplete; falta gen→condición

CRP
  CRP → hpt → HPRT (2.4.2.8)
  cAMP lo produce CyaA (4.6.1.1), no HPRT
  status = incomplete; el cierre no es en el operón hpt
```

## 4. Aprendizaje

1. **No todo efector lo produce el operón que regula.**
   `cAMP` viene de CyaA; `arabinosa` del transporte; `O₂` del entorno.
2. **Producto ≠ sustrato.**
   Rhea 2.7.1.16 produce ribulosa-5-P, no arabinosa.
3. **Rhea 2.4.2.8 no produce cAMP.**
   HPRT produce hipoxantina/PRPP.
4. **Rhea 4.1.3.27 no produce triptófano.**
   Antranilato sintasa produce antranilato; TrpA/TrpB (4.2.1.20) produce triptófano.
5. **Transporte/sensing no es feedback metabólico.**
   AraC y FNR requieren tipos distintos.
6. **Signo desconocido no invalida la topología.**
   Se conserva `sign_product=unknown` y se declara el faltante.
7. **La curaduría no es entrada del detector.**
   `CASES` no se usa; GT solo benchmark.

## 5. Otras especies para probar

### Bacillus subtilis

Datos locales:

```text
data/dbtbs/
data/regulation/subtilis/operons.tsv
data/regulation/subtilis/operon_genes.tsv
data/sigma/subtilis
```

Candidatos documentados:

| Lazo | Nodos | Qué probar |
|---|---|---|
| CcpA / catabolito | CcpA → serA / genes de carbono | activación/represión por glucosa |
| SinR / SinI | SinR → matriz; SinI antagoniza SinR | feedback de biofilm |
| Spo0A | Spo0A~P → spo0A / sinI | autoregulación/phosphorelay |
| PerR | PerR → mrgA etc. | sensing Fe/Mn/H₂O₂ |
| Fur | Fur → hierro | metal |

Referencia local: DBTBS. No hay `regulon.json` de B. subtilis; hay que construir
las aristas desde DBTBS/PRODORIC.

### Pseudomonas aeruginosa

Datos locales:

```text
data/regulation/paeruginosa/operons.tsv
data/regulation/paeruginosa/operon_genes.tsv
data/sigma/paeruginosa
```

Candidatos documentados:

| Lazo | Nodos | Qué probar |
|---|---|---|
| LasR/RhlR | LasR + C12-HSL → lasI/rhlR; RhlR + C4-HSL → rhlI | QS jerárquico |
| AlgU/AlgR/Vfr | AlgU → algR → Vfr → LasRI | switch mucoide |
| Anr | Anr → genes anaerobios | O₂ |
| Fur | Fur → hierro | metal |

Referencias:

- [AlgU/AlgR/Vfr y QS en P. aeruginosa](https://journals.plos.org/plosone/article/figure?id=10.1371/journal.pone.0096166.g006)
- [Red de regulación de P. aeruginosa, hubs LasR/Fur/Anr](http://www.scielo.br/j/mioc/a/QWMpkTDxXsHK6V79KDyvrPj/?lang=en)

No hay `regulon.json` de P. aeruginosa; hay que construirlo desde PRODORIC o
literatura.

### Otras especies con `regulon.json` local

Hay cientos de genomas con `regulon.json`; los de más aristas:

```text
GCF_019048105.1_ASM1904810v1   109
GCF_048565275.1_ASM4856527v1    79
ecoli_k12                       65
GCF_019048065.1_ASM1904806v1    59
GCF_028885455.1_ASM2888545v1    55
```

Se pueden probar ciclos topológicos, pero sin metabolismo/efectores completos
darán `incomplete`.

## 6. Protocolo de prueba

```text
1. elegir especie con operones
2. cargar regulón/GT solo como referencia
3. construir aristas TF→operón
4. cargar Rhea participants
5. cargar transporte
6. cargar efectores
7. correr regulatory_cycles
8. comparar con literatura/GT después
```

No usar literatura para crear la arista y luego reportarla como recuperada.
