# Benchmark v2 de filtros estructurales (piloto)

Fecha: 2026-11-26. Autor: auditoría de benchmark. Alcance: diseño y construcción de etiquetas.
**No se ejecutaron filtros, P2Rank, EnzyMM ni modelos.** No se modificó `labels30.tsv`, código ni
tests. No se descargaron estructuras ni se generaron modelos.

## 1. Contexto

El benchmark 30+30 anterior está retractado como calibración: los 30 negativos eran ORFs de
32–61 aa (mediana 50) y los 30 positivos eran 14 proteínas UniProt, de las cuales 9 eran
mioglobinas y 6 T4 lisozima. La auditoría (`docs/LABEL_AUDIT.md`,
`data/benchmark/structural_filters/labels_audited.tsv`) dejó 20 positivos utilizables y 30
negativos ambiguos. Este documento construye una v2 separada, sin calibrar, con negativos reales
y emparejamiento por longitud.

## 2. Criterios

### 2.1 Positivos

Un positivo v2 debe cumplir:

1. `label_status = curated_enzyme` en `labels_audited.tsv`; no se acepta ninguna otra fuente ni
   una etiqueta inferida de nuevo.
2. No ser `construct_mismatch` (se excluye `10DT`).
3. No ser mioglobina (las 9 ya eran `ambiguous/-1`; no se cuentan entre los 20).
4. Una sola estructura por proteína UniProt; se elige el representante más completo o el WT.
5. El constructo debe contener el dominio catalítico según la auditoría. Los casos límite se
   conservan con nota explícita (`10BE` EC preliminar; `10BV`/`10EM` EC solo RCSB; `10AX`,
   `10BZ`, `10BY`, `10EQ` constructos recortados).

### 2.2 Negativos

Un negativo v2 debe cumplir:

1. UniProt **reviewed** y **sin EC**.
2. Función no enzimática explícita: factor sigma, regulador transcripcional, transportador,
   ribosomal, chaperón/estructural.
3. Estructura local ya existente; no se descarga ni se pliega nada.
4. Una sola estructura por UniProt.
5. Longitud de cadena dentro de los bins de los positivos, con conteos por bin comparables.

No se acepta "Uncharacterized protein" genérica sin clase funcional. `P77504` es la excepción
parcial: es una permeasa ABC revisada, con keywords de transporte, pero sustrato desconocido; se
marca como el negativo de menor certeza funcional.

### 2.3 Longitud

Se usa el número de residuos con CA de la cadena más larga del archivo PDB. Es lo que ve un filtro
estructural, no la longitud UniProt ni el constructo completo. Los bins son:

`150–199`, `200–299`, `300–399`, `400–499`, `500–699`, `700–899`.

## 3. Conteos

| etapa | n |
|---|---:|
| filas auditadas | 60 |
| `curated_enzyme` | 20 |
| `construct_mismatch` | 1 |
| mioglobinas `ambiguous/-1` | 9 |
| negativos ORF `ambiguous/0` | 30 |
| positivos tras exclusiones | 20 |
| positivos únicos por UniProt | **12** |
| estructuras positivas redundantes eliminadas | 8 |
| negativos curados únicos | **12** |
| **total v2** | **24** |

## 4. Positivos (12)

| PDB | UniProt | EC | aa | constructo / nota |
|---|---|---|---:|---|
| `10DC` | P01112 | 3.6.5.2 | 162 | HRas 1–166; R68A; GppNHp |
| `102L` | P00720 | 3.2.1.17 | 163 | T4 lisozima 1–164; representante de 6 |
| `10AF` | A0A0J9XUF2 | 5.2.1.8 | 179 | PPIasa 1–171 + tag; K5H/S166A |
| `10BV` | A0A060IEI9 | 3.1.1.- | 248 | esterasa 1–246; EC RCSB; UniProt retirado |
| `10DJ` | P06241 | 2.7.10.2 | 277 | Fyn 263–537; saracatinib |
| `10BZ` | P48651 | 2.7.8.29 | 339 | PTDSS1 41–410 de 473; Ca2+ |
| `10BY` | A0A3Q2IAQ2 | 2.7.8.29 | 349 | PTDSS2; Ca2+/serina; representante de 10BW/10BY |
| `10EM` | A0AA37NJA5 | 3.2.1.18 | 353 | sialidasa GH33; EC RCSB; UniProt retirado |
| `10EI` | A0A4Y1WXT9 | 3.2.1.18 | 364 | sialidasa GH33 24–385; ácido siálico |
| `10AX` | Q8NB12 | 2.1.1.354 | 449 | SMYD1 7–469; sinefungina |
| `10BE` | Q9UKV8 | 3.1.26.n2 | 792 | AGO2 22–859; PIWI; ARN; EC preliminar |
| `10EQ` | Q8VZF3 | 3.4.21.- | 806 | endopeptidasa WT 63–961; representante de 10EO/10EP |

Estructuras redundantes eliminadas:

| UniProt | conservada | eliminadas | motivo |
|---|---|---|---|
| P00720 | `102L` | `103L`, `104L`, `107L`, `108L`, `109L` | misma proteína |
| A0A3Q2IAQ2 | `10BY` | `10BW` | misma proteína; `10BY` con Ca2+/serina |
| Q8VZF3 | `10EQ` | `10EO`, `10EP` | misma proteína; `10EQ` WT, 10EO/EP S781R |

## 5. Negativos (12)

| archivo | UniProt | clase | aa | pLDDT | organismo |
|---|---|---|---:|---:|---|
| `Zur.pdb` | P0AC51 | TF, regulador de Zn | 171 | 90.8 | E. coli K-12 |
| `A0A0H3CCX2.pdb` | A0A0H3CCX2 | sigma ECF SigF | 179 | 81.5 | Caulobacter |
| `A0A0M9ADP1.pdb` | A0A0M9ADP1 | ribosomal uL6 | 180 | 92.2 | Thermus aquaticus |
| `SrlR.pdb` | P15082 | TF, represor glucitol | 257 | 93.4 | E. coli K-12 |
| `A0A140NFA3.pdb` | A0A140NFA3 | transportador PhnE | 259 | 93.2 | E. coli B |
| `GntR.pdb` | P0ACP5 | TF, regulador HTH | 331 | 95.3 | E. coli K-12 |
| `CytR.pdb` | P0ACN7 | TF, represor HTH | 341 | 88.4 | E. coli K-12 |
| `GalR.pdb` | P03024 | TF, regulador HTH | 343 | 93.4 | E. coli K-12 |
| `LacI.pdb` | P03023 | TF, represor lac | 360 | 93.7 | E. coli K-12 |
| `A0A0H2ZGR9.pdb` | A0A0H2ZGR9 | sigma-54 | 497 | 76.7 | Pseudomonas |
| `P77504.pdb` | P77504 | transportador ABC YbbP | 804 | 80.8 | E. coli K-12 |
| `A0A0H3KP92.pdb` | A0A0H3KP92 | transportador RND HpnN | 877 | 89.2 | Burkholderia |

Composición: 2 sigma, 6 reguladores transcripcionales, 3 transportadores, 1 ribosomal.
Los 12 son UniProt reviewed, EC vacío, y modelos AlphaFold2 full-length (longitud = UniProt).
El 76,7 de pLDDT de sigma-54 es el mínimo; todos los demás están ≥80.

Fuentes locales:

- `data/allostery/work/af/` (6 TF; se cribaron 35 modelos, 2 enzimas excluidas: AlaS y BirA).
- `data/metabolism/targets/afdb25k/` (6: 2 sigma, 1 ribosomal, 3 transportadores).

## 6. Balance de longitud

| bin | positivos | negativos |
|---|---:|---:|
| 150–199 | 3 | 3 |
| 200–299 | 2 | 2 |
| 300–399 | 4 | 4 |
| 400–499 | 1 | 1 |
| 500–699 | 0 | 0 |
| 700–899 | 2 | 2 |
| **total** | **12** | **12** |

| conjunto | mínimo | mediana | media | máximo |
|---|---:|---:|---:|---:|
| positivos | 162 | 344 | 373.4 | 806 |
| negativos | 171 | 336 | 383.3 | 877 |

La mediana difiere en 8 aa (2,3%) y los rangos son casi coincidentes. El emparejamiento es por
bin; dentro de un bin no hay pares exactos. No hay estructuras en 500–699 en ninguno de los dos
lados.

## 7. Cribado de `data/sigma/structures/pdb`

El contexto indicaba 1.989 estructuras; el directorio actual tiene **2.223 PDB** (342 genomas).
Se auditó el estado actual:

| métrica | valor |
|---|---:|
| PDB totales | 2.223 |
| genomas | 342 |
| longitud mínima / mediana / máxima | 29 / 211 / 600 |
| con ≥150 aa | 1.557 |
| con ≥400 aa | 132 |
| descripciones con `uncharacterized` | 2.188 |
| descripciones con `sigma factor` o `RNA polymerase sigma` | **0** |
| `protein_id` que hacen join con `sigma_factors.tsv` | **0 / 2.223** |
| descripciones con `transporter` / `regulator` / `ribosomal` | 77 / 151 / 1 |

Los 2.223 son ORFs ab initio modelados; el nombre del archivo es el mejor homólogo UniProt, no
necesariamente la proteína modelada. Los 77/151/1 con anotación de transporte/regulación/ribosoma
son anotaciones por homología, no anotación curada del ORF. Por eso **no se usó ninguno** como
negativo. El nombre "sigma" del directorio no basta, tal como advertía la tarea.

## 8. Sesgos restantes

1. **Experimental vs AF2.** Positivos = PDB experimental; negativos = AlphaFold2. Un filtro puede
   separar fuente estructural, no función.
2. **Holo vs apo.** Positivos con ligandos/cofactores/ARN; negativos AF2 apo. Sesgo favorable a
   detectar bolsillos en positivos.
3. **Clase/organismo.** Negativos concentrados en E. coli K-12 y en TF; no hay estructurales,
   chaperonas ni >877 aa. Positivos de eucariotas, fago y bacterias.
4. **Confianza positiva desigual.** `10BV`/`10EM` con UniProt retirado y EC solo RCSB; `10BE` EC
   preliminar; constructos recortados en `10AX`/`10BZ`/`10BY`/`10EQ`; mutantes en `10EO/EP`
   (no usados). "Positivo" = dominio catalítico presente, no actividad medida.
5. **Anotación negativa.** "No enzima" = anotación curada de función no enzimática; no es una
   demostración experimental de ausencia de actividad. `P77504` es el caso más débil.
6. **Longitud.** Bins iguales en conteo, no en distribución fina; residuos observados vs
   full-length; sin bin 500–699.
7. **n = 12+12.** Intervalos anchos; no usar un único F1 como conclusión.
8. **Sin calibración.** No hay métricas nuevas; no se ejecutaron filtros.

## 9. Qué falta

- Negativos experimentales, o positivos AF2, para eliminar el sesgo de fuente.
- Pares holo/apo o negativos con ligandos comparables.
- Más clases y organismos; estructurales/chaperonas; negativos >877 aa y en 500–699.
- Verificación Pfam/InterPro de los dominios de los positivos recortados.
- Reemplazo/reauditoría de `10BV`/`10EM` si se exige UniProt vigente.
- Set de test independiente, métricas pre-registradas por clase/bin y bootstrap agrupado por
  UniProt.
- Control explícito cristal vs AF2 para descartar atajos de fuente.

## 10. Relación con el benchmark anterior

Este set **no es** una recalibración de `metrics30.tsv` y **no** debe citarse como F1/F2/F3. Los
30 negativos anteriores (ORFs de 50 aa) quedan fuera. Las 9 mioglobinas y `10DT` quedan fuera. La
auditoría de etiquetas sigue siendo la fuente de verdad de los positivos; este documento solo
selecciona y empareja.

## 11. Archivos y evidencia

- `data/benchmark/structural_filters/v2/labels.tsv` — 24 filas, 6 columnas.
- `data/benchmark/structural_filters/v2/README.md` — guía operativa y tablas.
- `docs/BENCHMARK_V2.md` — este informe.
- `data/benchmark/structural_filters/labels_audited.tsv` — insumo (no modificado).
- `data/benchmark/structural_filters/labels30.tsv` — no modificado.

Hashes:

- `labels30.tsv`: `551af9b1a54a4b9dd8d55fdb0e3a9b427727ab35e0d4c1810e39d3b02d1a8ca0`
- `labels_audited.tsv`: `027f63b67348b07e5fecf4ea3f60f4a52d60f5a6f9c7a849027d4207ebfee903`
- `v2/labels.tsv`: `abd0728d0d2b287264a16a6c439e258da418b24f50b6f69061c71706ed0fc0d7`

Verificación externa: UniProt REST (`https://rest.uniprot.org/uniprotkb/`) para nombre, EC,
longitud y reviewed; RCSB Data API para EC de `10BV`, `10EM`, `10EI`. Longitudes y pLDDT
calculados de los PDB locales (CA y B-factor). Sin GPU, sin filtros, sin P2Rank, sin EnzyMM.

## 12. Limitaciones del proceso

- La verificación de anotación es de bases de datos (UniProt/RCSB/PDB), no de literatura primaria
  ni de actividad medida.
- La comprobación de que un modelo AF2 es full-length se hizo por longitud y cabecera, no por
  alineamiento contra la secuencia canónica.
- No se hizo clustering de homología entre las 12 proteínas positivas ni entre las 12 negativas;
  la independencia es a nivel UniProt, no necesariamente evolutiva.
- El conteo de `data/sigma/structures/pdb` cambió respecto al contexto (1.989 → 2.223); se auditó
  el estado actual y se documenta la diferencia.
- No se auditó `labels.tsv` (40+40) ni `weak_labels.tsv`; esta v2 cubre solo la capa 30+30
  auditada.

---

_Última modificación: 2026-11-26._
