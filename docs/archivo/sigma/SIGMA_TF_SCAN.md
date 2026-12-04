# Escaneo de sitios TF con PWM contra promotores de operones (K-12)

> **Pregunta:** ¿los PWM de RegulonDB alcanzan para predecir qué operones regula
> cada TF, y con qué rendimiento?
>
> **Respuesta corta:** el ranking top-1/top-3 por TF es útil como lista corta de
> alta precisión (67 % / 53 % de acierto contra 1,5 % al azar), pero el umbral
> de percentil no es un clasificador: con el fondo genómico pedido, el umbral
> 0,95 deja pasar el 20,6 % de los pares y solo 3,6 % de ellos son aristas
> curadas. Sirve para priorizar hipótesis, no para reemplazar RegulonDB.

Generado por `scripts/sigma/93_scan_tf_sites.py`
v1.0.0. Salidas crudas en `data/sigma/tf_scan/`:
`tf_sites.tsv`,
`metrics.json` y
`report.md`.

---

## 1. Qué se escaneó

| Pieza | Valor |
|---|---|
| Genoma | `data/allostery/work/ecoli_k12.fna` (NC_000913.3, 4.641.652 pb, circular) |
| PWMs | 82 TF de `data/regulondb/gt/tf_pwms.tsv` (ancho 26–40 pb) |
| Operones | 2.544 de `data/regulation/ecoli_k12/operons.tsv` |
| Ventana | −250/+20 pb respecto del TSS del operón (270 pb, orientada 5'→3') |
| Fondo | 100 ventanas genómicas aleatorias de 270 pb por TF |
| Pares escaneados | **208.608** (82 × 2.544) |
| Score | máximo log-odds del PWM en la ventana |
| TSS | `start` en hebra +, `end` en hebra − (inicio 5' del primer gen) |

La geometría se validó contra las cajas −10 de `promoters.tsv`: el TSS y la
orientación reproducen las cajas en hebra + y −. El scorer FFT se validó contra
una implementación Python pura (diferencia < 10⁻³ en los tests y ~10⁻⁵ en la
práctica); `tests/test_sigma_tf_scan.py` cubre ambos caminos.

Para cada par (TF, operón) se guarda score, z, p-valor empírico, percentil,
rank dentro del TF, `threshold_pass` (percentil ≥ 0,95), secuencia del mejor
sitio y offset respecto del TSS. **No hay columna de signo**: el scan no lo
predice.

---

## 2. Cobertura de la verdad curada

`NetworkRegulatorGene.tsv` tiene 7.351 aristas, 318 reguladores. La intersección
con los 82 TF que tienen PWM y el mapeo gen→operón deja:

| Concepto | n | % |
|---|---:|---:|
| Aristas totales | 7.351 | 100 |
| Aristas cuyo regulador tiene PWM | 5.282 | 71,9 |
| Aristas cuyo gen diana mapea a un operón | 6.933 | 94,3 |
| **Aristas evaluables (ambas)** | **5.030** | **68,4** |
| Aristas evaluables / aristas con PWM | 5.030 / 5.282 | 95,2 |
| Pares TF→operón únicos | 3.089 | — |
| TF con PWM y al menos una diana mapeada | 82 / 82 | 100 |
| Genes diana mapeados | 2.645 / 2.793 | 94,7 |

Las 148 dianas que no mapean son sobre todo ARNt/ARNr y genes ausentes del TSV
de operones; 418 aristas no tienen ni siquiera un gen diana mapeable. Los 82 TF
con PWM tienen al menos una diana, así que no hay TF “sin verdad”.

---

## 3. Métricas globales contra RegulonDB

Verdad = 3.089 pares TF→operón curados y mapeados. “P azar” es la precisión
esperada si se eligieran k operones (o k TF) al azar con la misma cantidad de
predicciones.

### 3.1 Ranking top-k

| tarea | pred | verdad | TP | precision | recall | F1 | P azar |
|---|---:|---:|---:|---:|---:|---:|---:|
| top-1 operón por TF | 82 | 3.089 | 55 | **0,671** | 0,018 | 0,035 | 0,0148 |
| top-3 operones por TF | 246 | 3.089 | 130 | **0,528** | 0,042 | 0,078 | 0,0148 |
| top-1 TF por operón | 1.410 | 3.089 | 319 | **0,226** | 0,103 | 0,142 | 0,0267 |
| top-3 TF por operón | 4.230 | 3.089 | 492 | 0,116 | 0,159 | 0,134 | 0,0267 |

El ranking top-1 por TF acierta en 55 de 82 TF: **45× la precisión al azar**.
El top-1 por operón duplica la precisión del top-3 porque el operón promedio
tiene ~2,2 TF curados. El recall es bajo por construcción: 82 predicciones no
pueden cubrir 3.089 aristas (techo 2,7 % para top-1 y 8,0 % para top-3).
`metrics.json` guarda el desglose por TF de ambos rankings
(`topk_per_tf[*]` y `topk_per_operon[*].per_tf`).

### 3.2 Umbral de percentil

| umbral | candidatos | TP | precision | recall | F1 |
|---:|---:|---:|---:|---:|---:|
| 0,95 (default) | 42.931 | 1.539 | 0,036 | **0,498** | 0,067 |
| 0,98 | 24.654 | 1.183 | 0,048 | 0,383 | 0,085 |
| 0,99 | 17.798 | 996 | 0,056 | 0,322 | 0,095 |
| 1,00 | 10.357 | 727 | **0,070** | 0,235 | **0,108** |

El umbral 0,95 maximiza recall (49,8 %) y el 1,00 maximiza precisión (7,0 %) y
F1 (0,108). Ninguno es un clasificador aceptable: la precisión del umbral es
baja porque el espacio de candidatos es enorme (208.608 pares) y el PWM solo
mide compatibilidad de secuencia.

---

## 4. Por TF: dónde funciona y dónde no

La tabla completa (82 TF) está en
`report.md` y en
`metrics.json` → `metrics.per_tf`.
Extracto ordenado por dianas curadas:

| TF | dianas | P umbral | R umbral | F1 | top-1 | top-3 |
|---|---:|---:|---:|---:|---|---|
| Nac | 465 | 0,242 | 0,482 | **0,322** | sí | 3/3 |
| CRP | 294 | 0,229 | 0,293 | **0,257** | sí | 2/3 |
| Lrp | 279 | 0,138 | 0,405 | 0,205 | no | 0/3 |
| Fur | 180 | 0,130 | 0,372 | 0,193 | sí | 2/3 |
| FNR | 141 | 0,102 | 0,589 | 0,174 | sí | 3/3 |
| ArcA | 131 | 0,098 | 0,603 | 0,168 | no | 1/3 |
| H-NS | 116 | 0,104 | 0,629 | 0,178 | no | 0/3 |
| GlaR | 107 | 0,060 | 0,477 | 0,106 | no | 1/3 |
| CpxR | 93 | 0,064 | 0,731 | 0,118 | no | 1/3 |
| IHF | 90 | 0,060 | 0,544 | 0,108 | no | 1/3 |
| Fis | 82 | 0,050 | 0,378 | 0,088 | no | 0/3 |
| LexA | 39 | 0,052 | **0,846** | 0,097 | sí | 3/3 |
| ArgR | 45 | 0,039 | 0,689 | 0,074 | sí | 3/3 |

Lecturas:

- **Nac, CRP, Fur y FNR** son los mejores: PWM informativos y regulones grandes;
  el top-1 acierta y el umbral supera 10 % de precisión.
- **LexA, ArgR, PurR y MetR** tienen buen recall y top-3 perfecto, pero
  muchos candidatos: motivos cortos/degenerados generan falsos positivos.
- **Lrp, ArcA, H-NS, Fis, IHF y CpxR** son regulones grandes con top-1 fallido:
  el mejor score global no es la diana curada. En Lrp (279 dianas) el top-3
  acierta 0/3, señal de que el PWM no distingue sus sitios funcionales de otras
  regiones ricas en AT. Estos TF necesitan contexto (posición, cooperatividad,
  accesibilidad) que el scan no tiene.
- Los TF con 1–5 dianas tienen métricas inestables: un solo acierto mueve la
  precisión de 0 a 1.

Ejemplos de top-1 (score máximo) que sí coinciden con RegulonDB: Nac, CRP, Fur,
FNR, Cra, ArgR, Rob, LexA, PhoB, MetR. Ejemplos de top-1 que no: Lrp, ArcA,
H-NS, Fis, NsrR, SoxS.

---

## 5. Signo: no se infiere

El scan devuelve la **unión** de candidatos TF→operón, sin dirección. El signo
se toma de RegulonDB (`function`) cuando el par está curado; si no, `unknown`:

| signo curado | pares | TP del umbral 0,95 |
|---|---:|---:|
| `+` | 1.335 | 646 |
| `-` | 1.545 | 777 |
| dual (`-+`) | 204 | 113 |
| unknown | 5 | 3 |

Un candidato del scan no debe presentarse como activador ni represor: el score
no contiene esa información. Para los CASES de
[`SIGMA_CASES.md`](SIGMA_CASES.md) y [`SIGMA_REGULON.md`](SIGMA_REGULON.md) el
signo sigue viniendo de RegulonDB o de un experimento.

---

## 6. Límites

1. **El null no está pareado por composición.** Son ventanas de genoma completo;
   es probable que los promotores estén enriquecidos en AT, igual que los PWM.
   Por eso el umbral nominal 0,95 deja pasar 20,6 % de los pares, no ~5 %. El p-valor es
   conservador (el null puede contener sitios reales) pero el percentil no es
   un FDR.
2. **Resolución del null.** Con 100 ventanas el p-valor mínimo es 1/101 ≈ 0,0099
   y el percentil se mueve en pasos de 0,01. Para separar colas hacen falta más
   ventanas (200–1.000) o un modelo paramétrico.
3. **Ventana y TSS aproximados.** −250/+20 respecto del inicio del operón no
   cubre promotores internos, sitios dentro de genes ni sitios a más de 250 pb.
   El TSS es el inicio 5' del primer gen del TSV, no un TSS medido. Esto sesga
   el recall. Aparte, 252 aristas con PWM se pierden por el mapeo gen→operón.
4. **Techo del top-k.** Una predicción por TF no puede cubrir 3.089 dianas. El
   top-k mide ranking, no cobertura; para cobertura hay que usar el umbral.
5. **Verdad incompleta.** RegulonDB no es un negativo completo: un candidato no
   curado no es necesariamente falso. La precisión estimada es una cota inferior
   y no se usó la confianza S/W/C/? para ponderar.
6. **El set de PWM no es homogéneo.** Incluye ARN reguladores (RyhB, Spot
   42/`Spf`, GcvB, CyaR, RybB, SgrS) y una entrada duplicada de CsrA
   (`CsrA` y `carbon storage regulator CsrA`). El score es comparable dentro de
   un PWM, no entre mecanismos distintos.
7. **Sin verdad de posición.** No se evaluó si el offset del mejor sitio coincide
   con un sitio curado; solo se validó la geometría contra cajas −10 y el scorer
   contra la implementación simple.
8. **Un solo genoma.** El pipeline está atado a `ecoli_k12` (FASTA y operones
   curados); no se generalizó a los otros genomas.

---

## 7. Qué no funcionó

- **El umbral 0,95 como filtro de candidatos.** Deja 42.931 pares (20,6 %) y
  solo 3,6 % son curados. Es un generador de hipótesis, no un clasificador.
- **El percentil como control de errores.** El 0,95 no significa 5 %: el fondo
  genómico no representa la composición de los promotores.
- **Top-1 para regulones grandes y PWM poco específicos.** Lrp, ArcA, H-NS, Fis,
  IHF y CpxR fallan el top-1 (y varios el top-3) pese a tener decenas de dianas.
- **El mapeo gen→operón pierde señal.** 418 aristas no mapean y 252 aristas con
  PWM se pierden por genes ausentes del TSV; el recall máximo alcanzable es
  95,2 % de las aristas con PWM.
- **La primera versión del TSV era inconsistente en `threshold_pass`.** El
  percentil se guardaba como float32: 0,95 se redondeaba a 0,9499999 y
  `threshold_pass` no coincidía con el valor escrito. Se pasó a float64 y hay un
  test que verifica la consistencia.

---

## 8. Recomendación

1. **Usar el ranking, no el umbral, para la lista corta.** Top-1/top-3 por TF da
   67 %/53 % de precisión contra 1,5 % al azar. Es la salida más defendible.
2. **Usar el umbral para cobertura, con percentil 1,00 o 0,99.** A 0,95 el
   recall es 49,8 % pero la precisión 3,6 %; a 1,00 la precisión sube a 7,0 % y
   el recall baja a 23,5 %. Reportar ambos escenarios.
3. **No presentar el scan como predictor de signo ni de función.** El signo sale
   de RegulonDB o de un experimento; el candidato sin arista queda `unknown`.
4. **Recalibrar antes de escalar.** Próximo paso: null de promotores barajados
   (dinucleótido) y ventana extendida a promotores internos/TSS alternativos.
   Sin eso, agregar más PWM solo agrega falsos positivos.
5. **Integrar como prior, no como verdad.** El scan puede alimentar
   `91_annotate_cases.py` y
   `92_regulon_cases.py` como evidencia
   de compatibilidad de secuencia, manteniendo el signo y la confianza curados.

---

## 9. Reproducción

```bash
cd dna_poc
.venv/bin/python scripts/sigma/93_scan_tf_sites.py --selftest
.venv/bin/python scripts/sigma/93_scan_tf_sites.py --genome ecoli_k12 \
    --up 250 --down 20 --null 100 --threshold 0.95 --top-k 1,3
.venv/bin/python -m pytest tests/test_sigma_tf_scan.py -q
```

La corrida completa tarda ~16–24 s en este checkout (82 PWM × 2.544 operones +
100 null por TF, scorer FFT). `--seed` controla las ventanas de fondo.

## 10. Archivos

| Archivo | Contenido |
|---|---|
| `scripts/sigma/93_scan_tf_sites.py` | scanner, métricas, reporte y selftest |
| `tests/test_sigma_tf_scan.py` | scorer vs naive, geometría, null, métricas, TSV |
| `data/sigma/tf_scan/tf_sites.tsv` | 208.608 pares con score/z/p/percentil/rank |
| `data/sigma/tf_scan/metrics.json` | cobertura, métricas globales y por TF |
| `data/sigma/tf_scan/report.md` | reporte generado con los números de la corrida |

Columnas de `tf_sites.tsv`:

```
genome  tf  operon_id  operon_label  score  z  pvalue  percentile
rank  threshold_pass  site_seq  site_offset
```

`site_offset` es la posición del inicio del sitio respecto del TSS en la ventana
orientada (−250 a +20 − ancho del PWM). `rank` es 1 = mejor score del TF.

---

_Última modificación: 2026-11-26._
