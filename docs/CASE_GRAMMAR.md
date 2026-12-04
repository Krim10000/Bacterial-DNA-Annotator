# Gramática de CASES regulatorios

> **Idea:** el ADN no es solo una cadena de letras. Cada operón puede leerse
> como un **CASE**: regulador + signo + arquitectura del sitio + diana +
> condición + ruta.
>
> **Lo que sí podemos decir in silico:** cuántos CASES candidatos hay, de qué
> tipo, en qué operón y con qué término funcional.
>
> **Lo que no podemos decir sin laboratorio:** que el CASE ocurra en vivo, con
> qué magnitud y en qué condición exacta.

---

## 1. Definición operativa

Un `CASE` es una fila:

```text
CASE = (regulador, signo, arquitectura, operón diana, condición, ruta)
```

Ejemplo:

```text
LexA, represor, sitio no disponible, sulA, SOS, inhibidor de división celular
```

No es “LexA reprime sulA en toda condición”; es **la hipótesis de que LexA
regula sulA en condición SOS**, inferida de literatura/regulón y no medida acá.

---

## 2. Clasificación por ubicación relativa

Sea:

- `tf_dist` = distancia del sitio TF al inicio del gen diana;
- `prom_dist` = distancia del final de la caja -10 al inicio del gen.

| Signo | Posición | CASE | Lectura |
|---|---|---|---|
| `+` | `tf_dist > prom_dist + 30` | `activator_class_I_candidate` | activador aguas arriba |
| `+` | `prom_dist - 10 ≤ tf_dist ≤ prom_dist + 30` | `activator_class_II_candidate` | activador cerca de -35 |
| `-` | `tf_dist ≤ prom_dist + 20` | `repressor_steric_candidate` | represor solapa promotor |
| `-` | `tf_dist > prom_dist + 30` | `repressor_upstream_candidate` | posible looping/roadblock |
| `bend` | cualquiera | `architectural_bend` | IHF/arquitectura |
| `?`/vacío | — | `unknown_sign` | sin signo |
| sin promotor | — | `not_available` | no clasificable |

**Límite:** `looping` y `anti-activación` no se detectan solo con una posición.
Se reportan como `not_available` o `possible_looping`; nunca como confirmados.

---

## 3. ¿Cuántos CASES tiene una bacteria?

### K-12

| Métrica | Valor |
|---|---:|
| Aristas TF curadas | 65 |
| CASES anotados | **65** |
| Con promotor posicionable | 47 |
| CASE arquitectónico (IHF) | 34 |
| No clasificable | 18 |
| Activador clase I | 9 |
| Activador clase II | 2 |
| Represor aguas arriba | 2 |
| Represor estérico | 0 |

### 376 genomas con regulón

| Métrica | Valor |
|---|---:|
| CASES totales | **3.198** |
| Genomas | 376 |
| Media | 8,5 |
| Mediana | **4** |
| Máximo | 109 |
| Genomas con ≤2 CASES | 118 |
| Genomas con ≥10 CASES | 88 |

Por tipo global:

| CASE | n |
|---|---:|
| Arquitectónico (IHF/bend) | 1.683 |
| No clasificable | 1.334 |
| Activador clase I | 101 |
| Represor aguas arriba | 50 |
| Represor estérico | 13 |
| Activador clase II | 10 |
| Represor otro | 7 |

**Importante:** esto es el número de **CASES candidatos anotados**, no el
número total de CASES biológicos. Depende de cuántos TF estén modelados y de
cuántas aristas tenga el regulón. En K-12 hay 65 en el regulón local, no porque
la bacteria tenga solo 65.

### Regulón completo curado

Al usar `NetworkRegulatorGene.tsv` (RegulonDB), K-12 tiene:

| Métrica | Valor |
|---|---:|
| Aristas crudas | 7.351 |
| TF | 318 |
| CASES únicos TF→operón | **4.098** |
| Activadores | **1.796** |
| Represores | **2.080** |
| Duales | **214** |
| Operones diana | 1.585 |

Estos CASES tienen signo curado, pero **no posición de sitio** para todos:
`position_status=not_available`. Son la otra mitad del puzzle, no una
confirmación medida acá.

---

## 4. Rutas metabólicas involucradas

Cada CASE lleva `target_products`, `target_ec` y `pathway_terms`. En K-12:

| Término EC | n |
|---|---:|
| `3.1.4.52` | 2 |
| `2.3.1.54` | 2 |
| `2.3.1.18` | 2 |
| `3.2.1.108` | 2 |
| `1.7.1.7` | 1 |
| `1.6.5.9` | 1 |
| `1.7.5.1` | 1 |
| `2.4.2.18` | 1 |
| `4.1.1.48` | 1 |
| `4.1.2.8` | 1 |

Productos frecuentes:

- β-galactosidasa, permeasa de lactosa, transacetilasa (`lacZYA`);
- GMP reductasa (`guaC`);
- NADH:quinona oxidorreductasa (`ndh`);
- nitrato reductasa (`narGHJI`);
- inhibidor de división (`sulA`).

**Límite:** esto es **función génica/EC**, no KEGG. Para rutas completas hace
falta el mapa metabólico; el CASE puede cruzarse con él después.

---

## 5. Ejemplos K-12

| TF | Signo | CASE | Diana | Condición | Ruta/término |
|---|---|---|---|---|---|
| LexA | − | no clasificable (sin sitio) | `sulA` | SOS | inhibidor de división |
| CRP | + | activador clase II | `bhsA` | glucosa baja/cAMP | estrés de membrana |
| FNR | + | activador clase I | `ndh` | anaerobiosis | NADH:quinona oxidorreductasa |
| IHF | bend | arquitectónico | `yceB` | fase de crecimiento | lipoproteína |
| ArcA | − | represor aguas arriba | `ygiS` | redox | posible looping |
| LacI | − | no clasificable (sin sitio) | `lacZYA` | lactosa | β-galactosidasa |
| TrpR | − | no clasificable (sin sitio) | `trpLEDCBA` | triptófano | biosíntesis de Trp |

---

## 6. Qué significa “hablar el idioma”

Un CASE no es una verdad aislada: es una **frase** con contexto.

```text
[regulador] [signo] [arquitectura] [diana] [condición] [ruta]
```

Cambiar el contexto cambia el significado:

- CRP + sitio clase I en `ndh` no es lo mismo que CRP + sitio clase II en `bhsA`;
- LexA − en `sulA` es una respuesta SOS, no una represión housekeeping;
- IHF bend no es activador ni represor: es arquitectura.

Eso es lo que convierte el ADN en gramática y el metabolismo en una serie de
CASES con condiciones, no en un círculo de letras.

---

## 7. Reproducir

```bash
python scripts/sigma/91_annotate_cases.py --genome ecoli_k12
python scripts/sigma/91_annotate_cases.py --all
```

Salidas:

```text
data/sigma/cases/<genoma>/cases.tsv
data/sigma/cases/<genoma>/cases_summary.json
data/sigma/cases/<genoma>/cases_report.md

data/sigma/cases/cases_all.tsv
data/sigma/cases/cases_all_summary.json
```

---

## 8. La otra mitad: reguladores

Los CASES actuales usan 8 TF modelados. El genoma K-12 tiene **261 candidatos a
TF**, **105 represores** y **82 PWM**; los activadores todavía no se enumeran.
Detalle: [`REGULATOR_CHARACTERIZATION.md`](REGULATOR_CHARACTERIZATION.md).

## 9. Límites

- CASE = hipótesis, no confirmación.
- El número depende del regulón curado, no de la biología total.
- `looping` y `anti-activación` no se detectan solo con secuencia.
- La condición es supuesto de literatura, no medición.
- La ruta es producto/EC, no KEGG.
- Sin laboratorio no se confirma el CASE.

---

## 9. Frase

**Podemos contar CASES candidatos, clasificarlos por signo y posición, y
asociarlos a funciones metabólicas. Lo que no podemos es decir que el CASE se
ejecuta en vivo. Pero ya no es un círculo de letras: es una gramática de
contextos, con hipótesis explícitas.**

---

_Última modificación: 2026-11-26._
