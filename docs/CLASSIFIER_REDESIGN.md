# Rediseño del clasificador por clase

## Problema

Un clasificador binario enzima/no enzima falla porque mezcla clases biológicas:

- sigma factors;
- transportadores;
- reguladores;
- ribosomales;
- enzimas;
- estructurales.

P2Rank detecta cavidades, no función.  
M-CSA no cubre todas las enzimas.  
F1 detecta pliegue, no reacción.

## Decisión

Router de clase antes de F1–F5:

```text
secuencia + dominio + estructura + contexto
        ↓
clase probable
        ↓
rama específica
```

## Clases

```text
enzyme_like
sigma_regulator
other_regulator
transporter
ribosomal
structural_accessory
unknown
```

## Ramas

### Sigma / regulador

- HTH/Pfam;
- vecindad con RNAP/sigma;
- bolsillo de unión a ADN;
- no usar F3 como enzima;
- no usar F2 como enzima;
- confianza propia.

### Enzima

- F2 M-CSA;
- F3 P2Rank con score;
- F4 AlphaFill;
- F5 sitio activo;
- calibración propia.

### Transportador

- TM;
- Foldseek a transportadores;
- no usar F3 como enzima;
- sustrato desconocido.

### Ribosomal / estructural

- homología;
- contexto;
- no forzar hipótesis enzimática.

## Sigma: subclasificador

Datos:

- 1.989 estructuras sigma;
- etiquetas de `data/sigma`;
- genomas/operones.

Features:

- HTH;
- longitud;
- composición;
- estructura;
- vecindad;
- homología.

Validación:

- split por genoma, no aleatorio;
- precisión/recall por clase;
- no mezclar con enzimas.

## Etiquetas

Estados:

```text
experimental_enzyme
curated_enzyme
homology_enzyme
construct_mismatch
ambiguous
non_enzyme
```

Solo `experimental_enzyme` y `curated_enzyme` para positivos de calibración.

`construct_mismatch`:

- 10DT: Fgr SH3-SH2 sin dominio catalítico;
- 101M: mioglobina, no enzima clásica.

## M-CSA

`no_template` no es negativo.

Campos:

```text
f2_status: hit | no_template | not_run
mcsA_coverage: family/EC
```

Objetivo:

- medir cobertura por familia;
- expandir plantillas donde falte;
- no prometer cobertura total.

## F3

Añadir:

```text
p2rank_score
p2rank_threshold
```

Provisional:

```text
score >= 2
```

Solo en rama enzima.

## Calibración

Por rama, no global:

- enzima vs no enzima;
- sigma vs no sigma;
- transportador vs no transportador.

## Salidas nuevas

```text
protein_class
class_confidence
class_reason
route
label_status
f2_status
p2rank_score
branch_confidence
```

## GUI

- mostrar `route` y `protein_class`;
- ocultar hipótesis enzimática si `sigma_regulator`;
- mostrar `label_status`;
- mostrar `p2rank_score`;
- no mostrar una confianza global única.

## Regla

> **Primero clase; después filtros. Sigma no es un enzima fallido: es otra rama.**

## Estado de implementación

### Router

Implementado:

```text
webapp/protein_class_router.py
tests/test_protein_class_router.py
```

Pruebas: **52 passed**.

Salida:

```text
protein_class
class_confidence
class_reason
route
```

### F3 score

Implementado:

```text
P2RANK_MIN_SCORE = 2.0
p2rank_max_score
f3_pocket_any
f3_pocket_score
p2rank_threshold
```

La semántica antigua de `f3_pocket` se conserva.

### Integración

`structural_hypotheses.build` ya incluye:

- protein_class;
- route;
- branch_confidence;
- p2rank_score;
- label_status;
- f2_status.

### GUI/reportes

La GUI y los informes muestran:

- clase;
- ruta;
- score P2Rank;
- estado de etiqueta;
- F2 status.

## Auditoría del benchmark

El benchmark 30+30 fue **retractado**:

- los negativos no eran sigma;
- eran ORFs de 32–61 aa;
- los positivos eran 14 proteínas UniProt;
- 9 mioglobinas;
- 6 lisozimas;
- 1 constructo sin dominio catalítico.

Ver `CALIBRATION_RETRACTION.md` y `LABEL_AUDIT.md`.

## Cobertura M-CSA

- 5/30 enzimas con hit;
- 25/30 sin hit;
- 53/60 `no_template`;
- cobertura 16,7%.

Ver `MCSA_COVERAGE.md`.

## Próximo benchmark

No calibrar hasta:

- negativos curados;
- emparejados por longitud;
- sin redundancia;
- clases diversas;
- sigma reales, transportadores, ribosomales y estructurales.

## Diagnóstico M-CSA (2026-11-26)

No es “falta una plantilla”:

| causa | n | lectura |
|---|---:|---|
| `template_absent` | 5 | EC sin plantilla M-CSA |
| `template_exists_geometry_fail` | 10 | plantilla de otra familia/geometría |
| `construct_mismatch` | 1 | 10DT sin dominio catalítico |
| `not_enzyme` | 9 | mioglobinas mal etiquetadas |
| recuperable con plantillas pequeñas | 1 | 10AF |

Detalle:

- T4 lisozima (EC 3.2.1.17): hay 8 plantillas, pero son GH22, no GH24; no hay match.
- Peptidasa cloroplástica (3.4.21.-): solo plantillas pequeñas o cross-EC.
- PTDSS (2.7.8.29), Argonaute (3.1.26.n2), HRas (3.6.5.2): sin plantilla.
- `10AF`: se recupera con `--match-small-templates` y filtro logístico.

Decisión:

- no usar `--unfiltered` ni relajar RMSD como solución general;
- `--match-small-templates` solo con validación en negativos;
- ampliar plantillas por familia, no “completar M-CSA” genéricamente.

Ver `MCSA_GAP_ANALYSIS.md`.

## Benchmark v2

Estado: **piloto 12+12**, no calibración.

- 12 enzimas curadas;
- 12 no enzimas curadas (2 sigma, 6 reguladores, 3 transportadores, 1 ribosomal);
- emparejadas por bin de longitud;
- mezcla PDB experimental vs AF2;
- sin filtros ejecutados.

Ver `BENCHMARK_V2.md`.

---

_Última modificación: 2026-11-26._
