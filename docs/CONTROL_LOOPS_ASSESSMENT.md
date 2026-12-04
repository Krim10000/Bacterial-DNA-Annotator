# ¿Cómo vamos hacia anotar los lazos de control del ADN?

> **Siguiente paso:** plan priorizado en
> [`CONTROL_LOOPS_ROADMAP.md`](CONTROL_LOOPS_ROADMAP.md).
>
> **Actualización 2026-11-27:** se construyó `tf_sigma_edges.tsv` con **49
> aristas TF→gen sigma** (RegulonDB + PRODORIC), benchmark en
> [`TF_SIGMA_BENCHMARK.md`](TF_SIGMA_BENCHMARK.md). El grafo pasó de **0 a 1
> ciclo firmado** (LexA↔σ70), todavía `signed_cycle_candidate` de confianza
> baja. Ver [`CONTROL_GRAPH.md`](CONTROL_GRAPH.md).

> **Meta original:** desde ADN, llegar a genes, funciones, rutas, operones,
> promotores, reguladores y **bucles de regulación**, con evidencia y límites.
>
> **Respuesta corta:** tenemos el **esqueleto estructural** de la red
> (sigma→operón, TF→operón, módulos), pero **no tenemos lazos de control
> anotados**. Falta dirección, signo, condición y validación. El proyecto está
> en la fase de **grafo candidato**, no de anotación de bucles.

---

## 1. Qué es un lazo de control

Un lazo no es solo “TF→gen”. Para anotarlo hace falta:

| Componente | Ejemplo | ¿Lo tenemos? |
|---|---|---|
| Nodo regulador | σ32, LexA, CRP | Parcial |
| Nodo diana | operón `dnaKJ` | Sí |
| Borde | σ32→`dnaKJ` | Sí, candidato |
| Signo | activa/reprime | **No** |
| Condición | heat shock, SOS | **No** |
| Efector | ligando/cofactor | Parcial/no |
| Feedback | σ32→chaperonas→HrcA→σ32 | **No** |
| Validación | TSS, mutante, EMSA | **No** |

Sin signo y condición, el grafo es **topología**, no control.

---

## 2. Scorecard contra la meta

| Capa | Estado | Evidencia |
|---|---|---|
| Genes/proteínas | ✅ | 401 genomas, CDS/ARN |
| Función/EC | ✅ | DIAMOND/Swiss-Prot/Rhea |
| Operones/promotores | 🟡 | L2 F1 0,80; promotores 66 % |
| Sigma→operón | 🟡 | 73.202 asignaciones; top-1 K-12 57,0 % |
| TF→operón | 🟡 | K-12: 65 aristas, 8 TF |
| Sigma+TF co-regulación | 🟡 | 60 operones K-12 con overlap |
| Módulos funcionales | 🟡 | K-12 51 módulos, **0 FDR**; Subtilis 160, 4 FDR |
| Dirección/signo | ⛔ | No implementado |
| Efector | ⛔ | Cerrado en v1.0; sin ΔΔG |
| Feedback/loops | ⛔ | No implementado |
| Condición/expresión | ⛔ | Sin RNA-seq en el repo |
| Validación experimental | ⛔ | Sin laboratorio |

**Lectura:** 4 capas estructurales parciales; 0 capas de control dinámico.

---

## 3. Números actuales

| Métrica | Valor |
|---|---:|
| Genomas | 401 |
| Operones | 786.805 |
| Asignaciones sigma | 73.202 (9,3 %) |
| Factores sigma contables | 2.135 |
| Grupos ortólogos | 2.432 (663 contables) |
| Aristas sigma→regulón | 786.389 |
| Módulos globales | 1.081 (12 FDR) |
| K-12: aristas TF→operón | 65 (8 TF) |
| K-12: operones con sigma+TF | 60 |
| K-12: top-1 sigma | 57,0 % vs 62,6 % mayoría |
| K-12: módulos con FDR | **0** |
| Subtilis: módulos con FDR | 4 |
| TSS multi-sigma K-12 | 124 |

**Conclusión numérica:** hay más de 786.000 aristas estructurales candidatas,
pero **cero aristas con signo validado**. La red es un mapa de candidatos, no un
circuito.

---

## 4. Qué falta para “anotar lazos”

### 4.1 Dirección/signo

Para decir “σ32 activa `dnaKJ`” o “LexA reprime `sulA`” hace falta:

- posición del sitio respecto al promotor;
- datos de mutante/perturbación;
- o literatura curada con PMID.

Hoy el `sigma_status` dice “asignado/ambiguo”, no “activa/reprime”.

### 4.2 Feedback

Un lazo de feedback necesita:

- una arista de ida (σ→gen);
- una arista de vuelta (proteína→σ/TF);
- signo de cada arista;
- condición.

Podemos detectar **ciclos topológicos** en el grafo candidato, pero sin signo
solo son `structural_cycle`, no feedback funcional.

### 4.3 Condición

Sin RNA-seq/perturbación no se puede decir “en heat shock” o “en stationary”.
El módulo funcional es un prior, no una condición.

### 4.4 Validación

Sin laboratorio, la validación es **in silico**: RegulonDB/DBTBS/CollecTF,
conservación entre genomas y datos públicos de expresión. Eso no reemplaza
EMSA/ITC.

---

## 5. Primer cruce hecho

Ya se construyó el grafo candidato K-12 cruzando sigma, TF, genes y operones:

| Métrica | Valor |
|---|---:|
| Nodos | 2.590 |
| Aristas | 2.658 |
| sigma→operón | 2.544 |
| TF→operón | 65 |
| sigma→gen TF | 6 |
| TF→gen sigma | **49** |
| Ciclos σ/TF | **1 firmado** |
| Co-regulación σ+TF | 60 |
| Motivos | 31 |
| FFL | 5 (2 coherentes, 3 incoherentes) |
| FFL con confianza alta | **0** |

Detalle: [`CONTROL_GRAPH.md`](CONTROL_GRAPH.md). El cruce ya produce motivos,
pero no ciclos cerrados.

## 5.1 CASES regulatorios

Ya se anotaron CASES candidatos cruzando TF, signo, posición y diana:

- K-12: **65 CASES** (47 con promotor posicionable).
- 376 genomas: **3.198 CASES**; mediana 4, media 8,5, máximo 109.
- Global: 1.683 arquitectónicos (IHF), 101 activadores clase I, 13 represores
  estéricos, 10 activadores clase II, 50 represores aguas arriba.

Un CASE es una hipótesis de contexto, no una confirmación. Detalle:
[`CASE_GRAMMAR.md`](CASE_GRAMMAR.md).

---

## 6. Qué sí se puede hacer in silico

1. **Grafo candidato:** nodos σ/TF/operón y aristas con evidencia, confianza y
   `unknown` de signo.
2. **Ciclos topológicos:** detectar σ→operón→TF→σ, TF→σ→operón→TF, etc.
3. **Conservación:** si el ciclo se conserva en genomas emparentados, sube la
   confianza.
4. **Datos públicos:** RegulonDB/DBTBS para signos curados; GEO/ArrayExpress
   para condición, si se consiguen.
5. **Comparación con K-12:** precisión/recall de aristas contra el regulón
   curado.

Nada de eso convierte un ciclo topológico en un lazo validado.

---

## 7. Roadmap in silico realista

| Etapa | Producto | Gate |
|---|---|---|
| A. Grafo candidato | `control_graph.json` + `control_edges.tsv` | aristas con evidencia |
| B. Ciclos topológicos | `control_cycles.tsv` | ciclos de longitud 2–4 |
| C. Signos curados | `control_edges_signed.tsv` | solo con PMID/RegulonDB |
| D. Conservación | `control_edges_conserved.tsv` | ≥2 genomas |
| E. Condición | `control_edges_condition.tsv` | solo si hay datos públicos |
| F. Validación in silico | `control_loops_report.md` | precisión/recall K-12 |

**Gate principal:** sin signo, no se llama “lazo”; se llama
`structural_cycle_candidate`.

---

## 8. Veredicto

- **Meta original:** no alcanzada.
- **Estado:** esqueleto estructural de la red, con sigma, TF, operones y
  módulos.
- **Lo que falta:** signo, condición, feedback, efector y validación.
- **Lo que no se puede hacer sin laboratorio:** confirmar dirección/magnitud
  de un efector o un lazo en vivo.
- **Lo que sí se puede hacer:** grafo candidato, ciclos topológicos,
  conservación y comparación con K-12.

En una frase: **tenemos el mapa de calles, no el sentido de circulación. Para
anotar lazos de control falta el signo, la condición y el feedback; sin
laboratorio, el siguiente paso honesto es un grafo candidato con ciclos
topológicos y confianza, no una red “confirmada”.**

---

_Última modificación: 2026-11-26._
