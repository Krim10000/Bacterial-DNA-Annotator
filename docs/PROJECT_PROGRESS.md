# ¿Qué porcentaje llevamos?

> **Respuesta corta:** ~**60 %** si la meta es “anotar la gramática de control
> con evidencia y límites”. ~**75 %** si se mira solo la infraestructura
> estructural. ~**10–15 %** si se exige un lazo validado experimentalmente.
>
> El porcentaje depende del denominador. No es lo mismo “tener el mapa” que
> “tener el circuito confirmado”.

---

## 1. Rúbrica

| Capa | Peso | Score | Aporte |
|---|---:|---:|---:|
| Genoma, genes, proteínas | 15 % | 92 | 13,8 |
| Función/EC/rutas | 10 % | 75 | 7,5 |
| Operones/promotores | 10 % | 75 | 7,5 |
| Sigma factors | 15 % | 60 | 9,0 |
| TF: inventario, familia, efector | 15 % | 55 | 8,3 |
| Sitios de unión y CASES | 15 % | 45 | 6,8 |
| Lazos/feedback | 10 % | 20 | 2,0 |
| Validación/benchmark | 5 % | 30 | 1,5 |
| GUI/reproducibilidad | 5 % | 85 | 4,3 |
| **Total** | **100 %** | — | **~60 %** |

Los pesos no son biología: son prioridades del proyecto. Si se pondera más la
validación, el número baja; si se pondera más la infraestructura, sube.

---

## 2. Por capa

### 2.1 Genoma/genes/proteínas — 92 %

- 401 genomas, CDS/ARN, proteomas, funciones por homología.
- Es la capa más madura.

### 2.2 Función/EC/rutas — 75 %

- DIAMOND/Swiss-Prot, EC, Rhea, cierres metabólicos.
- Quedan desconocidas y anotaciones heredadas.

### 2.3 Operones/promotores — 75 %

- 786.805 operones; promotores F1 0,80; cobertura 66 %.
- No todos los promotores tienen caja canónica.

### 2.4 Sigma — 60 %

- 73.202 asignaciones; 2.135 factores contables.
- K-12 top-1 57,0 % vs mayoría 62,6 %.
- σ38 en Subtilis usa PWM ajeno (AUC 0,276); módulos K-12 0 FDR.
- **No es un clasificador validado**; es un generador de hipótesis.

### 2.5 TF: inventario, familia, efector — 55 %

- K-12: 261 candidatos, 105 represores, 68 con efector, 82 PWM.
- RegulonDB completo: 4.098 CASES curados (1.796 activadores, 2.080
  represores, 214 duales, 318 TF).
- Falta enumerar activadores propios y asignar familia/efector a todos.
- La familia sola no decide: balanced accuracy 0,423; ESM-2 0,585.

### 2.6 Sitios de unión y CASES — 45 %

- 65 CASES locales K-12 con posición; 4.098 CASES curados sin posición.
- Bug de escaneo corregido, pero los sitios actuales son del promotor del TF,
  no de todas las dianas.
- Falta escanear 82 PWM contra 2.544 operones.

### 2.7 Lazos/feedback — 20 %

- Grafo K-12: 31 motivos, 60 co-regulaciones, **0 ciclos**.
- 0 aristas TF→gen sigma; sin esa vuelta no hay feedback cerrado.
- Los 5 FFL son de confianza baja.
- Hay topología, no control dinámico.

### 2.8 Validación/benchmark — 30 %

- Gold K-12/Subtilis, capas y features.
- No hay laboratorio; no hay gold negativo; no hay validación de lazos.
- Los 6 mecanismos no tienen benchmark.

### 2.9 GUI/reproducibilidad — 85 %

- Vista Sigma, navegador, módulos, pipeline, tests, docs.
- Falta mostrar CASES/reguladores de forma más directa.

---

## 3. Qué significa 60 %

- **Como mapa estructural:** ~75 %.
- **Como gramática de control candidata:** ~60 %.
- **Como red funcional validada:** ~10–15 %.
- **Como lazos de feedback confirmados:** ~0 %.

No es un 60 % de “biología resuelta”. Es un 60 % de **infraestructura para
leer el código con contexto**, con errores que se propagan.

---

## 4. Qué falta para subir

| Prioridad | Qué | Impacto |
|---|---|---|
| 1 | Escanear 82 PWM en promotores de operones | **hecho**: P 0,036 / R 0,498 con umbral; top-1 P 0,671 |
| 1b | Cruzar PWM + sigma + función | **hecho**: el promedio empeora top-1 (0,671→0,329); usar filtro, no rerank |
| 1c | Segundo cruce con TF-RISet | **hecho**: 5.785 sitios, 5.517 mapeados, 3.422 con sigma edge |
| 1d | Modelo de estado de ruta | **piloto**: 4 rutas curadas (lactosa, arabinosa, maltosa, trp) |
| 1e | Ensamblaje de lazos por piezas | **prueba**: K-12 completo; no anotada parcial, sin falso lazo |
| 1f | Generalización a 5 rutas | **hecho**: K-12 5/5 completas; no anotada 0/5, faltantes explícitos |
| 1g | Partners de reguladores | **hecho**: 2.254 STRING K-12; 9.328 en 441 genomas; 66 anti-sigma |
| 1h | Sitios/bolsillos | **parcial**: 35 TF con UniProt sites; sin diccionario bolsillo→función |
| 1i | Estructuras Kaggler | **74 %** de 3.931 blancos con AFDB∪Kaggler; 1.024 sin estructura |
| 1j | Ingesta Kaggler | **hecho**: catálogo incremental, tiers A/B/C, cobertura por genoma |
| 1k | StructureStore | **hecho**: API reusable; features escasas (14 ligandos, 0 sitios) |
| 1l | Cola cuaternaria | **hecho**: 8 listos, 268 falta un partner, 9.052 sin estructura |
| 1m | P2Rank tier A | **prueba**: 8 estructuras, 48 pockets; lote reusable |
| 1n | Inputs de complejos | **hecho**: 10 FASTA A/B, 3 controles; falta modelador |
| 1o | Ingesta ipTM/PAE | **hecho**: parser AF/Boltz sin GPU |
| 2 | Enumerar activadores, no solo represores | completa la otra mitad |
| 3 | Asignar posición → CASE | clase I/II/estérico/looping |
| 4 | TF→gen sigma | habilita ciclos |
| 5 | Expresión/perturbación pública | condición y signo |
| 6 | Validación held-out | baja el overfitting |
| 7 | Estructura para familia/interfaz | prioriza, no confirma |

---

## 5. Frase

**Vamos ~60 % de la gramática candidata, ~75 % del mapa estructural y ~10–15 %
de la validación. Lo que falta no es una capa más: es escanear los sitios de los
TF en las dianas, enumerar activadores y cerrar TF→sigma para que haya ciclos.**

---

_Última modificación: 2026-11-26._
