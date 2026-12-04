# Prompt para el agente de torsión / topología del ADN

Copia el bloque siguiente en otro agente. El objetivo es que implemente los
componentes que faltan sin tocar los módulos existentes.

```text
Trabaja en /home/camilo/Documentos/GitHub/DNA_TOKEN_BAC/dna_poc.

No modifiques módulos existentes, webapp, docs existentes, créditos ni datos.
Crea únicamente:
- modules/dna_topology/ (ya existe una base; extiéndela sin romperla)
- modules/dna_architectural/ (nuevo, si separas proteínas arquitectónicas)
- modules/dna_loop/ (nuevo, para loops físicos de ADN)
- tests/test_dna_* correspondientes
- docs/DNA_TOPOLOGY_COMPONENTS.md

Contexto:
- `dna_topology` actual solo implementa features de secuencia:
  A-tracts, AT-richness, curvatura proxy, bendability, GC skew.
- No mide supercoiling, ΔLk, topoisomerasas, loops O1/O2/O3 ni ocupación.
- `control_loops` usa "ciclo regulatorio", no loop de ADN.
- No hay gold de torsión ni de loops.

Objetivo:
1. Separar cinco componentes:
   a. features de arquitectura del ADN (extender dna_topology);
   b. proteínas arquitectónicas H-NS/Fis/IHF/HU/StpA (no operadores discretos);
   c. supercoiling/torsión (ΔLk, topoisomerasas) como interfaz, no como medición;
   d. loops de ADN (LacI O1/O2/O3, distancia, orientación, fase);
   e. ocupación/roadblock (RNAP, nucleoide, competencia).
2. Cada componente debe declarar:
   - inputs y outputs;
   - estados candidate/no_evidence/not_checked;
   - límites y gold ausente;
   - integración con `control_loops`, `sigma_general`, `tf_candidates`.
3. `dna_loop`:
   - recibe sitios (PWM o coordenadas), distancia, orientación;
   - calcula fase helicoidal y compatibilidad geométrica;
   - no afirma loop sin evidencia;
   - LacI es caso de estudio, no entrenamiento.
4. `dna_architectural`:
   - features de secuencia y presencia de NAPs;
   - no confundir presencia de proteína con unión;
   - H-NS/Fis/IHF/HU no son operadores discretos.
5. Benchmarks:
   - no_gold para torsión/loops;
   - K-12/DBTBS solo como referencia parcial;
   - negativos shuffled y regiones codificantes;
   - no inventar F1.
6. Tests sintéticos, sin red, sin datos reales.
7. README con fecha, herramientas, créditos, benchmark.
8. No commit.

Entregables:
- módulos y tests;
- `docs/DNA_TOPOLOGY_COMPONENTS.md` con el plan de componentes, interfaces,
  datos necesarios y límites;
- informe de qué se implementó y qué quedó como interfaz.

No presentar proxies como mediciones.
No presentar presencia de NAP como unión.
No presentar un loop candidato como loop demostrado.
```

## Regla

```text
arquitectura ≠ supercoiling
presencia ≠ unión
loop candidato ≠ loop demostrado
LacI O1/O2/O3 ≠ ciclo regulatorio
```

---

_Última modificación: 2026-11-29._
