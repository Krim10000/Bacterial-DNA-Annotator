# Plan CPU-only con las 2.178 plegadas

## Estado

- 2.178 cortas plegadas.
- 7.114 clusters.
- 15.012 proteínas.
- 370 genomas.
- Faltan 392 cortas y 169 largas.

## Prioridad CPU

```text
1. Grafo de familias
2. Contexto génico
3. Bolsillos/sitios
4. Evidencia negativa
5. Matriz
6. Docking selectivo
```

## 1. Grafo de familias

### Secuencia

- MMseqs2 o CD-HIT.
- Clusters 90/70/50/30%.
- Representantes.

### Estructura

- Foldseek all-vs-all de las 2.178.
- Clusters por TM-score/fold.
- Intersección secuencia–estructura.

### Salida

- FAM_xxxx.
- Miembros.
- Representante.
- Consistencia secuencia/estructura.

## 2. Contexto génico

- 400 genomas.
- Ventana ±5 genes.
- Misma hebra/contig.
- Conservación de vecindad.
- Sintenía.
- Vecinos conocidos.
- Coocurrencia.

### Salida

- `context_score`.
- Candidatos a operón.
- Candidatos a complejo.

## 3. Bolsillos y sitios

- P2Rank sobre representantes de alta confianza.
- Mapeo M-CSA por alineamiento.
- AlphaFill solo seleccionados.
- TMHMM/Phobius para membrana.

### Salida

- bolsillo;
- cofactor;
- posible sitio catalítico;
- localización.

## 4. Evidencia negativa

- calidad del ORF;
- inicio/RBS;
- longitud;
- solapamiento;
- conservación;
- pLDDT/pTM.

### Salida

- `dubious_orf`;
- `no_evidence_for_X`.

## 5. Matriz

Aplicar `FAMILY_IDENTIFICATION_MATRIX.md`.

### Salida

- total;
- nivel A/B/C/D;
- clase tentativa;
- límites.

## 6. Docking selectivo

Solo top 20–50:

- Vina/Gnina en CPU;
- sustrato/cofactor conocido;
- no docking ciego masivo.

## Coste/tiempo

| tarea | CPU |
|---|---|
| MMseqs2 | minutos |
| Foldseek all-vs-all | decenas de minutos |
| contexto génico | <1 h |
| P2Rank 2k | horas |
| M-CSA seleccionado | horas |
| docking top | horas |

## Lo que NO haría en CPU

- AlphaFold-Multimer.
- ESMFold de las 169 largas.
- MD de 2k proteínas.
- Docking ciego masivo.

## Regla

> **CPU sirve para familias, contexto, bolsillos y priorización. La GPU se reserva para plegar y para complejos seleccionados.**

---

_Última modificación: 2026-11-26._
