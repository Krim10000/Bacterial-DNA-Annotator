# ¿Cuántos TF esperar en un cromosoma bacteriano?

> **Última modificación:** 2026-11-27
> **Respuesta corta:** decenas a varios cientos de TF **diferentes**; casi
> siempre **una copia por gen**. Las copias múltiples aparecen como parálogos
> de familia, no como regla.

## 1. Diferentes TF por cromosoma

No hay un número universal. Depende de tamaño del genoma, estilo de vida y
filo:

| Estilo de vida / genoma | TF diferentes esperables |
|---|---|
| endosimbionte / intracellular obligado (0,5–1,5 Mb) | ~10–60 |
| bacteria libre pequeña (1,5–3 Mb) | ~60–150 |
| bacteria libre típica (3–5 Mb) | ~100–300 |
| genoma grande / suelo (5–10 Mb) | ~200–600 |
| genomas muy grandes (>10 Mb) | ~500–1.000 |

Son órdenes de magnitud, no una ley. Un genoma pequeño puede tener más TF de
los esperados si tiene mucha regulación; uno grande puede tener menos si es
muy especializado.

## 2. Proyecto

| Genoma | TF curados | Proteínas | Comentario |
|---|---:|---:|---|
| K-12 | **243** | 4.300 | RegulonDB, gold |
| *B. subtilis* | **79** únicos en PRODORIC (60 mapeados) | 4.329 | gold incompleto |
| *P. aeruginosa* PAO1 | **40** mapeados de PRODORIC | 5.573 | gold incompleto |
| 442 genomas | mediana **88** candidatos `other_regulator + sigma_regulator` | mediana 2.136 | predicción, no gold |

Distribución de candidatos en 442 genomas:

```text
p10   12
p25   46
p50   88
p75  151
p90  220
máx  592
```

Proporción mediana: **3,1 %** del proteoma; p90 **4,5 %**; máximo **7,1 %**.

K-12: 243/4.300 = **5,7 %**.

Los candidatos de `protein_class` no son gold; incluyen reguladores no-TF y
falsos positivos. El número real de TF curados suele ser menor.

## 3. ¿Varias copias?

Distinguir:

1. **TF diferentes** — sí, cientos.
2. **Parálogos de la misma familia** — común (LysR, TetR, response regulators,
   sigma).
3. **Copias del mismo gen** — raro; normalmente una por cromosoma.

Reglas prácticas:

- un TF de secuencia específica suele tener **una copia**;
- las familias expandidas pueden tener 5–20 parálogos;
- los sigma son genes distintos (`rpoD`, `rpoS`, `rpoH`…), no copias idénticas;
- los sistemas de dos componentes suelen tener decenas de pares, no copias del
  mismo par;
- plásmidos y genomas accesorios pueden añadir copias, pero no son el
  cromosoma principal;
- la amplificación génica existe bajo selección, pero no es la norma estable.

## 4. Implicación para el anotador

- No usar un número fijo de TF por genoma.
- Comparar contra el tamaño del proteoma y el filo.
- Un genoma con 500 candidatos no es “mejor”; puede ser sobrerrepresentación.
- Un genoma con 20 no es “peor”; puede ser un endosimbionte.
- Las copias de familia se tratan como parálogos, no como duplicados exactos.
- El contexto (operón, estructura, linaje) decide cuál se expresa/funciona.

## 5. Frase

**Cientos de TF diferentes es normal; varias copias del mismo TF no. Lo que
cambia entre especies es el repertorio, no una cuota fija.**
