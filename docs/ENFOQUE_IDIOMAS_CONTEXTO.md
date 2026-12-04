# Enfoque: ADN, ARN y proteínas son idiomas; el contexto es rey

> **Última modificación:** 2026-11-27
> **Qué es:** el principio de diseño del anotador. No es una metáfora decorativa:
> cambia qué evidencia se acepta, cómo se combina y qué se declara `unknown`.

## 1. Tres idiomas, no tres listas

```text
ADN      → genes, operones, promotores, sitios, sintenía
ARN      → transcripción, procesamiento, ncRNA, TSS/TTS
proteína → plegado, dominio, complejo, bolsillo, función
```

Cada uno tiene **gramática**:

| Nivel | ADN | ARN | Proteína |
|---|---|---|---|
| unidad | gen | transcrito | dominio |
| frase | operón | unidad transcripcional | arquitectura |
| párrafo | regulón | red de expresión | complejo/ruta |
| contexto | vecindad, sintenía | condición, sigma | estructura, cofactor |

Un gen aislado no “es” una función. Un motivo aislado no “es” un TF. Un bolsillo
aislado no “es” un cofactor.

## 2. Contexto es rey

La misma secuencia puede significar cosas distintas según:

- el operón en el que está;
- el promotor y el sigma que la transcriben;
- los genes vecinos y su conservación;
- el complejo del que forma parte;
- el bolsillo y su cofactor;
- el linaje y la condición.

Por eso el proyecto no busca una etiqueta única, sino una **red de evidencia**.

## 3. Consecuencias para el pipeline

1. **No hay un score único.** Cada capa declara fuente, evidencia y confianza.
2. **La anotación no es el punto de partida.** Es evidencia de contraste.
3. **La estructura no es un oráculo.** Es geometría, familia e interfaz.
4. **El operón no es una prueba.** Es contexto de co-regulación y complejo.
5. **La ortología no es experimento.** Transfiere reglas, no verdades.
6. **`unknown` es una salida válida.** No es un negativo.
7. **Las reglas se cruzan entre gold sets.** K-12 y *B. subtilis* calibran;
   no definen toda la biología.
8. **Cada especie conserva su contexto.** No se calibra un filo sin gold.

## 4. Cómo se traduce en los módulos

```text
tf_candidates   dominio + arquitectura + homología + componente + operón
control_graph   TF → sigma → operón
complexes       subunidades + vecindad + conservación
pockets         geometría
pocket_metals   evidencia de cofactor
structure       Foldseek/PDB/AFDB
```

El contexto no se usa para “confirmar” una predicción: se usa para **acotar**,
**priorizar** y **marcar revisión**.

## 5. Regla de lectura

```text
secuencia → hipótesis
contexto  → prioridad
estructura→ familia/interfaz
gold      → calibración
experimento→ validación
```

Sin las cinco, hay anotación; no hay comprensión.

## 6. Frase

**No estamos leyendo una lista de genes; estamos leyendo un texto en tres
idiomas. La secuencia da las palabras; el contexto da el significado.**
