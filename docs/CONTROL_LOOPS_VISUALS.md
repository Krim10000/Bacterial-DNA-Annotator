# Visualizaciones recomendadas para lazos de control

> **Última modificación:** 2026-11-28
> **Regla:** no mostrar un “hairball” de 2.500 aristas sin filtro. Cada vista
> debe responder una pregunta y dejar visible la evidencia.

## 1. Tarjeta de operón

```text
genes →  promotor sigma  →  TF(s)  →  efector  →  lazo
```

- flechas de genes en el operón;
- badge de sigma con estado (`documented`, `ambiguous`, `unresolved`);
- TF con signo `+`/`−`/`?`;
- efector y enzima;
- estado de sospecha.

Pregunta: “¿qué le pasa a este operón?”

## 2. Diagrama de lazo

Nodos:

```text
TF → operón → enzima → metabolito → TF
```

Colores:

```text
verde   documented
ámbar   motif/candidate
gris    unknown
rojo    missing
```

Pregunta: “¿el lazo se cierra o falta una pieza?”

## 3. Matriz TF × operón

Filas TF, columnas operones, celdas:

```text
+ / − / ? / vacío
```

Con filtros por sigma, confianza y estado. Evita el grafo completo.

Pregunta: “¿qué TF tocan este conjunto de operones?”

## 4. Evidencia por arista

Panel lateral al seleccionar una arista:

```text
capa         documentado | motivo | sigma | operón | efector
fuente       RegulonDB / PWM / GT
condición
signo
estado
citación
```

Pregunta: “¿por qué el sistema cree esta arista?”

## 5. Sigma ambiguo

No mostrar una sola barra. Mostrar:

```text
sigma32  10.858  p=0.109
sigma70   9.680  p=0.109
margen    0.032
```

Con etiqueta:

```text
no distinguible con el PWM actual
```

Pregunta: “¿el sistema puede elegir sigma?”

## 6. “Qué falta”

Panel por operón:

```text
sin sitio PWM
sin efector
sin enzima de ruta
sin dirección
sin GT
```

Pregunta: “¿qué evidencia falta para cerrar el lazo?”

## 7. Qué evitar

- Grafo global sin filtro.
- Grosor de arista como “probabilidad” inventada.
- Color rojo/verde sin leyenda.
- Mostrar `motif` como si fuera `documented`.
- Ocultar `incomplete`.

## 7.1 Infografía lúdica

La pestaña **Infografía** es la primera pestaña y también funciona cuando el
genoma no tiene lazos curados: en ese caso muestra un operón con evidencia.

Muestra:

```text
cadena de ADN con genes del operón
→ promotor/sigma
→ regulador (represor/activador)
→ ruta metabólica
→ condición y sospecha
```

Es una vista divulgativa, no una prueba experimental.

## 8. Orden recomendado

```text
1. tarjeta de operón
2. lazo
3. matriz TF×operón
4. detalle de evidencia
5. qué falta
```
