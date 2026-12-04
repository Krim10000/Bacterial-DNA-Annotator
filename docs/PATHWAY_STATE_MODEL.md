# Modelo de estado de ruta: la idea que faltaba

> **Tu intuición es correcta:** una ruta no es una lista de genes. Es una
> **máquina de estados**:
>
> ```text
> estado por defecto → señal → sensor/regulador → activación o desrepresión
> → genes de la ruta → producto → feedback
> ```
>
> Eso es lo que permite decir “esta ruta está apagada por defecto y se enciende
> con lactosa”, en vez de solo “hay un sitio CRP cerca de lacZ”.

---

## 1. Las tres capas

| Capa | Qué responde | Ejemplo lactosa |
|---|---|---|
| Ruta metabólica | qué genes/enzimas | `lacZ`, `lacY`, `lacA` |
| Regulación | quién la prende/apaga | CRP-cAMP activa; LacI reprime |
| Estado | en qué condición | glucosa baja + lactosa |

La capa que faltaba es la tercera: **estado**.

---

## 2. Esquema propuesto

Cada ruta curada debería tener:

| Campo | Significado |
|---|---|
| `default_state` | `off`, `on`, `on_if_no_trp`… |
| `input_metabolite` | señal externa |
| `direct_signal` | metabolito que actúa directamente |
| `signal_source` | cómo se genera (transporte, enzima, cascada) |
| `sensor_regulator` | TF/sigma/TCS que detecta |
| `regulator_role` | activador, represor, dual |
| `co_regulator` | segunda señal |
| `sigma` | promotor |
| `logic` | `AND`, `NOT`, `OR` |
| `feedback` | si el producto de la ruta alimenta la señal |

---

## 3. Lactosa: el caso completo

```text
lacZYA
default_state = off
input = lactosa
direct_signal = alolactosa
signal_source = lactosa entra por LacY; LacZ la convierte en alolactosa
sensor = LacI (represor)
co_regulator = CRP-cAMP (activador)
sigma = sigma70
logic = (CRP-cAMP) AND NOT (LacI)
feedback = LacZ produce alolactosa; el basal permite arrancar
```

### Estado 1: sin lactosa, con glucosa

```text
LacI unido → OFF
CRP-cAMP bajo → sin activación
```

### Estado 2: con lactosa, con glucosa

```text
alolactosa → LacI se libera
pero CRP-cAMP bajo → activación débil
```

### Estado 3: con lactosa, sin glucosa

```text
alolactosa → LacI se libera
cAMP alto → CRP-cAMP activa
→ ON
```

Eso es la compuerta AND real, no una flecha.

---

## 4. Lo que esto mejora en el cruce

Sin modelo de estado, el cruce dice:

```text
CRP tiene sitio en lacZ → posible activación
LacI tiene sitio en lacZ → posible represión
```

Con modelo de estado, dice:

```text
lactosa presente + glucosa baja
→ alolactosa libera LacI
→ cAMP activa CRP
→ lacZYA ON
```

Y permite **descartar**:

- si no hay lactosa, no se espera inducción;
- si hay glucosa, la activación por CRP es débil;
- si falta LacI, el default no es “off”;
- si falta LacZ, no se genera alolactosa (feedback roto).

Eso es contexto, no solo secuencia.

---

## 5. Por qué ayuda a hacer mejores cruces

1. **Restringe candidatos:** solo importan reguladores cuyo efector esté
   conectado a la ruta.
2. **Predice signo:** activador/represor según estado y señal.
3. **Detecta piezas faltantes:** si la ruta está apagada y no hay sensor, el
   modelo está incompleto.
4. **Explica falsos positivos:** un sitio PWM sin efector conectado no es un
   CASE, es un sitio.
5. **Permite cascadas:** señal → enzima → metabolito → TF → ruta.
6. **Ordena experimentos:** qué metabolito medir, qué mutante hacer.

---

## 6. Lo que no resuelve

- **Estado por defecto no siempre es “off”:** biosíntesis suele ser “on” hasta
  que el producto la reprime.
- **Crosstalk:** una ruta puede tener varias entradas.
- **Condición:** sin expresión/perturbación, el estado es una hipótesis.
- **Reguladores no caracterizados:** si falta el sensor, el estado queda
  `unknown`.
- **Transferencia a 400 genomas:** la ruta puede estar, pero el regulador no.

---

## 7. Piloto de rutas curadas

Dejé un primer piloto en
[`data/sigma/pathways/pathways.tsv`](../data/sigma/pathways/pathways.tsv):

| Ruta | Default | Señal | Regulador | Lógica |
|---|---|---|---|---|
| Lactosa | off | lactosa/alolactosa | LacI, CRP | `(CRP-cAMP) AND NOT LacI` |
| Arabinosa | off | L-arabinosa | AraC, CRP | `(AraC-ara) AND (CRP-cAMP)` |
| Maltosa | off | maltotriosa | MalT | `MalT-maltotriosa-ATP` |
| Triptófano | on_if_no_trp | Trp | TrpR | `NOT TrpR-Trp` + atenuación |

No es una colección completa: es el **formato** que debería tener el set.

---

## 8. Cómo se conecta con lo que ya hay

```text
pathway_state
  × site_cases (TF-RISet)
  × regulondb_cases (TF→gen)
  × sigma_cases (sigma→gen/TU)
  × tf_sites (PWM)
  × modules/rutas
  = CASE con estado esperado
```

El `pathway_state` no reemplaza nada: **da el contexto** que faltaba.

---

## 9. Con incertidumbre

La tabla booleana es un ideal. La versión real es un **estado de creencia**:
ver [`PATHWAY_UNCERTAINTY.md`](PATHWAY_UNCERTAINTY.md) y
[`lactose_uncertain.json`](../data/sigma/pathways/lactose_uncertain.json).

## 10. Frase

**Una ruta curada no es solo “estos genes hacen lactosa”: es “esto está apagado
por defecto, esta señal lo enciende, este regulador lo desreprime, y este
producto alimenta la señal”. Sin esa capa, el cruce es topología; con esa capa,
es gramática de estados.**

---

_Última modificación: 2026-11-26._
