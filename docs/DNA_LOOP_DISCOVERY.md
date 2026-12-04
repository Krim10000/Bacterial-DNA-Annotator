# Descubrimiento de loops de ADN

> **Aviso:** el prototipo con PRODORIC es un **control positivo**, no la
> herramienta final. La validación anti-tautología está en
> [`DNA_LOOP_ABINITIO_PROTOCOL.md`](DNA_LOOP_ABINITIO_PROTOCOL.md). LacI no
> cuenta como prueba de descubrimiento: se usó para diseñar.

> **Última modificación:** 2026-11-30
> **Estado:** prototipo de descubrimiento; `candidate` no es un loop demostrado.
> **Archivos:** [`modules/dna_loop_discovery/`](../modules/dna_loop_discovery/),
> [`tests/test_dna_loop_discovery.py`](../tests/test_dna_loop_discovery.py).

## Qué cambia

`dna_loop` evalúa pares de sitios que ya recibe. Este módulo agrega la pieza
que faltaba: **descubrir los sitios y los pares candidatos a partir de un
modelo de unión del TF**, sin recibir las coordenadas ni los offsets del loop.

La entrada es:

- genoma;
- anotación de operones (para definir la región a escanear);
- un **PWM de unión del TF** (PRODORIC, SELEX, ChIP, estructura).

No se usa la respuesta del loop: ni O1/O2/O3, ni 92/401 pb, ni la literatura
del loop. La evaluación contra esos datos se hace **después**, como test.

## PWM y degeneración

El PWM **sí** está pensado para motivos degenerados: puntúa cada posición con
una distribución A/C/G/T, en vez de exigir una secuencia exacta. En LacI, O2
no está en los dos sitios de PRODORIC y aun así se recupera porque comparte la
preferencia de bases, no una cadena idéntica.

La prueba de “motivos repetidos” que dio 137 candidatos era **sin PWM**: usar
k-mers exactos es justamente lo que el PWM evita. Un PWM de 2 sitios es débil,
pero ya maneja la degeneración.

## Fase: qué es y cómo se usa

La fase es la posición relativa de dos sitios sobre la doble hélice, usando un
período ideal de **10.5 pb**:

- `distance / 10.5` da los giros totales;
- la parte fraccionaria, en grados, es `phase_deg`;
- si está cerca de un giro entero → `same_face`;
- si está cerca de medio giro → `opposite_face`;
- si no está a ≤1.5 pb de ninguno → `intermediate`.

Para LacI:

| Par | Distancia | Giros | Fase | Desviación | Clase |
|---|---:|---:|---:|---:|---|
| O1–O3 | 92 pb | 8.762 | 274.3° | 2.5 pb al entero, 2.7 al medio | `intermediate` |
| O1–O2 | 401 pb | 38.190 | 68.6° | 2.0 pb al entero, 3.2 al medio | `intermediate` |

`intermediate` **no significa imposible**: el modelo asume B-DNA rígido y no
incluye bending/untwisting inducido por LacI. Por eso la fase se usa como capa
blanda, no como filtro. Si se usara como filtro, O1–O2 y O1–O3 quedarían fuera.

### Capa de fase

El prototipo agrega un `phase_score` continuo y un **ensamble de períodos**:

```text
por período p en [10.3, 10.4, 10.5, 10.6, 11.1]:
    score_p = max(
      exp(-0.5 * (dev_same_p / 2.5 pb)^2),
      exp(-0.5 * (dev_opposite_p / 2.5 pb)^2)
    )
phase_score_ensemble = media(score_p)
```

El período 10.3 está respaldado por GalR (~11 giros/113 pb); 11.1 está medido
en AraC; 10.4–10.6 son interpolación. **No se incluye 10.2**: solo era un
ejemplo ilustrativo para LacI, incluirlo sería tuning al caso conocido.

Se suma al ranking con `--phase-weight` (0.5 por defecto). Así:

- una fase intermedia conserva score >0 (no se descarta);
- una fase exacta suma, pero no domina el motivo ni el promotor;
- el peso es configurable y debe calibrarse con datos independientes;
- se reporta `phase_classes` como rango de sensibilidad, no como verdad.

Con LacI, agregar la capa **no cambia el top 2**: O1–O3 (26.27) y O1–O2
(16.19). O2–O3 tiene mejor ensamble (0.938) pero queda tercero porque su
motivo/promotor es más débil. Eso muestra que la fase sola puede favorecer
pares no funcionales; debe combinarse.

## Flujo

1. Construir un PWM con los sitios de unión del TF.
2. Escanear la región del operón en ambas hebras.
3. Mapear coordenadas y deduplicar por locus.
4. Emparejar sitios dentro de una distancia máxima.
5. Rankear por score de motivo, cercanía al promotor y distancia.
6. Reportar `candidate` / `motif_pair_hypothesis`; nunca `loop demostrado`.

La fase helicoidal se reporta como **característica**, no como filtro. Si se
usara como filtro, O1–O2 y O1–O3 quedarían fuera por fase intermedia.

## Demo LacI

```bash
python -m modules.dna_loop_discovery \
  --tf LacI --operon lacZYA \
  --out out/dna_loop_discovery/lacZYA
```

El PWM se construye con los dos sitios LacI de PRODORIC
(`data/regulatory/external/prodoric/prodoric_binding_sites.tsv`). Esos dos
sitios corresponden a O1 y O3. **O2 no está en el PWM**: se recupera por
generalización del motivo.

### Resultado del escaneo

| Sitio | Coordenadas | Hebra | Score | ¿En el PWM? |
|---|---|---|---:|---|
| O2 | 365922–365942 | + | 11.73 | No |
| O1 | 366323–366343 | − | 21.86 | Sí |
| O3 | 366415–366435 | − | 21.86 | Sí |
| extra | 367685–367705 | − | 10.26 | No |

Se recuperan **3/3 operadores**. Hay un sitio extra; no se afirma que sea falso
ni que sea un operador: es un candidato PWM más.

### Pares top

| Rank | Par | Distancia | Fase 10.5 | `phase_score` | `ensemble` | Score total | Estado |
|---:|---|---:|---|---:|---:|---:|---|
| 1 | O1–O3 | 92 pb | 274.3° (`intermediate`) | 0.607 | 0.755 | 26.27 | `candidate` |
| 2 | O1–O2 | 401 pb | 68.6° (`intermediate`) | 0.726 | 0.857 | 16.19 | `candidate` |
| 3 | O2–O3 | 493 pb | 342.9° (`same_face`) | 0.980 | 0.938 | 15.98 | `candidate` |

O1–O3 y O1–O2 son los pares conocidos. El ranking no usó sus distancias: salen
del PWM y del emparejamiento. La fase intermedia no los elimina; se reporta.

## Cómo aplicarlo a otro TF

```bash
python -m modules.dna_loop_discovery \
  --tf AraC --operon araBAD \
  --operons data/regulation/<genoma>/operons.tsv \
  --genome data/<genoma>.fna \
  --prodoric <sitios_del_tf.tsv> \
  --out out/dna_loop_discovery/araBAD
```

Requisitos:

- el TF debe tener sitios/PWM en una fuente de unión;
- el operón debe estar anotado;
- si el PWM viene de otra base, adaptar el lector o exportarlo al formato de
  PRODORIC.

## Límites

- El PWM de LacI tiene solo 2 sitios; es débil y puede generar falsos positivos.
- `candidate` significa "sitio PWM + pareja dentro de distancia"; no es unión
  demostrada ni loop demostrado.
- La fase no demuestra ni descarta el loop; se reporta y se usa como capa
  blanda. El peso 0.5 no está calibrado contra un gold multi-TF.
- Un resultado en LacI no garantiza rendimiento en otros TFs. Falta un
  benchmark multi-TF con positivos y negativos independientes.
- Para demostrar el loop hacen falta 3C/4C, ChIP-exo, footprint o reportero.
- Si no hay PWM ni datos de unión del TF, el problema no es identificable solo
  con la secuencia: cualquier método necesitaría una prior de especificidad.

## Créditos

- Sitios LacI: PRODORIC 2021.9, vía
  `data/regulatory/external/prodoric/prodoric_binding_sites.tsv`.
- Genoma: `data/allostery/work/ecoli_k12.fna` (NC_000913.3).
- Geometría: `modules/dna_loop/geometry.py` del proyecto.
- Sin código de terceros.
