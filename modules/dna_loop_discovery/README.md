# `dna_loop_discovery`

Prototipo de descubrimiento de **pares candidatos** de sitios de unión a partir
de un PWM y una región genómica. No recibe coordenadas del loop ni offsets de
literatura.

## Flujo

1. Construye un PWM desde sitios de unión del TF (por ejemplo, PRODORIC).
2. Escanea la región del operón en ambas hebras.
3. Deduplica por locus y conserva el mejor score.
4. Empareja sitios dentro de una distancia máxima.
5. Reporta `candidate` / `motif_pair_hypothesis`; **nunca** `loop demostrado`.

## Demo LacI

```bash
python -m modules.dna_loop_discovery \
  --tf LacI --operon lacZYA \
  --out out/dna_loop_discovery/lacZYA
```

El modelo de motivo se construye con los sitios LacI de PRODORIC. No se usan
O1/O2/O3 ni sus distancias como entrada. La evaluación de si O1/O2/O3 aparecen
se hace **después**, como test/benchmark.

## Límites

- Un PWM de dos sitios es débil; puede generar falsos positivos.
- `candidate` significa "sitio PWM + pareja dentro de distancia", no unión.
- La geometría de fase se reporta como característica; no se usa como verdad.
- No demuestra el loop: para eso hacen falta 3C/ChIP-exo/footprint/reportero.


## Resultado LacI (test)

Con un PWM de 2 sitios PRODORIC se recuperan O1, O2 y O3 (O2 no está en el
PWM). Los pares top son O1–O3 (92 pb) y O1–O2 (401 pb). Ver
`docs/DNA_LOOP_DISCOVERY.md`.

---

_Última modificación: 2026-11-30._


## Fase

`phase_score` es una capa continua (gaussiana, sigma 2.5 pb) sobre la distancia
a cara entera o media cara. No filtra: `intermediate` conserva score > 0. El
peso se controla con `--phase-weight` (0.5 por defecto).
