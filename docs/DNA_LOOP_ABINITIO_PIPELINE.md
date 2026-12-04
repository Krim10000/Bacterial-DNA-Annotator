# Pipeline ab initio por especie

> **Última modificación:** 2026-11-30
> **Estado:** implementado como generador de candidatos; sin gold por especie.
> **Código:** [`modules/dna_loop_abinitio/`](../modules/dna_loop_abinitio/)
> **Tests:** [`tests/test_dna_loop_abinitio.py`](../tests/test_dna_loop_abinitio.py)

## Qué hace

Dado un genoma local y su anotación, produce:

- motivos de novo en promotores;
- sitios candidatos;
- pares de sitios dentro de 40–1000 pb;
- ranking global y **mejor candidato por operón**;
- comparación con `dna_sites.tsv` y con loops previos si existen.

No descarga nada. No usa PRODORIC, RegulonDB, operadores ni PWM curadas.

## Uso

```bash
python -m modules.dna_loop_abinitio \
  --genome GCF_007990505.1_ASM799050v1 \
  --out out/dna_loop_abinitio/GCF_007990505.1_ASM799050v1
```

Opciones útiles:

```text
--max-operons 0          todos los operones (default)
--top-motifs 4
--min-pwm-score 8
--scan-radius 1000
--min-loop-distance 40
--max-loop-distance 1000
--max-pairs-per-operon 2
--max-total-pairs 100
--operon lacZYA          filtrar salida
```

## Salidas

| Archivo | Contenido |
|---|---|
| `motifs.tsv` | semilla, consenso, PWM, información, enriquecimiento, ventanas |
| `sites.tsv` | sitios PWM por motivo, operón y distancia al TSS |
| `loop_candidates.tsv` | pares rankeados globalmente |
| `loop_candidates_by_operon.tsv` | mejor par por operón |
| `summary.json` | parámetros, conteos, comparación y límites |

Campos clave de `loop_candidates*`:

- `candidate_tf`, `tf_source`, `tf_distance`: TF candidato en el mismo operón o
  a ≤10 kb (`neighbor`);
- `distance_bp`, `orientation`;
- `phase_class` (10.5), `phase_score_ensemble`, `phase_classes`;
- `score`, `tier` (`A_tf_context` / `B_motif_pair`);
- `curated_site_overlap`, `previous_loop_overlap`;
- `status=candidate`, `claim_level=abinitio_motif_pair_hypothesis`,
  `loop_demonstrated=no`.

## Algoritmo

```text
operones + TSS aproximado
  → ventanas upstream 250 pb
  → k-mers 6/7/8 pb enriquecidos vs promotores barajados
  → filtro de motivos sin G/C y baja complejidad
  → PWM 12–14 pb (semilla + 3 pb flanco, ≤1 mismatch)
  → escaneo TSS ±1 kb, ambas hebras
  → deduplicar y asignar al TSS más cercano
  → pares 40–1000 pb
  → fase ensemble 10.3–11.1 + promotor + TF
  → ranking global + top por operón
```

### Filtros

- semilla en ≥3 ventanas y ≤20% de las ventanas;
- enriquecimiento ≥3;
- PWM con ≥4 sitios e información ≥6 bits;
- score PWM ≥8;
- par con al menos un sitio a ≤500 pb del TSS;
- máximo 2 pares por operón.

## Comparación con lo existente

El `summary.json` reporta:

- `curated_sites_available`;
- `previous_loop_pairs_available`;
- `pairs_with_curated_site_overlap`;
- `pairs_with_previous_loop_overlap`.

Para la mayoría de las 400 especies esos archivos no existen; el pipeline lo
declara en vez de inventar una comparación.

## Corrección aplicada (2026-11-30)

Se cambiaron tres cosas para reducir el falso negativo de `araBAD`:

- fondo **barajado de promotores** en vez de codificante;
- k-mers de **6, 7 y 8** pb, no solo 7;
- filtro de motivos **sin G/C** y baja complejidad;
- PWM de 12–14 pb (flanco 3), no 11.

Resultado: `araBAD` **ya no desaparece**. Con 60 operones aparece como candidato
con TF contextual `araC`, pero a **824 pb**, no a los 211 pb documentados.
`lacZYA` aparece a 466/111 pb, no a 401/92. Sigue sin ser una validación: el
cuello de botella ahora es el motivo, no la distancia.

## Prueba en K-12

Con 500 operones, `lacZYA` aparece como **mejor candidato de su operón**:

- par de ~466 pb y ~111 pb (según la corrida);
- `candidate_tf=lacI`, `tf_source=neighbor`.

Las distancias conocidas son 401 y 92 pb; los sitios del PWM están desplazados,
así que no coinciden exactamente. **No es una validación**: es una señal de que
la tabla por operón puede rescatar casos que el top global tapa.

## Límites

- Motivo de novo ≠ TF nombrado.
- Par de motivos ≠ loop demostrado.
- El ranking global tiene pares genéricos; usar `by_operon`.
- No hay gold por especie; no hay F1.
- Un genoma + proteoma no asigna especificidad; multi-genoma queda para
  después.
- La fase es una capa blanda; `intermediate` no se filtra.
- No descarga datos ni toca `webapp`.

## Tests

```bash
python -m pytest tests/test_dna_loop_abinitio.py -q
```

Cubren resolución local del genoma, parseo, corrida chica, salidas, ausencia de
fuentes curadas en runtime y ausencia de coordenadas de loop hardcodeadas.


## Rutas comparadas

- `kmer`: PWM de novo desde k-mers enriquecidos.
- `treemm`: PWM `box1` descubierta por TREEMM.
- `halfsite`: pares locales de k-mers con Hamming <=1.

Benchmark exploratorio en 7 casos de K-12:
[`DNA_LOOP_ABINITIO_ROUTES.md`](DNA_LOOP_ABINITIO_ROUTES.md).

Resumen: TREEMM es la mejor ruta individual (media 46 pb; 6/7 a ≤50 pb);
k-mer es complementaria (3/7 a ≤30 pb); half-site gana casos aislados
(`deoCABD`, `galETKM`); el ensemble ingenuo empeora por dilución.
