# Diseño del descubridor ab initio de loops de ADN

> **Última modificación:** 2026-11-30
> **Estado:** prototipo por especie implementado; sin test ciego ni
> generalización multi-especie.
> **Basado en:** [`DNA_LOOP_LITERATURE_CASES.md`](DNA_LOOP_LITERATURE_CASES.md)
> (31 casos, 18 métodos + 10 datasets) y
> [`DNA_LOOP_ABINITIO_PROTOCOL.md`](DNA_LOOP_ABINITIO_PROTOCOL.md).

## 1. Objetivo y no-objetivo

**Objetivo:** dado un conjunto de genomas bacterianos relacionados y sus
proteomas, proponer sitios y pares candidatos de loop **sin leer operadores,
PWMs ni distancias curadas en runtime**.

**No-objetivo:** demostrar el loop. La salida es una hipótesis rankeada; la
validación es experimental.

## 2. Lo que enseñó la literatura

- **31 casos**: **19/31** son *E. coli*/*S. enterica*/fago λ; **12** son otras
  bacterias, pero solo **5** tienen distancia en pb y la mayoría son
  `inferred` o `not_demonstrated`.
- **5/15** distancias en pb son `intermediate` con período 10.5 pb; **5/9**
  entre los `demonstrated`; **3/15** `opposite_face`, los tres no-*E. coli*
  (AmrZ, Fur, CRP; distancias derivadas o activador–RNAP).
- **0/5** casos no-*E. coli* con pb son `intermediate`. No hay un caso limpio
  no-*E. coli* que combine operadores degenerados + distancia en pb + fase
  intermedia.
- El período no es constante: **11.1 pb** medido en AraC; **~10.3 pb** implícito
  en GalR.
- Los operadores son degenerados: LacI O1/O2/O3, AraC half-sites, NagC/Mlc,
  PurR fuerte/débil, TrpR variantes. **Un consenso único no alcanza; hace falta
  PWM/energy matrix.**
- El proteoma/HTH prioriza familia y longitud, pero **no predice bases**:
  NagC y Mlc tienen HTH casi idénticos y operadores distintos.
- Sin ChIP/SELEX/genómica comparada, la especificidad **no es identificable**
  solo con un genoma + proteoma.

## 3. Decisión de alcance

| Datos disponibles | Qué puede hacer el pipeline | Qué debe declarar |
|---|---|---|
| 1 genoma + proteoma | motivos sobrerepresentados; pares candidatos | `motif_prior_only`, `specificity_unknown` |
| ≥2 genomas relacionados + proteomas | footprinting filogenético; PWM de novo; TF familia | `comparative_motif`, `tf_family_prior` |
| ChIP-exo/ChIP-seq | TESA/MEME/STREME; PWM de picos | `chip_supported` |
| SELEX/Spec-seq | energy matrix | `specificity_measured` |
| 3C/4C/EM/AFM | validación del loop | `loop_validated` (fuera del runtime) |

**Para multi-especie de verdad, el input mínimo es un conjunto de genomas
relacionados**, no un solo genoma. Con un solo genoma el problema es
subdeterminado; el pipeline puede generar candidatos, pero no asignar
especificidad.

El corpus actual permite un benchmark multi-especie **parcial de motivos y
ocupación** (proChIPdb, CollecTF, RegPrecise, ChIP-seq D09/D10), pero **no** un
benchmark multi-especie de loops físicos con distancia: los Hi-C dan contactos,
no pares TF–TF, y las 5 distancias no-*E. coli* son pocas, derivadas o de
activador–RNAP.

## 4. Arquitectura propuesta

```text
genomas + proteomas + anotación
        │
        ├─ 0. Ortología / operones / regiones regulatorias
        │     (incluye intra-operón: lac O2, gal OI)
        │
        ├─ 1. Inventario de TFs (HTH/Pfam, familia, oligomerización)
        │     no asigna motivo
        │
        ├─ 2. Motivos de novo
        │     multi-genoma: footprinting filogenético + MEME/STREME/TREEMM
        │     un genoma: enriquecimiento de k-mers/PWM; prior only
        │
        ├─ 3. PWM/energy matrix + escaneo ambas hebras
        │     sitios débiles permitidos; DNA shape solo rerank
        │
        ├─ 4. Pares motivo–motivo
        │     20–1000 pb; >1 kb solo σ54/λ/enhancer
        │     orientación + fase ensemble + promotor
        │
        ├─ 5. Prior de proteoma
        │     TF adyacente/familia; asignación suave, no nombre forzado
        │
        └─ 6. Salida
              candidate / motif_pair_hypothesis / specificity_unknown
```

### 4.1 Regiones

No limitarse a intergénicas. Los loops documentados tienen sitios:

- dentro de un gen: LacI O2 dentro de `lacZ`;
- dentro del operón: GalR OI dentro de `galE`;
- aguas arriba y aguas abajo del TSS;
- en promotores divergentes: NagC.

La ventana debe cubrir el operón y ±2 kb, con anotación de TSS si existe.

### 4.2 Motivos

- Anchos múltiples (p. ej. 14–24 pb) porque los operadores varían.
- PWM con pseudoconteo; no consenso único.
- Múltiples clases de motivo, no una sola.
- Fondo: intergénicas, barajado o modelo de Markov; nunca composición global
  sin corregir.
- E-value/estabilidad; sitios débiles conservados (O2/O3, PurBox2).
- Si no hay señal de unión: `motif_prior_only`, `specificity_unknown`.

### 4.3 Fase

La fase es una **capa blanda**, no un filtro:

```text
periods = 10.3, 10.4, 10.5, 10.6, 11.1
phase_score_ensemble = media de scores gaussianos por período
```

- 10.3 está respaldado por GalR (~11 giros/113 pb);
- 11.1 está medido en AraC;
- 10.4–10.6 son interpolación, no medidas;
- **no se incluye 10.2** porque solo se usó como ejemplo ilustrativo para LacI;
  incluirlo sería tuning al caso conocido.
- reportar `phase_class_10.5`, `phase_classes` (rango) y sensibilidad.
- `intermediate` no se descarta; `opposite_face` se penaliza, no se prohíbe.

### 4.4 Pares

- Ventana primaria **20–1000 pb**.
- >1 kb solo con prior de enhancer/σ54/λ.
- Orientación directa/invertida; no exigir una sola.
- Evitar pares en tándem adyacente (MelR −42.5/−62.5, 20 pb): eso es
  ocupación cooperativa, no puente.
- No forzar loop en represores de un solo sitio (PurR *E. coli*).
- Exigir contexto regulador: promotor, UTR o intra-operón.
- Penalizar pares sin TF candidato cercano, pero no vetar.

### 4.5 Proteoma

- `tf_candidates`/HTH/Pfam: familia, longitud, arquitectura, oligomerización.
- TF adyacente al operón: prior fuerte (LacI).
- Misma familia ≠ misma especificidad (NagC/Mlc; LacI/GalR).
- La asignación de TF es **suave**; si no hay evidencia, `tf_family_prior`.

## 5. Anti-tautología

1. El runtime no lee PRODORIC/RegulonDB/CollecTF ni operadores.
2. El benchmark se congela antes de correr; hash.
3. Split por familia/especie, no aleatorio.
4. Test ciego: *B. subtilis* y familias no usadas en diseño; hoy es solo un
   caso, así que **no alcanza** para afirmar multi-especie.
5. Controles: genoma barajado, codificantes, motivos permutados, pares
   aleatorios, TrpR como negativo.
6. Ablaciones: sin fase, sin proteoma, sin conservación, sin promotor.
7. Validación prospectiva: predecir en operones no documentados y validar
   después.

## 6. Plan de implementación

| Paso | Entregable | Criterio |
|---|---|---|
| 1 | `modules/dna_loop_abinitio/` con esquema de entrada | **hecho**: lee genomas/proteomas locales |
| 2 | Descubrimiento de motivos multi-genoma | **pendiente**: hoy es de novo por especie |
| 3 | Escaneo y pares | **hecho**: ambas hebras, fase ensemble |
| 4 | Prior de proteoma | **hecho**: TF mismo operón/vecino ≤10 kb |
| 5 | Benchmark ciego | **pendiente** |
| 6 | Validación prospectiva | **pendiente** |

## 7. Criterios de éxito y de abandono

**Éxito mínimo:** en el test ciego, los loops documentados aparecen en el top-k
más de lo esperado por azar, con FPR controlado y con aporte medible de al menos
una capa (motivo, fase o proteoma).

**Abandono o reformulación:**

- no supera decoys;
- solo funciona en LacI;
- la fase no aporta en ablación;
- el proteoma no aporta;
- el rendimiento cae en la especie no vista.

## 8. Límites actuales

- El prototipo por especie existe, pero no está validado ni benchmarkeado.
- El corpus es E. coli-céntrico (19/31); multi-especie de loops físicos no está
  probado.
- No hay benchmark multi-especie balanceado de loops físicos con distancia.
- El benchmark multi-especie posible hoy es de motivos/ocupación, no de loops.
- TREEMM está disponible, pero su salida actual es clase por promotor; falta
  extraer PWM/sitios.
- Sin ChIP/SELEX/genómica comparada, la especificidad no es identificable.

## 9. Estado de implementación

Ya existe un prototipo **por especie**:

- [`modules/dna_loop_abinitio/`](../modules/dna_loop_abinitio/);
- lee genoma, genes, operones y `tf_candidates` locales;
- descubre motivos de novo, escanea, empareja y rankea;
- salida global + **mejor candidato por operón**;
- fase ensemble 10.3–11.1;
- prior de TF en el mismo operón o a ≤10 kb;
- no descarga datos ni usa PRODORIC/RegulonDB.

Prueba K-12, 500 operones: `lacZYA` aparece como mejor candidato de su operón
(449 pb, `intermediate`; 105 pb, `same_face`; TF vecino `lacI`). Las distancias
conocidas son 401/92 pb; los sitios no coinciden exactamente. **No es una
validación**, es una señal de que la tabla por operón puede rescatar casos que
el top global tapa.

Archivo de ejemplo: [`docs/examples/dna_loop_abinitio/lacZYA/`](examples/dna_loop_abinitio/lacZYA/).

## 10. Próximo paso concreto

1. Correr el pipeline en una muestra estratificada de las 400 especies y medir
   cuántos candidatos tienen TF contextual.
2. Comparar contra `dna_sites.tsv`/`loop_geometry.tsv` donde existan.
3. Mejorar el descubrimiento de motivos (TREEMM/MEME/STREME) sin curar PWMs.
4. Correr el split ciego definido en el protocolo.
5. Reportar resultados, incluidos los negativos.
