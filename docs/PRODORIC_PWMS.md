# PWMs PRODORIC por especie: método y contrato

> **Última modificación:** 2026-11-30
> **Módulo:** [`prodoric_pwms`](../modules/prodoric_pwms/README.md)
> **Tipo:** capa de datos derivada de una fuente externa curada
> **Estado:** implementado con benchmark `partial` / `no_gold`
> **Salidas:** `data/regulatory/external/prodoric/pwms/<genoma>.tsv`,
> `out/prodoric_pwms/<genoma>/summary.json` y
> `out/prodoric_pwms/summary.json`

## 1. Objetivo

Transformar las matrices de factores de transcripción (TF) de PRODORIC en una
biblioteca de PWMs utilizable por [`motif_tf_assignment`](../modules/motif_tf_assignment/README.md),
sin inventar organismos, genes ni TFs.

La conversión responde tres preguntas verificables:

1. ¿A qué genoma local corresponde el organismo declarado por PRODORIC?
2. ¿El nombre del TF de la matriz existe en el inventario `tf_candidates` de
   ese genoma, directa o por un alias curado?
3. ¿Las cuentas A/C/G/T forman una matriz rectangular que se pueda publicar
   como PWM log-odds `width × 4`?

Si alguna respuesta es «no», la matriz se cuenta y se omite. El módulo publica
una **referencia**, no una predicción de unión: una PWM no demuestra que el TF
se una in vivo.

## 2. Fuente

- Ruta local: `data/regulatory/external/prodoric/matrices.json.gz`.
- Procedencia: API de [PRODORIC](https://www.prodoric.de/api/), versión 2021.9.
- Contenido observado: **409 matrices**, **28 organismos**, **55 deprecadas**
  (todas vacías) y **18 con hueco** (`gap_pos >= 0`).
- SHA-256 de la copia usada en la corrida documentada:
  `b3c8483b3f6a94e6bb893106fa1a6cdbd888966088208cc7a12f7f56fc92dad1`.

Cada entrada tiene la forma:

```json
{
  "mx": 1,
  "name": "MexR",
  "organism": {"name": "Pseudomonas aeruginosa"},
  "consensus": "GTTGAyCywrTCAAC",
  "pwm": {
    "A": [0.0, 0.0, ...],
    "C": [0.0, 0.5, ...],
    "G": [2.0, 0.0, ...],
    "T": [0.0, 2.0, ...],
    "gap_pos": -1, "gap_min": -1, "gap_max": -1
  },
  "deprecated": false
}
```

Las matrices no incluyen secuencias genómicas, umbrales ni sitios negativos.
`prodoric_binding_sites.tsv` existe en el proyecto, pero **no se usa** en esta
versión: no es necesario para construir la PWM y mezclarlo con la biblioteca
introduciría otra semántica (sitios observados ≠ motivo).

## 3. Flujo

```text
matrices.json.gz
   │
   ├─ organismo ──► tabla explícita de 7 especies
   │                  └─ desconocido: contar y descartar
   │
   ├─ deprecada / hueco / PWM inválida ──► contar y descartar
   │
   ├─ nombre TF ──► normalizar ──► índice tf_candidates + genes.tsv
   │                                  └─ sin cruce: contar y descartar
   │
   └─ cuentas A/C/G/T ──► pseudoconteo ──► normalizar ──► log2(p/0.25)
                              │
                              └─ deduplicar variantes por TF
                                   │
                                   ├─ TSV por genoma
                                   └─ summary.json por genoma + agregado
```

La construcción completa es independiente del genoma activo de la GUI: recorre
los siete genomas mapeados. El módulo declara `scope="catalog"` y
`modes=("catalog",)`.

## 4. Mapeo organismo → genoma

| Especie PRODORIC | Genoma local |
|---|---|
| *Escherichia coli* | `ecoli_k12` |
| *Bacillus subtilis* | `subtilis` |
| *Pseudomonas aeruginosa* | `paeruginosa` |
| *Staphylococcus aureus* | `saureus` |
| *Mycobacterium tuberculosis* | `mtb_h37rv` |
| *Vibrio cholerae* | `vcholerae` |
| *Clostridioides difficile* | `cdifficile` |

Reglas:

- Se normaliza el nombre del organismo (minúsculas, espacios colapsados).
- Se acepta coincidencia exacta o prefijo `especie + espacio` para tolerar
  sufijos de cepa (`Escherichia coli K-12`).
- No se usa similitud de cadenas, taxonomía externa ni «la especie más
  parecida».
- Un organismo no mapeado queda en `unmapped_organisms` con su conteo. No se
  crea un archivo con su nombre.

El mapeo es **por especie**, como pide el contrato. Asignar una cepa de
*E. coli* a `ecoli_k12` es una decisión de alcance, no una afirmación de
identidad de cepa.

## 5. Índice de TF y normalización de nombres

### 5.1 Clave de cruce

`normalize_tf_name()` produce una clave conservadora:

1. `strip` y minúsculas;
2. elimina paréntesis y contenido: `Crp (22mer)` → `crp`;
3. reemplaza `+` por espacio;
4. elimina todo lo que no sea `[a-z0-9]`.

Consecuencias:

| Entrada | Clave |
|---|---|
| `CRP` | `crp` |
| `Crp (22mer)` | `crp` |
| `MetJ (Selex: holo-repressor)` | `metj` |
| `Lrp + Leucin (SELEX)` | `lrpleucin` |
| `DnaA-ATP` | `dnaaatp` |
| `Sigma54` | `sigma54` |

### 5.2 Índice del genoma

La identidad se toma de `data/tf_candidates/<genoma>/tf_candidates.tsv`. Para
cada fila se indexan, cuando existen:

- `gene`;
- `gene_name` de `genes.tsv` (cruzado por `protein_id`/`gene_id`);
- `locus_tag`;
- `gene_id`;
- `protein_id`.

El nombre canónico prefiere `gene`; si está vacío usa `gene_name`, luego
`locus_tag`, luego `gene_id` y por último `protein_id`. Esto es importante en
genomas no modelo, donde `tf_candidates.gene` suele estar vacío pero
`genes.tsv` conserva el símbolo.

Si dos filas comparten una clave, se prefiere la que tiene
`tf_candidate=yes`/`true` y la que aporta símbolo de gen.

### 5.3 Alias curados

Solo si la clave directa no está en el índice se prueban alias. La lista es
deliberadamente corta y revisable:

| Alias | Candidatos |
|---|---|
| `ntrc` | `glnG`, `ntrC` |
| `sigma54` | `rpoN` |
| `sigma28` | `fliA` |
| `emrr` | `mprA` |
| `dnaaatp` | `dnaA` |
| `dinr` | `lexA` |
| `yycf` | `walR` |
| `lrpleucin` | `lrp` |
| `rpoesige` | `rpoE`, `algU` |

El orden de candidatos resuelve diferencias entre especies: `NtrC` es
`glnG` en *E. coli* y `ntrC` en *P. aeruginosa*. No se agregan alias
automáticos por ortología ni por homología: eso sería otra capa, con otra
evidencia.

## 6. Filtros y deduplicación

Orden de decisión por matriz:

1. **Deprecada**: si `deprecated=true`, se omite salvo
   `include_deprecated=true`.
2. **Hueco**: si `pwm.gap_pos >= 0`, se omite. El formato de salida no tiene
   una columna para espaciadores y aplanar los flancos cambiaría la geometría
   del motivo.
3. **Inválida**: faltan A/C/G/T, los anchos difieren, hay cuentas negativas o
   no finitas, o una columna queda sin cuentas y sin pseudoconteo.
4. **Sin TF**: `resolve_tf()` no encuentra la clave ni un alias en el índice.
5. **Válida y cruzada**: se prepara la PWM.

Después se agrupa por clave canónica. Para cada TF se conserva una variante con
este ranking:

```text
(no deprecada, sin paréntesis, mayor ancho, menor mx, nombre estable)
```

Las variantes descartadas no se pierden: `summary.json → tfs[].variants` las
lista con `source_name`, `matrix_id` y `width`. La deduplicación evita que
`motif_tf_assignment` cargue dos PWMs con la misma clave y que la última pise a
la primera en silencio.

## 7. PWM log-odds

Para cada posición `i` y base `b`:

```text
c'(b,i) = max(0, c(b,i)) + pseudocount
p(b,i)  = c'(b,i) / Σ_b c'(b,i)
score   = log2( p(b,i) / 0.25 )
```

Detalles:

- `pseudocount` por defecto `0.5`; se aplica a las cuatro bases.
- Fondo uniforme `0.25`; una columna sin sesgo da score `0` en las cuatro
  bases.
- Se redondea a 4 decimales; valores `|score| < 0.00005` se escriben como `0.0`.
- Orden de bases: **A, C, G, T**.
- `width` es la longitud de las listas de cuentas. Si el consenso de PRODORIC
  no coincide con ese ancho, se deriva por base mayoritaria y se cuenta en
  `n_consensus_derived` (0 en la corrida real).
- Con `pseudocount=0` una columna toda a cero es un error y la matriz se
  descarta; no se rellena con una distribución inventada.

La PWM es **log-odds aditiva**. No es una probabilidad, no está calibrada como
p-valor y no incluye un umbral de llamada. Ese umbral lo decide quien la usa
(`motif_tf_assignment` calcula su propio umbral nulo).

## 8. Contrato de salida

### 8.1 TSV por genoma

Ruta:

```text
data/regulatory/external/prodoric/pwms/<genoma>.tsv
```

Columnas exactas, en este orden:

```text
tf, width, consensus, pwm
```

| Columna | Tipo | Semántica |
|---|---|---|
| `tf` | texto | símbolo canónico del genoma (la clave de cruce es minúscula; se conserva la grafía del gen, p. ej. `sigB`) |
| `width` | entero | número de posiciones |
| `consensus` | texto | consenso de PRODORIC o derivado |
| `pwm` | JSON | matriz `width × 4` en orden A/C/G/T |

Filas ordenadas por `tf` (casefold). Una fila por TF. Si un genoma mapeado tiene matrices pero
ninguna PWM, el archivo se escribe con cabecera y cero filas; no se rellena
con otra especie.

### 8.2 Resúmenes

```text
out/prodoric_pwms/<genoma>/summary.json
out/prodoric_pwms/summary.json
```

El resumen por genoma contiene:

- `genome`, `organism`, `inputs` (rutas y presencia de `genes.tsv` y
  `tf_candidates.tsv`);
- conteos: `n_matrices`, `n_rows`, `n_matched_variants`, `n_deduped`,
  `n_unmatched`, `n_deprecated_skipped`, `n_gapped_skipped`,
  `n_invalid_skipped`, `n_candidate_rows`, `n_non_candidate_rows`,
  `n_consensus_derived`;
- `tfs`: TF publicados, con `source_name`, `matrix_id`, `width`, `candidate`,
  `status`, `protein_id` y variantes;
- `unmatched`: matrices válidas cuyo TF no cruzó, con `name`, `matrix_id` y
  organismo;
- `warnings` y rutas de salida.

El resumen agregado repite `genomes`, añade `totals`, `source` (ruta, SHA-256,
número de matrices) y `unmapped_organisms`. No incluye timestamps: dos corridas
idénticas producen los mismos bytes.

## 9. Cobertura observada

Corrida del 2026-11-30 sobre la copia local:

| Genoma | Matrices | PWMs | Deprecadas | Hueco | Sin TF |
|---|---:|---:|---:|---:|---:|
| `ecoli_k12` | 109 | 83 | 17 | 2 | 7 |
| `subtilis` | 93 | 51 | 29 | 8 | 5 |
| `paeruginosa` | 50 | 40 | 5 | 1 | 4 |
| `saureus` | 6 | 0 | 1 | 0 | 5 |
| `mtb_h37rv` | 6 | 4 | 0 | 0 | 1 |
| `vcholerae` | 11 | 3 | 0 | 0 | 8 |
| `cdifficile` | 15 | 3 | 1 | 7 | 4 |
| **Total** | **290** | **184** | **53** | **18** | **34** |

- 290 matrices pertenecen a los siete organismos mapeados; las otras 119, de
  21 organismos, no se asignan.
- 184 PWMs publicadas. 178 filas tienen `tf_candidate=yes`; 6 tienen
  `tf_candidate=no` (`dnaA`, `algZ`, `devR`, `zur`, `rgaR`, `spo0A`). Son
  matrices reales de PRODORIC y se publican con su estado para que el módulo
  consumidor decida.
- 1 deduplicación: `DevR` en *M. tuberculosis* tiene dos matrices válidas.
- `saureus` queda en 0 porque la anotación local no aporta símbolos para
  `AgrA`, `LexA`, `MgrA`, `SaeR`, `SarA`; los cinco nombres quedan en
  `unmatched`. Es una limitación de nombres, no de la fuente.

### 9.1 Ejemplo de fila

```text
tf      width  consensus     pwm
crp     22     ...           [[...],[...],...]
```

La PWM se puede reconstruir con `json.loads(row["pwm"])` y tiene
`len(pwm) == width` y `len(pwm[i]) == 4`.

## 10. Pruebas

`tests/test_prodoric_pwms.py` es sintético: no lee `data/`, no usa red y no
ejecuta herramientas externas. Cubre:

- registro del módulo y contrato de columnas;
- mapeo de las siete especies, insensibilidad a mayúsculas/espacios y rechazo
  de organismos desconocidos;
- normalización de TF y alias (`NtrC` → `glnG`);
- matriz simple → PWM de 4 columnas, pseudoconteo y columnas sin cuentas;
- construcción completa con TSV, resumen por genoma y agregado;
- organismo desconocido sin archivo inventado;
- omisión de deprecadas, huecos e inválidas;
- opción `include_deprecated`;
- dry-run sin escritura;
- idempotencia byte a byte y no mutación de la fuente;
- CLI con y sin `--write`;
- `status_fn` con y sin inventario.

```bash
python -m pytest tests/test_prodoric_pwms.py -q
```

## 11. Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

Motivos:

- No hay un gold universal de PWM por TF y especie.
- PRODORIC es la fuente curada de la que salen las matrices; usarla como gold
  sería circular.
- Las matrices no traen un conjunto independiente de sitios positivos y
  negativos comparable entre especies.
- La cobertura depende de la anotación local (`genes.tsv`/`tf_candidates`), no
  solo de PRODORIC.

Por eso el módulo reporta **cobertura y omisiones** (matrices totales, PWMs,
deprecadas, huecos, sin TF, deduplicadas), no precisión. No está inscrito en
`benchmarks/registry.tsv` porque esta entrega no modifica archivos existentes.

## 12. Límites y decisiones

- **No es evidencia de unión.** Un score alto de la PWM no demuestra unión in
  vivo ni regulación de un operón.
- **No maneja huecos.** Las 18 matrices con `gap_pos >= 0` se omiten. Aplanar
  flancos o elegir un espaciador sería inventar geometría.
- **Cruce por nombre, no por ortología.** Un TF con otro símbolo en el genoma
  queda `unmatched`; no se transfiere por homología.
- **Sin secuencias del genoma.** El fondo es uniforme; no se calcula composición
  GC ni umbral nulo. Una versión posterior podría usar fondo genómico, pero
  requeriría declarar esa fuente y recalibrar.
- **Mapeo por especie.** No se afirma identidad de cepa.
- **Filas no candidatas.** Se publican porque PRODORIC las considera TF; el
  estado local se conserva. No se ocultan ni se promueven.
- **`prodoric_binding_sites.tsv` no se usa.** Es una tabla de sitios
  observados; mezclarla con la PWM sin un diseño de validación sería
  metodológicamente incorrecto.
- **Licencia.** PRODORIC es CC BY-NC 4.0; la capa derivada es para uso
  académico, no comercial. El proyecto no redistribuye la base.

## 13. Reproducción

```bash
# dry-run: no escribe nada
python -m modules.prodoric_pwms.module

# escribe data/regulatory/external/prodoric/pwms/ y out/prodoric_pwms/
python -m modules.prodoric_pwms.module --write

# un genoma
python -m modules.prodoric_pwms.module --genome ecoli_k12 --write

# pruebas
python -m pytest tests/test_prodoric_pwms.py -q

# selftest del módulo
python -m modules --selftest prodoric_pwms
```

El `build()` de la API también acepta `genomes=None` (los siete), `write=False`
(dry-run), `pseudocount` e `include_deprecated`. La escritura en `data/` es
explícita: no ocurre al importar, al consultar `status()` ni al correr sin
`--write`.

## 14. Créditos y licencia

- **PRODORIC**: matrices TF curadas, versión 2021.9.
  [Sitio](https://www.prodoric.de/) ·
  [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037).
  Licencia CC BY-NC 4.0; uso académico, no comercial. No se redistribuye.
- **Proyecto**: inventario `tf_candidates` y anotación local.
- Créditos completos: [`CREDITOS.md`](../CREDITOS.md).
- Limitaciones de datos: [`DATA_NOTICE.md`](../DATA_NOTICE.md).
- Ficha del módulo: [`modules/prodoric_pwms/README.md`](../modules/prodoric_pwms/README.md).

> **Nota de entrega:** por indicación explícita no se modifica `CREDITOS.md`.
> El chequeo estricto de créditos puede marcar que ese archivo no menciona
> `prodoric_pwms`; los créditos de PRODORIC ya están en el archivo existente.
