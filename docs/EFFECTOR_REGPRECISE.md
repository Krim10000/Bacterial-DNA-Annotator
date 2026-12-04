# Efectores TF curados de RegPrecise (`effector_regprecise`)

> **Última modificación:** 2026-11-30
> **Fase:** catálogo de efectores · **Estado:** implementado con benchmark
> `partial` / `no_gold`
> **Módulo:** [`effector_regprecise`](../modules/effector_regprecise/README.md)
> **Código:** [`modules/effector_regprecise/module.py`](../modules/effector_regprecise/module.py)
> **Pruebas:** [`tests/test_effector_regprecise.py`](../tests/test_effector_regprecise.py)
> **Salida:** `out/effector_regprecise/effector_regprecise.tsv` y
> `out/effector_regprecise/summary.json`
> **Contrato de módulos:** [`modules/base.py`](../modules/base.py)

## 1. Objetivo

Publicar los efectores de factores de transcripción que **RegPrecise ya cura**
para un conjunto de genomas bacterianos, usando el contrato canónico de la
cadena de efectores y sin inferir nada que la fuente no declare.

El módulo separa cuatro cosas que suelen confundirse:

1. un efector **curado** en RegPrecise;
2. un efector **asignado a una especie** del mapa del proyecto;
3. un efector **demostrado** en el genoma consultado;
4. un efector **inferido** por homología, contexto o estructura.

Este módulo implementa 1 y, cuando el nombre de organismo coincide con el mapa
explícito, publica la etiqueta de genoma de 2. **No implementa 3 ni 4** y no
las infiere. El enlace a un genoma local es responsabilidad de un módulo de
ortología/consenso.

```text
efector curado en RegPrecise   ≠ efector local
especie mapeada                ≠ cepa idéntica
ruta metabólica                ≠ condición
ion explícito                  ≠ tipo inferido para el resto
```

## 2. Entrada

```text
data/allostery/work/regprecise_effectors.tsv
```

Columnas reales:

```text
organismo, genome_id, tf, efector, ruta, fuente
```

| Columna | Uso |
|---|---|
| `organismo` | nombre del organismo según RegPrecise; se conserva en `organism` y `source_taxon` |
| `genome_id` | identificador interno de RegPrecise (`genome.jsp?genome_id=`); **no** es un `taxid` ni un ensamblado local |
| `tf` | nombre del factor de transcripción; se conserva en `tf` y `reference_tf` |
| `efector` | efector curado; puede enumerar varios con `;` o `|` |
| `ruta` | ruta o proceso de RegPrecise; se conserva en `evidence`, no en `condition` |
| `fuente` | etiqueta de origen; se conserva en `evidence` |

La tabla se obtiene con el script existente
[`scripts/allostery/21_regprecise_effectors.py`](../scripts/allostery/21_regprecise_effectors.py),
que consulta las páginas públicas de RegPrecise. El módulo **no** accede a la
red: solo lee el TSV.

En la tabla de esta entrega (2026-11-30) hay 325 filas de entrada, 19
organismos, 102 TFs y 92 valores de efector distintos. Al separar los efectores
múltiples se publican 352 filas canónicas.

## 3. Mapa organismo → genoma

El mapa es **explícito, de especie y cerrado**. Solo estas especies reciben una
etiqueta de genoma del proyecto:

| Organismo (alias) | `genome` |
|---|---|
| *Escherichia coli*, *E. coli* | `ecoli_k12` |
| *Bacillus subtilis*, *B. subtilis* | `subtilis` |
| *Pseudomonas aeruginosa*, *P. aeruginosa* | `paeruginosa` |
| *Staphylococcus aureus*, *S. aureus* | `saureus` |
| *Mycobacterium tuberculosis*, *M. tuberculosis* | `mtb_h37rv` |
| *Vibrio cholerae*, *V. cholerae* | `vcholerae` |
| *Clostridioides difficile*, *Clostridium difficile*, *C. difficile* | `cdifficile` |
| cualquier otro organismo | `__catalog__` |

Detalles:

- La comparación se hace por palabras completas sobre el nombre normalizado
  (sin acentos, sin distinguir mayúsculas).
- `E. coli → ecoli_k12` es un mapa **de especie**. No afirma que cualquier
  cepa de *E. coli* sea K-12; la etiqueta identifica el genoma de referencia
  del proyecto, no la cepa exacta de la fuente.
- `Clostridium perfringens`, `Clostridium novyi` y `Clostridium difficile` son
  especies distintas: las dos primeras **no** se mapean a `cdifficile`.
- El `genome_id` de RegPrecise nunca se usa como `genome`. Se conserva en
  `evidence` como `regprecise_genome_id=...`.
- Si el organismo no está en el mapa, `genome="__catalog__"`. No se deduce un
  genoma por nombre, taxonomía, `genome_id` ni homología.

Consecuencia para la tabla actual: los 19 organismos presentes no pertenecen a
las siete especies del mapa, por lo que las 352 filas se publican con
`genome="__catalog__"`. Los conteos de K-12 y *B. subtilis* en esta entrega son
**0 y 0**; el mapa se ejercita en las pruebas sintéticas.

## 4. Contrato canónico (22 columnas)

```text
genome, tf, reference_tf, organism, source_taxon,
effector, effector_type, ion, condition, sign, mechanism,
source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict
```

| Columna | Valor en este módulo | Regla |
|---|---|---|
| `genome` | etiqueta del mapa o `__catalog__` | no se inventa |
| `tf` | TF de RegPrecise | grafía original |
| `reference_tf` | igual a `tf` | la fila **es** la referencia |
| `organism` | organismo de RegPrecise | sin normalizar la grafía |
| `source_taxon` | igual a `organism` | no se inventa taxonomía |
| `effector` | efector curado, o un componente si la fuente enumeraba varios | no se recorta el nombre |
| `effector_type` | `ion` si el texto lo declara con carga; vacío en el resto | no se infiere el tipo |
| `ion` | `Zn2+`, `Fe2+`, `Cd2+`, … | solo si el texto lo declara |
| `condition` | vacío | la fuente no declara condición |
| `sign` | vacío | la fuente no declara activación/represión |
| `mechanism` | vacío | la fuente no declara mecanismo |
| `source` | `RegPrecise` | fuente representante |
| `pmid` | vacío | la entrada no trae PMID |
| `identity`, `coverage`, `evalue` | vacío | no hay alineamiento ni DIAMOND |
| `evidence` | `RegPrecise[...]` | fuente, `genome_id`, ruta, `effector_raw` y mapa |
| `claim_level` | `curated_reference` | fila ya curada por la fuente |
| `status` | `curated_reference` | estado de publicación |
| `n_sources` | `1` | fuente única |
| `sources` | `RegPrecise` | fuente única |
| `conflict` | vacío | una fuente no discrepa consigo misma |

### 4.1 Efectores múltiples

RegPrecise usa `;` (y ocasionalmente `|`) para enumerar efectores de una misma
fila. Con `split_effectors=true` (default) se publica **una fila por efector**:

```text
Adenine; Guanine  →  Adenine
                     Guanine
```

El valor original se conserva en `evidence`:

```text
RegPrecise[database=RegPrecise;source=regprecise;
           regprecise_genome_id=279;pathway=Purine metabolism;
           effector_raw=Adenine; Guanine;genome_map=unmapped->__catalog__]
```

No se separa por comas: `Zinc ion, (Zn2+)` es un único efector. Si se desactiva
`split_effectors`, el valor combinado se publica tal cual y no se marca ion.

### 4.2 Iones

`ion` solo se rellena cuando el texto **del efector** nombra una especie iónica
con carga:

| Texto | `ion` |
|---|---|
| `Zinc ion, (Zn2+)` | `Zn2+` |
| `Cadmium, ion (Cd2+)` | `Cd2+` |
| `Iron ion, (Fe2+)` | `Fe2+` |
| `Fe2+` | `Fe2+` |
| `Molybdate` | vacío |
| `Iron` | vacío |
| `Iron ion, (Fe2+); Manganese ion, (Mn2+)` | vacío (varios iones) |

`effector_type` solo se convierte en `ion` cuando `ion` se pudo leer. Para el
resto queda vacío: RegPrecise no declara si es metabolito, condición o
proteína. Un `effector_type` vacío **no** significa “no es metabolito”:
significa “la fuente no lo declara y el módulo no lo inventa”.

### 4.3 Deduplicación

Clave: `(organism, tf, effector)`, sin distinguir mayúsculas.

- Se conserva una fila representante.
- `n_sources=1` y `sources=RegPrecise` porque la tabla tiene una sola fuente.
- `evidence` une la procedencia de todas las filas agrupadas: rutas y
  `genome_id` no se borran en silencio.
- `conflict` queda vacío: no hay una segunda fuente que discrepe. Las rutas
  distintas se conservan en `evidence`, no se elige una.
- La clave evita publicar dos veces el mismo `(organism, tf, effector)`. En la
  tabla actual no hay duplicados; la prueba sintética sí los ejercita.

## 5. Salidas

```text
out/effector_regprecise/effector_regprecise.tsv
out/effector_regprecise/summary.json
```

`summary.json` incluye:

- `module`, `claim_level`, `status`, `is_local_curation=false`,
  `is_inference=false`;
- `inputs` (ruta, presencia y columnas esperadas);
- `parameters` (`split_effectors`, `parse_ions`, `genome_catalog`,
  `dedupe_key`, `genome_map`);
- `outputs` (TSV y resumen);
- `columns` (contrato canónico);
- `metrics`/`counts`: `n_input_rows`, `n_rows`, `n_duplicates_removed`,
  `n_input_multi_effector_rows`, `n_rows_from_multi_effector`, `n_ion`,
  `n_mapped_genome`, `n_catalog_genome`, `n_organisms`, `n_tfs`,
  `n_effectors`, `n_by_genome`, `n_by_organism`, `n_by_effector_type`,
  `n_by_source`;
- `rules`, `warnings` y `limitations`.

## 6. API

```python
from modules.effector_regprecise.module import (
    MODULE, build, ion_from_effector, map_organism_to_genome, split_effectors,
)

MODULE.status_fn(data_root)          # ModuleStatus
MODULE.run_fn(ctx, None)             # ModuleResult; no usa especie activa
MODULE.selftest_fn()                 # str, rápido, sin red

result = build(data_root, out_dir, split_effectors=True, parse_ions=True)
result["rows"]        # list[dict] con el contrato canónico
result["metrics"]     # conteos
result["summary"]     # dict del summary.json
result["tsv"], result["summary_path"]
```

Helpers puros:

```python
map_organism_to_genome("E. coli K-12")          # "ecoli_k12"
map_organism_to_genome("Organismo inventado")   # "__catalog__"
split_effectors("Adenine; Guanine")             # ("Adenine", "Guanine")
ion_from_effector("Zinc ion, (Zn2+)")           # "Zn2+"
ion_from_effector("Molybdate")                  # ""
```

`run_fn` ignora la especie activa y escribe las dos salidas. `outputs` expone
`tsv`, `table`, `effector_regprecise`, `summary` y `summary_json`.

## 7. Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `split_effectors` | `true` | una fila por efector cuando la fuente enumera varios con `;` o `|`; el valor original queda en `evidence` |
| `parse_ions` | `true` | rellena `ion` y `effector_type=ion` solo cuando el texto declara una especie iónica con carga |

## 8. Pruebas

[`tests/test_effector_regprecise.py`](../tests/test_effector_regprecise.py)
usa exclusivamente tablas sintéticas en `tmp_path`. No lee `data/` ni usa red.
Cubre:

- registro del módulo y contrato de 22 columnas;
- mapa completo de las siete especies y rechazo de especies no listadas;
- separación de efectores múltiples y conservación de `effector_raw`;
- deduplicación por `(organism, tf, effector)` sin distinguir mayúsculas;
- iones explícitos (`Zn2+`, `Fe2+`, `Cd2+`) y no iones (`Molybdate`, `Iron`);
- `__catalog__` para organismos fuera del mapa, sin usar `genome_id` como
  genoma;
- campos vacíos (`pmid`, `sign`, `condition`, `mechanism`, alineamiento);
- opciones `split_effectors=false` y `parse_ions=false`;
- entrada ausente, entrada vacía y filas incompletas;
- métricas, reglas, advertencias y límites del resumen;
- API `parse_regprecise`, `parse_records` y `build`.

## 9. Benchmark

**Estado:** `partial` · **Gold:** `no_gold`.

No existe un gold universal de TF→efector. RegPrecise reconstruye regulones
por genómica comparativa: sus efectores son una referencia curada/inferida por
genoma, no una verdad experimental independiente para un genoma nuevo.
Este módulo no reporta precisión: publica cobertura de la tabla curada, mapeo de especie,
separación de efectores, iones explícitos, deduplicación y procedencia.

El módulo **no** está inscrito en `benchmarks/registry.tsv` en esta entrega
porque no se modifican archivos existentes.

## 10. Herramientas, licencias y créditos

| Recurso | Uso | Licencia / acceso | Crédito |
|---|---|---|---|
| **RegPrecise** | tabla curada de efectores TF y rutas | datos sin licencia explícita; acceso web para uso académico; el proyecto no redistribuye la base | [RegPrecise](https://regprecise.lbl.gov/) |
| **Novichkov et al. 2010** | artículo de RegPrecise | — | [Nucleic Acids Res. 38:D111–D118](https://doi.org/10.1093/nar/gkp894) |
| **Novichkov et al. 2013** | RegPrecise 3.0 | — | [BMC Genomics 14:745](https://doi.org/10.1186/1471-2164-14-745) |
| **Script existente** | descarga y parseo de `genome.jsp` | código del proyecto | [`scripts/allostery/21_regprecise_effectors.py`](../scripts/allostery/21_regprecise_effectors.py) |
| **Python estándar** (`csv`, `json`, `re`, `html`, `unicodedata`) | lectura, normalización y escritura | PSF | — |

Créditos completos del proyecto: [`CREDITOS.md`](../CREDITOS.md).
Limitaciones de datos: [`DATA_NOTICE.md`](../DATA_NOTICE.md).
Este documento y el módulo no modifican la webapp, los módulos existentes, los
créditos ni los datos.

## 11. Límites

- **No es curación local ni experimento.** Publica lo que RegPrecise ya
  registra; sus regulones se reconstruyen por genómica comparativa.
- **No asigna un genoma por parecido.** Solo usa el mapa explícito de especie;
  el resto queda en `__catalog__`.
- **No demuestra el lazo.** Un efector curado en otra especie o cepa no prueba
  que el TF regule un operón concreto en el genoma de interés.
- **El mapa es de especie.** `E. coli → ecoli_k12` no afirma que cualquier
  cepa de *E. coli* sea K-12.
- **No se infiere el tipo.** `effector_type` vacío significa “la fuente no lo
  declara”, no “no es metabolito”.
- **`condition` no es un metabolito.** “Heat shock” o “DNA damage” se conservan
  como efectores de la fuente; no se reclasifican.
- **Sin PMID local.** La tabla de entrada no aporta referencias; `pmid` queda
  vacío y no se promueven identificadores internos.
- **Sin DIAMOND.** `identity`, `coverage` y `evalue` quedan vacíos.
- **Una fila por efector.** La separación de `;`/`|` es una decisión de
  publicación; el valor original siempre queda en `evidence`.
- **No hay integración automática con el consenso.** El módulo escribe su
  propia salida; la cadena de consenso existente no se modifica en esta
  entrega.
