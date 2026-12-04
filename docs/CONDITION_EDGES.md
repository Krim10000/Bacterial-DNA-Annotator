# Aristas condición/entorno → TF

> **Última modificación:** 2026-11-30
> **Módulo:** [`condition_edges`](../modules/condition_edges/README.md)
> **Estado:** implementado; benchmark `partial`/`no_gold`
> **Tabla de referencia:**
> [`condition_sensor_map.tsv`](../data/regulatory/conditions/condition_sensor_map.tsv)

## 1. Objetivo

Publicar, para un genoma, aristas del tipo **condición o metabolito → TF** a
partir de una tabla de referencia curada y de la evidencia local ya producida
por la cadena de efectores. Los pares de referencia son:

```text
FNR/O2, Fur/Fe, PerR/H2O2, PhoP/fosfato, VpsT/c-di-GMP,
LasR/C12-HSL, RhlR/C4-HSL, AgrA/AIP, CcpA/glucosa, CRP/cAMP
```

El módulo responde una pregunta acotada: *¿qué TF de este genoma tienen un par
condición→TF conocido en la tabla de referencia?* No responde si el sensor
funciona, si el TF une ADN ni si el genoma responde al estímulo.

## 2. Qué es y qué no es

**Es** un join reproducible y auditable entre:

1. una tabla curada de pares conocidos;
2. la lista local de TF (`tf_candidates` y `regulon.json`);
3. las aristas locales de efector (`effector_consensus`, opcional);
4. el contexto de transporte (`transport_inference`, opcional).

**No es**:

- un sensor nuevo ni una simulación;
- una prueba de ortología: el enlace es por **nombre de TF**;
- una prueba de regulación, unión, transporte o fenotipo;
- un cierre de lazo metabólico o regulatorio;
- una consulta a PRODORIC/RegulonDB en runtime;
- un uso de CASES/GT.

## 3. Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Referencia | `data/regulatory/conditions/condition_sensor_map.tsv` | sí | pares conocidos; sin ella el módulo falla |
| Genes | `data/regulation/<genoma>/genes.tsv` | no | anota el gen local en `evidence` |
| Regulón | `data/regulation/<genoma>/regulon.json` | no | confirma TF local (`tfs_present`, nodos y aristas) |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | confirma TF local (`tf_candidate=yes`) |
| Consenso de efectores | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | soporte local curado del par |
| Transporte | `out/transport_inference/<genoma>/transport_inference.tsv` | no | contexto de transporte; no demuestra sensor |

### Presencia local

Se emite una fila solo si el TF aparece en:

- `regulon.json` (`tfs_present`, nodos `type=tf` o aristas `tf`), o
- `tf_candidates.tsv` con cualquier fila (la fila puede ser
  `tf_candidate=no`), o
- una arista local de `effector_consensus`.

`genes.tsv` **no** basta por sí solo para emitir: se usa para anotar el gen y
para que la evidencia sea trazable. Un gen en `genes.tsv` sin fila en
`tf_candidates`/`regulon` y sin arista de efector no genera fila.

`tfs_modeled` de `regulon.json` **no** se usa como prueba de presencia: es la
lista del modelo (por ejemplo, el set de E. coli aplicado a otro genoma), no
los TF detectados en el genoma consultado.

## 4. Tabla de referencia

Columnas exactas:

```text
tf, condition, metabolite, effect, sign, source, evidence
```

Contenido actual (10 pares):

| TF | Condición | Metabolito | `effect` | `sign` | Fuente |
|---|---|---|---|---|---|
| FNR | anaerobiosis | O2 | inhibits | − | Kiley & Beinert 2003 (PMID 12732309) |
| Fur | iron-replete | Fe2+ | co_repressor | + | Andrews et al. 2003 (PMID 12829269) |
| PerR | H2O2 stress | H2O2 | inactivates | − | Zuber 2009 (PMID 19575568) |
| PhoP | phosphate limitation | phosphate | activates | + | Hulett 1996 (PMID 8830274) |
| VpsT | high c-di-GMP | c-di-GMP | activates | + | Krasteva et al. 2010 (PMID 20150502) |
| LasR | C12-HSL quorum sensing | C12-HSL | activates | + | Schuster et al. 2003 (PMID 12644476) |
| RhlR | C4-HSL quorum sensing | C4-HSL | activates | + | Medina et al. 2003 (PMID 14526008) |
| AgrA | AIP quorum sensing | AIP | activates | + | Novick 2003 (PMID 12791129) |
| CcpA | glucose excess | glucose | activates | + | Fujita 2009 (PMID 19202299) |
| CRP | glucose limitation | cAMP | activates | + | Busby & Ebright 1999 (PMID 10550204) |

Reglas de la tabla:

- solo pares conocidos; no se agregan pares por inferencia;
- `sign` describe el efecto de la condición/metabolito sobre la **actividad
  del TF**, no sobre los genes diana;
- `effect` usa un vocabulario corto: `activates`, `inhibits`, `inactivates`,
  `co_repressor`;
- `source` cita literatura; `evidence` resume el mecanismo y, cuando aplica,
  el organismo de la referencia;
- no se usan CASES ni datos de ground truth.

### Sinónimos

El enlace local tolera alias de metabolito/condición (por ejemplo `Oxygen`→O2,
`Fe`/`iron`→Fe2+, `Hydrogen peroxide`→H2O2, `Phosphate starvation`→phosphate
limitation, `cyclic-AMP`→cAMP). Para `transport_inference` el alias debe ser
exacto: `(2S)-2-hydroxy-3-oxobutyl phosphate` no se confunde con `phosphate`.

## 5. Estados y nivel de evidencia

Toda fila publicada tiene `claim_level=curated_reference`: la fuente es la
tabla curada, no una medición de este genoma.

| `status` | Condición | Interpretación |
|---|---|---|
| `reference` | TF confirmado localmente **y** una arista curada de `effector_consensus` coincide en metabolito/condición y signo | el par conocido tiene soporte local curado |
| `candidate` | TF confirmado localmente, sin coincidencia local curada (o sin tabla de efectores) | el par es de referencia, pero no está apoyado en este genoma |
| `not_checked` | el TF solo consta como gen no candidato o como arista de efector | no se comprobó localmente su identidad como TF |

`reference` **no** significa “demostrado”: significa que el par está en la
tabla y que hay una coincidencia local curada. El conflicto de
`effector_consensus` se conserva en `evidence` (`status=conflict`).

## 6. Salidas

```text
out/condition_edges/<genoma>/condition_edges.tsv
out/condition_edges/<genoma>/summary.json
```

### `condition_edges.tsv`

```text
genome, tf, condition, metabolite, effect, sign, source, evidence,
claim_level, status
```

- `source`: cita de la tabla de referencia.
- `evidence`: `referencia: ... || tf_candidates: ... || regulon: ... ||
  effector_consensus: ... || transport_inference: ...`.
- `claim_level`: siempre `curated_reference`.
- `status`: `reference`, `candidate` o `not_checked`.

### `summary.json`

Declara, entre otros:

```text
n_reference_pairs, n_pairs_present, n_tfs_present, n_tfs_confirmed,
n_rows, n_reference, n_candidate, n_not_checked,
by_status, by_tf, by_condition, by_metabolite,
missing_pairs, skipped_pairs,
inputs.{genes,regulon,tf_candidates,effector_consensus,transport_inference},
benchmark {status: partial, gold: false}, warnings
```

`missing_pairs` son pares de referencia cuyo TF no aparece localmente;
`skipped_pairs` son pares presentes que las opciones ocultaron.

## 7. Algoritmo

```text
1. cargar y validar condition_sensor_map.tsv
2. cargar genes.tsv, regulon.json y tf_candidates.tsv del genoma
3. cargar effector_consensus y transport_inference si existen
4. para cada par de referencia:
     a. si el TF no está en tf_candidates/regulon/effector_consensus → no emitir
     b. confirmar TF = (tf_candidate=yes) o (TF en regulon)
     c. buscar coincidencia curada en effector_consensus (metabolito o
        condición + mismo signo)
     d. status = reference | candidate | not_checked
     e. componer evidence y aplicar opciones
5. escribir TSV + summary.json; no cerrar ningún lazo
```

La ausencia de una entrada opcional se declara en `warnings`; nunca se
convierte en una fila inventada.

## 8. Ejecución

```bash
python -m modules --describe condition_edges
python -m modules --selftest condition_edges
```

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("condition_edges")
res = mod.run(RunContext(Path("data"), Path("out"), mod.defaults()),
              "ecoli_k12")
print(res.ok, res.metrics)
```

## 9. Resultados K-12 y B. subtilis

Estado al 2026-11-30, con las salidas locales disponibles:

### K-12 (`ecoli_k12`)

Entradas: `tf_candidates` 4300 filas, `effector_consensus` 386 filas,
`transport_inference` 1510 filas. Resultado: **5 filas, 5 `reference`**.

| TF | Condición | Estado |
|---|---|---|
| FNR | anaerobiosis | reference |
| Fur | iron-replete | reference |
| PerR | H2O2 stress | reference |
| PhoP | phosphate limitation | reference |
| CRP | glucose limitation | reference |

No se emiten VpsT, LasR, RhlR, AgrA ni CcpA porque sus TF no aparecen en el
genoma.

### B. subtilis (`subtilis`)

Entradas: `tf_candidates` 4329 filas; **sin** `effector_consensus` ni
`transport_inference` para este genoma. Resultado: **5 filas, 5 `candidate`**.

| TF | Condición | Estado |
|---|---|---|
| FNR | anaerobiosis | candidate |
| Fur | iron-replete | candidate |
| PerR | H2O2 stress | candidate |
| PhoP | phosphate limitation | candidate |
| CcpA | glucose excess | candidate |

No se emiten VpsT, LasR, RhlR ni AgrA. CRP tampoco se emite: no aparece en el
genoma consultado (el set `tfs_modeled` no cuenta como presencia).

### Lectura de los resultados

- En K-12, FNR/O2, Fur/Fe y CRP/cAMP son los pares canónicos de la tabla con
  soporte local. **PerR/H2O2 y PhoP/fosfato entran por nombre**: la referencia
  canónica de PerR y PhoP es *Bacillus subtilis*; en K-12 `perR` es un
  regulador putativo de la familia LysR y `phoP` no es el regulador de fosfato
  de *B. subtilis*. El módulo no verifica ortología; estas dos filas deben
  revisarse antes de usarse. Es el límite explícito del enlace por nombre.
- En B. subtilis, PerR/H2O2, PhoP/fosfato y CcpA/glucosa son los pares
  canónicos; FNR y Fur también aparecen. Sin `effector_consensus` local no hay
  soporte curado y quedan `candidate`, no `reference`.

## 10. Límites

- El enlace es por nombre de TF; no hay verificación de ortología, familia ni
  especificidad de especie. Una fila `reference` no demuestra el par en ese
  organismo.
- `transport_inference` es evidencia suave y no convierte un par en
  `reference`.
- `effector_consensus` puede estar en conflicto; se conserva y se anota.
- No se cierra ningún lazo: condición→TF no implica regulación, unión,
  transporte ni fenotipo.
- No hay gold universal condición→TF; el benchmark es `partial`/`no_gold` y no
  se reporta F1.
- Sin la tabla de referencia, `run()` falla de forma explícita; no se devuelve
  una tabla vacía como si se hubiera comprobado algo.
- No se consultan PRODORIC ni RegulonDB en runtime y no se usan CASES/GT.

## 11. Herramientas, fuentes y créditos

| Recurso | Uso | Crédito |
|---|---|---|
| Kiley & Beinert 2003 (PMID 12732309) | FNR/O2 | [PubMed](https://pubmed.ncbi.nlm.nih.gov/12732309/) |
| Andrews et al. 2003 (PMID 12829269) | Fur/Fe | [PubMed](https://pubmed.ncbi.nlm.nih.gov/12829269/) |
| Zuber 2009 (PMID 19575568) | PerR/H2O2 | [PubMed](https://pubmed.ncbi.nlm.nih.gov/19575568/) |
| Hulett 1996 (PMID 8830274) | PhoP/fosfato | [PubMed](https://pubmed.ncbi.nlm.nih.gov/8830274/) |
| Krasteva et al. 2010 (PMID 20150502) | VpsT/c-di-GMP | [PubMed](https://pubmed.ncbi.nlm.nih.gov/20150502/) |
| Schuster et al. 2003 (PMID 12644476) | LasR/C12-HSL | [PubMed](https://pubmed.ncbi.nlm.nih.gov/12644476/) |
| Medina et al. 2003 (PMID 14526008) | RhlR/C4-HSL | [PubMed](https://pubmed.ncbi.nlm.nih.gov/14526008/) |
| Novick 2003 (PMID 12791129) | AgrA/AIP | [PubMed](https://pubmed.ncbi.nlm.nih.gov/12791129/) |
| Fujita 2009 (PMID 19202299) | CcpA/glucosa | [PubMed](https://pubmed.ncbi.nlm.nih.gov/19202299/) |
| Busby & Ebright 1999 (PMID 10550204) | CRP/cAMP | [PubMed](https://pubmed.ncbi.nlm.nih.gov/10550204/) |
| `tf_candidates`, `regulon.json`, `genes.tsv` | presencia local | anotaciones internas |
| `effector_consensus` | soporte local curado | [`CREDITOS.md`](../CREDITOS.md) |
| `transport_inference` | contexto de transporte | [`CREDITOS.md`](../CREDITOS.md) |

El módulo no descarga ni redistribuye bases externas. Créditos completos:
[`CREDITOS.md`](../CREDITOS.md). Aviso de datos: [`DATA_NOTICE.md`](../DATA_NOTICE.md).

## 12. Documentación relacionada

- [Ficha del módulo](../modules/condition_edges/README.md)
- [Tabla de referencia](../data/regulatory/conditions/condition_sensor_map.tsv)
- [Consenso de efectores](../modules/effector_consensus/README.md)
- [Contexto de efectores](../modules/effector_context/README.md)
- [Tests sintéticos](../tests/test_condition_edges.py)
- [Créditos](../CREDITOS.md)
