# Candidatos de TF

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿qué proteínas de este genoma pueden ser factores de
> transcripción, sin exigir que ya estén anotadas?
> **Respuesta:** candidatos con evidencia separada; no una anotación funcional.

## Qué hace

```text
proteoma
  ├─ HMM de dominio DBD (panel TF)
  ├─ HMM de arquitectura móvil (transposasa/integrasa/recombinasa)
  ├─ DIAMOND contra Swiss-Prot TF
  └─ contexto: operón, sigma, vecinos
        ↓
tf_candidates.tsv
```

- `tf_candidate=yes`: pasa dominio/arquitectura u homología.
- `tf_candidate=unknown`: HTH móvil sin homología TF; no se fuerza.
- `tf_candidate=no`: sin dominio DBD ni homología.

## Por qué arquitectura

Un HTH puede ser de un TF o de una transposasa/integrasa. El módulo consulta un
panel de movilidad y **no usa un HTH móvil como evidencia TF** salvo que haya
homología fuerte. En K-12 eso bajó los falsos positivos difíciles de 7 a 1.

## Evidencia externa

`use_external` lee `data/tf_external/<genoma>.tsv` y subcarpetas. Solo
**DeepTFactor** está en `TRUSTED_EXTERNAL`; PredicTF se guarda como evidencia
de familia, no como rescate. La unión con DeepTFactor:
K-12 0,969; *B. subtilis* 0,974; *P. aeruginosa* 0,974.
Detalle: [`docs/TF_EXTERNAL_BENCHMARK.md`](../../docs/TF_EXTERNAL_BENCHMARK.md).

## Benchmark

Prueba K-12 con 228 TF curados, 228 negativos fáciles y 120 negativos difíciles:

| Capa | precision | recall | F1 |
|---|---:|---:|---:|
| HMM DBD | 0,957 | 0,675 | 0,792 |
| DIAMOND TF | 1,000 | 0,671 | 0,803 |
| Unión | 0,966 | 0,864 | 0,912 |
| Unión + arquitectura | **0,995** | **0,864** | **0,925** |

En *P. aeruginosa* PAO1 (40 positivos PRODORIC, 40 negativos, 40 difíciles):
unión F1 0,889; módulo con familia F1 **0,919** (34 TP, 6 FN, 0 FP).

En *B. subtilis* (60 positivos PRODORIC, 60 negativos, 20 difíciles):

| Capa | precision | recall | F1 |
|---|---:|---:|---:|
| Unión | 1,000 | 0,767 | 0,868 |
| Unión + arquitectura | 1,000 | 0,767 | 0,868 |

Detalle: [`docs/TF_DETECTION_BENCHMARK.md`](../../docs/TF_DETECTION_BENCHMARK.md).

En la corrida del módulo sobre K-12: **197/228** positivos, **0/228**
negativos fáciles y **1/120** negativos difíciles marcados `yes`.

En *B. subtilis* (segunda especie): **46/60** positivos, **0/60** negativos
fáciles y **0/20** difíciles. Detalle:
[`docs/TF_DETECTION_BSU.md`](../../docs/TF_DETECTION_BSU.md).

El recall sigue limitado: 74 TF curados no tienen dominio en el panel; la
homología recupera 31 de ellos. No se declara que un `no` sea “no TF”.

## Rescate por familia

`family_rescue` activa reglas por familia **solo en filos calibrados**:

- sigma factor;
- regulador de respuesta;
- antitoxina/arquitectónico/sigma regulator → `review_required`, no automático.

Calibración: [`family_calibration.json`](family_calibration.json).
K-12 (Pseudomonadota) F1 0,932; *B. subtilis* (Bacillota) F1 0,938. En un filo
no calibrado, `family_action=not_calibrated` y se conserva el baseline.

## Función de los otros genes del operón

Cada fila incluye:

```text
operon_products      productos de los otros genes
operon_components    conteo por componente (enzyme:2, transporter:1…)
operon_dominant      componente dominante del operón
```

Ejemplo K-12 `thrA`:

```text
operon_products   thr operon leader peptide; homoserine kinase; threonine synthase
operon_components enzyme:2
operon_dominant   enzyme
```

Sirve para **contexto de complejo/ruta**: un TF en un operón de enzimas no es
más TF por eso, pero ayuda a interpretar co-regulación y partners. No se usa
como veto.

K-12, *B. subtilis* y *P. aeruginosa* tienen `operon_genes.tsv`:

- K-12: motor de reglas del proyecto;
- *B. subtilis*: [`14_build_bsu_operon_genes.py`](../../scripts/regulation/14_build_bsu_operon_genes.py) desde BSGatlas/DBTBS;
- *P. aeruginosa*: `11_predict_operons.py --genome paeruginosa`.

En los 400 la cobertura de operones varía.

## Contexto de complejo

El módulo reporta `complex_id`, `complex_name`, `complex_status` y
`complex_confidence` desde `data/complexes/<genoma>.complexes.tsv`.
No se usa para vetar ni rescatar TF; es contexto de complejo.
Detalle: [`docs/COMPLEX_CONTEXT.md`](../../docs/COMPLEX_CONTEXT.md).

## Componentes no-TF

Cada proteína recibe también `component`, aunque no sea TF:

```text
ribosomal, flagellar, sporulation, chaperone, septation,
transporter, enzyme, mobile, toxin_antitoxin, architectural,
sigma_regulator, other
```

Ejemplos K-12: 1.011 enzimas, 292 transportadores, 94 ribosomales, 110 móviles.
En *B. subtilis*: 949 enzimas, 310 transportadores, 74 ribosomales, 202 móviles.

No se descartan: se reportan con `component_evidence`. Los componentes
`toxin_antitoxin`, `architectural` y `sporulation` quedan en revisión, no en
veto automático. Criterios y límites:
[`docs/TF_CRITERIA.md`](../../docs/TF_CRITERIA.md).

## Tamaño y composición

El módulo reporta `length`, `basic_frac`, `acidic_frac`, `aromatic_frac` y
`hydrophobic_frac`, pero **no los usa como filtro**. En K-12 la composición sola
da F1 0,793 y la longitud 0,622; el baseline es 0,925. En *B. subtilis*, usarla
como rescate sube el F1 de 0,868 a 0,905. Detalle:
[`docs/TF_COMPOSITION_BENCHMARK.md`](../../docs/TF_COMPOSITION_BENCHMARK.md).

## Foldseek

La capa estructural se probó en un subconjunto con PDB local: 14/576
candidatos, 2/6 positivos con estructura. No entra al benchmark completo porque
faltan estructuras. Ver
[`docs/TF_FOLDSEEK_SUBSET.md`](../../docs/TF_FOLDSEEK_SUBSET.md).

## Límites

- Detecta potencial de unión a ADN, no diana, signo ni condición.
- El panel HMM no cubre todas las familias.
- DIAMOND depende de Swiss-Prot.
- El contexto K-12 está saturado; en un genoma nuevo puede discriminar más.
- Un candidato no es un TF validado.

## Censo en 400 genomas

El módulo puede correr los 400 proteomas de `annotations_ab_initio`. Muestra
estratificada de 24: **76.642 proteínas, 2.590 candidatos, 226 de alta
confianza**. El censo completo no se ejecutó; comando y límites en
[`docs/TF_CANDIDATES_CENSUS.md`](../../docs/TF_CANDIDATES_CENSUS.md).

## Reproducir

```bash
python -m modules --selftest tf_candidates
```

Salida:

```text
data/tf_candidates/<genoma>/tf_candidates.tsv
data/tf_candidates/<genoma>/tf_candidates_summary.json
```

## Herramientas y bases de datos

- **HMMER** — perfiles de dominio; **Pfam** — modelos HMM.
- **DIAMOND** — homología contra Swiss-Prot.
- **Swiss-Prot/UniProt** — proteínas curadas.
- **RegulonDB** — gold de TF y signo.
- **PRODORIC** — contraste de TF en otras especies.
- **Foldseek** — capa estructural opcional (subconjunto).
- **Mobile PFAM panel** — arquitectura de transposasa/integrasa.

Detalle y licencias: [`CREDITOS.md`](../../CREDITOS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `tf_candidates` |
| `name` | Proteínas reguladoras candidatas (TF) |
| `version` | `0.1.0` |
| `scope` | `reference_species` — especie activa + referencia/modelo externo. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `tf_candidates` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `sigma_promoters` | `data/sigma/{genome}/sigma_promoters.tsv` | Promotores sigma-dependientes y factor asignado. |
| `functional_annotation` | `data/annotations_ab_initio/{genome}/functional.tsv` | Función por gen (DIAMOND/Swiss-Prot) de la anotación. |
| `complexes` | `data/complexes/{genome}.complexes.tsv` | Candidatos a complejo por genoma. |
| `tf_panel` | `data/tf_external` | Panel externo de candidatos/arquitecturas de TF; opcional. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

- **Principal** (`deliverable`): `tf_candidates`.
- **Carpeta de ejecución**: `out/tf_candidates/<genoma>/` (o `out/tf_candidates/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **DIAMOND** (`SRC:diamond`) — dominios y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Foldseek** (`SRC:foldseek`) — dominios y homología (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **HMMER** (`SRC:hmmer`) — dominios y homología (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios y homología (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **PRODORIC** (`SRC:prodoric`) — curaduría de TF (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría de TF (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — dominios y homología (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | K-12 + B. subtilis + P. aeruginosa; negativos fáciles/difíciles | precision/recall/F1 | K-12 0,969; B. subtilis 0,974; P. aeruginosa 0,974 (con DeepTFactor) | `docs/TF_DETECTION_BENCHMARK.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **8 opciones**: `evalue`, `min_identity`, `min_coverage`, `threads`, `use_complex_context`, `use_external`, `family_rescue`, `use_architecture`.
- Botón de ejecución: «Detectar TF candidatos»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
