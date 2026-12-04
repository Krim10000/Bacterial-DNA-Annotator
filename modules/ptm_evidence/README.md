# Evidencia PTM de fósforo en TFs

> **Última modificación:** 2026-11-30
>
> **Módulo:** `ptm_evidence` · **Alcance:** especie activa · **Estado:** experimental
>
> **Qué produce:** una tabla de candidatos de fosforilación en factores de
> transcripción bacterianos, con dominio, residuo candidato, quinasa de
> contexto, condición y nivel de evidencia.

## Qué hace y qué no

Busca señales de fosforilación en los TFs candidatos de un genoma:

- dominios **REC/CheY**, **HisKA**, **HAMP**, **PAS** y **GAF**;
- motivos **DxxD/DD** (Asp) y **H-box** (His);
- residuos Asp/His/Ser/Thr candidatos;
- quinasa cognata por operón, vecindad o prior de literatura.

Emite `state=phosphorylated_candidate` cuando encuentra un dominio aceptor y un
residuo candidato. **No demuestra fosforilación in vivo**, no mide ocupancia,
no identifica la Asp/His aceptora exacta y no afirma unión a ADN ni regulación.
Todas las filas llevan `claim_level=computational_prior`.

`status=not_checked` **no es un negativo**: es ausencia de dominio o motivo
evaluable en la secuencia disponible.

## Por qué existe

Los TFs de respuesta (Spo0A, AgrA, PhoP, NarL, OmpR, etc.) suelen activarse por
fosforilación de un Asp o una His. Esa fosforilación no se puede inferir solo
del nombre del gen. Este módulo separa tres cosas:

1. **dominio detectable** (REC/CheY/HisKA) — evidencia estructural débil;
2. **residuo candidato** dentro del dominio o motivo — prior, no sitio;
3. **quinasa/condición** — contexto de operón o prior de literatura.

La tabla sirve para priorizar revisión y para conectar con otras capas
(`sigmas`, `control_loops`, `regulon`), no para reanotar.

## Entradas

| Entrada | Ruta | Obligatoria |
|---|---|---|
| genes | `regulation/<genoma>/genes.tsv` | sí |
| proteínas | `regulation/<genoma>/proteins.faa` | sí |
| TFs candidatos | `tf_candidates/<genoma>/tf_candidates.tsv` | sí |
| operones | `regulation/<genoma>/operon_genes.tsv` | opcional |
| dominios | `regulatory/ptm/receiver_domains.tsv` | creada por el módulo |
| panel HMM | `db/pfam/panel_domain_closure.hmm` | opcional |
| GO/etiquetas | `labels/go_*/<genoma>/…`, `labels/gene_evidence/<genoma>.tsv` | opcional |
| functional | `annotations_ab_initio/<genoma>/functional.tsv` | opcional |

No se descarga nada. Si no hay `hmmsearch` o panel local, se usan motivos y
anotación textual.

## Método

1. Se leen los TFs con `tf_candidate=yes` o familia `response_regulator`.
2. Si `hmmsearch` y el panel local existen, se buscan los modelos
   `Response_reg`, `HAMP`, `PAS_4` y `PAS_9`.
3. Sin HMMER, se aplica un patrón conservador de receptor de respuesta
   (parche ácido N-terminal, Asp catalítica, Ser/Thr y Lys) solo a TFs
   anotados como respuesta/`~P`.
4. Se buscan motivos `DxxD`/`DD` y H-box; el residuo reportado es una
   **posición candidata**, no la asignación del sitio aceptor.
5. La quinasa se infiere del mismo operón, de nombres cognatos presentes en el
   genoma, de genes vecinos o de un prior de literatura.
6. La condición se toma de priors para los TFs pedidos y del producto/componente
   cuando existe.

## Salidas

En `out/ptm_evidence/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `ptm_evidence.tsv` | una fila por TF/residuo candidato o `not_checked` |
| `ptm_candidates.tsv` | solo filas `status=candidate` |
| `ptm_evidence_summary.json` | conteos, entradas, HMMER, benchmark y límites |

Columnas de `ptm_evidence.tsv`:

| Columna | Significado |
|---|---|
| `genome` | genoma activo |
| `tf` | nombre del gen (o `protein_id`) |
| `protein_id` | identificador de proteína |
| `ptm_type` | `phospho_aspartate`, `phospho_histidine`, `phospho_serine`, `phospho_threonine` o `none` |
| `domain` | dominio aceptor y, si aplica, contexto (`REC;HAMP`); `response_regulator_family` si es prior de familia |
| `residue` | Asp/His/Ser/Thr candidato (p. ej. `D10`) |
| `kinase` | quinasa de contexto o `unknown` |
| `condition` | condición/estado asociado, si se conoce |
| `evidence` | dominio, motivo, etiqueta y límites |
| `claim_level` | siempre `computational_prior` |
| `status` | `candidate` o `not_checked` |
| `state` | `phosphorylated_candidate` o `not_checked` |

## Estados

| `status` | `state` | Significado |
|---|---|---|
| `candidate` | `phosphorylated_candidate` | hay dominio aceptor y residuo candidato, o familia RR/`~P` sin dominio detectable (`response_regulator_family`, residuo `unknown`) |
| `not_checked` | `not_checked` | no hay dominio/motivo evaluable o falta secuencia |

`candidate` no es “fosforilado”: es “candidato a revisar”. `not_checked` no es
“no fosforilado”. Un `candidate` con `domain=response_regulator_family` no tiene
un dominio detectado: es un prior de familia, no una asignación de dominio.

## Uso

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("ptm_evidence")
ctx = RunContext(data_root=Path("data"), out_root=Path("out"),
                 config=mod.config({"use_hmmer": True}))
result = mod.run(ctx, "subtilis")
print(result.metrics)
print(result.outputs["table"])
```

## Opciones

| Opción | Default | Uso |
|---|---|---|
| `use_hmmer` | `True` | usa el panel local si existe; no descarga |
| `hmmer_cpu` | 2 | hilos de `hmmsearch` |
| `hmmer_timeout` | 180 | segundos; si se agota, cae a motivos |
| `use_labels` | `True` | lee GO/evidencia local opcional |
| `use_functional` | `True` | lee `functional.tsv` ab initio opcional |
| `include_not_checked` | `True` | incluye filas `not_checked` |
| `max_tfs` | 0 | 0 = todos |

## Resultado de prueba

Corrida local con HMMER y el panel del proyecto (no es validación biológica):

| Genoma | TFs evaluados | `candidate` | `not_checked` | Hits HMMER |
|---|---:|---:|---:|---:|
| *E. coli* K-12 | 298 | 30 | 268 | 29 |
| *B. subtilis* | 316 | 33 | 283 | 35 |

Ejemplos (todos `computational_prior`):

| Genoma | TF | Dominio | Residuo | Quinasa de contexto |
|---|---|---|---|---|
| *B. subtilis* | Spo0A | REC | D10 | KinA/… (prior) |
| *B. subtilis* | PhoP | REC | D9 | PhoR (mismo operón) |
| *B. subtilis* | DctR | REC | D13 | DctS (mismo operón) |
| K-12 | PhoP | REC | D8 | PhoQ (mismo operón) |
| K-12 | PhoB | REC | D10 | PhoR (mismo operón) |
| K-12 | NarL | REC | D13 | NarX (mismo operón) |
| K-12 | OmpR | REC | D11 | EnvZ (mismo operón) |

En estas corridas no aparecieron TFs con HisKA; el soporte de H-box queda
disponible pero no se fuerza.

## Límites

- No demuestra fosforilación in vivo, ni ocupancia, ni estequiometría.
- No asigna la Asp/His aceptora exacta: reporta un residuo candidato.
- La quinasa puede ser un prior de literatura; no se verifica en el genoma.
- Un dominio REC no convierte al TF en regulador funcional ni demuestra unión.
- `not_checked` no es un negativo.
- HMMER solo lee modelos locales; no se descargan Pfam ni estructuras.
- Las etiquetas GO y `functional.tsv` son evidencia indirecta.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Enlace |
|---|---|---|---|
| **Python estándar** (`csv`, `json`, `re`, `subprocess`, `tempfile`) | TSV/JSON y reglas locales | PSF-2.0 | [Python](https://www.python.org/) |
| **HMMER 3.x** (`hmmsearch`) | búsqueda local del panel; opcional | BSD-3-Clause | [HMMER](http://hmmer.org/) |
| **Pfam** (`db/pfam/panel_domain_closure.hmm`) | `Response_reg` (PF00072), `HAMP` (PF00672), `PAS` (PF00989) | CC0 | [Pfam](https://www.ebi.ac.uk/interpro/) |
| **Pfam** (tabla `receiver_domains.tsv`) | REC, CheY, HisKA, HAMP, PAS, GAF | CC0 | [Pfam](https://www.ebi.ac.uk/interpro/) |
| **GO local** (`data/labels/go_*`) | etiquetas de fosforilación, opcional | CC BY 4.0 | [Gene Ontology](https://geneontology.org/) |
| **UniProt/Swiss-Prot** | texto de `diamond_target`/`component_evidence` precalculado | CC BY 4.0 | [UniProt](https://www.uniprot.org/) |

Créditos completos: [`CREDITOS.md`](../../CREDITOS.md). **No se modificó**
`CREDITOS.md`; el panel Pfam y las etiquetas ya formaban parte de los datos del
proyecto.

## Benchmark `partial/no_gold`

**Estado:** `partial` · **Gold:** `no_gold`.

- No existe un gold de fosforilación in vivo para estos TFs en el proyecto.
- K-12 y *B. subtilis* se usan como **referencia parcial de anotación**, nunca
  como gold.
- No se reporta F1, accuracy, precision, recall ni AUC.
- Los conteos de la tabla anterior dependen de las tablas locales y del panel;
  no son una evaluación biológica.

## Pruebas

```bash
python -m pytest tests/test_ptm_evidence.py -q
```

Las pruebas usan secuencias sintéticas tipo Spo0A/AgrA/PhoP, un TF sin dominio
y un TF sin proteína. No usan CASES, no descargan datos y no escriben fuera de
`tmp_path`.

## Créditos y alcance

- No se modificaron otros módulos, `webapp`, `docs` existentes, créditos ni
  datos preexistentes.
- Solo se añadieron este módulo, su README, `tests/test_ptm_evidence.py`,
  `docs/PTM_EVIDENCE.md` y `data/regulatory/ptm/receiver_domains.tsv`.
- Sin red, sin commit.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `ptm_evidence` |
| `name` | Evidencia PTM de fósforo en TFs |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `ptm_evidence` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `proteins` | `data/annotations_ab_initio/{genome}/proteins.faa` | Proteoma derivado de la anotación. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `labels` | `data/labels/{genome}/operon_labels.tsv` | Etiquetas de proceso por gen/operón. |
| `functional_annotation` | `data/annotations_ab_initio/{genome}/functional.tsv` | Función por gen (DIAMOND/Swiss-Prot) de la anotación. |
| `pfam_panel` | `data/db/pfam/panel_focus.hmm` | Panel HMMER/Pfam de dominios de interés. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `ptm_evidence` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `ptm_evidence`.
- **Carpeta de ejecución**: `out/ptm_evidence/<genoma>/` (o `out/ptm_evidence/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `ptm_evidence` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **Gene Ontology** (`SRC:go`) — ontología y anotación (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **HMMER** (`SRC:hmmer`) — dominios (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **Pfam / InterPro** (`SRC:pfam`) — dominios (decorador `@credit`) · [https://www.ebi.ac.uk/interpro/](https://www.ebi.ac.uk/interpro/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — ontología y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | HMMER REC/HisKA | fosforilación | K-12 30 candidates; no gold | `docs/PTM_EVIDENCE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **7 opciones**: `use_hmmer`, `hmmer_cpu`, `hmmer_timeout`, `use_labels`, `use_functional`, `include_not_checked`, `max_tfs`.
- Botón de ejecución: «Detectar fosforilación candidata»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
