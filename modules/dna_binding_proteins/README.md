# `dna_binding_proteins`: proteínas de unión al ADN

## Archivos

```text
dna_binding_proteins.tsv    una fila por proteína de entrada (auditoría)
dna_binding_candidates.tsv  solo las 507 candidatas (sin unknown)
```

## Cifra que no debe confundirse

```text
4.534 = proteínas de entrada de K-12
  507 = candidatas clasificadas
4.027 = unknown: sin evidencia suficiente, NO son "no une ADN"
```

El módulo **no dice que las 4.534 proteínas se unan al ADN**.

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI/CLI · **Orden:** 56 · **Categoría:** regulación
> **Estado:** experimental (v0.1.0) · CPU, sin red, sin datos nuevos
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/DNA_BINDING_PROTEINS.md`](../../docs/DNA_BINDING_PROTEINS.md).

Clasifica proteínas bacterianas que se unen al ADN **más allá de TF y
sigma**. El módulo no demuestra unión ni función: emite un *prior* funcional
a partir de anotación textual (producto/función), dominios declarados en
`tf_candidates.tsv`/`sigma_factors.tsv`, GO local opcional,
`functional.tsv` opcional y, si existe, el dataset estructural
`data/structures/pdb_contacts`.

Todas las filas llevan:

- `claim_level=functional_prior`
- `status=candidate`

## Clases

| `class` | Etiqueta | Evidencia principal |
|---|---|---|
| `TF` | factor de transcripción con DBD | `tf_candidates.tsv`: `hmm_dbd`, `diamond_tf=yes` o familia TF específica |
| `sigma` | factor sigma | `sigma_factors.tsv`; si falta, texto explícito «sigma factor» |
| `NAP` | NAP / proteína del nucleoide | H-NS, Fis, IHF, HU, StpA, Lsr2 y otros «nucleoid-associated» |
| `RNAP_subunit` | subunidad de RNA polimerasa | producto «RNA polymerase subunit» (no sigma) |
| `DNA_polymerase` | ADN polimerasa | producto «DNA polymerase»; subclase I–V cuando se declara |
| `DNA_ligase` | ADN ligasa | producto «DNA ligase»; subclase NAD/ATP cuando se declara |
| `ssDNA_binding` | unión a ADN monocatenario | «single-stranded DNA-binding», «ssDNA-binding», SSB o GO:0003697 |
| `recombinase_integrase_transposase` | recombinasa / integrasa / transposasa | transposasa, integrasa, recombinasa, resolvasa, invertasa, excisionasa |
| `DNA_repair` | reparación del ADN | RecA, LexA, UvrA/B/C, MutS/L/H, fotoliasa, Holliday junction |
| `helicase_topoisomerase_gyrase` | helicasa / topoisomerasa / girasa | ADN helicasa, topoisomerasa, ADN girasa |
| `restriction_modification_methyltransferase` | restricción-modificación / metiltransferasa | enzima de restricción, ADN metiltransferasa, metilasa de restricción |
| `nuclease_other_DNA_binding` | nucleasa / otra proteína de unión al ADN | ADN nucleasa, «DNA-binding protein» sin clase específica |
| `unknown` | no resuelta | falta evidencia, señal ambigua o inhibidor de la enzima diana |

`unknown` **no** es un negativo: significa que no hay evidencia suficiente para
una clase. No se fuerza una clase por el nombre del gen.

### Subclases TF

Cuando la clase es `TF`, `subclass` resume la familia o el dominio:

- `LysR`, `LysR_substrate`, `LacI`, `TetR`, `response_regulator`, `GntR`,
  `MarR`, etc. desde `tf_family` cuando es específica;
- `HTH` cuando `hmm_dbd` es un HTH (`HTH_1`, `HTH_18`, …);
- `winged_helix` cuando `hmm_dbd` declara `wHTH`/`WHTH`/winged helix;
- `LysR`/`LacI`/`TetR` normalizados desde `hmm_dbd` (`LysR_substrate`,
  `TetR_N`, …) si la familia de la tabla es genérica (`other`);
- `DBD_unresolved` si solo hay `diamond_tf=yes` sin dominio ni familia.

La familia específica de `tf_family` gana sobre el HMM genérico. Un HTH
detectado solo por texto **no** basta para crear un TF: se exige la tabla con
DBD.

## Qué hace

1. Lee `data/regulation/<genoma>/genes.tsv` como universo de proteínas.
2. Cruza con `tf_candidates.tsv` y `sigma_factors.tsv` por `protein_id` y,
   si es único, por nombre de gen. Las filas huérfanas de TF/sigma se añaden
   sin perderlas.
3. Clasifica con reglas ordenadas: sigma → anti-sigma/inhibidor →
   proteína-que-une-la-diana → NAP → RNAP → ADN polimerasa → ADN ligasa →
   ssDNA → reparación → recombinasa → helicasa/topoisomerasa/girasa →
   restricción-modificación → nucleasa → TF → otra unión al ADN → GO →
   `unknown`.
4. Puede leer GO local (`data/labels/go_*/<genoma>/gene_go.tsv`) y
   `functional.tsv` ab initio; ambas fuentes son opcionales y de confianza
   baja cuando son la única evidencia.
5. Si existe `data/structures/pdb_contacts`, añade
   `structure_contact=available` **a nivel de dataset**. No lee los PDB, no
   asigna una estructura a un gen y no afirma contacto: por eso la
   disponibilidad estructural no sube la confianza por sí sola.
6. Escribe una tabla por proteína y un resumen JSON.

## Qué NO hace

- **No** demuestra unión al ADN ni función: solo emite un prior funcional.
- **No** clasifica como TF si `tf_candidates.tsv` no declara DBD. Un
  `tf_candidate=yes` con `tf_family=other` y sin `hmm_dbd`/`diamond_tf` queda
  como `unknown` u otra clase.
- **No** usa el nombre del gen como única evidencia. Un gen llamado `recA`
  con producto «hypothetical protein» queda en `unknown`.
- **No** confunde un inhibidor con la enzima: «DNA gyrase inhibitor»,
  «RecA inhibitor», «DNA ligase inhibitor» o «single-stranded DNA-binding
  protein inhibitor» no se clasifican como girasa/reparación/ligasa/ssDNA.
- **No** confunde una proteína que une la diana con la diana:
  «DNA polymerase III subunit beta-binding protein» o «RecA-binding protein»
  quedan en `unknown`.
- **No** mapea `data/structures/pdb_contacts` a genes ni interpreta
  `structure_contact=available` como unión demostrada.
- **No** usa red, no descarga datos y no modifica otros módulos.
- **No** calcula F1, accuracy, precision, recall ni AUC.

## Entradas

| Entrada | Ruta | Obligatoria | Columnas usadas |
|---|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | sí | `gene_id`, `locus_tag`, `gene_name`, `product` |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` o `out/tf_candidates/<genoma>/tf_candidates.tsv` | no | `protein_id`, `gene`, `tf_candidate`, `tf_family`, `architecture`, `hmm_dbd`, `diamond_tf`, `component_evidence`, `confidence` |
| Sigma | `data/sigma/<genoma>/sigma_factors.tsv` | no | `gene_id`, `gene_name`, `product`, `sigma_type`, `sigma_class`, `status`, `confidence`, `evidence` |
| Functional ab initio | `data/annotations_ab_initio/<genoma>/functional.tsv` | no | cabecera `protein_id`/`gene_id`/`gene`/`product`/`function` o DIAMOND m8 sin cabecera |
| GO local | `data/labels/go_mf_cc/<genoma>/gene_go.tsv`, `go_bp`, `go_cc` | no | `gene_id`, `gene_name`, `go_id`, `go_name` |
| Contactos estructurales | `data/structures/pdb_contacts/` | no | solo se comprueba que exista el directorio; **no se parsea ni se mapea a genes** |

Si `out/tf_candidates/<genoma>/tf_candidates.tsv` existe, se prefiere sobre
`data/`; es la tabla generada por el módulo `tf_candidates`.

`pdb_contacts` es un dataset global del proyecto, no una tabla por genoma. El
módulo comprueba que exista el directorio, pero no lee cabeceras
PDB ni intenta identificar proteínas: esa ausencia de identidad impide
cualquier mapeo PDB→gen.

## Salidas

En `out/dna_binding_proteins/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `dna_binding_proteins.tsv` | una fila por proteína con `FIELDS` |
| `dna_binding_proteins_summary.json` | conteos por clase/confianza, entradas, benchmark y límites |

Columnas exactas:

```text
genome  gene  protein_id  class  subclass  evidence  confidence  claim_level  status
```

- `evidence`: campos `clave=valor` separados por `; ` (producto, tabla,
  dominio, familia, GO, regla, canales y, si aplica, estructura).
  Ejemplos:
  - `source=genes.tsv; product=DNA polymerase III subunit alpha;
    rule=DNA_polymerase_text; channels=text`
  - `source=genes.tsv; product=HTH domain protein; tf_candidate=yes;
    dbd=HTH_18; tf_family=other; tf_subclass=HTH;
    rule=DBD_present_in_tf_candidates; channels=text+domain`
  - `structure_contact=available; structure_scope=dataset_level_no_gene_mapping`
    (dataset presente; **no** significa que esta proteína tenga contacto)
- `confidence`: `high`, `medium` o `low`, calculada por canales (ver abajo).
- `subclass`: familia/función fina (`H-NS`, `Fis`, `RecA`, `UvrB`,
  `sigma70`, `DNA_gyrase`, `DNA_polymerase_III`, `DNA_ligase_NAD`,
  `ssDNA_binding`, `HTH`, `winged_helix`, `LysR_substrate`, etc.).

## Estados y confianza

| Valor | Significado |
|---|---|
| `claim_level=functional_prior` | prior funcional; no es función confirmada |
| `status=candidate` | hipótesis candidata, nunca anotación validada |
| `confidence=high` | ≥2 canales fuertes concordantes |
| `confidence=medium` | 1 canal fuerte |
| `confidence=low` | GO solo, functional solo, texto genérico/hipotético o `unknown` |

Canales fuertes: `text` (producto específico), `domain` (DBD/familia TF o
tabla sigma) y `structure` (contacto proteína–estructura **con identidad**).
GO es un canal débil: no sube la confianza por sí solo. La mera existencia de
`data/structures/pdb_contacts` se marca como `structure_contact=available`,
pero **no** cuenta como canal porque no hay mapeo PDB→gen; solo contaría si
el llamador aporta identidad (`structure_contact=True` en `classify_protein`).
`unknown` siempre queda en `low`.

## Regla TF

Un TF se acepta solo si `tf_candidates.tsv` aporta **DBD**:

- `hmm_dbd` no vacío, o
- `diamond_tf=yes`, o
- `tf_family` específica (p. ej. `LysR_substrate`, `LacI`, `GntR`,
  `response_regulator`).

No cuentan como DBD `tf_candidate=yes` solo, `tf_family=other`, `antitoxin`,
`sensor_kinase` ni `architecture=tf_like`. Un HTH móvil
(`architecture=non_tf_mobile` o `HTH_Tnp_*`) sin homología TF fuerte no se
trata como TF.

Subclases admitidas: `HTH` y `winged_helix` desde `hmm_dbd`; `LysR`
(incluido `LysR_substrate`), `LacI`, `TetR` y `response_regulator` desde
`tf_family` o desde el HMM; otras familias específicas se conservan tal cual.

## Ambigüedad: `unknown`

Se queda en `unknown` cuando:

- no hay producto/función/dominio/GO utilizable;
- solo hay un nombre de gen;
- la proteína es un inhibidor de la enzima diana, no la enzima;
- la proteína une la enzima/factor diana (`X-binding protein`), pero no es
  la enzima/factor;
- la nucleasa no declara sustrato DNA (p. ej. «endoribonuclease» o
  «endonuclease/exonuclease/phosphatase domain-containing protein»);
- la helicasa no declara DNA (p. ej. «ATP-dependent RNA helicase»);
- `tf_candidate=yes` carece de DBD y el texto no permite otra clase.

## API

```python
from modules.dna_binding_proteins import (
    CLASSES,
    FIELDS,
    MODULE,
    classify_protein,
    classify_records,
    run_fn,
    selftest_fn,
    status_fn,
)
```

- `classify_protein(product=..., functional_text=..., tf_row=...,
  sigma_row=..., go_terms=..., gene=..., protein_id=...,
  structure_available=False, structure_contact=False) -> dict`:
  clasificación pura, sin leer archivos. `structure_available` añade la marca
  de dataset; `structure_contact` solo debe usarse con identidad
  proteína–estructura y entonces cuenta como canal.
- `classify_records(genome, records, functional=..., go=...,
  structure_available=False) -> list[dict]`.
- `detect_structure_contacts(data_root) -> Path | None`: comprueba presencia
  de `data/structures/pdb_contacts` sin leer PDB ni mapear genes.
- `run_fn(ctx, genome) -> ModuleResult`: escribe tabla y resumen.
- `selftest_fn() -> str`: autoprueba sintética, sin red.
- `status_fn(data_root) -> ModuleStatus`: disponibilidad y conteos de entradas.

Opciones del módulo:

| Opción | Por defecto | Uso |
|---|---|---|
| `include_unknown` | `True` | si se desactiva, la tabla omite `unknown`; el resumen los sigue contando |
| `use_go` | `True` | usa GO local si existe |
| `use_functional` | `True` | usa `functional.tsv` si existe |

Ejecución desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

module = get("dna_binding_proteins")
ctx = RunContext(Path("data"), Path("out"), module.config({}))
result = module.run(ctx, "ecoli_k12")
print(result.metrics, result.outputs)
```

## Integración

| Módulo | Interfaz | Regla |
|---|---|---|
| `tf_candidates` | lee `tf_candidates.tsv` | solo TF con DBD; no se reescribe la tabla |
| `sigma` | lee `sigma_factors.tsv` | sigma gana sobre TF para el mismo `protein_id` |
| `dna_architectural` | comparte la familia NAP | no se modifica; este módulo no modela ocupación |
| `structure_catalog` | comparte `data/structures/pdb_contacts` | solo se comprueba presencia; no se reescribe ni se mapea a genes |
| `protein_class` | comparte el universo de proteínas | no se modifica; las clases son independientes |
| `functional_prior` | puede consumir la tabla como contexto | no se modifica |

No se modificó ningún otro módulo, webapp, doc, crédito ni dato.

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python estándar** (`csv`, `json`, `re`, `pathlib`) | TSV/JSON y reglas locales | PSF-2.0 | [Python](https://www.python.org/) |
| **RegulonDB / DBTBS** | referencia parcial declarada; **no usadas** para puntuar | — | No aplica |
| **GO local** (`data/labels/go_*`) | evidencia funcional opcional | CC BY 4.0 (GO) | [Gene Ontology](https://geneontology.org/) |
| **UniProt/Swiss-Prot** | texto de `component_evidence`/functional precalculado | CC BY 4.0 | [UniProt](https://www.uniprot.org/) |
| **PDB local** (`data/structures/pdb_contacts`) | solo se comprueba presencia; **no se lee ni se descarga** | CC0 | [RCSB PDB](https://www.rcsb.org/) |
| **HMMER / DIAMOND** | **no ejecutados**; solo se leen columnas precalculadas | — | No aplica |
| **Biopython** | **no usado** | — | No aplica |

Créditos completos: [`CREDITOS.md`](../../CREDITOS.md). No se modificó
`CREDITOS.md`; el PDB local ya formaba parte de los datos del proyecto.

## Benchmark: `partial/no_gold`

**Estado actual: `partial/no_gold` con referencia parcial
(`partial_reference`).**

- No hay gold de unión al ADN para todas las clases en estas anotaciones.
- K-12/RegulonDB/DBTBS se usan solo como referencia parcial de anotación,
  nunca como gold.
- No se reporta F1, accuracy, precision, recall ni AUC.
- Ejemplo descriptivo en K-12 (no validación):
  - 4 534 proteínas procesadas;
  - 507 clasificadas y 4 027 `unknown`;
  - `TF=261`, `sigma=8`, `NAP=12`, `RNAP_subunit=4`,
    `DNA_polymerase=14`, `DNA_ligase=2`, `ssDNA_binding=3`,
    `recombinase=43`, `DNA_repair=22`,
    `helicase/topoisomerase=14`, `RM=10`,
    `nuclease/other=114`;
  - confianza: `high=274`, `medium=231`, `low=4 029`;
  - `data/structures/pdb_contacts` presente: todas las filas llevan
    `structure_contact=available` con alcance de dataset, sin mapeo PDB→gen.
- Estas cifras dependen de las tablas locales y no son una evaluación
  biológica.

## Límites

- `functional_prior` no es función demostrada.
- Un dominio DBD no demuestra unión in vivo ni diana.
- `functional.tsv` y GO son evidencia indirecta: cuando son la única fuente,
  la confianza es `low`.
- `structure_contact=available` solo indica que existe el dataset
  `pdb_contacts`; no demuestra contacto, no identifica la proteína y no se
  mapea a genes.
- La clasificación por texto puede quedarse corta en productos genéricos;
  `unknown` es preferible a forzar una clase.
- El benchmark es `no_gold`: no se inventan métricas supervisadas.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `dna_binding_proteins` |
| `name` | Proteínas de unión al ADN |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `dna_binding_proteins` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `sigma_factors` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `dna_binding_proteins` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `dna_binding_proteins`.
- **Carpeta de ejecución**: `out/dna_binding_proteins/<genoma>/` (o `out/dna_binding_proteins/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `dna_binding_proteins` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **DBTBS** (`SRC:dbtbs`) — curaduría regulatoria (decorador `@credit`) · [http://dbtbs.hgc.jp/](http://dbtbs.hgc.jp/)
- **DIAMOND** (`SRC:diamond`) — dominios y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Gene Ontology** (`SRC:go`) — ontología y anotación (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **HMMER** (`SRC:hmmer`) — dominios y homología (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **PDB / wwPDB** (`SRC:pdb`) — estructuras (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **RegulonDB** (`SRC:regulondb`) — curaduría regulatoria (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — ontología y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | genes/tf/sigma | clasificación ADN | K-12 507 clasificadas; sin gold | `docs/DNA_BINDING_PROTEINS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `include_unknown`, `use_go`, `use_functional`.
- Botón de ejecución: «Clasificar unión al ADN»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
