# Prior funcional de TF: diseño y contrato

> **Última modificación:** 2026-11-30
> **Módulo:** `modules/functional_prior`
> **Salida:** `out/functional_prior/<genoma>/functional_prior.tsv` +
> `summary.json`
> **Claim level:** `functional_prior` · **Estados:** `candidate` /
> `not_checked`

## 1. Objetivo

Derivar un **prior funcional** por factor de transcripción sin usar CASES ni
un regulón documentado:

- `role`: repressor, activator, dual, sigma o unknown;
- `effector`: metabolito/ion/condición que la anotación menciona;
- `condition`: contexto ambiental explícito;
- `sign_target`: efecto del TF sobre su diana;
- `sign_effector`: efecto del efector sobre la actividad del TF.

El módulo no demuestra una regulación, no asigna genes diana y no cierra
ciclos. Solo convierte anotación funcional/proteína ya disponible en filas
revisables.

## 2. No objetivos y prohibiciones

- **No CASES.** No lee `data/cases` ni tablas de casos curados.
- **No GT.** No lee verdades de referencia, RegulonDB ni PRODORIC.
- **No regulón documentado.** No lee `regulon.json` ni usa las dianas de un
  TF para inferir su efector.
- **Sin red.** No importa `requests`/`urllib` ni consulta UniProt, GO, NCBI,
  AlphaFold DB ni ningún servicio.
- **Sin escritura en `data/`.** Solo lee `data/` y escribe en `out/`.
- **No inventa roles.** Un «transcriptional regulator» genérico queda
  `unknown`; no se deduce por el nombre del gen ni por el operón.
- **No inventa efectores.** Solo se aceptan términos del diccionario explícito
  presentes en la anotación o en una unión GO.
- **No copia signos.** `sign_effector` no se rellena con `sign_target`.

## 3. Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | recomendada | `gene_id`, `locus_tag`, `gene_name`, `product`, `acc` |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | universo de TF; `tf_candidate`, `tf_family`, `architecture`, `component`, `product` si existe |
| Anotación funcional | `data/annotations_ab_initio/<genoma>/functional.tsv` | no | descripción Swiss-Prot/DIAMOND |
| Respaldo local | `data/regulation/<genoma>/diamond_swissprot.tsv` | no | misma semántica; se usa si no hay `functional.tsv` |
| GO | `data/labels/go_*/<genoma>/gene_go.tsv` y `gene_bp.tsv` | no | roles, uniones y condiciones |
| TF externo | `data/tf_external/<genoma>.tsv` | no | `tf_class`, score; contexto, no crea filas |
| UniProt local | `data/sigma/mapping/uniprot/<acc>.json` | no | keywords y comentarios FUNCTION/COFACTOR/REGULATION/INDUCTION/SUBUNIT |
| Estructuras | `data/structures/afdb/<genoma>/*.pdb` | no | solo se cuenta la cobertura; no se leen HETATM |

### 3.1 Formatos de anotación funcional

`functional.tsv` puede ser:

1. **Sin encabezado, outfmt 6 de 13 columnas** (DIAMOND/BLAST):
   `qseqid, sseqid, pident, length, mismatch, gapopen, qstart, qend, sstart,
   send, evalue, bitscore, stitle`. La última columna es la descripción.
2. **TSV con encabezado** que contenga un identificador
   (`qseqid`, `query`, `protein_id`, `gene_id`) y una descripción
   (`stitle`, `description`, `product`).
3. **Tabla de 2+ columnas** donde la primera es el identificador y la última
   la descripción (modo tolerante).

Si hay varias filas para el mismo identificador, se conserva la de mayor
bitscore. La descripción se limpia de `OS=`, `OX=`, `GN=`, `PE=` y `SV=` y se
extrae `GN=` para el join por nombre de gen.

### 3.2 Join

Orden de resolución:

```text
protein_id / gene_id  →  gene_name / locus_tag  →  accesión  →  GN=
```

El `tf` de salida se toma de `genes.gene_name`, luego de
`tf_candidates.gene`, luego de `genes.locus_tag` y por último de
`protein_id`.

### 3.3 Universo de TF

Se incluyen filas de `tf_candidates.tsv` con:

- `tf_candidate` en `yes`/`true`/`1`/`si`/`unknown`; o
- la columna `tf_candidate` ausente y `status` distinto de
  `not_candidate`/`no`.

Por excepción documentada, `recA` y `lexA` pueden incluirse como **accesorios
SOS no-TF** (`include_sos_accessory=true`). Se marcan en `evidence` y no
cierran el ciclo. `recX` y otros genes que solo mencionan «RecA» en su
producto **no** se incluyen.

## 4. Contrato de salida

```text
genome, tf, role, effector, effector_type, condition, sign_target,
sign_effector, evidence, claim_level, status
```

| Campo | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma consultado |
| `tf` | texto | nombre resuelto del TF |
| `role` | enum | `repressor`, `activator`, `dual`, `sigma`, `unknown` |
| `effector` | texto | términos canónicos del diccionario, `;` si hay varios |
| `effector_type` | texto | `metabolite`, `ion`, `small_molecule`, `cofactor`, `condition`; `;` si hay varios |
| `condition` | texto | condiciones canónicas, `;` si hay varias; vacío si no hay señal |
| `sign_target` | enum | `+`, `-`, `unknown` |
| `sign_effector` | enum | `+`, `-`, `unknown` |
| `evidence` | texto | procedencia y regla aplicada |
| `claim_level` | texto | siempre `functional_prior` |
| `status` | enum | `candidate` o `not_checked` |

### 4.1 `status`

- `candidate`: se derivó al menos uno de `role != unknown`, `effector` no
  vacío o `condition` no vacío.
- `not_checked`: no hay señal derivable. **No es ausencia**: el TF existe,
  pero la anotación consultada no permite afirmar rol/efector/condición.

`claim_level=functional_prior` se mantiene también en `not_checked` porque es
el nivel del contrato, no una afirmación de evidencia.

## 5. Reglas de rol

Precedencia:

```text
texto (producto, tf_candidates.product, functional/diamond, UniProt)
  > GO
  > familia
  > unknown
```

### 5.1 Texto

- `dual`: «dual», «bifunctional», o represor y activador en la misma frase.
- `sigma`: «sigma factor», «sigma-54», «sigmaE», etc. Se excluyen
  «anti-sigma», «sigma regulator», «regulator of sigma» y «sigma factor
  regulator».
- `repressor`: «repressor», «repressing», «negative regulator».
- `activator`: «activator», «activating», «positive regulator».
- Cualquier otra cosa: `unknown`.

El texto es el del TF, no el de los productos del operón. `operon_products` de
`tf_candidates.tsv` **no** se usa para rol ni efector: describe vecinos y
produciría falsos positivos.

### 5.2 GO

- `DNA-binding transcription repressor activity` o
  `negative regulation of DNA-templated transcription` → repressor.
- `DNA-binding transcription activator activity` o
  `positive regulation of DNA-templated transcription` → activator.
- `sigma factor activity` → sigma.
- Represor y activador a la vez → dual.
- `DNA-binding transcription factor activity` sola → no decide el rol.

### 5.3 Familia

Solo se usan señales léxicas de la familia (`tf_family`), normalizando `_` y
`-` a espacios:

- contiene `dual` → dual;
- contiene `sigma` (sin `sigma regulator`/`anti sigma`) → sigma;
- contiene `repressor` → repressor;
- contiene `activator` → activator.

No hay una tabla TF→rol por nombre. `LexA` o `Fur` no se fuerzan a un rol si el
texto no lo dice.

## 6. Diccionario de efectores

El diccionario es **explícito, pequeño y documentado**. No es una base de
datos de ligandos y no pretende cubrir todo el metaboloma. Se aplica con
límites de palabra y comparación en minúsculas.

| Canónico | Tipo | Clase de efecto | Alias aceptados |
|---|---|---|---|
| `tryptophan` | metabolite | corepressor | tryptophan, l-tryptophan |
| `arabinose` | metabolite | inducer | arabinose, l-arabinose |
| `lactose` | metabolite | inducer | lactose, allolactose |
| `maltose` | metabolite | inducer | maltose, maltotriose |
| `rhamnose` | metabolite | inducer | rhamnose, l-rhamnose |
| `xylose` | metabolite | inducer | xylose, d-xylose |
| `galactose` | metabolite | inducer | galactose, d-galactose |
| `glucose` | metabolite | ligand | glucose |
| `leucine` | metabolite | ligand | leucine |
| `arginine` | metabolite | ligand | arginine |
| `cysteine` | metabolite | ligand | cysteine |
| `cAMP` | small_molecule | coactivator | camp, cyclic amp, 3',5'-cyclic amp |
| `c-di-GMP` | small_molecule | ligand | c-di-gmp, cyclic di-gmp |
| `heme` | cofactor | ligand | heme |
| `biotin` | cofactor | ligand | biotin |
| `thiamine` | cofactor | ligand | thiamine, thiamin |
| `FAD` | cofactor | ligand | fad, fadh2 |
| `NAD` | cofactor | ligand | nad+, nadh |
| `pyridoxal phosphate` | cofactor | ligand | pyridoxal phosphate, plp |
| `S-adenosylmethionine` | cofactor | ligand | s-adenosylmethionine |
| `iron` | ion | corepressor | iron, ferric, ferrous |
| `zinc` | ion | ligand | zinc |
| `copper` | ion | ligand | copper |
| `nickel` | ion | ligand | nickel |
| `manganese` | ion | ligand | manganese |
| `magnesium` | ion | ligand | magnesium |
| `calcium` | ion | ligand | calcium |
| `nitrate` | ion | inducer | nitrate |
| `nitrite` | ion | inducer | nitrite |
| `oxygen` | condition | inhibitor | oxygen, o2 |
| `nitric oxide` | small_molecule | ligand | nitric oxide |
| `hydrogen peroxide` | small_molecule | ligand | hydrogen peroxide, h2o2 |
| `citrate` | metabolite | ligand | citrate |
| `fumarate` | metabolite | ligand | fumarate |
| `succinate` | metabolite | ligand | succinate |
| `malate` | metabolite | ligand | malate |
| `pyruvate` | metabolite | ligand | pyruvate |
| `acetate` | metabolite | ligand | acetate |
| `purine` | metabolite | ligand | purine |

Reglas:

- No se acepta un efector por el nombre del gen (`trpR` no implica triptófano)
  ni por el nombre del operón.
- Un término debe aparecer en el producto del TF, en su descripción funcional,
  en keywords UniProt o en una unión GO (`X binding`).
- Si hay varios efectores, se listan ordenados y separados por `;`.
- `effector_type` se deriva de la tabla; si hay varios tipos, se listan únicos
  separados por `;` (no necesariamente en el mismo orden que `effector`).

### 6.1 GO y metales

`GO:... X binding` cuenta como mención de efector. Esto puede incluir metales
estructurales (por ejemplo, zinc en un dominio estructural) que no son el
efector regulatorio. La fila queda `candidate` y `evidence` indica la fuente
GO; es un prior para revisar, no una afirmación de unión regulatoria.

## 7. Diccionario de condiciones

| Condición | Alias |
|---|---|
| `DNA damage/SOS` | dna damage, dna repair, recombination, recombinase, sos response, sos, ssdna, single-stranded dna |
| `anaerobic` | anaerobic, anaerobiosis, anaerobically |
| `aerobic` | aerobic, aerobiosis |
| `oxygen` | oxygen |
| `iron availability` | iron, ferric, ferrous |
| `nitrate` | nitrate |
| `nitrite` | nitrite |
| `heat shock` | heat shock, heat-shock |
| `oxidative stress` | oxidative stress, superoxide |
| `osmotic stress` | osmotic |
| `stationary phase` | stationary phase, stationary-phase |
| `starvation` | starvation, starved |
| `acid stress` | acid stress, low ph |
| `temperature` | temperature |
| `nitrogen limitation` | nitrogen limitation, nitrogen-limited |
| `phosphate limitation` | phosphate limitation, phosphate-limited |
| `carbon limitation` | carbon limitation, carbon-limited |

`condition` se llena solo con estas señales. No se deriva del efector. Por eso
un TF con `effector=tryptophan` puede tener `condition=""`.

## 8. Signos

### 8.1 `sign_target`

```text
repressor → -
activator → +
sigma     → +   (dirección de la ARN polimerasa; prior)
dual      → unknown
unknown   → unknown
```

### 8.2 `sign_effector`

Solo se calcula si `role` es `repressor` o `activator` y el efector tiene una
clase de efecto distinta de `ligand`:

| Clase | Rol repressor | Rol activator |
|---|---|---|
| `corepressor` | `+` (aumenta la represión) | `-` (inhibe al activador) |
| `inducer` | `-` (alivia la represión) | `+` (activa al activador) |
| `coactivator` | `unknown` | `+` |
| `inhibitor` | `-` | `-` |
| `ligand` | `unknown` | `unknown` |

- Si hay varios efectores y sus signos no coinciden, o alguno es `ligand` sin
  dirección, el resultado es `unknown`.
- `dual`, `sigma` y `unknown` siempre dejan `sign_effector=unknown`.
- Sin efector, `sign_effector=unknown`.
- `sign_effector` no se copia de `sign_target`.

### 8.3 Ejemplos

```text
TrpR (repressor) + triptófano (corepresor)
  sign_target = -
  sign_effector = +
  → feedback negativo

AraC (activator) + arabinosa (inductor)
  sign_target = +
  sign_effector = +

LacI (repressor) + lactosa (inductor)
  sign_target = -
  sign_effector = -

FNR (dual) + oxígeno (inhibidor)
  sign_target = unknown
  sign_effector = unknown   # dual no permite decidir
```

En `RecA`/`LexA` no se cierra el ciclo:

```text
RecA: role=unknown, condition=DNA damage/SOS
LexA: role=repressor, sin efector, sign_effector=unknown
```

La relación `daño → RecA* → LexA → SOS` no se escribe en esta tabla.

## 9. `evidence`

Formato típico:

```text
genes.product=...; diamond_swissprot=...; GO=GO:0001217 ... | ...;
role=repressor (anotación); effector=tryptophan;
effector[tryptophan]=metabolite/corepressor;fuente=functional;
sign_target=- (rol=repressor);
sign_effector=+ (rol=repressor; clase=tryptophan:corepressor);
prior funcional revisable; no usa CASES/GT;
no demuestra regulación in vivo
```

Para `not_checked` termina con «sin rol/efector/condición derivable;
not_checked no es ausencia». Para accesorios SOS añade «accesorio SOS no-TF;
no cierra el ciclo». Las descripciones largas se truncan en `evidence`; la
tabla fuente no se modifica.

## 10. `summary.json`

Claves principales:

```text
module, version, genome, claim_level, no_cases, no_ground_truth, network
inputs: genes, tf_candidates, functional, go, tf_external,
        uniprot_keywords, structures
n_rows, n_tfs, n_selected, n_sos_accessory
by_role, by_status, by_effector
n_with_effector, n_with_condition, n_with_sign_target, n_with_sign_effector
dictionary: effectors, conditions
warnings
benchmark: status=partial, gold=false, metric, note
outputs (solo al ejecutar run_fn)
```

`inputs` declara presencia, filas y rutas relativas a `data/`. `benchmark`
tiene `status=partial` y `gold=false` (`partial/no_gold`); nunca reporta F1
porque no hay gold universal TF→efector.

## 11. Prueba en K-12 (2026-11-30)

Comando:

```python
from pathlib import Path
from modules.base import RunContext
from modules.functional_prior.module import MODULE

ctx = RunContext(data_root=Path("data"), out_root=Path("out"),
                 config=MODULE.defaults())
MODULE.run(ctx, "ecoli_k12")
```

Resultado:

| Métrica | Valor |
|---|---|
| filas | 313 |
| TF + accesorio | 312 + 1 (`recA`) |
| `candidate` / `not_checked` | 243 / 70 |
| roles | activator 54, dual 91, repressor 77, sigma 8, unknown 83 |
| con efector | 30 |
| con condición | 31 |
| `sign_target` conocido | 139 |
| `sign_effector` conocido | 2 (`lacI`, `malI`) |
| accesorio SOS | 1 (`recA`) |

Filas de control:

| TF | role | effector | condition | sign_target | sign_effector |
|---|---|---|---|---|---|
| `trpR` | repressor | | | - | unknown |
| `araC` | dual | arabinose | | unknown | unknown |
| `lacI` | repressor | lactose | | - | - |
| `crp` | dual | cAMP | | unknown | unknown |
| `fur` | dual | iron;zinc | iron availability | unknown | unknown |
| `fnr` | dual | fumarate;nitrate | nitrate | unknown | unknown |
| `lexA` | repressor | | | - | unknown |
| `recA` | unknown | | DNA damage/SOS | unknown | unknown |

Notas:

- **TrpR no recibe triptófano en K-12** porque la anotación local
  (`DNA-binding transcriptional repressor TrpR`, `Trp operon repressor`) no
  menciona el metabolito. La prueba sintética con «tryptophan-binding» sí lo
  deriva. No se decodifica «Trp» a triptófano ni se usa el regulón.
- **AraC es `dual` en K-12** porque el producto de `genes.tsv` dice «dual
  regulator». La prueba sintética con «transcriptional activator» da
  `activator`.
- El zinc de `fur` y otros metales vienen de uniones GO; son candidatos
  revisables, no una prueba de efector regulatorio.
- No se leen CASES, GT, RegulonDB/PRODORIC ni regulón; no hay red.

## 12. Pruebas

`tests/test_functional_prior.py` es sintético y no usa los datos reales:

- TrpR represor + `tryptophan-binding` → `repressor`, `tryptophan`,
  `sign_target=-`, `sign_effector=+`.
- AraC activador + `arabinose-responsive` → `activator`, `arabinose`,
  `sign_target=+`, `sign_effector=+`.
- RecA `DNA recombination/repair` → `condition=DNA damage/SOS`,
  `status=candidate`, sin ciclo.
- Candidato sin texto → `not_checked`, `role=unknown`, sin efector.
- GO `DNA-binding transcription repressor activity` + `tryptophan binding` →
  rol y efector desde GO.
- `functional.tsv` sin encabezado y con encabezado.
- `sign_effector` no se copia de `sign_target`; `dual` deja signos unknown.
- `run_fn` escribe tabla y `summary.json` con el contrato.
- `include_not_checked=false` elimina las filas `not_checked`.
- El código no importa red ni declara artefactos CASES/regulón/GT.

```bash
python -m pytest tests/test_functional_prior.py -q
python -m modules --selftest functional_prior
```

## 13. Limitaciones

- Diccionario léxico y pequeño; un efector no listado no se reconoce.
- Una mención no es una unión; `candidate` no es validación.
- GO `X binding` puede reflejar un sitio estructural.
- El rol `dual`/`unknown` bloquea el signo del efector.
- `condition` no se infiere del efector ni del operón.
- No hay diana, ciclo ni dirección de regulación global.
- No se ejecutan herramientas externas; solo se leen tablas locales.

## 14. Créditos

- **UniProtKB/Swiss-Prot** (CC BY 4.0): descripciones funcionales, keywords y
  comentarios locales.
- **Gene Ontology Consortium** (CC BY 4.0): roles, uniones y condiciones.
- **NCBI RefSeq/GenBank** (dominio público): identificadores y productos.
- **DIAMOND** (GPL-3.0): generación upstream de las tablas Swiss-Prot.
- **HMMER** (BSD-3-Clause): generación upstream de `tf_candidates`.
- **AlphaFold DB** (CC BY 4.0): cobertura estructural opcional, no
  interpretada.
- **RegulonDB / PRODORIC**: no usados en este módulo.

Ver [`CREDITOS.md`](../CREDITOS.md) para el detalle legal y de
redistribución.

## 15. Documentación relacionada

- [`SIGN_SEMANTICS.md`](SIGN_SEMANTICS.md): separación de `sign_target` y
  `sign_effector`.
- [`modules/functional_prior/README.md`](../modules/functional_prior/README.md):
  contrato de módulo, opciones y benchmark.
- [`modules/tf_candidates/README.md`](../modules/tf_candidates/README.md):
  universo de candidatos.
