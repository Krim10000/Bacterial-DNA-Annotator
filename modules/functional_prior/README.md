# Prior funcional de TF (`functional_prior`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 54 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/FUNCTIONAL_PRIOR.md`](../../docs/FUNCTIONAL_PRIOR.md).

## Qué hace

Deriva, para cada TF candidato de un genoma, un **prior funcional revisable**:

```text
data/regulation/<genoma>/genes.tsv                  product, gene_name
data/tf_candidates/<genoma>/tf_candidates.tsv       candidato, familia, product
data/annotations_ab_initio/<genoma>/functional.tsv  (opcional; campos variables)
data/regulation/<genoma>/diamond_swissprot.tsv      (opcional; respaldo local)
data/labels/go_*/<genoma>/gene_go.tsv, gene_bp.tsv   (opcional)
data/tf_external/<genoma>.tsv                       (opcional)
data/sigma/mapping/uniprot/<acc>.json               (opcional; UniProt local)
        │
        ▼
rol ← texto/familia/GO
efector ← diccionario explícito o unión GO
condición ← señales ambientales explícitas
sign_target / sign_effector ← reglas separadas
        │
        ├─ out/functional_prior/<genoma>/functional_prior.tsv
        └─ out/functional_prior/<genoma>/summary.json
```

No lee CASES, verdades de referencia, RegulonDB/PRODORIC ni regulones
documentados. No consulta la red y no crea una relación TF→gen diana: el lazo
sigue siendo competencia de `regulon`, `control_loops` y `regulatory_cycles`.

## Contrato de salida

Exactamente 11 columnas, en este orden:

```text
genome, tf, role, effector, effector_type, condition, sign_target,
sign_effector, evidence, claim_level, status
```

| Campo | Semántica |
|---|---|
| `genome` | genoma consultado |
| `tf` | `gene_name` de `genes.tsv`, o `gene` de `tf_candidates.tsv`, o `protein_id` |
| `role` | `repressor`, `activator`, `dual`, `sigma` o `unknown`; sale del texto/familia/GO, no se inventa |
| `effector` | metabolito/ion/condición mencionado por la anotación y presente en el diccionario explícito; varios con `;` |
| `effector_type` | `metabolite`, `ion`, `small_molecule`, `cofactor` o `condition`; varios con `;` |
| `condition` | contexto ambiental explícito: `DNA damage/SOS`, `anaerobic`, `iron availability`, etc.; vacío si no hay señal |
| `sign_target` | efecto del TF sobre su diana: `+`, `-` o `unknown` |
| `sign_effector` | efecto del efector sobre la actividad del TF: `+`, `-` o `unknown` |
| `evidence` | procedencia verificable: producto, descripción funcional, GO, familia, UniProt, regla de signo |
| `claim_level` | siempre `functional_prior` |
| `status` | `candidate` si se derivó rol/efector/condición; `not_checked` si no hay señal |

`claim_level` y `status` son deliberadamente distintos de un caso curado o de
una verdad de referencia.

## Rol

Precedencia:

```text
producto / descripción funcional / UniProt
  > GO (repressor/activator activity, positive/negative regulation,
        sigma factor activity)
  > familia (p. ej. Trp_repressor, sigma)
  > unknown
```

- `dual` si el texto dice «dual», «bifunctional» o menciona represor y
  activador a la vez.
- `sigma` solo para factores sigma; `anti-sigma`, `sigma regulator` y
  `regulator of sigma` **no** se convierten en `sigma`.
- «transcriptional regulator» sin más queda `unknown`: no se deduce el rol por
  el nombre del gen ni por el operón.

## Efectores

El diccionario es pequeño, explícito y documentado en
[`docs/FUNCTIONAL_PRIOR.md`](../../docs/FUNCTIONAL_PRIOR.md). No es una lista
exhaustiva de metabolitos. Un término solo se acepta si aparece en el texto
del TF o en una unión GO (`X binding`). No se deduce un efector a partir del
nombre del gen, del operón ni de una tabla de casos.

Categorías incluidas:

- aminoácidos y azúcares: triptófano, arabinosa, lactosa, maltosa, ramnosa,
  xilosa, galactosa, glucosa, leucina, arginina, cisteína;
- señalización/cofactores: cAMP, c-di-GMP, hemo, biotina, tiamina, FAD, NAD,
  piridoxal fosfato, S-adenosilmetionina;
- iones: hierro, zinc, cobre, níquel, manganeso, magnesio, calcio, nitrato,
  nitrito;
- redox/estrés: oxígeno, óxido nítrico, peróxido de hidrógeno;
- ácidos orgánicos y purinas: citrato, fumarato, succinato, malato, piruvato,
  acetato, purina.

## Condición

Solo se emite cuando el texto contiene una señal explícita del diccionario de
condiciones:

```text
DNA damage/SOS, anaerobic, aerobic, oxygen, iron availability, nitrate,
nitrite, heat shock, oxidative stress, osmotic stress, stationary phase,
starvation, acid stress, temperature, nitrogen limitation,
phosphate limitation, carbon limitation
```

`condition` no se rellena con el efector: un TF puede tener `effector` y
`condition=""` si la anotación solo nombra el ligando.

## Signos separados

```text
sign_target:   efecto del TF sobre la diana
sign_effector: efecto del efector sobre la actividad del TF
```

No son intercambiables. `sign_effector` **no** se copia de `sign_target`.

| Rol | Efector | `sign_target` | `sign_effector` |
|---|---|---|---|
| repressor | corepresor (triptófano, hierro) | `-` | `+` |
| repressor | inductor (arabinosa, lactosa) | `-` | `-` |
| activator | inductor/coactivador (arabinosa, cAMP) | `+` | `+` |
| activator | inhibidor (oxígeno) | `+` | `-` |
| dual / sigma / unknown | cualquiera | `unknown` (sigma: `+`) | `unknown` |
| cualquiera | sin efector | según rol | `unknown` |

Si hay varios efectores con signos distintos o alguno de clase `ligand` sin
dirección, el conjunto queda `unknown`. Es preferible no afirmar un signo a
inventarlo.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | recomendada | `gene_id`, `gene_name`, `product`, `acc` |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | universo de TF, `tf_family`, `architecture`, `component`, `product` opcional |
| Anotación funcional | `data/annotations_ab_initio/<genoma>/functional.tsv` | no | producto/descripción Swiss-Prot (headerless de 13 columnas o TSV con encabezado) |
| Respaldo K-12 | `data/regulation/<genoma>/diamond_swissprot.tsv` | no | misma semántica que `functional.tsv` cuando el pipeline base no lo dejó |
| GO | `data/labels/go_*/<genoma>/gene_go.tsv`, `gene_bp.tsv` | no | rol, uniones y condiciones |
| TF externo | `data/tf_external/<genoma>.tsv` | no | contexto/familia (`tf_class`), no crea filas |
| UniProt local | `data/sigma/mapping/uniprot/<acc>.json` | no | keywords/comentarios ya descargados; nunca red |
| Estructuras | `data/structures/afdb/<genoma>/*.pdb` | no | solo se cuenta la cobertura; no se interpretan HETATM |

La tabla de anotación funcional puede venir sin encabezado (DIAMOND/BLAST
outfmt 6: la última columna es la descripción) o con encabezado
`qseqid/query/protein_id/gene_id` + `stitle/description/product`. El join es
por `protein_id`/`gene_id`, luego por accesión y por `GN=`.

## Uso

```python
from modules.functional_prior.module import build, COLUMNS

result = build(
    data_root="data",
    genome="ecoli_k12",
    include_not_checked=True,
    include_sos_accessory=True,
    include_go_effectors=True,
    include_uniprot=True,
)
result["rows"]       # list[dict] con las 11 columnas
result["summary"]    # dict serializable con cobertura, inputs y benchmark
```

`build()` no escribe archivos. La ejecución GUI/CLI usa `MODULE.run(ctx,
genome)` y escribe:

```text
out/functional_prior/<genoma>/functional_prior.tsv
out/functional_prior/<genoma>/summary.json
```

Autoprueba sintética:

```bash
python -m modules --selftest functional_prior
python -m modules --describe functional_prior
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_not_checked` | `true` | emite filas `not_checked` para TF sin señal |
| `include_sos_accessory` | `true` | incluye `recA`/`lexA` no-TF como accesorios SOS, marcados y sin cerrar el ciclo |
| `include_go_effectors` | `true` | acepta términos GO `X binding` como mención de efector |
| `include_uniprot` | `true` | lee keywords/comentarios de UniProt local; nunca consulta la red |

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **UniProtKB / Swiss-Prot** | descripciones funcionales y keywords locales (`functional.tsv`, `diamond_swissprot.tsv`, JSON) | CC BY 4.0 · [uniprot.org](https://www.uniprot.org/) |
| **Gene Ontology** | roles, uniones y condiciones desde `data/labels/go_*` | CC BY 4.0 · [geneontology.org](https://geneontology.org/) |
| **NCBI RefSeq / GenBank** | identificadores y productos de genes | dominio público · [ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/) |
| **DIAMOND** | generación upstream de `functional.tsv` / `diamond_swissprot.tsv` | GPL-3.0 · [Buchfink et al. 2015](https://doi.org/10.1038/nmeth.3176) |
| **HMMER** | generación upstream de `tf_candidates` (dominios DBD) | BSD-3-Clause · [hmmer.org](http://hmmer.org/) |
| **AlphaFold DB** | cobertura de estructuras locales (no interpretadas) | CC BY 4.0 · [alphafold.ebi.ac.uk](https://alphafold.ebi.ac.uk/) |
| **RegulonDB / PRODORIC** | **no usados** en este módulo | ver [`CREDITOS.md`](../../CREDITOS.md) |

El detalle legal y las restricciones de redistribución están en
[`CREDITOS.md`](../../CREDITOS.md).

## Créditos

- **UniProtKB/Swiss-Prot** (CC BY 4.0): descripciones, keywords y comentarios
  locales.
- **Gene Ontology Consortium** (CC BY 4.0): roles, uniones y condiciones.
- **NCBI RefSeq/GenBank** (dominio público): identificadores y productos.
- **DIAMOND** (GPL-3.0) y **HMMER** (BSD-3-Clause): generación upstream de
  las tablas que este módulo solo lee.
- **AlphaFold DB** (CC BY 4.0): cobertura estructural opcional, no
  interpretada.
- **RegulonDB / PRODORIC**: no usados en este módulo.

## Benchmark

**Estado:** `partial` · **Gold:** no · **Benchmark:** `partial/no_gold` ·
**Métrica:** cobertura de rol, efector, condición y signos; sin F1.

No existe un gold universal TF→efector/condición para bacterias, y este módulo
no lo pretende: sus filas son **priors** revisables. El `summary.json` reporta
cobertura y procedencia, no accuracy.

Ejemplo K-12 (2026-11-30, `MODULE.run(ctx, "ecoli_k12")`):

| Métrica | Valor |
|---|---|
| filas | 313 (312 TF + 1 accesorio SOS no-TF, `recA`) |
| `candidate` / `not_checked` | 243 / 70 |
| roles | activator 54, dual 91, repressor 77, sigma 8, unknown 83 |
| con efector | 30 |
| con condición | 31 |
| con `sign_target` conocido | 139 |
| con `sign_effector` conocido | 2 (`lacI`/lactosa y `malI`/maltosa) |
| accesorio SOS | 1 (`recA`, condición `DNA damage/SOS`) |

Casos concretos:

- `trpR`: `role=repressor`, `sign_target=-`; **sin efector** porque la
  anotación local de K-12 no menciona triptófano. El caso sintético con texto
  «tryptophan-binding» sí deriva `effector=tryptophan` y `sign_effector=+`.
- `araC`: `role=dual` (producto de K-12), `effector=arabinose`, signos
  `unknown`; el caso sintético con «transcriptional activator» da
  `role=activator`, `sign_target=+` y `sign_effector=+`.
- `lacI`: `repressor`, `lactose`, `sign_target=-`, `sign_effector=-`.
- `lexA`: `repressor`, `sign_target=-`, `sign_effector=unknown`; no se cierra
  el ciclo SOS.
- `recA`: `role=unknown`, `condition=DNA damage/SOS`, `status=candidate`;
  accesorio no-TF, sin ciclo.
- `fur`: `dual`, `iron;zinc`, `condition=iron availability`; el zinc viene de
  una unión GO y queda como candidato revisable.
- `crp`: `dual`, `cAMP`; `fnr`: `dual`, `fumarate;nitrate`,
  `condition=nitrate`.

## Límites

- El diccionario es léxico y pequeño; no cubre todo el metaboloma.
- Una mención no es una unión demostrada. `candidate` significa «hay una
  señal funcional», no «está validado».
- GO `X binding` puede reflejar un sitio estructural (p. ej. zinc) y no un
  efector regulatorio; se marca y se revisa.
- El rol `dual` o `unknown` bloquea el signo del efector.
- No se asigna gen diana, no se calcula un ciclo y no se lee regulón.
- Un genoma sin `functional.tsv`, GO ni producto informativo queda
  `not_checked`; no es ausencia.
- No se ejecutan DIAMOND, HMMER, P2Rank ni docking: solo se leen tablas ya
  calculadas.

## Documentación relacionada

- [Diseño y reglas detalladas](../../docs/FUNCTIONAL_PRIOR.md)
- [Semántica de signos](../../docs/SIGN_SEMANTICS.md)
- [Candidatos TF](../tf_candidates/README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `functional_prior` |
| `name` | Prior funcional de TF |
| `version` | `1.0.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `functional_prior` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `functional_prior` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `functional_prior`.
- **Carpeta de ejecución**: `out/functional_prior/<genoma>/` (o `out/functional_prior/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `functional_prior` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — estructura y curaduría (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **DIAMOND** (`SRC:diamond`) — homología y dominios (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Gene Ontology** (`SRC:go`) — anotación y ontología (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **HMMER** (`SRC:hmmer`) — homología y dominios (decorador `@credit`) · [http://hmmer.org/](http://hmmer.org/)
- **NCBI RefSeq / GenBank** (`SRC:ncbi`) — anotación y ontología (decorador `@credit`) · [https://www.ncbi.nlm.nih.gov/](https://www.ncbi.nlm.nih.gov/)
- **PRODORIC** (`SRC:prodoric`) — estructura y curaduría (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — estructura y curaduría (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — anotación y ontología (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | anotación funcional/GO | rol/efector/signo | K-12 243 candidate/70 not_checked; sin gold | `docs/FUNCTIONAL_PRIOR.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `include_not_checked`, `include_sos_accessory`, `include_go_effectors`, `include_uniprot`.
- Botón de ejecución: «Derivar prior funcional TF»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
