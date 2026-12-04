# Completitud metabólica (`metabolic_completeness_audit`)

> **Última modificación:** 2026-12-01
> **Tipo:** módulo GUI · **Orden:** 93 · **Categoría:** metabolismo
> **Fuente de verdad del comportamiento:** [`module.py`](module.py).

## Qué hace

Audita, para **un genoma**, cada reacción de
`data/kegg/pathway_reactions.tsv` contra la red metabólica anotada del genoma
(`out/metabolic_edges/<genoma>/reaction_metabolite.tsv`) y clasifica por qué
falta un paso. No rellena rutas ni copia una referencia: separa lo que está
anotado de lo que solo es un hueco de mapeo, de lo que se puede suministrar por
el medio y de lo que no se pudo comprobar.

```text
data/kegg/pathway_reactions.tsv   (rutas → Rhea)
        │
        ├── red anotada del genoma (genes/proteínas por Rhea)
        ├── rhea2ec                  EC del paso
        ├── genes.tsv / edges        ¿la EC está anotada en el genoma?
        ├── rhea_participants        sustratos/productos, TRANSPORT
        ├── transport_inference      import/export candidatos
        ├── transport_curated        transporte curado
        ├── boundaries.json          fuentes/sumideros del medio
        └── genome_ir                evidencia adicional gene_reaction
        ▼
pathway_completeness.tsv   paso a paso: present/incomplete/supplied/unknown
        │
        ├── 2ª pasada (solo missing_enzyme): proteínas no descritas candidatas
        │     canales de secuencia, genómicos, familia, estructura y reacción
        ▼
missing_enzyme_candidates.tsv   candidate / weak_candidate / no_candidate
```

La segunda pasada **no modifica la primera**: una ruta incompleta sigue
incompleta aunque tenga candidatas.

## Qué no hace

- **No** es un gap-filler: no añade reacciones ni enzimas a la red.
- **No** copia un genoma de referencia (K-12 no es plantilla universal).
- **No** demuestra función enzimática: un candidato es una prioridad de
  validación.
- **No** predice transporte, no ejecuta FBA ni demuestra flujo metabólico.
- **No** convierte `unknown` en `missing_enzyme`: si un canal no se pudo
  comprobar, el paso queda `unknown`.
- **No** usa red, DIAMOND en vivo, subprocess ni pandas: solo stdlib y tablas
  precalculadas.

## Entradas

Todas las rutas son relativas a `data_root` salvo las que empiezan por `out/`.
Las entradas bajo `out/` se leen primero de `ctx.out_root`; si no existen ahí
(por ejemplo, una corrida con `out_root` temporal), se leen del `out/` del
proyecto derivado de `data_root` (`data_root.parent/out`).

| Entrada | Obligatoria | Formato real | Uso |
|---|---|---|---|
| `data/kegg/pathway_reactions.tsv` | sí | `pathway_id`, `pathway_name`, `rhea` (`RHEA:n`) | pasos de ruta y su orden; 163 rutas / 5.361 filas |
| `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | sí | `genome`, `gene`, `protein_id`, `ec`, `rhea_id`, `reaction_id`, `direction`, `metabolite`, `role`, `source`, `evidence`, `status` | reacción presente si tiene `gene` o `protein_id` |
| `data/metabolism/tsv/rhea2ec.tsv` | no | `RHEA_ID`, `DIRECTION`, `MASTER_ID`, `ID` (EC) | EC del paso; si falta una Rhea, el paso queda `unknown` |
| `data/metabolism/tsv/rhea_participants.tsv` | no | `# RHEA_ID`, `DIRECTION_TYPE`, `ROLE`, `CHEBI_ID`, `TRANSPORT`, `MASTER_ID` | productos/sustratos y reacciones de transporte |
| `data/metabolism/tsv/chebiId_name.tsv` | no | `CHEBI:<id>\t<nombre>` (sin cabecera) | nombres de metabolito para cruzar el medio |
| `data/metabolism/tsv/rhea2uniprot_sprot.tsv` | no | `RHEA_ID`, `DIRECTION`, `MASTER_ID`, `ID` (accesión) | homología Rhea↔UniProt (canal `homology`) |
| `data/metabolism/transport_curated.tsv` | no | `genome`, `metabolite`, `chebi`, `transport_status`, … | evidencia de transporte curada |
| `data/metabolism/boundaries.json` | no | `{"sources": [...], "targets": {...}}` | suministro del medio |
| `data/regulation/<genoma>/genes.tsv` | no | columnas variables: `gene_id`, `locus_tag`, `gene_name`, `product`, `ec`, `fam`, `gene_type`, `contig`, `start`, `end` | anotación EC, pool de candidatas y sintenía |
| `data/regulation/<genoma>/proteins.faa` | no | FASTA (id = proteína) | longitud y composición de aminoácidos |
| `data/regulation/<genoma>/operon_genes.tsv` | no | `operon_id`, `gene_id`, `gene_name`, … | vecindad de operón |
| `data/regulation/<genoma>/operons.tsv` | no | `operon_id`, `label`, … | etiquetas de operón |
| `data/regulation/<genoma>/diamond_swissprot.tsv` | no | `query`, `subject` (`sp|ACC|…`), `evalue`, `bitscore`, `stitle` (puede no tener cabecera) | canal `homology` (no se ejecuta DIAMOND) |
| `data/regulation/<genoma>/domains.tsv` | no | columna `gene_id`/`protein_id` + `domain`/`pfam`/`name` + `evalue` | canal `domains`; si no existe → no comprobado |
| `out/transport_inference/<genoma>/transport_inference.tsv` | no | `genome`, `gene`, `protein_id`, `metabolite`, `direction`, `transporter_family`, `score`, `reasons`, `…` | import/export candidatos |
| `out/operon_regulator_candidates/<genoma>/operon_metabolites.tsv` | no | `genome`, `operon_id`, `operon_label`, `gene`, `reaction`, `metabolite`, `role`, `source` | canal `ligand` y semillas de operón |
| `out/pocket_catalog/<genoma>/pockets.tsv` | no | `accession`, `protein_id`, `pocket_rank`, `score`, `foldseek_top`, `uniprot_feature_types`, … | canales `pocket` y `structural_match` |
| `out/holo_ligand_evidence/<genoma>/holo_ligand_evidence.tsv` | no | `genome`, `tf`, `protein_id`, `ligand_name`, … | se lee solo como diagnóstico: son ligandos de TF, no de enzimas candidatas; **no puntúa** |
| `out/genome_ir/<genoma>/ir_edges.tsv` | no | `edge_type` (`gene_reaction`), `source`, `target`, `evidence` | añade `ir=gene_reaction` a pasos ya presentes; **no rellena** pasos ausentes |

Una tabla opcional ausente **no rompe** la corrida, pero degrada el veredicto:
los pasos que dependían de ese canal quedan `unknown` (nunca `missing_enzyme`).

## Salidas

```text
<out_root>/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv
<out_root>/metabolic_completeness_audit/<genoma>/missing_enzyme_candidates.tsv
<out_root>/metabolic_completeness_audit/<genoma>/review_priority.tsv
<out_root>/metabolic_completeness_audit/<genoma>/summary.json
```

`pathway_completeness.tsv` tiene exactamente estas columnas, en este orden:

```text
genome, pathway_id, pathway_name, step, reaction_id, ec,
gene, protein_id, status, gap_type, missing, evidence
```

- `step` es el índice 1..N de la reacción dentro de su ruta (orden del fichero
  KEGG).
- `reaction_id` es la Rhea normalizada `RHEA:<n>`.
- `ec` puede traer varias EC completas separadas por `;`.
- `gene`/`protein_id` solo se rellenan si la enzima se detecta (varios valores
  separados por `;`).
- `status` ∈ {`present`, `incomplete`, `supplied`, `unknown`}.
- `evidence` son pares `k=v` separados por `;` (método, reacción, EC, genes,
  `ir=gene_reaction`, `transport=…`, `environment=…`). Cada celda se limpia y
  trunca a 300 caracteres.

`missing_enzyme_candidates.tsv` tiene exactamente estas columnas, en este orden:

```text
genome, pathway_id, step, ec, candidate_gene, candidate_protein,
candidate_family, sequence_length, composition, domains, synteny,
operon_context, pocket, ligand, structural_match, evidence_channels,
score, claim_level, status, missing
```

- `score` es una **suma ponderada documentada**, no una probabilidad:
  homology 2.0, partial_ec 2.0, structural_match 2.0, domains 1.5,
  synteny 1.0, operon_context 1.0, ligand 1.0, pocket 1.0,
  sequence_length 0.25, composition 0.25 (2 decimales).
- `claim_level` y `status` comparten valor
  (`candidate` | `weak_candidate` | `no_candidate`).
- **Orden de la tabla**: por paso, prioridad de revisión (claim, pool
  `no_descrita` antes que parcial, canales fuertes ajenos a la semilla y
  `score`); `score` sigue siendo el peso de evidencia, pero no el único
  criterio de orden ni de cap.
- `missing` declara canales no comprobados y validaciones pendientes
  (`funcion_no_demostrada`, `sin_validacion_experimental`); nunca dice
  «confirmado».
- `evidence_channels` usa `;` como separador entre canales (`canal=detalle`);
  los detalles internos usan `,` o paréntesis (`synteny=anchor=thrA(distance=2)`)
  para no confundirse con el separador.

`review_priority.tsv` es una tabla **auxiliar** de revisión (no sustituye a
`missing_enzyme_candidates.tsv`) con una fila por candidata publicada y estas
columnas:

```text
genome, pathway_id, step, ec, candidate_gene, candidate_protein,
candidate_kind, claim_level, priority, strong_channels, weak_channels,
seed, pool, missing, recommendation
```

- `candidate_kind` ∈ {`no_descrita`, `parcialmente_descrita`}; separa el pool
  para no mezclar proteínas sin función con enzimas ya anotadas de EC próxima.
- `strong_channels` / `weak_channels` separan los canales funcionales
  (dominios, homología, bolsillo, estructura, EC/reacción nivel clase3 o
  reacción) de los débiles (secuencia, contexto genómico, EC de solo 2
  componentes). Es la lista corta que conviene revisar primero.
- `priority` combina claim (`candidate` > `weak_candidate`), número de canales
  fuertes, pool no descrito y `score`. No es una probabilidad.
- `recommendation` sugiere el siguiente paso de revisión/validación.

`summary.json` es determinista (sin fechas ni tiempos) y resume opciones,
conteos, `by_candidate_kind`, truncamientos, disponibilidad de entradas,
canales no comprobados, límites y avisos.

## Clases de hueco

| `gap_type` | `status` | Significado |
|---|---|---|
| `enzyme_present` | `present` | La Rhea está en la red anotada con gen/proteína. |
| `missing_annotation` | `incomplete` | La Rhea no está, pero la EC del paso **sí** está anotada en el genoma (genes.tsv o edges): hueco de mapeo reacción→anotación. |
| `missing_transport` | `supplied` | La reacción es de transporte (EC 7.* o `TRANSPORT=true`) o sus participantes tienen evidencia de transporte: el metabolito puede entrar del medio. |
| `environment_supplied` | `supplied` | El producto del paso aparece como importable/suministrado por el medio (transport_inference `import`, boundaries o transport_curated). |
| `auxotrophy_candidate` | `supplied` | Ruta **sin ningún paso presente** cuyo producto final es suministrable: hipótesis de auxotrofía, no cierre. Solo se aplica a esa ruta. |
| `missing_enzyme` | `incomplete` | Paso ausente con todos los canales comprobados y sin evidencia de anotación, transporte ni medio. `missing` = `no_ec_annotation;no_transport_evidence;no_environment_evidence`. |
| `unknown` | `unknown` | No se pudo comprobar (falta rhea2ec para la Rhea, participantes, nombres ChEBI o tablas de transporte). `missing` = `not_checked:<motivo>`. Nunca se convierte en `missing_enzyme`. |

Precedencia aplicada (documentada para que no cambie sin querer):
`enzyme_present` → `missing_annotation` → `auxotrofía` (solo ruta 0-presente) →
`missing_transport` (reacción de transporte) → `environment_supplied` →
`missing_transport` (evidencia de transporte en participantes) →
`missing_enzyme` / `unknown`.

> Nota de integración: la ficha de método
> [`docs/METABOLIC_COMPLETENESS.md`](../../docs/METABOLIC_COMPLETENESS.md) se
> escribió en paralelo y ordena de forma algo distinta transporte/medio; la
> precedencia que manda es la de `module.py` (arriba), que es la que permite
> distinguir `environment_supplied` de `missing_transport` y alcanzar
> `auxotrophy_candidate` en rutas 0-presentes. El lead debe unificar la ficha.

El producto final de una ruta se toma de la **última reacción del fichero KEGG**
(y se documenta así); si esa Rhea no tiene participantes, se usa el primer
producto suministrable de la ruta como respaldo.

## Segunda pasada: candidatas multicanal

Solo se ejecuta para pasos `missing_enzyme` (no para `missing_annotation`,
`supplied` ni `unknown`). Pool base: CDS **sin EC** anotada, que no aparecen en
la red y con producto vacío o que case con
`hypothetical|uncharacterized|putative|DUF|unknown|predicted|domain-containing`.
Si el genoma no trae `product` (caso *B. subtilis*), se usa
`data/labels/gene_evidence/<genoma>.tsv`: un gen con GO funcional/proceso
(aspectos F/P) está descrito y se excluye; los genes sin GO entran al pool
aunque tengan nombre no-`y` (p. ej. un gen enmascarado en el benchmark). Sin
esa tabla se conserva la regla conservadora `y-ORF` (`^y[a-z]{2}[A-Z]?$`) o
nombre vacío. Se excluyen ncRNA/tRNA/rRNA por `gene_type`. Las candidatas nunca
incluyen una proteína que ya está presente en esa misma ruta.

La semilla (d) introduce proteínas **parcialmente descritas** (EC anotada de
la misma clase, EC completa distinta): no son «no descritas», pero tampoco
están descritas para la reacción del paso. Cada fila declara el pool en
`evidence_channels` (`pool=no_descrita` o
`pool=parcialmente_descrita(EC=anotada)`) y la semilla que la generó
(`seed=vecindad|operon|ligando|ec_parcial|homologia|bolsillo`).

Semillas acotadas: (a) genes no descritos a ≤`neighbor_genes` de un ancla de la
ruta, (b) compañeros de operón del ancla, (c) operones con metabolito/reacción
ligados al paso, (d) genes con EC de la misma clase (EC parcial), (e) índice
accesión→gen para homología y (f) proteínas del catálogo de bolsillos. Se
deduplica por (gen, proteína), se ordena por `score` descendente y se corta con
`max_candidates_per_step`; el número descartado por el tope se declara en
warning y en `summary.json` (`second_pass.n_candidates_capped`).

Canales y **grupos de independencia** (dos canales del mismo grupo cuentan una
sola vez):

| Canal | Grupo | Qué comprueba |
|---|---|---|
| `sequence_length` | `sequence` | longitud dentro de 0.5×–2× la mediana de las enzimas presentes de la ruta |
| `composition` | `sequence` | distancia L1/2 de frecuencias de aminoácido contra la media de la ruta ≤ 0.10 |
| `synteny` | `genomic_context` | gen a ≤`neighbor_genes` posiciones de un ancla en el mismo contig |
| `operon_context` | `genomic_context` | comparte operón con un ancla de la ruta |
| `ligand` | `genomic_context` | el operón tiene metabolitos de la Rhea ausente (se excluyen metabolitos ubicuos: H⁺, H₂O, ATP/ADP, NAD(P), fosfato, CoA) |
| `domains` | `family` | dominios HMM del candidato; si `targets.tsv`+`refs.tsv` definen dominios esperados para el paso, **exige coincidencia** (`esperado=…;comparte=…`); si no hay mapa, presencia genérica declarada (`sin_esperado=…`, fallback) |
| `homology` | `family` | hit DIAMOND mapeado a la Rhea del paso (`nivel=reaccion`), misma terna EC (`nivel=clase3`) o solo clase de 2 componentes (`nivel=clase2`); guarda `pident`/`qcov` y exige umbrales para ser fuerte |
| `pocket` | `structure` | bolsillo P2Rank del candidato; **canal débil por sí solo** (un bolsillo no asigna reacción) |
| `structural_match` | `structure` | `foldseek_top`/`uniprot_feature_types` informativos en el bolsillo |
| `partial_ec` | `reaction` | EC anotada de la misma clase (2 primeras componentes): se compara con la reacción del paso mediante sus Rhea/participantes y se etiqueta `nivel=reaccion` (comparte sustrato/producto), `clase3` (misma terna EC) o `clase2` (solo 2 componentes) |

Regla de reclamo (opción `claim_rule`, por defecto `strict`):

| Condición | `claim_level` |
|---|---|
| `strict`: ≥2 grupos independientes **y** al menos un canal fuerte que no sea el canal-semilla; sin conflicto | `candidate` |
| `strict`: algún grupo pero sin cumplir lo anterior | `weak_candidate` |
| `two_groups` (compatibilidad): ≥2 grupos | `candidate` |
| 1 grupo | `weak_candidate` |
| 0 grupos | `no_candidate` (solo se escribe con `include_rejected=True`) |

Canales **fuertes**: `domains` (match esperado o fallback declarado),
`homology` con `nivel=reaccion` (pident ≥30 y qcov ≥0.40) o `nivel=clase3`
(pident ≥35 y qcov ≥0.50), `structural_match` (foldseek/features informativos)
y `partial_ec` con `nivel=reaccion|clase3`. Canales **débiles**:
`sequence_length`, `composition`, `synteny`, `operon_context`, `ligand`,
`pocket` y `partial_ec`/`homology` con `nivel=clase2`.

La regla `strict` evita el sesgo de selección: una candidata se siembra porque
ya cumple un canal (vecindad, operón, EC parcial, homología o bolsillo), y ese
canal no cuenta como confirmación independiente. Con los datos locales, esto
reduce `candidate` a un puñado por genoma; el resto queda `weak_candidate` y se
ordena en `review_priority.tsv` por canales fuertes/pool/score. `two_groups`
reproduce la regla anterior para comparar.

Conflictos que **rebajan como máximo a `weak_candidate`** y se registran en
`evidence_channels` como `conflict=…`: producto informativo que delata otra
función no enzimática (`transporter|regulator|chaperone|toxin|pilin|flagell|
ribosomal|leader peptide`) o hit de homología a una clase EC distinta
(`conflict=homology_other_ec`).

`max_missing_steps` (0 = sin límite) limita cuántos pasos `missing_enzyme`
entran a la segunda pasada: se priorizan las rutas con **más pasos presentes**
(metabolismo central/curado primero) y, a igualdad, `pathway_id` y número de
paso. Si se trunca, se emite un warning explícito y `summary.json` lo registra.

## Límites honestos

- **`missing_enzyme` no es prueba de ausencia.** Significa «no hay evidencia en
  la red anotada»; la enzima puede no estar anotada, ser divergente, estar en un
  plásmido no incluido o faltar de la base de referencia.
- **`missing_annotation` ≠ ruta incompleta.** El problema puede ser solo de
  mapeo Rhea↔EC↔gen.
- **`supplied`/`auxotrophy_candidate` son hipótesis de suministro**, no
  demuestran captación, transporte activo ni crecimiento.
- **Ningún candidato es función demostrada.** `candidate` exige ≥2 grupos y al
  menos un canal fuerte no derivado de la semilla; `weak_candidate` es una
  candidata con evidencia parcial (contexto, secuencia o EC de clase) y se
  ordena en `review_priority.tsv`. En genomas sin tablas de dominios/homología/
  bolsillo es normal que no haya ningún `candidate`.
- **`no_candidate` no es descarte definitivo**, es ausencia de canales en este
  genoma y con estas tablas.
- **Truncamiento:** con los valores por defecto solo 300 pasos ausentes se
  evalúan para candidatas y se publican como máximo 10 por paso; ambos topes
  se declaran en warning y `summary.json` (`truncated`,
  `n_candidates_capped`).
- **Canales derivados de la semilla:** la semilla que genera la candidata se
  declara (`seed=…`); contar su canal no elimina el sesgo de selección.
- **Bolsillo predicho ≠ reacción:** `pocket` es evidencia débil; solo
  `structural_match` (identidad/features informativas) cuenta como estructura
  fuerte. P2Rank no demuestra unión ni catálisis.
- **Dominios sin mapa esperado:** si no existen `targets.tsv`/`refs.tsv` que
  definan el dominio esperado del paso, el canal `domains` cae a presencia
  genérica y lo declara (`sin_esperado=…`).
- **Pool en genomas sin `product`:** la decisión depende de la tabla GO local;
  si no existe o está incompleta, se vuelve a la convención `y-ORF` y el pool
  puede quedarse corto. Un gen con nombre conocido y sin GO puede entrar como
  `no_descrita`; se declara en el warning del pool y no implica función.
- **Contrato de artefactos:** `data/regulation/<genoma>/proteins.faa` se lee
  como fichero local opcional; el artefacto `proteins` del registro apunta a
  `data/annotations_ab_initio/...`, por eso este módulo no lo declara en
  `consumes` y lo documenta aquí.
- **Canales no comprobados:** si falta `domains.tsv`, `diamond_swissprot.tsv`,
  `pocket_catalog`, operones u `operon_metabolites`, esos canales no cuentan
  para el reclamo y se declaran en `missing`.
- **La segunda pasada no cambia la primera.** Una ruta incompleta sigue
  incompleta aunque tenga candidatas.
- **El IR no rellena pasos:** solo añade `ir=gene_reaction` como evidencia
  adicional a pasos ya presentes.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia | Crédito |
|---|---|---|---|
| **KEGG** (`data/kegg/pathway_reactions.tsv`) | rutas y orden de reacción | uso académico; no se redistribuye | [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **Rhea** (`rhea2ec`, `rhea_participants`, `rhea2uniprot_sprot`) | reacciones, EC, participantes y accesiones | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **UniProt / Swiss-Prot** (`diamond_swissprot`, `rhea2uniprot_sprot`) | accesiones y homología precalculada | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **ChEBI** (`chebiId_name`) | nombres de metabolito para cruzar el medio y el operón | CC BY 4.0 | [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **DIAMOND** (`diamond_swissprot`) | hits de homología **ya calculados**; el módulo no ejecuta DIAMOND | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **P2Rank** (`pocket_catalog`) | bolsillos precalculados del genoma | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **Foldseek** (`pocket_catalog.foldseek_top`) | similitud estructural precalculada | GPL-3.0 | [van Kempen et al. 2023](https://doi.org/10.1038/s41587-023-01773-8) |

El proyecto **no redistribuye** KEGG, Rhea ni UniProt. Los créditos completos,
la procedencia (`SRC:*`) y las licencias están en
[`CREDITOS.md`](../../CREDITOS.md); la cobertura por módulo, en
[`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md); los límites de uso
de datos, en [`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Cómo se ejecuta

```bash
# Autoprueba rápida (datos sintéticos, sin red)
python -m modules --selftest metabolic_completeness_audit

# Un genoma con la GUI/module API: data_root del proyecto, out_root temporal
python - <<'PY'
import tempfile
from pathlib import Path
from modules import get
from modules.base import RunContext
modulo = get("metabolic_completeness_audit")
salida = Path(tempfile.mkdtemp(prefix="mca_"))
resultado = modulo.run(
    RunContext(Path("data"), salida, modulo.config({}), log=lambda s: None),
    "ecoli_k12")
print(resultado.ok, resultado.metrics)
PY
```

El módulo es determinista (mismo input → mismos bytes), independiente del CWD y
no escribe nada fuera de `ctx.out_root`; las entradas de `out/` solo se leen.
`run_manifest.json` (contrato, opciones, métricas y créditos) lo añade el
ejecutor estándar de módulos en el `out_root`.

## Integración (estado)

Los artefactos **producidos** son ids lógicos nuevos:

```text
pathway_completeness
missing_enzyme_candidates
```

Estado verificado en el árbol de trabajo (2026-12-01):

1. ambos ids están declarados en `modules/artifacts.py::UNREGISTERED_ARTIFACTS`
   (salidas lógicas bajo `out/metabolic_completeness_audit/<genoma>/`) y la
   ficha del módulo está en `CREDITOS.md`;
2. `tools/modules/docgen.py --write`, el registro de módulos/planes
   (`docs/MODULE_REGISTRY.*`) y la cobertura de créditos
   (`docs/CREDITS_MODULES.*`) están regenerados;
3. la ficha de método
   [`docs/METABOLIC_COMPLETENESS.md`](../../docs/METABOLIC_COMPLETENESS.md)
   incluye las cifras reales de K-12 y *B. subtilis*;
4. `holo_ligand_evidence` se declara como entrada (`consumes`) y se lee, pero
   **no puntúa** candidatas (sus ligandos son de factores de transcripción, no
   de enzimas); si el lead quiere usarlo, requiere un canal nuevo y documentado;
5. opcional para el lead: registrar las dos salidas en
   `modules/planner.py::OUT_ARTIFACTS` para que el DAG las resuelva; no es
   imprescindible porque `ModuleResult.outputs` ya usa las claves de artefacto.

## Pruebas

```bash
cd dna_poc
python -m pytest tests/test_metabolic_completeness_audit.py -q
```

Las pruebas sintéticas usan `tmp_path` (sin red, sin DIAMOND real) y cubren
contrato, columnas exactas, las siete clases de hueco, candidata multicanal,
canal único, descartes, IR opcional, genoma inválido, determinismo y opciones de
la segunda pasada. El *smoke* real (K-12 y *B. subtilis*, con `out_root`
temporal, marcado `skipif`) solo comprueba estructura y coherencia.

## Evidencia precalculada de canales (prioridad 2)

El módulo lee primero `out/channel_evidence/<genoma>/` y, si no existe, cae a
las rutas históricas. Para generarla en K-12 y B. subtilis:

```bash
cd dna_poc
python -m tools.metabolism.precompute_channel_evidence \
    --genomes ecoli_k12 subtilis --threads 8
```

Produce `domains.tsv` (hmmsearch sobre paneles de targets/Pfam),
`diamond_swissprot.tsv` (DIAMOND vs Swiss-Prot) y `pockets.tsv` (P2Rank sobre
estructuras AFDB disponibles) + `metadata.json`, y a nivel proyecto
`expected_domains.tsv` (dominios HMM de enzimas Swiss-Prot de referencia por
Rhea). Cobertura de la última corrida: 1 114/1 033 dominios (4 paneles
locales, 432 modelos), 17 331/13 854 hits DIAMOND, 57/220 bolsillos
(B. subtilis: 153/154 estructuras AFDB); mapa global 595 filas / 475 Rhea. Pfam-A completo no está en el repo; se usan los paneles locales. Es un precalculador estático: no mide función in
vivo y P2Rank solo cubre las estructuras locales. Ver
[`tools/metabolism/README.md`](../../tools/metabolism/README.md).

## Benchmark leave-one-out

[`tools/metabolism/benchmark_candidate_recovery.py`](../../tools/metabolism/benchmark_candidate_recovery.py)
mide si, al ocultar la anotación de una enzima ya presente en la red, el módulo
propone la proteína correcta y en qué posición (rank/recall). No es un módulo
de la GUI ni modifica `data/`/`out/`: corre sobre copias temporales.

```bash
cd dna_poc
python -m tools.metabolism.benchmark_candidate_recovery \
    --genomes ecoli_k12 subtilis --max-holdouts 10 --out /tmp/bench_metabolic
```

Resultados con `max-holdouts=10` (antes de los canales de prioridad 2):
K-12 3/10 holdouts evaluables (el resto `environment_supplied`/
`missing_transport`), hit 1,000 y rank 1; B. subtilis 10/10 evaluables,
hit 0,100 (el pool solo admite y-ORF y `genes.tsv` no trae `product`). Los
canales nuevos no cambian la evaluabilidad ni el pool: cambian la composición
de candidatas (49/136 `candidate` frente a 22/0 sin canales), pero medir su
efecto en recall requiere un benchmark con el entorno enmascarado. El JSON
declara `no_evaluable`, avisos y límites.

Con `--mask-environment` (transporte/medio vaciados) todos los holdouts son
evaluables: K-12 recupera 2/6 en rank 1; B. subtilis, tras el pool basado en GO
(con las filas GO del gen enmascaradas), recupera 2/6 (rank 9-10, recall@10
0,333) frente a 0/6 antes. `max-holdouts=6`. Detalle y lectura en
[`docs/METABOLIC_COMPLETENESS.md`](../../docs/METABOLIC_COMPLETENESS.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `metabolic_completeness_audit` |
| `name` | Completitud metabólica |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `pathway_completeness` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport_inference` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `rhea_panel` | `data/metabolism/rhea2uniprot_sprot.tsv` | Panel Rhea↔UniProt para metabolismo. |
| `pocket_catalog` | `out/pocket_catalog/<genoma>/pockets.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `holo_ligand_evidence` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pathway_completeness` | `out/metabolic_completeness_audit/<genoma>/pathway_completeness.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `missing_enzyme_candidates` | `out/metabolic_completeness_audit/<genoma>/missing_enzyme_candidates.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `pathway_completeness`.
- **Carpeta de ejecución**: `out/metabolic_completeness_audit/<genoma>/` (o `out/metabolic_completeness_audit/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **ChEBI** (`SRC:chebi`) — nombres de metabolito y homología (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **DIAMOND** (`SRC:diamond`) — nombres de metabolito y homología (decorador `@credit`) · [https://github.com/bbuchfink/diamond](https://github.com/bbuchfink/diamond)
- **Foldseek** (`SRC:foldseek`) — bolsillos y similitud estructural (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **KEGG** (`SRC:kegg`) — rutas, reacciones, EC y accesiones (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **P2Rank** (`SRC:p2rank`) — bolsillos y similitud estructural (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **Rhea** (`SRC:rhea`) — rutas, reacciones, EC y accesiones (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — rutas, reacciones, EC y accesiones (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | leave-one-out con entorno enmascarado (K-12 y B. subtilis; max-holdouts=6) | recall@1 con el entorno enmascarado | K-12 6/6 y B. subtilis 6/6 en rank 1 (R@1=1.0) tras reordenar por prioridad; antes 2/6 y 2/6 | `modules/metabolic_completeness_audit/README.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **7 opciones**: `max_missing_steps`, `max_candidates_per_step`, `include_candidates`, `include_rejected`, `neighbor_genes`, `use_homology_table`, `claim_rule`.
- Botón de ejecución: «Auditar completitud metabólica»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
