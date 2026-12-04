# Evidencia de ligando TF (`tf_ligand_evidence`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 46 · **Categoría:** estructura
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/TF_LIGAND_EVIDENCE.md`](../../docs/TF_LIGAND_EVIDENCE.md).

## Qué hace

Convierte las salidas ya calculadas de `effector_structure` y
`effector_consensus` —más las tablas de metal, identidad, bolsillos y el
catálogo holo opcional— en una tabla **TF → ligando** con procedencia
explícita.

No hace docking, no ejecuta P2Rank/BioMetAll/LMetalSite/AlphaFill, no consulta
la red y no escribe en `data/`. Un bolsillo no es una unión: `pocket_only` es
geometría y `ligand_candidate` es la **co-ocurrencia** de un bolsillo con un
efector de consenso de nivel TF. Ninguno demuestra unión in vivo.

```text
out/effector_structure/<genoma>/tf_effector_structure.tsv
        │  bolsillo, metal, ligando estructural, estado, identidad
out/effector_consensus/<genoma>/tf_effector_edges.tsv
        │  TF → efector (nivel TF; no se asigna a un bolsillo)
out/pocket_catalog/<genoma>/pockets.tsv
        │  ligando crudo del bolsillo (AlphaFill) y procedencia
data/sigma/structures/pocket_metal_curated.tsv
data/sigma/structures/pocket_metal_predictions_by_pocket.tsv
data/sigma/structures/structure_identity.tsv
data/reference/tf_ligands.tsv                  (opcional; holo curado)
data/regulation/<genoma>/genes.tsv             (resolución TF ↔ proteína)
        │
        ▼
modules/tf_ligand_evidence
        │
        ├─ out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv
        └─ out/tf_ligand_evidence/<genoma>/summary.json
```

## Prioridad

```text
1. holo_structure        catálogo holo con identidad
   metal_curated         metal curado con identidad
2. metal_predicted       BioMetAll/LMetalSite, o metal curado degradado
3. ligand_alpha_fill     el bolsillo trae ligando estructural/AlphaFill
4. ligand_candidate      bolsillo + efector de effector_consensus
5. pocket_only           solo geometría
6. no_data / not_checked sin evidencia estructural (o sin cobertura)
```

La prioridad se aplica **por TF × bolsillo**. `evidence` conserva las fuentes
de los niveles inferiores; no se borran.

## Contrato de salida

Exactamente 11 columnas, en este orden:

```text
genome, tf, protein_id, pocket_id, ligand, ligand_type, metal, source,
evidence, claim_level, status
```

| Campo | Semántica |
|---|---|
| `genome` | genoma local consultado |
| `tf` | nombre del TF (`gene`/`gene_name`); si falta, `protein_id` |
| `protein_id` | proteína local resuelta por `genes.tsv` o por la entrada |
| `pocket_id` | `<accession>:p<pocket_rank>`; vacío en estados sin bolsillo |
| `ligand` | ligando/efector propuesto. En metales es el ion; en `ligand_candidate` es el efector de consenso; en `ligand_alpha_fill` son los códigos HETATM (`ZN;POA`). **No se inventa** |
| `ligand_type` | `metal`, `metabolite`, `ion`, `protein`, `condition`, `small_molecule`, `cofactor`, `mixed` o `unknown`; varios separados por `;` |
| `metal` | ion(es) con soporte estructural (`Zn`, `Mg;Mn`). Vacío si la fuente no declara el ion o si solo hay consenso TF |
| `source` | fuentes que aportan la fila (`effector_structure`, `pocket_catalog`, `metal_curated`, `biometall`, `alphafill`, `effector_consensus`, `tf_ligands`, `structure_identity`, …), separadas por `;` |
| `evidence` | detalle verificable de todas las fuentes; termina con «no demuestra union in vivo» |
| `claim_level` | igual a `status` cuando hay evidencia; vacío en `no_data`/`not_checked` |
| `status` | estado de la fila |

### Estados

| Estado | Significado |
|---|---|
| `holo_structure` | `data/reference/tf_ligands.tsv` declara un ligando holo curado y la identidad estructura↔proteína es utilizable |
| `metal_curated` | ion curado en el bolsillo **y** metal con identidad utilizable |
| `metal_predicted` | BioMetAll/LMetalSite, **o** metal curado sin identidad / sin join curado (degradado y explicado) |
| `ligand_alpha_fill` | ligando estructural/AlphaFill en el bolsillo; no afirma unión |
| `ligand_candidate` | bolsillo + efector de `effector_consensus`; el consenso es de nivel TF y no se asigna al bolsillo |
| `pocket_only` | solo geometría, sin metal, ligando ni efector de consenso |
| `no_data` | se comprobó el TF y no hay bolsillo/ligando en las fuentes consultadas |
| `not_checked` | el genoma no tiene cobertura estructural comprobada; **no es ausencia** |

## Reglas de decisión

- **`pocket_only` nunca se eleva a `ligand_candidate` sin efector/ligando.** Si
  no hay consenso, ligando estructural ni metal, la fila queda `pocket_only`
  con `ligand=""` y `metal=""`.
- **`ligand_candidate` ≠ unión demostrada.** Es co-ocurrencia de un bolsillo
  con un efector de consenso. El consenso no se asigna a un bolsillo concreto y
  no aporta `metal`.
- **Solo metal con identidad.** `metal_curated` y `holo_structure` exigen
  identidad estructura↔proteína numérica; no hay opción para desactivar esta
  regla. Sin identidad, el metal curado se degrada a `metal_predicted`
  (`evidence` explica el motivo). `curated_join_allowed=False` también impide
  elevar.
- **`metal_predicted` no declara ion si la herramienta no lo hace.** BioMetAll
  suele predecir el sitio sin ion; `metal=""` y `ligand=""` con
  `ligand_type="metal"` es correcto.
- **`ligand_alpha_fill` es un trasplante/bolsillo, no una medición.** Si el
  código HETATM es un ion monoatómico, se reconoce en `metal`; un ligando
  orgánico queda en `ligand`.
- **Holo opcional.** Si `data/reference/tf_ligands.tsv` no existe, no hay
  `holo_structure`; el TF se decide con las demás fuentes. Un holo sin
  identidad no se eleva y se informa.
- **Sin cobertura estructural, `not_checked`.** Un genoma sin filas
  `effector_structure` diferentes de `not_checked` y sin `pocket_catalog` no
  declara ausencia: sus TF quedan `not_checked`. Con `pocket_catalog` presente,
  un TF sin bolsillo queda `no_data`.
- **No se escribe en `data/`.** El módulo solo lee TSV ya calculados y publica
  bajo `out/`.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Estructura de efectores | `out/effector_structure/<genoma>/tf_effector_structure.tsv` | sí | base de TF, `protein_id`, bolsillo, metal/ligando estructural, identidad y estado |
| Consenso | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | efector de nivel TF para `ligand_candidate` o contexto en `no_data` |
| Catálogo de pockets | `out/pocket_catalog/<genoma>/pockets.tsv` | no | ligando crudo del bolsillo, probabilidad, residuos, estado |
| Identidad del catálogo | `out/pocket_catalog/<genoma>/structure_identity.tsv` | no | `curated_join_allowed` y refuerzo de identidad (hermano del catálogo) |
| Metal curado | `data/sigma/structures/pocket_metal_curated.tsv` | no | iones/residuos curados por `(accession, pocket_rank)` |
| Predicciones | `data/sigma/structures/pocket_metal_predictions_by_pocket.tsv` | no | BioMetAll/LMetalSite por `(accession, pocket_rank)` |
| Identidad global | `data/sigma/structures/structure_identity.tsv` | no | identidad/cobertura/join curado por accesión o secuencia |
| Holo curado | `data/reference/tf_ligands.tsv` | no | `holo_structure`; si falta, no se inventa |
| Genes | `data/regulation/<genoma>/genes.tsv` | no | resolución `gene_name ↔ gene_id` para TFs sin `protein_id` |

El join principal es `(tf, protein_id)`; después `(accession, pocket_rank)` con
las tablas de metal y `accession`/`sequence_id` con las de identidad. Un TF que
no está en `effector_structure` pero sí en el consenso con evidencia se incluye
para declarar `no_data`; un consenso sin efector y sin `claim_level` no crea un
TF nuevo.

## Deduplicación y conflicto

- Una fila por **TF × bolsillo**. Si un bolsillo tiene metal curado,
  predicción y ligando estructural, se emite una sola fila con el mejor nivel y
  todas las fuentes en `evidence`.
- Un TF con varios bolsillos produce varias filas; el consenso TF→efector se
  repite en cada bolsillo porque no se puede asignar a uno concreto.
- Varios efectores de consenso se conservan unidos por `;` en `ligand`
  (`cd;co;cu;fe;fe2+;mn`); `ligand_type` resume los tipos y `evidence` lista
  cada efector con su tipo.
- Un TF con consenso y sin bolsillo queda `no_data` (o `not_checked` sin
  cobertura) y el consenso se conserva en `evidence`, no en `ligand`.
- No hay voto ni promedio: la prioridad es una regla explícita del proyecto, no
  una probabilidad calibrada. `pocket_only` no se eleva por tener score o
  `probability`.

## API

```python
from modules.tf_ligand_evidence.module import build, CONTRACT_COLUMNS

result = build(
    data_root="data",
    genome="ecoli_k12",
    out_root="out",
    include_no_data=True,
    include_pocket_only=True,
    include_consensus=True,
    include_alpha_fill=True,
    include_holo=True,
    require_curated_join=True,
    min_identity=0.0,
)
result["rows"]       # list[dict] con las 11 columnas
result["summary"]    # dict serializable con cobertura, inputs y benchmark
```

`build()` no escribe archivos. La ejecución GUI/CLI usa `MODULE.run(ctx,
genome)` y escribe la tabla y el `summary.json`. La autoprueba es sintética:

```bash
python -m modules --selftest tf_ligand_evidence
python -m modules --describe tf_ligand_evidence
```

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_no_data` | `true` | emite `no_data`/`not_checked` para TF sin evidencia |
| `include_pocket_only` | `true` | emite `pocket_only` por geometría sin elevar |
| `include_consensus` | `true` | usa `effector_consensus` para `ligand_candidate` |
| `include_alpha_fill` | `true` | usa el ligando estructural/AlphaFill del bolsillo |
| `include_holo` | `true` | lee `tf_ligands.tsv` si existe |
| `require_curated_join` | `true` | si `curated_join_allowed=False`, no eleva a holo/metal curado |
| `min_identity` | `0.0` | umbral 0–1 para holo/metal curado; `0` lo desactiva |

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **P2Rank** | geometría y score de bolsillos (vía `pocket_catalog`/`effector_structure`) | MIT · [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **fpocket** | bolsillos alternativos del catálogo | MIT · [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **MetalPDB / BioLiP / UniProt** | metal curado | MetalPDB paper CC BY-NC; BioLiP «freely available»; UniProt CC BY 4.0 · ver [`CREDITOS.md`](../../CREDITOS.md) |
| **BioMetAll** | predicción geométrica de metal | LGPL-3.0 (verificar PyPI) · [Sánchez-Aparicio et al. 2021](https://doi.org/10.1021/acs.jcim.0c00827) |
| **LMetalSite** | predicción de metal por secuencia | CC BY-NC-ND 4.0 · [Yuan et al. 2022](https://doi.org/10.1093/bib/bbac444) |
| **AlphaFill** | trasplante de ligandos | uso académico · [Hekkelman et al. 2023](https://doi.org/10.1038/s41592-022-01685-y) |
| **RegulonDB / PRODORIC** | efector de consenso (vía `effector_consensus`) | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **Foldseek / EnzyMM** | procedencia de plantillas del catálogo | GPL-3.0 / MIT · ver [`CREDITOS.md`](../../CREDITOS.md) |

El detalle legal y las restricciones de redistribución están en
[`CREDITOS.md`](../../CREDITOS.md). LMetalSite y AlphaFill no se redistribuyen
como modelos; solo se leen sus tablas derivadas.

## Benchmark

**Estado:** `partial` · **Gold:** no · **Métrica:** cobertura por estado y
procedencia, sin F1.

No existe un gold universal de unión TF–ligando in vivo para bacterias. El
`summary.json` reporta cuántos TF tienen bolsillo, ligando, metal y qué nivel de
evidencia; no convierte la cobertura en accuracy. `ligand_candidate`,
`ligand_alpha_fill`, `metal_predicted` y `pocket_only` son hipótesis, no
positivos de benchmark.

Ejemplo K-12 (2026-11-29, `build("data", "ecoli_k12", "out")`):

| Métrica | Valor |
|---|---|
| filas | 316 |
| TF | 298 |
| `ligand_candidate` | 17 (araC 5, crp 3, fnr 6, fur 3) |
| `pocket_only` | 9 (lacI 2, lexA 1, rpoD 4, rpoS 2) |
| `no_data` | 290 |
| `metal_curated` / `metal_predicted` / `ligand_alpha_fill` / `holo_structure` | 0 / 0 / 0 / 0 |
| TF con bolsillo | 8 |
| TF con ligando propuesto | 4 |
| TF con metal | 0 |

En K-12 las tablas de metal no cubren las accesiones del `pocket_catalog`, así
que ninguna fila alcanza metal curado/predicho; los 17 candidatos provienen de
`effector_consensus`. `fnr` aparece como `ligand_type=condition` (Oxygen): el
consenso lo declara efector, pero no es un ligando molecular del bolsillo.

## Límites

- La cobertura es de los **TF y bolsillos del catálogo**, no de todos los
  genomas. Un genoma sin cobertura queda `not_checked`, no `no_data`.
- `ligand_candidate` es una co-ocurrencia TF→efector × bolsillo; no asigna el
  efector a un bolsillo, no estima afinidad y no demuestra unión.
- Un efector de tipo `condition` o `protein` no es un ligando molecular del
  bolsillo; se conserva con su `ligand_type` para no perder la evidencia.
- `metal_curated` depende de la identidad global; en genomas con estructuras
  plegadas localmente puede quedar vacío y degradar muchos metales.
- AlphaFill propone ligandos trasplantados de estructuras homólogas; no mide
  afinidad, estequiometría ni unión en la célula.
- BioMetAll/LMetalSite detectan preorganización o propensión; no confirman el
  ion ni su estado redox.
- No se ejecutan P2Rank, fpocket, BioMetAll, LMetalSite, AlphaFill ni docking:
  el módulo es una capa de integración sobre tablas precalculadas.
- Un bolsillo puede ser interfaz, cavidad, sitio catalítico o artefacto.

## Documentación relacionada

- [Diseño y contrato detallado](../../docs/TF_LIGAND_EVIDENCE.md)
- [Efectores desde estructura](../effector_structure/README.md)
- [Consenso de efectores](../effector_consensus/README.md)
- [Catálogo de pockets](../pocket_catalog/README.md)
- [Diseño de `effector_structure`](../../docs/EFFECTOR_STRUCTURE.md)
- [Catálogo de pockets (diseño)](../../docs/POCKET_CATALOG.md)
- [Pockets en K-12](../../docs/K12_POCKETS.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `tf_ligand_evidence` |
| `name` | Evidencia de ligando TF |
| `version` | `1.0.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `tf_ligand_evidence` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `pockets` | `data/sigma/structures/pocket_candidates_enriched.tsv` | Tabla agregada de bolsillos P2Rank/fpocket del proyecto. |
| `metal_evidence` | `data/sigma/structures/pocket_metal_curated.tsv` | Evidencia curada de metales por bolsillo (MetalPDB/BioLiP/UniProt). |
| `structure_identity` | `data/sigma/structures/structure_identity.tsv` | Identidad estructura↔UniProt por alineamiento global. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `tf_effector_structure` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |

- **Principal** (`deliverable`): `tf_ligand_evidence`.
- **Carpeta de ejecución**: `out/tf_ligand_evidence/<genoma>/` (o `out/tf_ligand_evidence/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).

### Créditos

- **AlphaFill** (`SRC:alphafill`) — metal y ligandos (decorador `@credit`) · [https://github.com/PDB-REDO/alphafill](https://github.com/PDB-REDO/alphafill)
- **BioLiP3** (`SRC:biolip3`) — metal y ligandos (decorador `@credit`) · [https://zhanggroup.org/BioLiP/](https://zhanggroup.org/BioLiP/)
- **BioMetAll** (`SRC:biometall`) — metal y ligandos (decorador `@credit`) · [https://github.com/insilichem/biometall](https://github.com/insilichem/biometall)
- **EnzyMM / PyJess** (`SRC:enzymm`) — curaduría y homología (decorador `@credit`) · [https://github.com/rdk/enzymm](https://github.com/rdk/enzymm)
- **Foldseek** (`SRC:foldseek`) — curaduría y homología (decorador `@credit`) · [https://github.com/steineggerlab/foldseek](https://github.com/steineggerlab/foldseek)
- **fpocket** (`SRC:fpocket`) — bolsillos (decorador `@credit`) · [https://github.com/Discngine/fpocket](https://github.com/Discngine/fpocket)
- **LMetalSite** (`SRC:lmetalsite`) — metal y ligandos (decorador `@credit`) · [http://bio-web1.nscc-gz.cn/app/lmetalsite](http://bio-web1.nscc-gz.cn/app/lmetalsite)
- **MetalPDB** (`SRC:metalpdb`) — metal y ligandos (decorador `@credit`) · [https://metalpdb.cerm.unifi.it/](https://metalpdb.cerm.unifi.it/)
- **P2Rank** (`SRC:p2rank`) — bolsillos (decorador `@credit`) · [https://github.com/rdk/p2rank](https://github.com/rdk/p2rank)
- **PRODORIC** (`SRC:prodoric`) — curaduría y homología (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría y homología (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — metal y ligandos (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | pocket_catalog + effector_consensus + metal | ligando/metal TF | K-12 17 ligand_candidate/9 pocket_only; no unión | `docs/TF_LIGAND_EVIDENCE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **7 opciones**: `include_no_data`, `include_pocket_only`, `include_consensus`, `include_alpha_fill`, `include_holo`, `require_curated_join`, `min_identity`.
- Botón de ejecución: «Construir evidencia de ligando TF»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
