# Consenso de evidencia suave (`soft_evidence_consensus`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 47 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/SOFT_EVIDENCE_CONSENSUS.md`](../../docs/SOFT_EVIDENCE_CONSENSUS.md).

## Qué hace

Integra cinco canales de evidencia **ya calculada** —transporte, motivo→TF,
ligando, prior funcional y signo— en un score ponderado y en un estado
explícitamente acotado. No descubre transporte, no escanea motivos, no hace
docking, no normaliza signos por su cuenta y no consulta la red.

```text
out/transport_inference/<g>/transport_inference.tsv       (0.20)
out/motif_tf_assignment/<g>/motif_tf_assignment.tsv       (0.20)
out/tf_ligand_evidence/<g>/tf_ligand_edges.tsv            (0.20)
out/holo_ligand_evidence/<g>/holo_ligand_evidence.tsv     (0.20, mismo canal)
out/functional_prior/<g>/functional_prior.tsv             (0.25)
out/sign_normalization/<g>/tf_sign_normalization.tsv      (0.15)
out/regulatory_cycles/<g>/cycles.tsv                      (contexto, sin peso)
        │
        ▼
modules/soft_evidence_consensus
        │  agrupa por TF; enlaza transporte solo si el metabolito coincide
        │  con el ligando; separa curado de independiente; marca conflictos
        ▼
out/soft_evidence_consensus/<genoma>/soft_evidence_edges.tsv
out/soft_evidence_consensus/<genoma>/summary.json
```

El término «consenso» no significa «verdad». Significa que varias fuentes
débiles se presentan juntas, con su peso, su procedencia y sus discrepancias.
El claim máximo es `supported_candidate`; **nunca** `closed`.

## Pesos

| Canal | Peso | Qué aporta |
|---|---:|---|
| `transport` | 0.20 | metabolito transportado; se enlaza al ligando del TF si coincide sin ambigüedad |
| `motif` | 0.20 | motivo→TF asignado con score |
| `ligand` | 0.20 | ligando candidato o holo; `pocket_only` no suma |
| `functional_prior` | 0.25 | rol/función previa revisable (UniProt/GO/PDB, familia/DBD) |
| `sign` | 0.15 | `sign_target`/`sign_effector` ya normalizados |

Los pesos suman exactamente `1.0`. Si un genoma solo tiene algunos canales, el
score se **normaliza entre los presentes**:

```text
soft_score = Σ (peso_canal × score_canal) / Σ peso_canal
```

No se suma un cero por una tabla ausente. Un canal con score `0` (por ejemplo
un signo `unknown`) no entra en el denominador; se conserva como razón.

## Estados y claim

```text
claim_level = supported_candidate | insufficient
status      = supported_candidate | insufficient
```

`supported_candidate` exige **las tres** condiciones:

1. `soft_score ≥ 0.55`;
2. al menos **2 canales independientes**;
3. `conflict=no`.

En cualquier otro caso el claim y el status quedan en `insufficient`. No existe
`closed`, `confirmed` ni `validated` en esta tabla. Un conflicto no borra el
score: se publica con `conflict=yes` y `claim_level=insufficient`.

## Evidencia curada frente a independiente

`documented` **no** es evidencia independiente. El módulo publica dos columnas
separadas:

| Columna | Contenido |
|---|---|
| `independent_evidence` | canales cuyo aporte no está marcado como documentado/curado |
| `curated_evidence` | canales marcados `documented`, `curated`, `curated_reference`, `holo_structure`, `holo_ligand` o `metal_curated` |

Reglas:

- Una fila `functional_prior` con `claim_level=functional_prior` es un prior
  funcional independiente; si la fila se marca `documented`/`curated`, pasa a
  `curated_evidence`.
- Una normalización de signo con `claim_level=soft`/`normalized_prior` es
  independiente; si se marca `documented`, es curada.
- Un holo estructural (`holo_structure`/`holo_ligand`) es curado.
- El score incluye ambos tipos de evidencia, pero **el gate de
  `supported_candidate` sólo cuenta canales independientes**. Un TF con dos
  canales curados puede tener score alto y seguir `insufficient`.
- Si un mismo canal mezcla filas curadas e independientes, aparece en ambas
  columnas y `reasons` incluye `evidencia_mixta=...`.

## `pocket_only` no suma como ligando

`pocket_only` es geometría de bolsillo, no unión ni ligando. Se ignora para el
canal `ligand` y para el score; si el TF tiene otros canales, queda anotado:

```text
pocket_only=3|no_suma_como_ligando=true
```

Un TF con **solo** `pocket_only` no genera fila de consenso. `summary.json`
cuenta las filas ignoradas en `n_pocket_only_ignored`.

## Conflictos explícitos

`conflict=yes` cuando ocurre al menos uno de estos casos:

- la fila de entrada declara conflicto (columna `conflict` o texto
  `conflict=yes`/`status=conflict` cuando la tabla no tiene columna propia);
- dos filas de ligando del mismo TF proponen conjuntos de ligandos disjuntos;
- dos signos del **mismo** `sign_semantics` son `+` y `-` (un `sign_target` y
  un `sign_effector` opuestos **no** son conflicto: son semánticas distintas);
- el mismo `motif_class` aparece asignado a más de un TF;
- el transporte del mismo metabolito mezcla `import` y `export`;
- un ciclo del TF está marcado como conflicto.

Si la tabla publica una columna `conflict`, esa decisión manda: el módulo no
resucita un `conflict=yes` interno que una normalización aguas arriba ya
resolvió. Los conflictos se conservan en `conflict` y en `reasons`; la evidencia
que discrepa no se borra.

## Ciclos

`cycles.tsv` es **solo contexto**. Añade `ciclo=<id>|<status>|missing=<n>` y,
si corresponde, `ciclo_incompleto=true` o un conflicto de ciclo. No crea filas
por sí solo, no suma al score y no puede convertir una fila en `closed`. La
columna `claim_level` nunca supera `supported_candidate`.

## Entradas

Todas son opcionales. Se leen de `out/<módulo>/<genoma>/...`:

| Entrada | Ruta | Columnas usadas (se aceptan alias) |
|---|---|---|
| Transporte | `out/transport_inference/<g>/transport_inference.tsv` | `metabolite`, `gene`, `direction`, `score`, `status`, `source`, `claim_level` |
| Motivo→TF | `out/motif_tf_assignment/<g>/motif_tf_assignment.tsv` | `motif_class`, `tf`, `score`, `status`, `source` |
| Ligando | `out/tf_ligand_evidence/<g>/tf_ligand_edges.tsv` | `tf`, `ligand`, `status`, `source`, `claim_level` |
| Holo | `out/holo_ligand_evidence/<g>/holo_ligand_evidence.tsv` | `tf`, `ligand_name`/`ligand_code`, `status`, `claim_level` |
| Prior funcional | `out/functional_prior/<g>/functional_prior.tsv` | `tf`, `role`/`function`, `score`/`prior`, `sign`, `status`, `claim_level` |
| Signo | `out/sign_normalization/<g>/tf_sign_normalization.tsv` | `tf`, `sign_target`, `sign_effector`, `sign`/`sign_semantics`, `conflict`, `status`, `claim_level` |
| Ciclos | `out/regulatory_cycles/<g>/cycles.tsv` | `tf`, `cycle_id`, `status`, `n_missing`, `missing`, `sign_product` |

Detalles:

- Los scores de entrada se esperan en `0–1`; se recortan a ese rango. Si una
  tabla no trae score, se usa un valor neutro documentado (`0.50`; ligando
  `0.65` para `ligand_candidate`, `1.00` para holo) y se anota en `reasons`.
- `ligand_candidate` es independiente; `holo_structure`/`holo_ligand` es curado.
- `pocket_only` se ignora como ligando (ver arriba).
- `no_data`/`not_checked`/`no_ligand` no crean filas. `no_effector` y
  `binding_only` del normalizador de signo sí pueden conservar `sign_target`.
- El transporte se enlaza al TF solo si un metabolito transportado coincide con
  un ligando del TF. La coincidencia por nombre base (p. ej. `Arabinose` frente
  a `L-arabinose`) es conservadora: si hay D- y L- simultáneos, no se colapsan.
- Sin ninguna tabla, la salida es una tabla vacía con cabecera y un
  `summary.json` con `status=no_inputs`; no se inventan filas.

## Salida

`soft_evidence_edges.tsv`, exactamente 12 columnas:

```text
genome, subject, edge_type, source, evidence_type, soft_score,
independent_evidence, curated_evidence, conflict, claim_level, status, reasons
```

| Columna | Semántica |
|---|---|
| `subject` | TF en filas `tf_soft_consensus`; metabolito en `transport_metabolite` |
| `edge_type` | `tf_soft_consensus` o `transport_metabolite` |
| `source` | módulos y etiquetas de fuente que aportaron |
| `evidence_type` | canales presentes, en orden `transport;motif;ligand;functional_prior;sign` |
| `soft_score` | score normalizado `0–1` (3 decimales) |
| `independent_evidence` | canales independientes separados por `;` |
| `curated_evidence` | canales curados separados por `;` |
| `conflict` | `yes`/`no` |
| `claim_level` | `supported_candidate`/`insufficient` |
| `status` | igual al claim; nunca `closed` |
| `reasons` | `clave=valor` separados por `;`; los `;` internos se escapan como `|` |

`transport_metabolite` agrupa por metabolito y publica los transportes que no
se enlazaron a ningún TF. Siempre es `insufficient`: un canal único no basta.
Se puede desactivar con `include_transport_standalone=false`.

`summary.json` declara pesos, umbrales, `closure_policy=never_closed`,
disponibilidad de cada entrada, conteos por estado/claim/canal/edge, conflictos,
`pocket_only` ignorados, transportes enlazados/no enlazados, ciclos,
`benchmark: partial/no_gold` y advertencias.

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `include_transport` | `true` | usa transporte como canal y lo enlaza al ligando del TF |
| `include_transport_standalone` | `true` | publica `transport_metabolite` para los no enlazados |
| `include_pocket_only` | `true` | anota `pocket_only` en `reasons`, sin sumarlo |
| `use_cycles` | `true` | lee `cycles.tsv` solo como contexto |

## API y ejecución

Desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("soft_evidence_consensus")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "ecoli_k12")
print(res.ok, res.error, res.metrics)
print(res.outputs["edges"], res.outputs["summary"])
```

API estable del módulo: `MODULE`, `MODULE_ID`, `OUTPUT_COLUMNS`, `WEIGHTS`,
`WEIGHT_SUM`, `EVIDENCE_ORDER`, `MIN_SUPPORTED_SCORE`,
`MIN_INDEPENDENT_CHANNELS`, `CLAIM_LEVELS`, `STATUSES`, `build()`, `read_tsv()`,
`write_tsv()`, `status_fn()`, `run_fn()`, `selftest_fn()`.

Autoprueba sintética, sin red ni datos reales:

```bash
python -m modules --selftest soft_evidence_consensus
python -m modules --describe soft_evidence_consensus
```

## K-12 (snapshot 2026-11-30)

Con las tablas disponibles ese día en `out/`:

```text
filas totales            687
filas TF                 243
filas transporte         444 (no enlazadas a TF)
supported_candidate        2  (araC, fnr)
insufficient             685
conflict                  18  (3 TF: crp, fur, trpR; 15 transporte)
pocket_only ignorados      9
transporte enlazado        2  (cAMP, Fe(2+))
transporte no enlazado   444
canales: functional_prior 243 · sign 38 · ligand 4 · motif 1 · transport 446
```

Lectura: la mayoría de los TF solo tienen prior funcional (`0.500`) y quedan
`insufficient`; `araC` y `fnr` alcanzan `0.550` con ligando + prior + signo y
quedan `supported_candidate`, no `closed`; `crp`/`fur` conservan el conflicto de
ligando de entrada y `trpR` el conflicto de ciclo. Las cifras son una foto: si
se añaden `holo_ligand_evidence` o más tablas, cambian.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de canales,
conflictos y estados acotados. No se reporta F1 porque no existe una verdad de
referencia universal de evidencia suave TF–ligando–transporte. Las pruebas
[`tests/test_soft_evidence_consensus.py`](../../tests/test_soft_evidence_consensus.py)
son sintéticas, sin red y sin datos reales.

## Herramientas y bases de datos

Transporte, motivos, ligandos, prior funcional y signos; ver [`CREDITOS.md`](../../CREDITOS.md).

## Créditos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| Python 3 stdlib (`csv`, `json`, `pathlib`, `re`, `tempfile`) | lectura/escritura TSV y score | PSF |
| `transport_inference` | aporta el canal de transporte | módulo del proyecto |
| `motif_tf_assignment` | aporta motivo→TF | módulo del proyecto |
| `tf_ligand_evidence` | aporta ligando candidato | módulo del proyecto |
| `holo_ligand_evidence` | aporta holo curado | módulo del proyecto |
| `functional_prior` | aporta rol/función previa | módulo del proyecto; procedencia UniProt/GO/PDB |
| `sign_normalization` | aporta signos normalizados | módulo del proyecto |
| `regulatory_cycles` | contexto de ciclo, sin peso | módulo del proyecto |
| **PRODORIC** | procedencia posible de efectores/signos de entrada | CC BY-NC 4.0; uso académico |
| **RegulonDB** | procedencia posible de GT de *E. coli* K-12 | ver [`DATA_NOTICE.md`](../../DATA_NOTICE.md) |
| **UniProt / GO / PDB** | procedencia posible del prior funcional y del holo | UniProt CC BY 4.0; GO CC BY 4.0; PDB dominio público |
| **Rhea / KEGG** | procedencia posible de reacciones/metabolitos de entrada | Rhea CC BY 4.0; KEGG con suscripción |

El módulo **no descarga ni redistribuye** ninguna base y no ejecuta herramientas
externas. Sólo agrega tablas ya publicadas por los módulos del proyecto.
Créditos completos: [`CREDITOS.md`](../../CREDITOS.md).

## Límites

- El score es una **regla del proyecto**, no una probabilidad calibrada.
- `supported_candidate` no demuestra regulación, unión ni transporte in vivo.
- El enlace transporte↔ligando es heurístico y conservador; un metabolito con
  nombre distinto puede quedar sin enlazar.
- Un TF ausente de una tabla no es evidencia de ausencia: puede ser falta de
  cobertura.
- Los conflictos de semántica de signo sólo se comparan dentro de la misma
  semántica; no se inventa una semántica única.
- `pocket_only` no es unión; `ligand_candidate` no es unión demostrada; un holo
  curado no demuestra función in vivo.
- Un ciclo incompleto o conflictivo no se cierra por suma de evidencias suaves.

## Documentación relacionada

- [Consenso de evidencia suave (doc)](../../docs/SOFT_EVIDENCE_CONSENSUS.md)
- [Semántica del signo](../../docs/SIGN_SEMANTICS.md)
- [Evidencia de ligando TF](../tf_ligand_evidence/README.md)
- [Asignación de motivos a TF](../motif_tf_assignment/README.md)
- [Inferencia de transporte](../transport_inference/README.md)
- [Ciclos regulatorios](../regulatory_cycles/README.md)
- [Créditos](../../CREDITOS.md)

## Decisión por gates

El `soft_score` ponderado es solo orden/visualización. La decisión
`supported_candidate` se toma por gates:

```text
>=2 canales independientes
sin conflicto
cada canal >= 0.50
```

No es una probabilidad; no cierra el ciclo.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `soft_evidence_consensus` |
| `name` | Consenso de evidencia suave |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `soft_evidence_consensus` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `transport_inference` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `motif_tf_assignment` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `holo_ligand_evidence` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `functional_prior` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `sign_normalization` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `soft_evidence_consensus` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `soft_evidence_consensus`.
- **Carpeta de ejecución**: `out/soft_evidence_consensus/<genoma>/` (o `out/soft_evidence_consensus/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `soft_evidence_consensus` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **Gene Ontology** (`SRC:go`) — curaduría y anotación (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **KEGG** (`SRC:kegg`) — reacciones y rutas (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **PDB / wwPDB** (`SRC:pdb`) — curaduría y anotación (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **PRODORIC** (`SRC:prodoric`) — curaduría y anotación (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría y anotación (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **Rhea** (`SRC:rhea`) — reacciones y rutas (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — curaduría y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | transporte/motivo/ligando/prior/signo | score suave | K-12 2 supported/685 insufficient; never_closed | `docs/SOFT_EVIDENCE_CONSENSUS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **4 opciones**: `include_transport`, `include_transport_standalone`, `include_pocket_only`, `use_cycles`.
- Botón de ejecución: «Construir consenso de evidencia suave»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
