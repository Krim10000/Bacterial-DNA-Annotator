# Consenso vectorial con signo (`evidence_vector_consensus`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 48 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/EVIDENCE_VECTOR_CONSENSUS.md`](../../docs/EVIDENCE_VECTOR_CONSENSUS.md).

## Qué hace

Reemplaza la idea binaria de un ciclo `closed` por una **acumulación
vectorial con signo**. Cada evidencia puede apoyar, contradecir o ser neutral;
la evidencia contraria no se borra, se publica como `conflict_mass` y aparece
en `top_negative`.

```text
out/regulatory_cycles/<g>/cycles.tsv
out/effector_consensus/<g>/tf_effector_edges.tsv
out/ligand_pathway_match/<g>/ligand_pathway_match.tsv
out/metabolic_edges/<g>/reaction_metabolite.tsv
out/transport_inference/<g>/transport_inference.tsv
out/sign_normalization/<g>/tf_sign_normalization.tsv
data/regulation/<g>/regulon.json            (opcional)
        │
        ▼
modules/evidence_vector_consensus
        │  enlaza evidencia a cada loop_id
        │  v_e = w_canal × d_e × r_e
        │  separa apoyo de conflicto y calcula un IC determinista
        ▼
out/evidence_vector_consensus/<genoma>/evidence_vectors.tsv
out/evidence_vector_consensus/<genoma>/summary.json
```

El módulo **solo lee** tablas ya calculadas. No descarga, no ejecuta docking,
no consulta la red, no escribe en `data/` y **nunca emite `closed`**.

## Canales y pesos

| Canal | Peso | Qué aporta |
|---|---:|---|
| `cycle_sign` | 0.20 | signo topológico declarado en `cycles.tsv`; un conflicto/rechazo lo vuelve negativo |
| `tf_operon` | 0.20 | arista TF→operón del regulón local (`regulon.json`) |
| `reaction` | 0.15 | enzima/EC ↔ metabolito del ciclo, con rol producto/consumo |
| `ligand` | 0.15 | efector/ligando declarado por `effector_consensus` o `ligand_pathway_match` |
| `transport` | 0.10 | transporte del metabolito del ciclo |
| `condition` | 0.10 | condición/ambiente declarada por `effector_consensus` |
| `sign` | 0.10 | `cycle_sign`/`sign_target`/`sign_effector` normalizados |

`Σ pesos = 1.0` en el perfil por defecto. Los pesos son **unidades de masa
calibrables**, no probabilidades; se pueden cambiar con `weights=` en
`build()` o con la opción `weight_overrides` (JSON). No hay una suma oculta:
el perfil usado se publica en `summary.json`.

## Modelo

```text
v_e = w_canal × d_e × r_e

d_e = +1  apoya
d_e = -1  contradice
d_e =  0  neutral (no entra)

support_mass  = Σ max(v_e, 0)
conflict_mass = Σ |min(v_e, 0)|
net_support   = support_mass − conflict_mass
n_channels    = canales distintos con al menos una evidencia con signo
```

La fiabilidad `r_e` sale del `score` numérico de la fila (0–1) cuando existe.
Si no existe, se deriva de `confidence`/`claim_level`/`status` con una tabla
explícita en `module.py` (`_QUALITY`). Las filas `not_checked`, `no_data`,
`no_ligand` o `no_effector` no crean evidencia. Las filas repetidas se
deduplican por canal/fuente/clave/dirección antes de sumar masa.

### Dirección de cada canal

| Canal | `d=+1` cuando… | `d=-1` cuando… |
|---|---|---|
| `cycle_sign` | hay `sign_product` conocido y no hay conflicto | la fila de ciclo declara conflicto/rechazo |
| `tf_operon` | la arista TF→operón se enlaza al ciclo | la arista está rechazada/contradicha |
| `reaction` | en ciclo metabólico el rol es `product`; en sensado, `consume` | el rol es el opuesto al tipo de ciclo |
| `ligand` | el efector/ligando se enlaza al TF/ciclo | la fila declara conflicto/rechazo |
| `transport` | hay transporte del metabolito con score > 0 | la fila declara conflicto/rechazo |
| `condition` | la condición/ambiente se enlaza al ciclo | la fila declara conflicto/rechazo |
| `sign` | el signo normalizado coincide con el `sign_product` o lo completa | discrepa del `sign_product` o declara conflicto |

El signo de una arista TF→operón **no** se interpreta como apoyo/contradicción
del ciclo: una represión documentada sigue apoyando la existencia de esa
arista. La coherencia direccional se evalúa en `sign`, no en `tf_operon`.

## Bootstrap determinista

`lower_ci`/`upper_ci` son un intervalo percentil calculado con semilla fija
(`20261130` por defecto) y `2000` remuestreos:

- `bootstrap_unit=evidence`: remuestrea los aportes `v_e` (default);
- `bootstrap_unit=channel`: remuestrea la masa neta de cada canal.

El mismo insumo, semilla y unidad producen exactamente el mismo IC. No es una
probabilidad ni un intervalo de confianza experimental: mide estabilidad del
signo de la suma.

## Estados

Se evalúan en este orden:

```text
sin evidencia con signo y con topología   → topological_only
sin evidencia con signo y sin topología   → insufficient
net_support > 0 y lower_ci > 0            → supported
net_support < 0 y upper_ci < 0            → contradicted
en cualquier otro caso                    → undetermined
```

- `undetermined` incluye el caso en que el IC cruza 0 o la masa neta es 0.
- `topological_only` no es un cierre: solo existe la topología del ciclo.
- `insufficient` no es ausencia biológica: es ausencia de datos utilizables.
- `claim_level` es siempre `convergent_support`. No existe `closed`.

## Salida

`evidence_vectors.tsv`, exactamente 15 columnas:

```text
genome, loop_id, tf, cycle_type, status, net_support, support_mass,
conflict_mass, n_channels, lower_ci, upper_ci, top_positive, top_negative,
evidence, claim_level
```

| Columna | Semántica |
|---|---|
| `loop_id` | `cycle_id` de `cycles.tsv`; sin ciclos no se inventan lazos |
| `net_support` | `support_mass − conflict_mass` |
| `support_mass` | suma de aportes positivos |
| `conflict_mass` | suma del valor absoluto de aportes negativos |
| `n_channels` | canales con evidencia con signo |
| `lower_ci`/`upper_ci` | IC percentil determinista |
| `top_positive`/`top_negative` | canal(es) con mayor masa positiva/negativa |
| `evidence` | topología + cada aporte con `d`, `r`, `w`, `v` y fuente |
| `claim_level` | siempre `convergent_support` |

`summary.json` declara pesos, canales, reglas de estado, configuración del
bootstrap, disponibilidad de cada entrada, conteos por estado/canal/tipo,
`benchmark: partial/no_gold`, limitaciones y advertencias. Su `status` de
ejecución es `ok` si hay filas, `no_inputs` si no hay ninguna entrada,
`no_cycles` si hay entradas pero falta `cycles.tsv`, y `no_rows` si los ciclos
no produjeron filas.

## API y ejecución

```python
from pathlib import Path
from modules.evidence_vector_consensus import module as evc

result = evc.build(
    Path("out"), "ecoli_k12", Path("data"),
    bootstrap_iterations=2000,
    bootstrap_seed=20261130,
    bootstrap_unit="evidence",
)
print(result["rows"])
print(result["summary"]["n_supported"])
```

API estable: `MODULE`, `MODULE_ID`, `OUTPUT_COLUMNS`, `CHANNELS`,
`CHANNEL_ORDER`, `WEIGHTS`, `WEIGHT_SUM`, `CLAIM_LEVEL`, `STATUSES`,
`RULES`, `STATUS_RULES`, `build()`, `bootstrap_ci()`, `resolve_weights()`,
`read_tsv()`, `write_tsv()`, `status_fn()`, `run_fn()`, `selftest_fn()`.

Autoprueba sintética, sin red ni datos reales:

```bash
python -m modules --selftest evidence_vector_consensus
python -m modules --describe evidence_vector_consensus
```

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `bootstrap_iterations` | `2000` | remuestreos deterministas del IC |
| `bootstrap_seed` | `20261130` | semilla fija; mismo insumo, mismo IC |
| `bootstrap_unit` | `evidence` | `evidence` o `channel` |
| `ci_level` | `0.95` | nivel del intervalo percentil |
| `use_regulon` | `true` | lee `regulon.json` para `tf_operon` |
| `dedupe_evidence` | `true` | evita inflar masa con filas idénticas |
| `weight_overrides` | `""` | JSON de pesos, p. ej. `{"tf_operon": 0.25}` |

## Pruebas sintéticas

[`tests/test_evidence_vector_consensus.py`](../../tests/test_evidence_vector_consensus.py)
cubre, sin red ni datos reales:

- contrato, pesos, columnas y ausencia de `closed`;
- **TrpR-like**: evidencia convergente → `supported`;
- **FNR incomplete**: topología incompleta + condición en conflicto →
  `undetermined`;
- **PerR conflict**: evidencia contraria dominante → `contradicted`;
- **HapR topological**: solo topología → `topological_only`;
- **sin evidencia**: sin ciclos → tabla vacía; sin topología → `insufficient`;
- determinismo del bootstrap y del orden de filas;
- pesos calibrables y rechazo de pesos inválidos;
- escritura del TSV/JSON de salida.

## K-12 (snapshot 2026-11-30)

Con las tablas disponibles ese día en `out/`:

```text
filas                      4
evidencias                43  (25 positivas, 18 negativas)
canales usados             7
supported                  1  (AraC)
contradicted               0
undetermined               3  (CRP, FNR, TrpR)
insufficient               0
topological_only           0
```

| TF | Estado | net | support | conflict | canales | IC 95 % |
|---|---|---:|---:|---:|---:|---|
| AraC | `supported` | +0.935 | 1.288 | 0.353 | 6 | [0.152, 1.633] |
| CRP | `undetermined` | +0.008 | 0.345 | 0.338 | 5 | [−0.498, 0.605] |
| FNR | `undetermined` | +0.290 | 0.350 | 0.060 | 2 | [−0.180, 0.570] |
| TrpR | `undetermined` | +0.153 | 0.970 | 0.818 | 5 | [−0.690, 1.053] |

Lectura: AraC acumula apoyo suficiente y estable; CRP queda prácticamente
empatado por el conflicto de ligando; FNR conserva un lazo incompleto y una
condición en conflicto; TrpR tiene mucha masa a favor y en contra, con IC que
cruza 0. Ninguno se declara `closed`. Las cifras son una foto: dependen de las
tablas y de los pesos.

## B. subtilis (snapshot 2026-11-30)

No hay `out/regulatory_cycles/subtilis/cycles.tsv`, `effector_consensus` ni
`transport_inference` para ese genoma en el snapshot. El módulo lee
`ligand_pathway_match` (78 filas) y `regulon.json` (532 aristas), pero **no
inventa `loop_id`**: la salida queda vacía con `status=no_cycles`. Es un
resultado de cobertura, no una ausencia biológica.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de canales,
masa de apoyo/conflicto y estados acotados. No se reporta F1 porque no existe
una verdad de referencia universal de ciclos regulatorios. Las pruebas son
sintéticas y no usan `CASES`, RegulonDB GT ni datos reales.

## Herramientas y bases de datos

Entradas del proyecto: `regulatory_cycles`, `effector_consensus`,
`ligand_pathway_match`, `metabolic_edges`, `transport_inference`,
`sign_normalization` y `regulation` (regulón). Procedencia posible de esas
tablas: RegulonDB, PRODORIC, RegPrecise, UniProt/GO/PDB, Rhea/KEGG y ChEBI.
Ver [`CREDITOS.md`](../../CREDITOS.md) y [`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Créditos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| Python 3 stdlib (`csv`, `json`, `math`, `random`, `re`, `unicodedata`) | lectura/escritura, bootstrap y normalización | PSF |
| `regulatory_cycles` | andamio de `loop_id`, topología y `sign_product` | módulo del proyecto |
| `effector_consensus` | efectores, condiciones y conflictos | módulo del proyecto |
| `ligand_pathway_match` | calces TF–ligando–operón | módulo del proyecto |
| `metabolic_edges` | reacción/EC ↔ metabolito | módulo del proyecto; Rhea |
| `transport_inference` | transporte de metabolito | módulo del proyecto |
| `sign_normalization` | signos normalizados | módulo del proyecto |
| `regulation` / `regulon.json` | aristas TF→operón | módulo del proyecto; RegulonDB |
| **RegulonDB** | procedencia posible de GT de *E. coli* K-12 | ver [`DATA_NOTICE.md`](../../DATA_NOTICE.md) |
| **PRODORIC / RegPrecise** | procedencia posible de efectores y condiciones | uso académico; ver créditos |
| **UniProt / GO / PDB** | procedencia posible de prior/estructura | UniProt CC BY 4.0; GO CC BY 4.0; PDB dominio público |
| **Rhea / KEGG / ChEBI** | procedencia posible de reacciones/metabolitos | Rhea CC BY 4.0; KEGG con suscripción; ChEBI CC BY 4.0 |

El módulo **no descarga ni redistribuye** ninguna base y no ejecuta herramientas
externas. Créditos completos: [`CREDITOS.md`](../../CREDITOS.md).

## Límites

- `convergent_support` no demuestra regulación, unión ni transporte in vivo.
- Los pesos son una decisión del proyecto, no una probabilidad calibrada.
- El bootstrap mide estabilidad del signo, no error experimental.
- Un ciclo incompleto puede conservar evidencia; el estado no lo convierte en
  cierre.
- La dirección de una reacción se interpreta respecto del tipo de ciclo; no es
  flujo metabólico medido.
- El enlace por metabolito/EC/nombre es textual y conservador; no demuestra
  identidad química.
- Sin `cycles.tsv` no hay `loop_id`: no se inventan lazos a partir de evidencia
  suelta.
- Un TF ausente de una tabla no es evidencia de ausencia: puede ser falta de
  cobertura.
- No hay gold universal de ciclos regulatorios; el benchmark es
  `partial/no_gold` y no se reporta F1.

## Documentación relacionada

- [Consenso vectorial con signo (doc)](../../docs/EVIDENCE_VECTOR_CONSENSUS.md)
- [Ciclos regulatorios](../regulatory_cycles/README.md)
- [Consenso de efectores](../effector_consensus/README.md)
- [Calce ligando–ruta](../ligand_pathway_match/README.md)
- [Aristas metabólicas](../metabolic_edges/README.md)
- [Inferencia de transporte](../transport_inference/README.md)
- [Normalización de signos](../sign_normalization/README.md)
- [Créditos](../../CREDITOS.md)
- [Aviso de datos](../../DATA_NOTICE.md)


## Calibración descriptiva

`tools/regulation/calibrate_vector_weights.py --write` usa los ciclos enlazados
al benchmark de 49 y compara el soporte neto por canal entre documentados
cerrados y abiertos.

Corrida actual:

```text
14 ciclos enlazados: 7 cerrados / 7 abiertos
pesos: tf_operon 0.134; reaction 0.397; transport 0.469; resto 0
```

Es una calibración **descriptiva**, no un gold ni una probabilidad; puede
sobreajustar y debe validarse dejando fuera especie.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `evidence_vector_consensus` |
| `name` | Consenso vectorial con signo |
| `version` | `0.1.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `evidence_vector_consensus` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulatory_cycles` | `out/regulatory_cycles/<genoma>/cycles.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `ligand_pathway_match` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `metabolic_edges` | `out/metabolic_edges/<genoma>/reaction_metabolite.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `transport_inference` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `sign_normalization` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `evidence_vector_consensus` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `evidence_vector_consensus`.
- **Carpeta de ejecución**: `out/evidence_vector_consensus/<genoma>/` (o `out/evidence_vector_consensus/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `evidence_vector_consensus` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **ChEBI** (`SRC:chebi`) — reacciones y rutas (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **Gene Ontology** (`SRC:go`) — curaduría y anotación (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **KEGG** (`SRC:kegg`) — reacciones y rutas (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **PDB / wwPDB** (`SRC:pdb`) — curaduría y anotación (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **PRODORIC** (`SRC:prodoric`) — curaduría y anotación (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegPrecise** (`SRC:regprecise`) — curaduría y anotación (decorador `@credit`) · [http://regprecise.lbl.gov/](http://regprecise.lbl.gov/)
- **RegulonDB** (`SRC:regulondb`) — curaduría y anotación (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **Rhea** (`SRC:rhea`) — reacciones y rutas (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — curaduría y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | ciclos+evidencia | vector neto | K-12 4 ciclos; no gold | `docs/EVIDENCE_VECTOR_CONSENSUS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **8 opciones**: `bootstrap_iterations`, `bootstrap_seed`, `bootstrap_unit`, `ci_level`, `use_regulon`, `dedupe_evidence`, `use_calibrated_weights`, `weight_overrides`.
- Botón de ejecución: «Construir consenso vectorial con signo»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
