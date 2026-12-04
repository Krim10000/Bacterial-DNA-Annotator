# Normalización de signos (`sign_normalization`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 41 · **Categoría:** regulación
> **Alcance:** `catalog_species` · **Modos:** `species`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py),
> [`tests/test_sign_normalization.py`](../../tests/test_sign_normalization.py) y
> [`docs/SIGN_NORMALIZATION.md`](../../docs/SIGN_NORMALIZATION.md).
> **Antecedente conceptual:** [`docs/SIGN_SEMANTICS.md`](../../docs/SIGN_SEMANTICS.md)
> (no se modifica en este cambio).

## Qué hace

Separa dos relaciones que el proyecto venía mezclando en una sola columna
`sign`:

```text
sign_target    TF -> operón        + activa   - reprime
sign_effector  efector -> TF       + activa   - inhibe
```

Después normaliza alias de TF y de efector, resuelve lo que la evidencia
sostiene y **conserva el desacuerdo** cuando no se puede resolver. No crea
evidencia de unión ni de metabolismo: solo reclasifica, normaliza y documenta
la que ya existe.

```text
data/regulation/<genoma>/regulon.json                 (TF -> operón, sign)
out/effector_consensus/<genoma>/tf_effector_edges.tsv (efector -> TF, "sign")
out/functional_prior/<genoma>/functional_prior.tsv    (opcional; rol/sign_effector)
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv   (opcional; unión, sin signo)
data/metabolism/tsv/chebiId_name.tsv                  (alias de metabolito)
        │
        ▼
  normalizar TF/efector -> separar semánticas -> resolver o marcar conflicto
        │
        ▼
out/sign_normalization/<genoma>/tf_sign_normalization.tsv
out/sign_normalization/<genoma>/summary.json
```

## El problema, en una tabla

| Dato de entrada | Qué significa realmente | Cómo se usa aquí |
|---|---|---|
| `regulon.json` `"sign": "-"` | el TF reprime el operón | `sign_target=-` |
| `effector_consensus` `sign` | signo de la fuente, a menudo `regulation` del target | **no** se copia a `sign_effector` |
| `active_conformation=...TF-efector...` | el complejo TF-efector es la forma que une ADN | apoyo para `sign_effector=+` |
| `active_conformation=...inactiva...` | el complejo no une ADN | apoyo para `sign_effector=-` |
| `functional_prior.sign_effector` | prior funcional explícito y revisable | `sign_effector` (soft) |
| `tf_ligand_evidence` | hay un ligando compatible; no demuestra unión ni dirección | solo identidad/evidencia |

Ejemplo del problema que motiva el módulo: para TrpR, `effector_consensus`
publica `L-tryptophan -` y `Tryptophan +`. No son dos biologías: son dos
alias y dos convenciones. El módulo los unifica y obtiene `sign_target=-`,
`sign_effector=+`, `cycle_sign=-`.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Regulón | `data/regulation/<genoma>/regulon.json` | una de las dos primeras | `sign_target` desde `edges[].sign`; `bend` se ignora |
| Consenso de efectores | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | una de las dos primeras | identidad del efector y evidencia de `regulation`/`active_conformation` |
| Prior funcional | `out/functional_prior/<genoma>/functional_prior.tsv` | no | `role`, `sign_effector` y, como respaldo blando, `sign_target`; se marca `target_source=soft_prior` |
| Evidencia de ligando | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | no | apoyo de identidad; nunca se convierte en signo |
| Alias ChEBI | `data/metabolism/tsv/chebiId_name.tsv` | no | nombre canónico de metabolito; si falta, se usan los alias explícitos |

El módulo no lee `CASES`, no usa RegulonDB GT como entrada, no descarga nada y
no escribe fuera de `out/sign_normalization/<genoma>/`.

## Normalización

### TF

- La clave de comparación usa minúsculas y solo alfanuméricos:
  `TrpR`, `trpR`, `TRPR` son el mismo TF.
- La grafía publicada prefiere la del regulón; si no existe, la del consenso o
  la del prior. La procedencia queda en `evidence`.
- El emparejamiento es por nombre de TF, no por homología.

### Efector

- Se limpian espacios, guiones Unicode y mayúsculas.
- Alias explícitos de nomenclatura:
  - `Tryptophan`, `L-tryptophan`, `L-Trp` → `L-tryptophan`;
  - `cAMP`, `cyclic-AMP`, `3',5'-cyclic AMP` → `3',5'-cyclic AMP`.
- Si el nombre coincide exactamente con un nombre ChEBI, se publica el nombre
  ChEBI (`CHEBI:57912`, `CHEBI:58165`).
- Los alias se resuelven **antes** de comparar signos. Dos grafías del mismo
  metabolito no crean dos filas ni un conflicto artificial.
- No se fusionan nombres ambiguos que ChEBI distingue (por ejemplo,
  `D-arabinose` y `L-arabinose` quedan separados).

### `sign_target`

- Se agrega por TF a partir de las aristas TF→operón con signo `+`/`-`.
- `bend` y otros signos no regulatorios se cuentan como `ignored` y no fijan
  el signo.
- Si el TF tiene aristas `+` y `-`, `sign_target=unknown` y
  `conflict=yes`: no se elige una mayoría.
- Si el regulón no da signo, se acepta `sign_target` del `functional_prior`
  como **prior blando**; la fila queda `soft` y la evidencia lo declara
  `target_source=soft_prior`. No se inventa un operón.

### `sign_effector`

Se acepta solo evidencia con semántica de efector→TF:

1. `active_conformation` que nombra el complejo TF-efector y lo describe como
   forma que une ADN: `+`. Si lo describe como inactivo/no une ADN: `-`.
2. `functional_prior.sign_effector` explícito (externo o prior mínimo).
3. Un `mechanism` explícito del prior (`corepressor`, `inducer`,
   `coactivator`, `inhibitor`) combinado con el rol.

**No se acepta** `regulation=repressed` ni `regulation=activated` como
`sign_effector`. Esos valores describen el efecto sobre el target y quedan en
`evidence` como `semantics=target_regulation(rejected)`. Tampoco se usa la
mera presencia de un ligando como signo.

Si dos fuentes con semántica de efector discrepan, `sign_effector=unknown` y
`conflict=yes`. Si no hay ninguna, queda `unknown` y `status=partial` (no se
inventa un signo).

### `cycle_sign`

Producto de los dos signos, solo si ambos están resueltos y no hay conflicto:

```text
cycle_sign = sign_target * sign_effector     (+/-)
cycle_sign = unknown                          si falta un signo o hay conflicto
```

Es el signo del lazo TF→operón→...→TF, no una demostración del lazo.

## Salidas

```text
out/sign_normalization/<genoma>/tf_sign_normalization.tsv
out/sign_normalization/<genoma>/summary.json
```

Columnas exactas (12):

| Columna | Contenido |
|---|---|
| `genome` | genoma consultado |
| `tf` | TF en la grafía preferida |
| `effector` | efector normalizado; vacío si el TF no tiene efector |
| `sign_target` | `+`, `-` o `unknown` |
| `sign_effector` | `+`, `-` o `unknown` |
| `cycle_sign` | producto de los dos signos, o `unknown` |
| `sign_semantics` | texto fijo que declara qué significa cada signo |
| `sources` | módulos que aportaron (`regulon`, `effector_consensus`, `functional_prior`, `tf_ligand_evidence`) |
| `conflict` | `yes`/`no` |
| `evidence` | procedencia resumida, con `regulation` rechazado y alias aplicados |
| `claim_level` | `normalized_prior` o `soft` |
| `status` | `normalized`, `partial`, `conflict`, `no_effector`, `binding_only` |

`status` describe cuánto se pudo resolver; `claim_level` describe la fuerza de
la afirmación. Una fila `normalized` con `claim_level=soft` tiene los dos
signos, pero al menos uno depende de un prior funcional. Un lazo
`normalized_prior` sigue siendo una hipótesis revisable, no un lazo
demostrado.

## Conflictos

`conflict=yes` solo cuando hay una contradicción entre semánticas
comparables:

- el TF tiene efectos `+` y `-` sobre operones;
- dos fuentes explícitas de efector→TF dan signos distintos;
- el rol declarado (`activator`/`repressor`) choca con `sign_target`.

Un `conflict=yes` en `effector_consensus` por alias o por `regulation` del
target **no se hereda**: se cuenta en
`summary.n_consensus_conflict_rows` y se conserva en `evidence`, pero no se
presenta como conflicto de `sign_effector` porque no comparte semántica.

## API

```python
from modules.sign_normalization.module import MODULE, build

MODULE.status_fn(data_root)          # ModuleStatus
MODULE.run_fn(ctx, "ecoli_k12")      # ModuleResult; escribe TSV + summary
MODULE.selftest_fn()                 # str, rápido, sin red

result = build(out_root, "ecoli_k12", data_root)
result["rows"]       # filas listas para escribir
result["summary"]    # dict serializable
```

- `build(out_root, genome, data_root, **opciones)` no escribe en disco.
- `run_fn` escribe `tf_sign_normalization.tsv` y `summary.json` y expone
  `outputs["table"]`, `outputs["summary"]`, `outputs["sign_normalization"]`.
- `selftest_fn` construye un genoma sintético mínimo (TrpR/AraC, alias y
  `regulation=repressed`) y no lee `data/`.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `include_no_effector` | `true` | emite fila con `effector` vacío para TF del regulón sin efector |
| `use_functional_prior` | `true` | lee `out/functional_prior/<genoma>/functional_prior.tsv` si existe |
| `use_builtin_prior` | `true` | aplica el prior mínimo revisable de TrpR/AraC; al desactivarlo, AraC queda `unknown` si no hay otra evidencia |
| `use_ligand_evidence` | `true` | adjunta `tf_ligand_evidence` como apoyo de identidad, sin signo |
| `include_binding_only` | `false` | emite pares TF-ligando que solo tienen unión, con `sign_effector=unknown` |

El prior mínimo es explícito y está en `BUILTIN_FUNCTIONAL_PRIORS`; no es una
lista de casos por genoma. Se puede desactivar y las pruebas demuestran que
AraC queda `unknown` sin él. Para TrpR, `active_conformation` sigue sosteniendo
`sign_effector=+` aunque el prior esté desactivado.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **Python estándar** (`csv`, `json`, `re`, `pathlib`, `collections`) | lectura, normalización y escritura | PSF · [python.org](https://www.python.org/) |
| **RegulonDB** | origen de `regulon.json` y de parte de `effector_consensus` | académico, no comercial; no se redistribuye · [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **PRODORIC** | origen de efectores y `regulation` en `effector_consensus` | académico, no comercial; verificar · [PRODORIC](https://www.prodoric.de/) · [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037) |
| **ChEBI** | nombres canónicos y alias de metabolitos | CC BY 4.0; se usan identificadores, no se redistribuye la base · [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **UniProt / GO** | anotación funcional del prior mínimo TrpR/AraC | UniProt CC BY 4.0 · GO CC BY 4.0 · [UniProt](https://www.uniprot.org/) · [GO](https://geneontology.org/) |
| `effector_consensus` | tabla de efectores del proyecto | ver ficha y [`CREDITOS.md`](../../CREDITOS.md) |
| `functional_prior` | prior funcional opcional del proyecto | ver ficha y créditos |
| `tf_ligand_evidence` | evidencia de ligando del proyecto | ver ficha y créditos |

El módulo no descarga ni redistribuye ninguna base. Créditos completos:
[`CREDITOS.md`](../../CREDITOS.md). Este cambio **no modifica** `CREDITOS.md`,
`DATA_NOTICE.md` ni `THIRD_PARTY_LICENSES.md`.

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura, signos
resueltos y conflictos; **no F1**.

No existe una verdad de referencia universal para la semántica del signo:
distintas bases usan `sign` con convenciones distintas. El módulo informa
cuántos TF tienen `sign_target`, cuántos `sign_effector`, cuántos quedan
`partial`, `no_effector` o `conflict`, y cuántos conflictos heredados de
`effector_consensus` se conservaron como evidencia sin reutilizarse. Las
pruebas son sintéticas, sin red y sin datos reales.

## Pruebas

```bash
python -m pytest tests/test_sign_normalization.py -q
```

Cubren contrato, TrpR/AraC/CRP, alias, rechazo de `regulation`, conflicto de
`sign_target`, conflicto de `sign_effector`, choque de rol, ausencia de
efector, prior externo, ligando solo-unión y validación de genoma. Son
sintéticas: no leen `data/` ni `out/` reales.

## Limitaciones

- No crea evidencia de unión efector-TF ni de metabolismo.
- `sign_target` se agrega por TF; un regulador dual puede necesitar una fila
  por operón (no implementado).
- El prior mínimo solo cubre TrpR y AraC; el resto depende de
  `active_conformation`, `functional_prior` o queda `unknown`.
- La tabla de alias es conservadora: ChEBI exacto + alias explícitos. Otras
  sinonimias quedan separadas y se declaran en `evidence`.
- `binding_only` no implica afinidad, unión in vivo ni dirección.

## Documentación relacionada

- [Semántica del signo](../../docs/SIGN_SEMANTICS.md) (antecedente).
- [Normalización de signos](../../docs/SIGN_NORMALIZATION.md) (diseño,
  ejemplos y resultados K-12).
- [Consenso de efectores](../effector_consensus/README.md).
- [Evidencia de ligando TF](../tf_ligand_evidence/README.md).
- [Créditos](../../CREDITOS.md).
- [Módulos](../README.md).

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `sign_normalization` |
| `name` | Normalización de signos |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `sign_normalization` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `effector_consensus` | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `functional_prior` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `chebi_names` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `sign_normalization` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `sign_normalization`.
- **Carpeta de ejecución**: `out/sign_normalization/<genoma>/` (o `out/sign_normalization/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `sign_normalization` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **ChEBI** (`SRC:chebi`) — metabolitos y anotación (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **Gene Ontology** (`SRC:go`) — metabolitos y anotación (decorador `@credit`) · [https://geneontology.org/](https://geneontology.org/)
- **PRODORIC** (`SRC:prodoric`) — curaduría regulatoria (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría regulatoria (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — metabolitos y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | regulón+consenso+prior | sign_target/sign_effector | K-12 8 normalized/148 partial | `docs/SIGN_NORMALIZATION.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **5 opciones**: `include_no_effector`, `use_functional_prior`, `use_builtin_prior`, `use_ligand_evidence`, `include_binding_only`.
- Botón de ejecución: «Normalizar signos TF/efector»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
