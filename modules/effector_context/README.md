# Contexto de efectores (`effector_context`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 39 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/EFFECTOR_CONTEXT_CONSENSUS.md`](../../docs/EFFECTOR_CONTEXT_CONSENSUS.md).

## Qué hace

Para cada TF del regulón de un genoma busca una cadena **explícita**:

```text
regulon.json: TF → operón regulado
operon_genes.tsv: operón → genes miembros
genes.tsv: identificadores equivalentes (gene_id, locus_tag, acc, nombre)
curated_pathways.tsv: gen miembro → paso de ruta curado → metabolito diana
        │
        ▼
context_candidate: "el metabolito X es candidato a efector del TF T"
```

No infiere un efector por nombre, familia, vecindad ni por pertenecer a una
ruta. Si falta cualquier eslabón, la fila queda `no_data` o `not_checked`.

La cadena es **contexto**, no mecanismo: el TF regula un operón que contiene un
gen de un paso curado hacia el metabolito. Eso no demuestra que el metabolito
una al TF ni que la ruta esté activa.

## Asociación explícita

Solo se propone un metabolito cuando se cumplen estas condiciones:

1. `regulon.json` contiene una arista TF→operón (o TF→gen que se resuelve a un
   operón de `operon_genes.tsv`).
2. El operón tiene genes en `operon_genes.tsv`.
3. Uno de esos genes es `candidate_gene`/`candidate_protein` de una fila de
   `curated_pathways.tsv` del genoma.
4. La fila curada declara un `target`/`target_id` no vacío.

No se usa la pertenencia a una ruta sin gen enlazado. No se usa una reacción
parecida. No se transfiere un efector de otra especie.

## Entradas

| Entrada | Ruta real | Obligatoria | Uso |
|---|---|---|---|
| Regulón | `data/regulation/<genoma>/regulon.json` | sí | lista de TF y aristas TF→operón; sin él no hay TF que consultar |
| Operones | `data/regulation/<genoma>/operon_genes.tsv` | sí | genes miembros y enlace operón→gen |
| Genes | `data/regulation/<genoma>/genes.tsv` | no | alias `locus_tag`/`acc`/`gene_name` → `gene_id` |
| Rutas curadas | `data/metabolism/curated_pathways/<genoma>/curated_pathways.tsv` | no | asociación gen→paso de ruta→metabolito; sin ella todo queda `not_checked` |
| Plantilla de targets | `data/metabolism/targets/targets.tsv` | no | enriquece `priority`, `tier`, `ec`, `rhea`, `pathway` por `target_id` |
| Red metabólica | `data/metabolism/<genoma>_network.json` | no | comprueba si `step_rhea` existe en la red; no infiere reacciones |

`genes.tsv` es opcional porque `operon_genes.tsv` y `curated_pathways.tsv`
pueden compartir el mismo identificador. Si no lo comparten y falta
`genes.tsv`, la fila queda `no_data` con `sin_genes_tsv`; no se enlaza “por
posición”.

## Salidas

```text
out/effector_context/<genoma>/tf_effector_context.tsv
out/effector_context/<genoma>/summary.json
```

El TSV usa primero las **22 columnas del contrato canónico** y después columnas
de contexto:

```text
genome, tf, reference_tf, organism, source_taxon, effector, effector_type,
ion, condition, sign, mechanism, source, pmid, identity, coverage, evalue,
evidence, claim_level, status, n_sources, sources, conflict,
operon_id, operon_genes, target_genes, target_gene,
pathway_id, pathway, target_id, target, step_ec, step_rhea,
priority, tier, tf_edge_sign, network_reaction, context_kind
```

- `claim_level=context_candidate` en todas las filas, incluso `no_data`: es el
  nivel de la evidencia que produce el módulo, no una afirmación de efector.
- `status=context_candidate` cuando hay asociación explícita;
  `status=no_data` cuando se comprobó y no hubo enlace; `status=not_checked`
  cuando falta `curated_pathways.tsv` o no se pudo comprobar.
- `effector` y `target` son el metabolito diana del paso curado.
- `effector_type=metabolite`; `condition` e `ion` quedan vacíos porque las
  entradas no declaran una condición o ion.
- `sign=unknown`: el módulo no convierte la arista TF→operón en signo del
  efector. El signo original de la arista se conserva en `tf_edge_sign`.
- `mechanism` vacío: el contexto no demuestra unión ni mecanismo.
- `sources` conserva las rutas usadas y `n_sources` las cuenta.
- `network_reaction=yes|no|not_checked`; `not_checked` no es ausencia.
- `conflict=no`: varias fuentes de contexto no se contradicen aquí; el
  conflicto entre módulos lo calcula `effector_consensus`.

`summary.json` declara `genome`, disponibilidad de cada entrada, `n_tfs`,
`n_candidates`, `n_no_data`, `n_not_checked`, cobertura de operones/rutas,
conteos por estado y las advertencias.

## Opciones

| Opción | Default | Qué hace |
|---|---|---|
| `max_tfs` | `0` | limita los TF procesados (0 = todos); el resumen refleja el subconjunto |
| `include_no_data` | `true` | emite `no_data`/`not_checked` por TF sin asociación |
| `use_network` | `true` | consulta la red metabólica opcional para `network_reaction` |

## Cómo se ejecuta

Desde la GUI, eligiendo un genoma. Desde Python:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("effector_context")
ctx = RunContext(Path("data"), Path("out"), mod.defaults())
res = mod.run(ctx, "GCF_000010305.1_ASM1030v1")
print(res.ok, res.error, res.metrics)
```

Autoprueba sin red ni datos reales:

```bash
python -m modules --describe effector_context
python -m modules --selftest effector_context
```

## Límites

- **No es un efector demostrado.** La asociación es operón + paso curado; no hay
  prueba de unión, cinética, mutante ni expresión.
- **No hay gold universal TF→efector**: el benchmark es `partial`/`no_gold` y no
  se reporta F1.
- La cobertura depende de que existan regulón, operones y rutas curadas para el
  genoma. En genomas sin `curated_pathways.tsv` el resultado correcto es
  `not_checked`, no una lista vacía de efectores.
- `curated_pathways.tsv` enlaza genes a pasos; no todos los pasos tienen un
  metabolito que sea efector del TF. La hipótesis puede ser biológicamente
  incorrecta aunque la cadena de datos sea válida.
- La ausencia de una arista TF→operón no prueba que el TF no regule ese operón.
- La red metabólica se usa solo como comprobación de Rhea; no se ejecuta FBA ni
  se infieren metabolitos.
- No se usan PRODORIC ni RegPrecise directamente en este módulo. Esas fuentes
  entran por `effector_curated`/`effector_orthology`, no por contexto.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| Regulón y operones del proyecto | aristas TF→operón y genes miembros | tablas propias; ver [`CREDITOS.md`](../../CREDITOS.md) |
| Rutas curadas del proyecto | gen→paso→metabolito | derivadas de KEGG/Rhea/UniProt; ver créditos |
| **KEGG** | identificadores de ruta (`mapXXXXX`) en la tabla curada | suscripción; **no redistribuir**; [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **Rhea** | reacciones de cada paso (`RHEA:...`) | CC BY 4.0; [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **UniProt** | accesiones de enzimas de referencia | CC BY 4.0; [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |

No se añade una fuente nueva ni se descarga nada en tiempo de ejecución. Los
créditos completos y las licencias están en [`CREDITOS.md`](../../CREDITOS.md) y
[`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de contexto
explícito, no F1.

No existe una verdad de referencia universal de TF→efector para los genomas del
proyecto. El módulo reporta cuántos TF tienen una cadena explícita y cuántos
quedan `no_data`/`not_checked`; no convierte la cobertura en precisión.

Pruebas: [`tests/test_effector_context.py`](../../tests/test_effector_context.py)
usa datos sintéticos, sin red y sin datos reales.

## Documentación relacionada

- [Contexto y consenso de efectores](../../docs/EFFECTOR_CONTEXT_CONSENSUS.md)
- [Fase 1 de efectores](../../docs/EFFECTOR_PHASE1.md)
- [Contrato canónico](../../docs/EFFECTOR_CONTEXT_CONSENSUS.md#3-contrato-canónico)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `effector_context` |
| `name` | Contexto de efectores |
| `version` | `0.1.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `tf_effector_context` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `curated_pathways` | `data/metabolism/curated_pathways/{genome}/curated_pathway_steps.tsv` | Pasos de rutas curadas P1/P2/P3 evaluados por genoma. |
| `target_catalog` | `data/metabolism/targets/targets.tsv` | Catálogo curado P1/P2/P3 de targets esenciales. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_effector_context` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `tf_effector_context`.
- **Carpeta de ejecución**: `out/effector_context/<genoma>/` (o `out/effector_context/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `tf_effector_context` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **KEGG** (`SRC:kegg`) — rutas y anotación (decorador `@credit`) · [https://www.kegg.jp/](https://www.kegg.jp/)
- **Rhea** (`SRC:rhea`) — rutas y anotación (decorador `@credit`) · [https://www.rhea-db.org/](https://www.rhea-db.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — rutas y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| no_gold | regulón/operón/ruta | contexto TF→metabolito | K-12 8 TF; 0 context_candidate | `docs/EFFECTOR_PHASE1_RESULTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **3 opciones**: `max_tfs`, `include_no_data`, `use_network`.
- Botón de ejecución: «Buscar contexto de efectores»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
