# Elementos reguladores de metal (`metal_regulatory_elements`)

> **Última modificación:** 2026-11-29
> **Tipo:** módulo GUI · **Orden:** 44 · **Categoría:** regulación
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/METAL_REGULATORY_ELEMENTS.md`](../../docs/METAL_REGULATORY_ELEMENTS.md).

## Qué hace

Busca **candidatos de elementos de ADN** regulados por metal en ventanas aguas
arriba de operones. Es deliberadamente distinto de `pocket_metals`:

```text
pocket_metals:  proteína → bolsillo → ion          (estructura)
este módulo:    ADN → ventana upstream → PWM → sitio candidato
```

Un bolsillo metálico en una proteína **no** es un sitio de ADN regulado por
metal. Una caja Fur en el ADN **no** es el bolsillo de Fur. El módulo mantiene
esa separación en las entradas, las salidas y el texto de evidencia.

## Familias

| Familia | TF | Señal declarada | Elemento de ADN | PWM actual |
|---|---|---|---|---|
| Fur | Fur | Fe²⁺ | Fur box | sí, si existe en `tf_pwms.tsv` |
| Zur | Zur | Zn²⁺ | Zur box | solo si existe |
| NikR | NikR | Ni²⁺ | NikR site | solo si existe |
| MerR | MerR | Hg²⁺ | mer promoter | solo si existe |
| CueR | CueR | Cu⁺/Ag⁺ | cue promoter | solo si existe |
| ArsR | ArsR | As³⁺ | ars promoter | solo si existe |
| DtxR/IdeR | DtxR/IdeR | Fe²⁺ | DtxR box | solo si existe |
| FNR | FNR | O₂ / centro Fe-S | FNR box | solo si existe |

La señal de la tabla es una **referencia bibliográfica de familia**
([`profiles.py`](profiles.py)), no una medición de este genoma. Se marca
`metal_claimed_by=family_reference`. Si existe una fuente específica
(`effector_consensus` o un `effector` del regulón local), esa fuente se usa y
se registra en `metal_claimed_by` y `metal_declared`.

FNR se mantiene separado: `signal_type=redox`, `metal=""` y
`metal_required=no`. Su centro Fe-S no lo convierte en un sensor metálico
obligatorio.

## Método

1. **Inventario local de TF.** Lee `tf_candidates.tsv`, `regulon.json`,
   `genes.tsv` y `regulators_inventory.tsv` si existen. Un gen entra en una
   familia solo por alias exacto de gen (`fur`, `zur`, `nikR`, …) o por una
   frase de producto específica (`ferric uptake regulation protein`, …). Un
   dominio MerR aislado no basta.
2. **PWM por familia.** Busca el PWM en `data/regulondb/gt/tf_pwms.tsv`. Si no
   está, busca en una tabla `de_novo` **declarada** por el usuario. Si no hay
   PWM en ninguna de las dos, el estado es `no_pwm`; no se inventa un motivo,
   un consenso ni un nombre.
3. **Ventana upstream.** Por defecto, 300 pb antes del inicio del operón y
   50 pb después. Para hebra `-` la ventana se toma después de `end`, porque
   el inicio transcripcional está en ese extremo. Las coordenadas de salida
   son 1-based inclusive, como `operons.tsv`.
4. **Escaneo en ambas hebras.** Se puntúa la PWM en cada posición de la ventana
   forward y de su hebra reversa. Se conserva el **mejor sitio por TF y
   operón**; no se emiten todos los hits.
5. **p-valor empírico.** Se generan ventanas nulas barajando las bases de las
   ventanas reales (composición mononucleotídica conservada) y se calcula
   `p = (1 + nulos con score ≥ observado) / (1 + n nulos)`. El valor por
   defecto son 2000 ventanas nulas; `seed` hace el resultado reproducible.
6. **FDR.** Benjamini-Hochberg sobre todos los pares TF×operón evaluados, no
   solo sobre los que ya pasaron el umbral. Se escribe un sitio si
   `p ≤ p_max` y `q ≤ fdr_max`.
7. **Contexto de promotor (opcional).** Con `promoter_pwms.tsv` se anotan las
   cajas -10/-35 del sigma elegido y el solapamiento del sitio candidato. Es
   contexto, no evidencia de unión.
8. **Efector.** Se cruza con `out/effector_consensus/<genoma>/tf_effector_edges.tsv`
   y con `effector` del regulón local. Si no hay fuente, queda la referencia de
   familia. `out/pocket_metals/...` solo se usa como apoyo de efector.

## Estados

| Estado | Significado |
|---|---|
| `curated_motif` | sitio candidato con PWM curada de RegulonDB GT |
| `de_novo_motif` | sitio candidato con PWM de una tabla `de_novo` declarada |
| `predicted_occupancy` | ocupación predicha sin hit de PWM que pase umbral, pero con destinos documentados en el regulón local |
| `no_pwm` | TF local sin PWM disponible; no se inventa sitio |
| `no_evidence` | no se detectó TF de la familia, o el PWM no tuvo ningún hit que pasara umbral |
| `not_checked` | falta inventario, secuencia, operones o ventana evaluable |

Todas las filas de sitio llevan `claim_level=predicted_occupancy`. Nunca se
emite `ChIP`, `unión demostrada`, `footprint experimental` ni
`metal unido demostrado`.

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Operones | `data/regulation/<genoma>/operons.tsv` | una de dos | ventanas upstream |
| Genes | `data/regulation/<genoma>/genes.tsv` | una de dos | fallback de pseudo-operones e inventario |
| Genes del operón | `data/regulation/<genoma>/operon_genes.tsv` | no | nombres de genes de la ventana |
| Regulón | `data/regulation/<genoma>/regulon.json` | no | TF presentes, destinos y `effector` |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | no | inventario de TF y familia |
| PWMs de TF | `data/regulondb/gt/tf_pwms.tsv` | no | motivos curados; sin archivo → `no_pwm` |
| PWMs de promotor | `data/regulondb/gt/promoter_pwms.tsv` | no | cajas -10/-35 |
| Secuencia | `genes_meta.json` → `seq_source`; `reference_genomes/`, `annotations/`, `raw/`, `regulation/` | sí para escanear | FASTA/GenBank, plano o `.gz` |
| Efector | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | no | ion/efector declarado |
| Bolsillos | `out/pocket_metals/<genoma>_pocket_metal_labels.tsv` o catálogo | no | **solo apoyo de efector** |
| Motivos de novo | opción `motif_table` o `data/metal_regulatory_elements/<genoma>/de_novo_motifs.tsv` | no | `de_novo_motif` explícito |

La secuencia se busca en este orden: `seq_source.path` de `genes_meta.json`,
`reference_genomes/<genoma>/`, `annotations/`, `regulation/<genoma>/`, `raw/`,
`genomes/` y la raíz de `data/`. Si hay un solo contig y el nombre no coincide,
se usa ese contig y se declara en la evidencia.

## Salidas

```text
out/metal_regulatory_elements/<genoma>/metal_tfbs_candidates.tsv
out/metal_regulatory_elements/<genoma>/metal_effector_candidates.tsv
out/metal_regulatory_elements/<genoma>/summary.json
```

`metal_tfbs_candidates.tsv` (una fila por sitio candidato) incluye:

```text
genome, family, tf, tf_gene, tf_protein_id, tf_source,
motif_tf, motif_source, motif_status, motif_consensus, motif_width,
motif_n_sites, motif_info_bits,
operon_id, operon_label, operon_genes, contig, operon_strand,
operon_start, operon_end, site_start, site_end, site_sequence, site_strand,
orientation, dist_to_tss, score, pvalue, fdr, rank,
promoter_box_overlap, promoter_box, promoter_box_distance,
signal, signal_type, metal, metal_family, metal_claimed_by, metal_required,
status, claim_level, evidence
```

`orientation` es `same` si la hebra del sitio coincide con la del operón y
`opposite` si no. `dist_to_tss` es positivo aguas arriba del inicio
transcripcional y negativo aguas abajo.

`metal_effector_candidates.tsv` (una fila por TF; si no hay TF, una fila por
familia) incluye:

```text
genome, family, tf, tf_gene, tf_protein_id, tf_source, tf_confidence,
present, pwm_available, motif_status, motif_source, motif_consensus,
motif_width, n_sites, n_operons_scanned, best_pvalue, best_fdr,
best_operon_id, best_site, best_site_strand, best_site_start, best_site_end,
signal, signal_type, metal, metal_family, metal_required, metal_claimed_by,
metal_declared, metal_conflict, metal_reference, effector_source,
effector_pmid, effector_evidence, regulon_targets, pocket_metal_support,
pocket_metal_ions, status, claim_level, evidence, warnings
```

`metal` solo se llena si una fuente lo declara. `metal_family` conserva la
referencia de familia aunque haya conflicto. `pocket_metal_support` es apoyo
de efector y nunca cambia `status` ni `claim_level` del sitio.

`summary.json` declara `not_chip=true`, `claim_level`, `never_claims`,
`params`, disponibilidad de cada entrada, conteos por estado/familia, warnings
y límites. No hay F1 ni métrica calibrada.

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `upstream_bp` | `300` | pb antes del inicio del operón |
| `downstream_bp` | `50` | pb después del inicio |
| `p_max` | `0.05` | p-valor empírico máximo |
| `fdr_max` | `0.10` | FDR de Benjamini-Hochberg |
| `null_windows` | `2000` | ventanas nulas para el p-valor |
| `seed` | `13` | semilla reproducible del shuffle |
| `max_operons` | `0` | `0` = todos los operones |
| `max_tfbs` | `5000` | corta la salida; el FDR se calcula antes |
| `promoter_sigma` | `sigma70` | sigma de las cajas -10/-35; `none` las omite |
| `promoter_min_score` | `0.0` | umbral de anotación de cajas, no p-valor |
| `motif_table` | vacío | TSV `tf,width,consensus,pwm` de motivos de novo |
| `use_regulon` | `true` | usa destinos/efector del regulón local |
| `use_effector_consensus` | `true` | usa efector/ion de `effector_consensus` |
| `use_pocket_metals` | `true` | usa `pocket_metals` solo como apoyo |
| `include_no_evidence` | `true` | emite también `no_pwm`/`no_evidence`/`not_checked` |

## API

El contrato público es el de todos los módulos:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

module = get("metal_regulatory_elements")
ctx = RunContext(data_root=Path("data"), out_root=Path("out"),
                 config=module.defaults())
result = module.run(ctx, "ecoli_k12")
print(result.ok, result.outputs, result.metrics)
```

También se pueden importar `TFBS_COLUMNS`, `EFFECTOR_COLUMNS`, `STATUSES`,
`LIMITS`, `_bh_fdr` y `_empirical_p` desde
[`module.py`](module.py), y `FAMILIES`, `FAMILY_BY_ID`, `FAMILY_ORDER` desde
[`profiles.py`](profiles.py).

## Cómo se ejecuta

```bash
# GUI: Módulos → Elementos reguladores de metal → Escanear elementos de metal
python -m modules --describe metal_regulatory_elements
python -m modules --selftest metal_regulatory_elements
```

No descarga datos, no llama a MEME/FIMO y no ejecuta estructuras. Para un
genoma real necesita que `data/regulation/<genoma>/` exista y, para escanear,
una secuencia localizable.

## Límites

- **No es ChIP ni footprint.** Un hit de PWM es un candidato de ocupación
  predicha; no demuestra unión, metal unido ni protección experimental.
- **Sin PWM no hay sitio.** Zur, NikR, MerR, CueR, ArsR y DtxR/IdeR solo se
  escanean si su PWM existe. El catálogo actual de `tf_pwms.tsv` no los cubre
  para *E. coli* K-12; quedan `no_pwm`, no “sin sitios”.
- **No se descubre de novo.** La única vía `de_novo_motif` es una tabla
  externa declarada. El módulo no aprende motivos de las ventanas.
- **La señal de familia no es una medición.** Fe²⁺, Zn²⁺, etc. salen de
  referencias; solo `effector_consensus` o el regulón local aportan una
  declaración específica del genoma.
- **FNR es redox/O2.** `metal_required=no`; su centro Fe-S no es un requisito
  metálico obligatorio.
- **Una ventana y un mejor sitio.** No se modela cooperatividad, dimerización,
  competencia con RNAP ni sitios múltiples del mismo operón.
- **p-valor empírico, no calibrado.** Depende de `null_windows`, del shuffle
  mononucleotídico y de la composición de las ventanas; no es una afinidad.
- **Cajas de promotor solo como contexto.** `promoter_pwms.tsv` anota -10/-35;
  no infiere TSS experimental ni ocupación.
- **`pocket_metals` no cambia nada.** Es apoyo de efector y se declara así en
  `summary.json`.
- **Inventario incompleto.** Un TF ausente del inventario local produce
  `no_evidence`, no una prueba de que la familia no exista en el genoma.
- **Sin gold universal.** No hay verdad de referencia de sitios de ADN
  regulados por metal para todas las familias; el benchmark es
  `partial`/`no_gold` y no se reporta F1.

## Herramientas y bases de datos

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **RegulonDB GT** | PWMs de TF y de promotor (`data/regulondb/gt/`) | ver [`CREDITOS.md`](../../CREDITOS.md) y [`DATA_NOTICE.md`](../../DATA_NOTICE.md) |
| **RegulonDB / pipeline local** | operones, genes, regulón y promotores en `data/regulation/<genoma>/` | ver [`CREDITOS.md`](../../CREDITOS.md) |
| **PRODORIC** | efector/ion vía `out/effector_consensus/` (opcional) | CC BY-NC 4.0; uso académico; [PRODORIC](https://www.prodoric.de/) |
| **MetalPDB, BioLiP3, UniProt** | solo apoyo de bolsillo vía `out/pocket_metals/` | ver [`modules/pocket_metals/README.md`](../pocket_metals/README.md) y créditos |
| **NumPy** | cálculo vectorizado del escaneo PWM (opcional; hay fallback Python) | BSD-3-Clause |
| **Python estándar** | E/S TSV, FASTA/GenBank, estadística | PSF |

El módulo no descarga ni redistribuye ninguna base. Los créditos completos y
las licencias del proyecto están en [`CREDITOS.md`](../../CREDITOS.md); el
aviso de datos, en [`DATA_NOTICE.md`](../../DATA_NOTICE.md).

## Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura de
familias, sitios candidatos y estados, no F1 universal.

No existe un gold universal de sitios de ADN regulados por metal para las ocho
familias. *E. coli* K-12 aporta PWMs curadas de Fur y FNR en RegulonDB GT y
destinos del regulón local, pero eso no es un conjunto completo de positivos y
negativos de ocupación. Por eso el módulo reporta:

- cuántas familias tienen TF local, PWM y sitios;
- cuántas quedan `no_pwm`, `no_evidence` o `not_checked`;
- p-valor empírico y FDR de cada sitio;
- número de sitios que solapan cajas -10/-35 (contexto, no validación).

Las pruebas [`tests/test_metal_regulatory_elements.py`](../../tests/test_metal_regulatory_elements.py)
son sintéticas, sin red y sin datos reales: verifican orientación, coordenadas,
p/FDR, estados, FNR redox y la regla de no inventar motivos. El benchmark de
referencia y sus límites se detallan en
[`docs/METAL_REGULATORY_ELEMENTS.md`](../../docs/METAL_REGULATORY_ELEMENTS.md).

## Documentación relacionada

- [Diseño y contrato de elementos reguladores de metal](../../docs/METAL_REGULATORY_ELEMENTS.md)
- [Plan original y aclaración metal en proteína vs ADN](../../docs/METAL_REGULATORY_ELEMENTS_PLAN.md)
- [Alcances de módulos](../../docs/MODULE_SCOPES.md)
- [Modos de módulos](../../docs/MODULE_MODES.md)
- [Metales en bolsillos (proteína)](../pocket_metals/README.md)
- [Módulos](../README.md)
- [Créditos](../../CREDITOS.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `metal_regulatory_elements` |
| `name` | Elementos reguladores de metal |
| `version` | `1.0.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `metal_tfbs_candidates` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `operons` | `data/regulation/{genome}/operons.tsv` | Operones por reglas deterministas. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `operon_genes` | `data/regulation/{genome}/operon_genes.tsv` | Membresía gen → operón. |
| `regulon` | `data/regulation/{genome}/regulon.json` | Regulón TF–operón con aristas y evidencia; lo produce ``regulon``. |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `metal_tfbs_candidates` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |
| `metal_effector_candidates` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `metal_tfbs_candidates`.
- **Carpeta de ejecución**: `out/metal_regulatory_elements/<genoma>/` (o `out/metal_regulatory_elements/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `metal_tfbs_candidates`, `metal_effector_candidates` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **BioLiP3** (`SRC:biolip3`) — sitios metálicos (decorador `@credit`) · [https://zhanggroup.org/BioLiP/](https://zhanggroup.org/BioLiP/)
- **MetalPDB** (`SRC:metalpdb`) — sitios metálicos (decorador `@credit`) · [https://metalpdb.cerm.unifi.it/](https://metalpdb.cerm.unifi.it/)
- **PRODORIC** (`SRC:prodoric`) — curaduría regulatoria (decorador `@credit`) · [https://www.prodoric.de/](https://www.prodoric.de/)
- **RegulonDB** (`SRC:regulondb`) — curaduría regulatoria (decorador `@credit`) · [https://regulondb.ccg.unam.mx/](https://regulondb.ccg.unam.mx/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — sitios metálicos (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | motivos metal + promotores | candidatos TFBS metal | no gold de sitios; no ChIP | `docs/METAL_REGULATORY_ELEMENTS.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **15 opciones**: `upstream_bp`, `downstream_bp`, `p_max`, `fdr_max`, `null_windows`, `seed`, `max_operons`, `max_tfbs`, `promoter_sigma`, `promoter_min_score`, `motif_table`, `use_regulon`, `use_effector_consensus`, `use_pocket_metals`, `include_no_evidence`.
- Botón de ejecución: «Escanear elementos de metal»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
