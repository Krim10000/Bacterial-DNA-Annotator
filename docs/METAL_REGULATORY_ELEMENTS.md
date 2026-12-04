# Elementos de ADN regulados por metal

> **Última modificación:** 2026-11-29
> **Módulo:** [`modules/metal_regulatory_elements`](../modules/metal_regulatory_elements/README.md)
> **Estado:** implementado; benchmark `partial` / `no_gold`.
> **Objetivo:** separar un **sitio de ADN** regulado por metal de un
> **bolsillo metálico en una proteína**.

## 1. Qué problema resuelve

`pocket_metals` responde una pregunta estructural:

```text
proteína → bolsillo → ion metálico
```

Este módulo responde una pregunta distinta:

```text
ADN → ventana aguas arriba → PWM de familia → sitio candidato
```

No son intercambiables:

```text
Fur box  ≠  bolsillo de Fur
motivo   ≠  ocupación
ocupación predicha  ≠  ChIP
footprint in silico  ≠  footprint experimental
```

La consecuencia práctica es que un genoma puede tener un bolsillo metálico
predicho en Fur y **no** tener ninguna Fur box candidata, o al revés. El
módulo reporta ambas cosas por separado y nunca usa `pocket_metals` para subir
el estado de un sitio de ADN.

## 2. Familias y señal

| Familia | TF | Señal declarada | `signal_type` | `metal_required` |
|---|---|---|---|---|
| Fur | Fur | Fe²⁺ | `metal` | `yes` |
| Zur | Zur | Zn²⁺ | `metal` | `yes` |
| NikR | NikR | Ni²⁺ | `metal` | `yes` |
| MerR | MerR | Hg²⁺ | `metal` | `yes` |
| CueR | CueR | Cu⁺ / Ag⁺ | `metal` | `yes` |
| ArsR | ArsR | As³⁺ | `metal` | `yes` |
| DtxR/IdeR | DtxR/IdeR | Fe²⁺ | `metal` | `yes` |
| FNR | FNR | O₂ / centro Fe-S | `redox` | `no` |

La señal es una referencia de familia en
[`profiles.py`](../modules/metal_regulatory_elements/profiles.py), no una
medición del genoma. El módulo la marca
`metal_claimed_by=family_reference`.

Reglas de declaración:

1. `out/effector_consensus/<genoma>/tf_effector_edges.tsv` aporta `ion` o
   `effector` cuando `effector_type` es metálico. Se marca
   `metal_claimed_by=effector_consensus`.
2. Un `effector` metálico del `regulon.json` local se marca
   `metal_claimed_by=regulon_effector`.
3. Si no hay fuente específica, se conserva la referencia de familia.
4. Si la fuente específica declara un ion fuera de `allowed_metals` de la
   familia, se emite `metal_conflict=yes` y se conserva `metal_family`.
5. **FNR nunca exige metal.** `signal_type=redox`, `metal=""` y
   `metal_required=no`. Si una fuente declara Fe para FNR, se registra como
   declaración, pero FNR sigue siendo redox/O₂.

## 3. Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Operones | `data/regulation/<genoma>/operons.tsv` | ventanas upstream |
| Genes | `data/regulation/<genoma>/genes.tsv` | fallback de pseudo-operones e inventario |
| Genes del operón | `data/regulation/<genoma>/operon_genes.tsv` | nombres de genes del operón |
| Regulón | `data/regulation/<genoma>/regulon.json` | `tfs_present`, destinos documentados, `effector` |
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | inventario local y familia |
| PWMs de TF | `data/regulondb/gt/tf_pwms.tsv` | motivos curados |
| PWMs de promotor | `data/regulondb/gt/promoter_pwms.tsv` | cajas -10/-35 como contexto |
| Secuencia | `genes_meta.json` → `seq_source`, `reference_genomes/`, `annotations/`, `raw/`, `regulation/` | FASTA/GenBank, plano o `.gz` |
| Efector | `out/effector_consensus/<genoma>/tf_effector_edges.tsv` | ion/efector declarado |
| Bolsillos | `out/pocket_metals/...` | **solo apoyo de efector** |
| Motivos de novo | opción `motif_table` o `data/metal_regulatory_elements/<genoma>/de_novo_motifs.tsv` | `de_novo_motif` explícito |

El inventario se construye con todas las fuentes disponibles, no solo con una.
Un TF puede aparecer en `tf_candidates`, en el regulón y en `genes.tsv`; las
fuentes se conservan en `tf_source`. La familia se asigna por alias exacto de
gen o por una frase de producto específica. Un dominio MerR aislado no basta:
BluR, por ejemplo, no se trata como MerR metal-regulador.

## 4. Método

### 4.1 Ventana

Para un operón en hebra `+`:

```text
[TSS - upstream_bp, TSS + downstream_bp]
```

Para un operón en hebra `-`, el inicio transcripcional está en `end`:

```text
[end - downstream_bp, end + upstream_bp]
```

La ventana se extrae en coordenadas forward del genoma. El escaneo prueba la
matriz forward y la matriz reversa en cada posición. El mejor sitio por TF y
operón se conserva; no se emiten todos los hits.

Coordenadas de salida: **1-based inclusive**, igual que `operons.tsv`.
`dist_to_tss` es positivo aguas arriba del inicio transcripcional y negativo
aguas abajo.

### 4.2 PWM

`sólo se escanea un motivo que existe`:

1. `tf_pwms.tsv` → `curated_motif`, `motif_source=regulondb_gt_tf_pwms`.
2. tabla `de_novo` declarada → `de_novo_motif`, `motif_source=de_novo_table`.
3. ninguna de las dos → `no_pwm`.

No se deriva un consenso de las ventanas, no se inventa un nombre y no se
ejecuta MEME/FIMO/STREME. La tabla `de_novo` es una entrada externa explícita;
el módulo no la genera.

### 4.3 p-valor empírico

Para cada PWM se generan `null_windows` ventanas nulas barajando las bases de
las ventanas reales. El barajado conserva la composición mononucleotídica y
destruye el orden, de modo que el nulo mide “cuánto puntúa este PWM en una
secuencia de composición parecida”.

```text
p = (1 + nulos con score ≥ score observado) / (1 + n nulos)
```

El p-valor mínimo está limitado por `null_windows + 1`; con el valor por
defecto (2000) es ≈ 0.0005. `seed` hace el proceso reproducible.

### 4.4 FDR

Benjamini-Hochberg sobre **todos** los pares TF×operón evaluados, no solo sobre
los que ya pasaron el p-valor. Se escribe un sitio si:

```text
p ≤ p_max  y  q ≤ fdr_max
```

El FDR se calcula antes de truncar por `max_tfbs`; si hay truncamiento, se
declara en `summary.json`.

### 4.5 Contexto de promotor

Si `promoter_pwms.tsv` está disponible, se buscan las cajas -10 y -35 del sigma
elegido en la hebra del operón y se anota:

- `promoter_box_overlap`: `yes`/`no`;
- `promoter_box`: cajas y consensos que solapan;
- `promoter_box_distance`: distancia mínima en pb.

Es contexto de secuencia, no un TSS experimental ni una prueba de ocupación.

## 5. Estados

| Estado | Cuándo se emite | `claim_level` |
|---|---|---|
| `curated_motif` | hay PWM curada y al menos un sitio pasa p/FDR | `predicted_occupancy` |
| `de_novo_motif` | hay PWM de tabla de novo y al menos un sitio pasa p/FDR | `predicted_occupancy` |
| `predicted_occupancy` | no hay hit de PWM que pase umbral, pero el regulón local documenta destinos del TF | `predicted_occupancy` |
| `no_pwm` | TF local sin PWM en ninguna fuente | vacío |
| `no_evidence` | inventario disponible pero no hay TF de la familia, o el PWM no tuvo hit que pasara umbral | vacío |
| `not_checked` | falta inventario, secuencia, operones o ventana evaluable | vacío |

La diferencia importante es:

```text
no_pwm       = no se puede escanear porque falta el motivo
no_evidence  = se pudo escanear y no apareció un sitio que pasara umbral
not_checked  = no se pudo evaluar por falta de un insumo
```

Nunca se usa `no_evidence` para “no hay metal”. Tampoco se usa `no_pwm` como
“no hay sitio”: significa que no hay motivo para buscar.

## 6. Salidas

```text
out/metal_regulatory_elements/<genoma>/metal_tfbs_candidates.tsv
out/metal_regulatory_elements/<genoma>/metal_effector_candidates.tsv
out/metal_regulatory_elements/<genoma>/summary.json
```

### 6.1 `metal_tfbs_candidates.tsv`

Una fila por sitio candidato. Columnas principales:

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
`opposite` si no. `site_sequence` se escribe en la hebra del sitio: para un
sitio `-`, es el reverso complementario de la ventana forward.

### 6.2 `metal_effector_candidates.tsv`

Una fila por TF y familia. Si la familia no tiene TF local, una fila con
`present=no` y `status=no_evidence` (o `not_checked` si falta inventario).
Columnas principales:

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

`metal_family` conserva la referencia de familia; `metal` es la declaración
efectiva (fuente específica si existe). `pocket_metal_support` solo informa si
el bolsillo de la proteína tiene metal; no cambia `status`.

### 6.3 `summary.json`

Incluye:

- `module`, `version`, `genome`, `generated_at`, `coordinate_system`;
- `claim_level=predicted_occupancy`, `not_chip=true`, `never_claims`;
- `params` y disponibilidad/rutas de cada entrada;
- `counts`: familias, TF, PWMs curadas/de novo, no_pwm, sitios, filas de
  efector y ocupación predicha;
- `by_status`, `by_motif_status`, `by_family`;
- `warnings` y `limits`.

No incluye F1 ni una métrica calibrada.

## 7. API y ejecución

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

```bash
python -m modules --describe metal_regulatory_elements
python -m modules --selftest metal_regulatory_elements
```

El contrato del módulo declara:

```text
id=metal_regulatory_elements
scope=species
modes=("species",)
input_kind=genome
order=44
category=regulación
experimental=True
```

## 8. Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura y estados.

No hay un gold universal de sitios de ADN regulados por metal para las ocho
familias. *E. coli* K-12 ofrece:

- PWMs curadas de Fur y FNR en RegulonDB GT;
- operones, promotores y regulón local;
- destinos documentados para varios TF.

Eso permite comprobar que el escaneo, el p-valor, el FDR, la orientación y los
estados funcionan, pero **no** permite calcular un F1 universal de sitios. Las
demás familias quedan `no_pwm` si no hay PWM, que es el resultado correcto y
no un fallo silencioso.

Las pruebas [`tests/test_metal_regulatory_elements.py`](../tests/test_metal_regulatory_elements.py)
son sintéticas: genoma de 4 kb, motivos colocados, PWM sintéticas y casos de
`no_pwm`, `not_checked`, `de_novo_motif`, conflicto de ion y apoyo de
`pocket_metals`. No usan red ni datos reales.

## 9. Límites y no-afirmaciones

- No demuestra unión TF-ADN, ocupación, footprint ni metal unido.
- No sustituye ChIP-seq/ChIP-exo, EMSA, footprinting ni RNA-seq.
- No descubre motivos: solo usa PWMs existentes o una tabla declarada.
- No modela cooperatividad, dimerización, competencia con RNAP ni sitios
  múltiples del mismo operón; conserva el mejor sitio por TF y operón.
- No infiere TSS experimental; las cajas -10/-35 son contexto.
- La señal de familia es bibliográfica, no una medición.
- FNR es redox/O₂; `metal_required=no`.
- `pocket_metals` es apoyo de efector y no evidencia de ADN.
- Un inventario incompleto puede producir `no_evidence` falso.
- El p-valor empírico depende del shuffle, de `null_windows` y de la
  composición de las ventanas; no es una afinidad ni una probabilidad
  calibrada.
- El benchmark es `partial`/`no_gold`; no se reporta F1 universal.

## 10. Herramientas y créditos

| Recurso | Uso | Crédito |
|---|---|---|
| RegulonDB GT | PWMs de TF y promotor | [`CREDITOS.md`](../CREDITOS.md), [`DATA_NOTICE.md`](../DATA_NOTICE.md) |
| RegulonDB / pipeline local | operones, genes, regulón | [`CREDITOS.md`](../CREDITOS.md) |
| PRODORIC | efector/ion opcional vía `effector_consensus` | CC BY-NC 4.0; uso académico |
| MetalPDB, BioLiP3, UniProt | apoyo de bolsillo vía `pocket_metals` | [`modules/pocket_metals/README.md`](../modules/pocket_metals/README.md) |
| NumPy | cálculo vectorizado del escaneo | BSD-3-Clause |

El módulo no descarga ni redistribuye bases. Los créditos completos están en
[`CREDITOS.md`](../CREDITOS.md).

## 11. Documentación relacionada

- [Ficha del módulo](../modules/metal_regulatory_elements/README.md)
- [Plan original y aclaración conceptual](METAL_REGULATORY_ELEMENTS_PLAN.md)
- [Alcances de módulos](MODULE_SCOPES.md)
- [Modos de módulos](MODULE_MODES.md)
- [Metales en bolsillos (proteína)](../modules/pocket_metals/README.md)
- [Pruebas sintéticas](../tests/test_metal_regulatory_elements.py)
- [Créditos](../CREDITOS.md)
