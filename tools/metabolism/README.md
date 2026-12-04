# tools/metabolism — benchmark de candidatas y evidencia por canal

> **Última modificación:** 2026-12-01

Dos herramientas de evaluación (ninguna es un módulo de la GUI) para
`metabolic_completeness_audit`:

1. **Benchmark de recuperación de candidatas** (esta primera parte del
   README): si se oculta la anotación de una enzima que la red ya tenía,
   ¿el módulo propone la proteína correcta como candidata y en qué
   posición?
2. **Productor de evidencia por canal** (sección final): precalcula
   dominios HMM, homología remota DIAMOND y bolsillos P2Rank en
   `out/channel_evidence/<genoma>/`, más un mapa global de dominios
   esperados por Rhea en `out/channel_evidence/expected_domains.tsv`, para
   que el módulo los lea por canal.

## Uso

```bash
cd dna_poc

# corrida real (resultados en un directorio, nunca en data/ ni out/ por defecto)
python -m tools.metabolism.benchmark_candidate_recovery \
    --genomes ecoli_k12 subtilis --max-holdouts 10 --out /tmp/bench_metabolic

# equivalente ejecutable
python tools/metabolism/benchmark_candidate_recovery.py \
    --genomes ecoli_k12 --max-holdouts 3 --out /tmp/bench_metabolic
```

Opciones: `--genomes`, `--max-holdouts`, `--out`, `--seed`, `--data-root`
(default `data/` del proyecto), `--out-root` (default `out/` del proyecto),
`--mask-environment` y `--quiet`. Con `--mask-environment` el árbol temporal
deja `transport_inference`/`transport_curated` solo con cabecera y
`boundaries.json` sin fuentes: mide recuperación del gen cuando el único hueco
posible es la enzima, no el transporte/medio. La salida son `benchmark_leave_one_out.tsv` (una fila por holdout) y
`benchmark_summary.json` (parámetros, agregados por genoma/global, versión del
módulo, fecha ISO, limitaciones y detalle de cada holdout).

## Qué hace cada holdout

1. **Selección** (determinista): Rhea presente en
   `out/metabolic_edges/<genoma>/` con un único gen; paso de
   `data/kegg/pathway_reactions.tsv` cuya ruta conserva >= 2 pasos presentes
   adicionales; gen con anotación funcional ocultable (`ec` o `product`), no
   transportador y con identidad proteína que cruza con `proteins.faa`.
   Criterio de viabilidad declarado: el gen solo participa en esa reacción de
   la red y la Rhea tiene EC completa (si no, el enmascarado no podría volver a
   proponerlo ni clasificar el paso). Los candidatos se ordenan por
   `(pathway_id, step, proteína)`, se deduplican por gen y se muestrean de
   forma uniforme; `--seed` desplaza la fase del muestreo.
2. **Enmascarado** en `tempfile.TemporaryDirectory()`: `genes.tsv` se copia
   vaciando `ec`/`product`/`fam` **solo** de la fila del gen; el resto de
   `data/` se enlaza en solo lectura; `reaction_metabolite.tsv` se copia sin
   las filas de la Rhea; las entradas opcionales de `out/` se enlazan si
   existen. El módulo se ejecuta con `RunContext(tmp/data, tmp/out, config)`.
3. **Medición**: se localiza `(pathway_id, step)` en
   `pathway_completeness.tsv`. Si `gap_type != missing_enzyme`, el holdout es
   `evaluable=False` (se cuenta en la tasa de evaluables y queda fuera del
   recall). Si es evaluable, se busca la proteína/gen enmascarado en
   `missing_enzyme_candidates.tsv` del paso y se calcula el rank 1-based en el
   orden del TSV, `claim_level`, `evidence_channels`, `score` y
   `seed`/`pool` (de `review_priority.tsv` si el módulo la publica).
   `recall@1/5/10/25/50` = 1 si `rank <= k`; no aparecer cuenta como 0.

El benchmark sube `max_missing_steps` al máximo del módulo para que el paso
oculto entre en la 2ª pasada (el default 300 trunca). El resto de opciones son
los defaults del módulo y nunca se hardcodea su conjunto (`MODULE.config({})`).

## Límites honestos

- Oculta una anotación in silico: mide recuperación, **no** función in vivo.
- Sesgo de selección: solo genes recuperables en principio y rutas con anclas;
  el recall es una cota optimista del canal de candidatas.
- Con `max_candidates_per_step=10` el rank publicado no pasa de 10:
  `recall@25` y `recall@50` solo cambian si se sube ese límite.
- El recall es **extremo a extremo**: también cuenta como fallo el gen que el
  módulo no llega a proponer por su política de pool o porque no se siembra.
  Si el genoma no tiene `product` anotado (p. ej. *B. subtilis*), el módulo
  restringe su pool a nombres tipo y-ORF y el recall se resiente; el JSON lo
  declara como aviso (`genoma_sin_products_anotados`).
- Un `no_evaluable` no es un fallo del módulo: es un caso fuera del alcance del
  benchmark (transporte, suministro por el medio, hueco de anotación, etc.).

## Pruebas

```bash
cd dna_poc && python -m pytest tests/test_metabolic_candidate_benchmark.py -q
```

Fixture sintético en `tmp_path` (sin red ni datos reales), determinismo,
`--max-holdouts`, genoma inválido/traversal y un *smoke* real opcional marcado
con `skipif`. El TSV es determinista byte a byte con la misma entrada y
semilla; el JSON lo es salvo `generated_at` y `elapsed_seconds`.

## Productor de evidencia por canal (`precompute_channel_evidence`)

Herramienta distinta del benchmark: **no mide recall**, precalcula la evidencia
estática por canal que consume `metabolic_completeness_audit` en
`out/channel_evidence/<genoma>/`. Escribe `domains.tsv` (dominios HMM),
`diamond_swissprot.tsv` (homología remota), `pockets.tsv` (P2Rank sobre AFDB) y
`metadata.json` (comandos, versiones, entradas, conteos, tiempos y avisos).

```bash
cd dna_poc

# corrida real (genomas por defecto: ecoli_k12 subtilis)
python -m tools.metabolism.precompute_channel_evidence \
    --genomes ecoli_k12 subtilis --threads 8

# subconjunto declarado de estructuras si P2Rank es lento
python -m tools.metabolism.precompute_channel_evidence \
    --genomes subtilis --max-structures 20

# recalcular solo el mapa global de dominios esperados (no repite canales)
python -m tools.metabolism.precompute_channel_evidence \
    --genomes ecoli_k12 subtilis --only-expected-domains

# plan sin escribir nada
python -m tools.metabolism.precompute_channel_evidence --dry-run
```

Opciones: `--genomes`, `--data-root` (default `data/` del proyecto),
`--out-root` (default `out/` del proyecto), `--threads`, `--skip-pockets`,
`--max-structures`, `--skip-expected-domains`, `--only-expected-domains`,
`--dry-run` y `--quiet`. Cada genoma escribe en
`<out-root>/channel_evidence/<genoma>/`; el producto global, en
`<out-root>/channel_evidence/expected_domains.tsv`. Todo con `tmp + rename`
(nunca en `data/`).

### Formato de salida

| fichero | columnas (exactas) |
|---|---|
| `domains.tsv` | `protein_id, gene_id, domain, evalue, profile, source` |
| `diamond_swissprot.tsv` | `query, subject, pident, length, mismatch, gapopen, qstart, qend, sstart, send, evalue, bitscore, stitle` |
| `pockets.tsv` | `accession, tier, genome, protein_id, pocket_rank, score, probability, residues, ligand, foldseek_top, uniprot_feature_types, evidence, confidence, status, source` |
| `expected_domains.tsv` (global) | `rhea, domain, n_refs, n_support, support, source` |

- `domains.tsv`: `hmmsearch --domtblout` contra
  `data/metabolism/targets/panel.hmm` (15 modelos),
  `data/db/pfam/panel_domain_closure.hmm` (144) y
  `data/db/pfam/panel_focus.hmm` (18); hits con `min(E-value, i-Evalue) <=
  1e-5`; una fila por `(protein_id, domain)` con el mejor E-value. `domain` =
  NAME del modelo HMM, `profile` = panel y `source` = ruta relativa del panel.
- `diamond_swissprot.tsv`: `diamond blastp` contra `data/db/swissprot.dmnd`,
  `outfmt 6` con `stitle`, `--max-target-seqs 5`, `--evalue 1e-3`; ordenado por
  `(query, evalue, bitscore desc)`.
- `pockets.tsv`: P2Rank 2.x por estructura AFDB de
  `data/structures/afdb/<genoma>/*.pdb` (top-5 bolsillos por proteína).
  `accession` = accesión UniProt del PDB; `protein_id` mapeado por
  `genes.tsv:acc` o, si esa columna no tiene valores (B. subtilis), por el
  top-hit DIAMOND; `evidence` = `p2rank:<pdb>`; `confidence` = `low` si
  `probability < 0.5`, si no `medium`; `status` = `pocket_only`.
- `metadata.json`: `genome`, `generated_at` (ISO), `tools` (binario y versión de
  diamond/hmmsearch/p2rank), `inputs`, `counts` (`domains`, `diamond`,
  `pockets`, `structures_used`, `expected_domains`), `runtime_seconds`,
  `warnings`, `commands` y `determinism` (además de tiempos y estado por
  canal, incluido el producto global).

### Dominios esperados por Rhea (producto global, no por genoma)

`out/channel_evidence/expected_domains.tsv` responde: **para cada Rhea de
`data/kegg/pathway_reactions.tsv`, qué dominios HMM están soportados por sus
referencias UniProt-SwissProt**. Se calcula **una sola vez por corrida** (no
por genoma) y usa:

1. `data/metabolism/tsv/rhea2uniprot_sprot.tsv` restringido a las Rhea de
   `data/kegg/pathway_reactions.tsv` (4 258 Rheas; formato canónico
   `RHEA:<n>`). Para B. subtilis no se usa el genoma: es un mapa de
   referencias.
2. Subconjunto FASTA en streaming de `data/db/uniprot_sprot.fasta` con solo las
   accesiones de referencia (≈141 700 accesiones con secuencia; no se carga el
   FASTA completo en memoria).
3. Una pasada de `hmmsearch --domtblout` por panel
   (`panel.hmm`, `panel_domain_closure.hmm`, `panel_focus.hmm`) contra ese
   subconjunto, con el mismo umbral `min(E-value, i-Evalue) <= 1e-5`.

Agregación declarada: `n_refs` = accesiones de referencia de la Rhea **con
secuencia** en el FASTA; `n_support` = cuántas de ellas tienen el dominio;
`support = n_support/n_refs`. Solo se publican dominios con
`n_support >= 2` y `support >= 0.5` (constantes
`EXPECTED_MIN_N_SUPPORT`/`EXPECTED_MIN_SUPPORT_FRACTION`); una fila por
`(rhea, domain)`, ordenada por Rhea numérica ascendente y dominio. `source` es
el panel donde el dominio apareció primero.

El resumen (filas, Rheas cubiertas, criterio, `n_refs_with_sequence`, paneles
usados, tiempo y avisos) se incorpora al `metadata.json` de **cada** genoma
(`counts.expected_domains`, `channel_runtime_seconds.expected_domains`,
`channels.expected_domains` y `warnings`). Si falta el FASTA de SwissProt, el
mapa Rhea→accesiones o un panel, el producto se omite con aviso y el resto de
la corrida continúa; `--skip-expected-domains` lo salta explícitamente y
`--only-expected-domains` lo recalcula sin repetir dominios/homología/bolsillos
(actualizando los `metadata.json` existentes).

**Corrida real de referencia (2026-12-01, `--threads 8`):** 595 filas, 475 de
las 4 258 Rheas con al menos una fila (3 605 tienen referencias con secuencia),
141 695 accesiones de referencia con secuencia en el FASTA; 408 filas con
`support = 1.0` y 24 en el umbral `support = 0.5`; `source`:
`panel_domain_closure.hmm` 501, `panel.hmm` 74, `panel_focus.hmm` 14; tiempo
del producto global 264 s (la corrida completa de los 3 canales por genoma y
este mapa tardó ≈14 min incluyendo P2Rank).

### Determinismo y degradación

- TSV deterministas: mismas filas y bytes con la misma entrada; `metadata.json`
  solo varía en `generated_at`, `runtime_seconds` y tiempos por canal.
- Si falta un binario o una base, se declara `warning` y se salta **ese**
  canal sin fallar; sin ningún binario solo se escribe `metadata.json`. Los
  canales saltados no escriben su TSV (si existía uno previo se conserva y se
  avisa), de modo que el módulo consumidor degrada a su ruta histórica.
- `--max-structures N` usa un subconjunto determinista (muestreo uniforme
  sobre el orden por accesión) y lo declara en `metadata.json`/`warnings`: los
  bolsillos del subconjunto no son el catálogo completo del genoma.
- P2Rank corre secuencialmente (una JVM por estructura) y es el canal más
  caro: en `subtilis` (154 estructuras) la corrida real usó
  `--max-structures 20`; `ecoli_k12` usa sus 17 estructuras completas.

### Pruebas

```bash
cd dna_poc && python -m pytest tests/test_channel_evidence.py -q
```

No ejecutan herramientas reales: monkeypatch de `run_command` y fixtures
recortadas de `domtblout`/`predictions.csv`/DIAMOND. Cubre parsers, filtro de
E-value, dedupe y orden, mapping accesión→proteína (genes y fallback DIAMOND),
falta de binarios, `--dry-run`, genoma inválido y determinismo. El cuarto
producto tiene pruebas de agregación/umbrales (fixtures sintéticas de
referencias) y de su integración en `metadata.json`, sin ejecutar
hmmsearch real. Smoke real opcional con `DNA_POC_CHANNEL_SMOKE=1` (además
de `skipif` si faltan binarios o datos).

---

_Última modificación: 2026-12-01._
