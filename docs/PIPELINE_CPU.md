# Pipeline CPU: estructura, pockets y complejos

> **Alcance:** etapas de `run_pipeline.sh` que corren en CPU y no modelan
> complejos. Indexan estructuras, calculan pockets y preparan/ingieren los
> insumos del modelado. El modelado en sí es GPU/externo y no está integrado.
>
> Referencias de detalle: [`KAGGLER_INGEST.md`](KAGGLER_INGEST.md),
> [`P2RANK_BATCH.md`](P2RANK_BATCH.md),
> [`QUATERNARY_QUEUE.md`](QUATERNARY_QUEUE.md),
> [`COMPLEX_MODELING_INPUTS.md`](COMPLEX_MODELING_INPUTS.md),
> [`COMPLEX_SCORE_INGEST.md`](COMPLEX_SCORE_INGEST.md),
> [`CPU_GPU_LIMITS.md`](CPU_GPU_LIMITS.md) y
> [`CPU_SATURATION.md`](CPU_SATURATION.md) (alerta/diagnóstico de CPU).

---

## 1. Orden y dependencias

```text
data/Kaggler/*.zip
  → sigma_kaggler (99)      catálogo + tiers A/B/C
  → sigma_structures (100)  features (ligando/pocket/sitio) por accesión
  → sigma_structures (100)  features de estructura
  → sigma_pocket_dict (105) pockets + ligando/UniProt/Foldseek
  → sigma_quaternary (101)  cola de pares regulador–partner
       ├─ sigma_p2rank (102, tier A)     pockets reutilizables
       │    └─ sigma_p2rank_b (102, tier B, opcional)
       └─ sigma_complex_inputs (103)     FASTA A/B + manifiesto
            → [modelador GPU/externo: AlphaFold-Multimer/Boltz/ColabFold]
            → sigma_complex_scores (104) ipTM/pTM/PAE ingeridos
```

`sigma_p2rank` y `sigma_complex_inputs` son ramas independientes: ambas leen
`structure_features.tsv`, pero ninguna necesita a la otra. `sigma_complex_scores`
solo tiene sentido cuando existe un directorio de salida del modelador.

Comandos:

```bash
bash run_pipeline.sh sigma_kaggler          # indexa zips Kaggler (rerun tras cada bloque)
bash run_pipeline.sh sigma_structures       # features por accesión
bash run_pipeline.sh sigma_structures       # features de estructura
bash run_pipeline.sh sigma_pocket_dict      # pockets + evidencia
bash run_pipeline.sh sigma_quaternary       # cola de pares
bash run_pipeline.sh sigma_p2rank           # tier A, 4 workers, reanudable
bash run_pipeline.sh sigma_p2rank_b         # opcional: tier B, 4 workers
bash run_pipeline.sh sigma_complex_inputs   # FASTA A/B para el modelador
bash run_pipeline.sh sigma_complex_scores /ruta/al/output_modelador
```

`run_pipeline.sh` **no** mete estas etapas en `all`: hay que pedirlas. Las seis
aceptan `--help` en su script, y la ayuda del orquestador las agrupa en `cpu:`.

---

## 2. Tiempos observados / estimados

Órdenes de magnitud en una máquina CPU local; no son garantías. El único paso
realmente largo es P2Rank.

| etapa | alcance | tiempo | reanudable |
|---|---|---:|---|
| `sigma_kaggler` | 20 zips, 1.713 estructuras | ~5–15 s | sí: reconstruye el catálogo |
| `sigma_structures` | 1.713 accesiones | ~5–15 s | sí: reescribe la tabla |
| `sigma_quaternary` | 9.328 pares | ~5 s | sí: reconstruye la cola |
| `sigma_p2rank` | 616 tier A, `--jobs 4` | **~2–3 h** | **sí** (ver abajo) |
| `sigma_p2rank_b` | 597 tier B, `--jobs 4` | **~2–3 h** | sí |
| `sigma_complex_inputs` | 11 pares (10 con secuencia) | ~1–5 s | sí: reescribe FASTA/manifiesto |
| `sigma_complex_scores` | JSON del modelador | ~1–10 s | sí: reescribe la tabla |

La corrida de humo de P2Rank (8 estructuras) dio 48 pockets en ~2–3 min. La
corrida completa no escala linealmente con `--jobs` porque cada estructura
arranca una JVM de P2Rank; el cuello es CPU. Medición de referencia:
≈4–5 estructuras/min con 4 workers, de ahí las ~2–3 h por tier.

**Reanudación de `sigma_p2rank`/`sigma_p2rank_b`:** `102_p2rank_batch.py` omite
cualquier accesión cuyo `*_predictions.csv` ya exista. Si se corta, se vuelve a
lanzar el mismo comando y continúa donde quedó. `--force` solo debe usarse para
recalcular a propósito. Para una prueba corta:

```bash
python scripts/sigma/102_p2rank_batch.py --tier A --limit 8 --jobs 4
```

No agregar estas etapas a `all`: P2Rank puede tardar horas.

---

## 3. CPU frente a GPU

| etapa | CPU | GPU | requisito real |
|---|---|---|---|
| `sigma_kaggler` | sí | no | zips en `data/Kaggler/` |
| `sigma_structures` | sí | no | catálogo de `sigma_kaggler` |
| `sigma_quaternary` | sí | no | `partners_all.tsv` + `structure_features.tsv` |
| `sigma_p2rank` | sí | no | binario `p2rank` en `PATH` |
| `sigma_complex_inputs` | sí | no | genes/proteínas de `ecoli_k12` |
| `sigma_complex_scores` | sí | no | un directorio con JSON de scores |
| `sigma_protein_cost` | sí | no | proteomas en `data/annotations_ab_initio/*/proteins.faa` |
| **modelado de complejos** | no práctico | **sí** | AlphaFold-Multimer/Boltz/ColabFold, pesos y MSA |

Todo lo anterior se puede correr **sin GPU**. Lo que no se puede hacer sin GPU
es predecir una interfaz nueva, ipTM/PAE o estequiometría; `sigma_complex_inputs`
solo deja FASTA y `sigma_complex_scores` solo ingiere resultados ajenos.
Tampoco hay modelador instalado en esta sesión.

---

## 4. Criterios

### Tiers de estructura (99/100/102)

| tier | criterio | uso |
|---|---|---|
| A | `pLDDT ≥ 0,80` y `pTM ≥ 0,70` | pockets y residuos finos |
| B | `pLDDT ≥ 0,70` | pockets de menor confianza |
| C | `pLDDT < 0,70` | no usar para residuos catalíticos |

- Un tier alto indica confianza del modelo, **no** función ni sitio.
- P2Rank devuelve cavidades geométricas: un pocket con score alto no implica
  ligando correcto ni reacción.
- `sigma_p2rank` procesa tier A por defecto; tier B es opcional y posterior.
- Tier C se corre solo para cobertura/baja confianza; no para residuos finos.
  C suele ser pliegue propio Kaggler, no “cobertura” ni calidad biológica.

### Cola cuaternaria (101/103)

- `ready_both`: los dos monómeros tienen estructura; **no** implica que
  interactúen.
- `needs_fold_partner`: falta plegar uno.
- `no_structure`: no hay estructura de ninguno.
- Los controles positivos K-12 (FliA–FlgM, RpoE–RseA/B) están en los FASTA; sin
  recuperarlos, no se interpretan los candidatos.

### Scores de complejo (104)

| métrica | umbral de trabajo |
|---|---|
| ipTM | ≥ 0,60 |
| PAE de interfaz | ≤ 10 Å |
| pLDDT de interfaz | ≥ 70 |
| control positivo | debe recuperarse |
| control negativo | no debe recuperarse (todavía no hay) |

`104` calcula `mean_pae` global, no PAE de interfaz, y no separa cadenas A/B. Un
`complex_scores.tsv` no valida el modelo ni demuestra interacción in vivo.

### Perfil de coste de aminoácidos (123)

`sigma_protein_cost` no es estructura: mide longitud y coste biosintético
(~P por residuo, Akashi & Gojobori 2002) de cada proteína, lo estandariza
dentro de su especie y marca `small_expensive` / `large_cheap`. Detalle en
[`PROTEIN_COST.md`](PROTEIN_COST.md). Es un descriptor de secuencia, no una
anotación: no dice qué hace la proteína.

### Regla de interpretación

Ninguna de estas etapas cierra una brecha ni etiqueta función como confirmada.
El estado máximo es una hipótesis estructural revisable. Ver
[`CPU_GPU_LIMITS.md`](CPU_GPU_LIMITS.md).

---

## 5. Requisitos y fallos esperados

- `p2rank` no está en `PATH`: `sigma_p2rank` falla; comprobar con
  `p2rank --version`.
- `data/Kaggler/` vacío: `sigma_kaggler` genera catálogo vacío y `sigma_structures`
  no puede enriquecer nada; la autoprueba de `100` asume catálogo no vacío.
- `sigma_quaternary` depende de `sigma_structures`; sin él, todos los pares caen
  en `no_structure`.
- `sigma_complex_inputs` depende de `data/regulation/ecoli_k12/genes.tsv` y
  `proteins.faa`; sin secuencias, los pares quedan en `missing_sequence`.
- `sigma_complex_scores` **exige** el directorio como segundo argumento; sin él
  imprime el uso y sale con error, no inventa scores.
- `sigma_protein_cost` no necesita binarios externos: si faltan los proteomas
  de `data/annotations_ab_initio/` sale con error explícito en vez de tabla vacía.
- `data/sigma/` es regenerable y no se versiona. No editar sus TSV a mano.

---

## 6. Verificación

```bash
bash -n run_pipeline.sh
python -m pytest tests/test_pipeline_stages.py -q
```

`tests/test_pipeline_stages.py` solo lee texto: comprueba que las etapas existen,
que la ayuda las lista y que cada `scripts/...` referenciado existe. No ejecuta
P2Rank ni la pipeline. Las autopruebas de cada script son:

```bash
python scripts/sigma/99_ingest_kaggler.py --selftest
python scripts/sigma/100_enrich_structures.py --selftest
python scripts/sigma/101_quaternary_queue.py --selftest
python scripts/sigma/102_p2rank_batch.py --selftest
python scripts/sigma/103_prepare_complex_inputs.py --selftest
python scripts/sigma/104_ingest_complex_scores.py --selftest
```

---

_Última modificación: 2026-11-26._
