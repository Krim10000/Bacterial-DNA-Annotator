# `motif_tf_assignment`: asignación suave de motivos a TF

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 48 · **Categoría:** regulación
> **Estado:** experimental · **Benchmark:** `partial` / `no_gold`
> **Fuente de verdad:** [`module.py`](module.py) y
> [`docs/MOTIF_TF_ASSIGNMENT.md`](../../docs/MOTIF_TF_ASSIGNMENT.md).

## Qué hace

Cruza las clases de motivo de `de_novo_tfbs` con el inventario
`tf_candidates` y las PWMs de TF para proponer un TF candidato por clase:

```text
out/de_novo_tfbs/<genoma>/de_novo_tfbs.tsv          clase por operón
out/sigma_general/<genoma>/promoter_candidates.tsv  promotores y ventanas
out/sigma_general/<genoma>/treemm/promoters.seq     100 pb terminales
data/tf_candidates/<genoma>/tf_candidates.tsv       familia, DBD, contexto
data/regulondb/gt/tf_pwms.tsv                       PWMs (opcional)
data/regulatory/external/prodoric/pwms/<genoma>.tsv PWMs de la especie
        │
        ▼
out/motif_tf_assignment/<genoma>/motif_tf_assignment.tsv
out/motif_tf_assignment/<genoma>/summary.json
```

Evidencia:

1. **PWM exacta**: escaneo en ambas orientaciones, umbral nulo por barajado,
   cobertura, AUC y BH entre TF con PWM.
2. **PWM de familia** (opcional, `use_family_pwm=True`): si un TF no tiene PWM
   propia pero su familia DBD (LysR, LacI, TetR, …) sí tiene una PWM en la
   biblioteca, se usa como **prior débil**. La PWM no se presenta como
   específica: la fila queda `assigned_candidate_family` y el `evidence`
   incluye `pwm_transfer=family:<familia>` y el PWM donante.
3. **DBD/familia**: prior del inventario, nunca suficiente por sí solo.
4. **Contexto de operón** y co-ocurrencia con otros TF del mismo operón.

Si no hay evidencia suficiente, la clase queda `not_checked`; no se rellena con
un TF inventado.

## Contrato

```text
genome, motif_class, tf, score, evidence, claim_level, status
```

- `claim_level`: siempre `soft_assignment`.
- `status`: `assigned_candidate`, `assigned_candidate_family` o
  `not_checked`.
- `assigned_candidate`: PWM exacta del TF, con score ≥ 0.30.
- `assigned_candidate_family`: PWM de familia penalizada, score acotado a
  `≤ 0.29` para que nunca supere a una PWM exacta.
- Una fila por clase. `tf` y `score` quedan vacíos en `not_checked`.

Umbrales por defecto: `q ≤ 0.05`, `AUC ≥ 0.55`, `cobertura ≥ 0.10`, margen
`≥ 0.02` sobre el segundo TF y `score ≥ 0.30` (exacta). La rama familiar usa
los mismos umbrales estadísticos, pero su score se multiplica por
`family_penalty` (0.75) y se acota a 0.29; además exige `score ≥ 0.15`.

## Score

```text
exacta:  pwm = 0.50*auc + 0.20*cobertura + 0.10*especificidad
         score = pwm + 0.10*dbd + 0.07*operón + 0.03*coocurrencia

familia: pwm = (0.50*auc + 0.20*cobertura) * family_penalty
         score = min(pwm + 0.10*dbd + 0.07*operón + 0.03*coocurrencia, 0.29)
```

La rama familiar no usa especificidad: la PWM es compartida por toda la
familia. Si varias PWMs familiares o varios TF de la misma familia empatan, la
clase queda `not_checked` con el motivo explícito («familia ambigua»), salvo
que el contexto de operón distinga a un único TF.

## Opciones

| Opción | Defecto | Efecto |
|---|---|---|
| `use_family_pwm` | `True` | activa la transferencia por PWM de familia |
| `family_penalty` | `0.75` | castiga AUC/cobertura de la PWM familiar |
| `max_fdr`, `min_auc`, `min_coverage`, `min_margin` | 0.05 / 0.55 / 0.10 / 0.02 | umbrales estadísticos |
| `null_replicates`, `seed`, `window`, `min_class_size` | 2 / 17 / 100 / 5 | escaneo y tamaño mínimo |

## K-12 y B. subtilis (valores por defecto)

```text
                         K-12      B. subtilis
TF en inventario          297          316
biblioteca de PWMs        112          127
TF con PWM exacta          98           56
TF con PWM familiar        73          113
PWMs donantes de familia   51           50
pares TF×PWM familiar     464          426
assigned_candidate          2            1
assigned_candidate_family   0            0
not_checked                 3            4
```

K-12: `treemm:0 → malT` (AUC 0.630, cobertura 11/89 = 12.4 %, q 7.4e-4) y
`treemm:2 → mprA` (AUC 0.560, cobertura 72/434 = 16.6 %, q 1.4e-3).
B. subtilis: `treemm:3 → ccpN` (AUC 0.592, cobertura 79/784 = 10.1 %,
q 6.2e-12). En ambos genomas la rama familiar se evaluó pero **no asignó
ninguna clase**: sus PWMs no alcanzaron AUC/cobertura/FDR o quedaron ambiguas
(varias PWMs o varios TF de la misma familia). El `evidence` de las filas
`not_checked` conserva el mejor intento familiar. No es F1 ni una validación
biológica.

## Benchmark

**Estado:** `partial` · **Dataset:** fixtures sintéticos + K-12/B. subtilis ·
**Métrica:** cobertura de asignaciones suaves y trazabilidad de la evidencia ·
**Valor:** sin gold universal de asignación; no se reporta F1.

Las pruebas sintéticas cubren: PWM exacta, TF sin PWM pero con PWM familiar,
TF sin familia/PWM familiar, ambigüedad exacta, ambigüedad de familia y
desactivación con `use_family_pwm=False`. `selftest_fn()` verifica una
asignación exacta, una familiar y una clase sin señal sin tocar datos reales.

## API

```python
from modules.motif_tf_assignment import build, run_fn, selftest_fn, status_fn

result = build(data_root, out_root, "ecoli_k12")
result["rows"], result["summary"]
result["n_assigned"]          # exactas
result["n_assigned_family"]   # por familia
result["n_assigned_total"]
```

## Herramientas y bases de datos

Python 3.10, NumPy; TREEMM vía `sigma_general`; PWMs de RegulonDB y PRODORIC;
panel `tf_candidates` (HMMER/Pfam, DIAMOND/Swiss-Prot, RegulonDB/PRODORIC).
Ver [`CREDITOS.md`](../../CREDITOS.md).

## Límite

```text
clase de motivo ≠ TF nombrado
PWM que predice sitios ≠ unión demostrada
PWM de familia ≠ PWM específica del TF
contexto de operón ≠ regulación demostrada
```

No usa `regulon.json` documentado, GT ni `source=documented`. No ejecuta FIMO,
MEME, STREME ni HOMER.

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `motif_tf_assignment` |
| `name` | Asignación suave de motivos a TF |
| `version` | `0.2.0` |
| `scope` | `species` — solo especie activa (genoma/FASTA/proteínas). |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `motif_tf_assignment` |
| `experimental` | sí |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `de_novo_tfbs` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |
| `promoter_candidates` | `data/sigma/general/{genome}/promoter_candidates.tsv` | Candidatos promotor-primero (PWM o k-mer enriquecido). |
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `motif_tf_assignment` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `motif_tf_assignment`.
- **Carpeta de ejecución**: `out/motif_tf_assignment/<genoma>/` (o `out/motif_tf_assignment/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `motif_tf_assignment` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **TREEMM** (`SRC:treemm`) — motivos de entrada (decorador `@credit`) · [http://genome.jouy.inra.fr/~pnicolas/treemm/](http://genome.jouy.inra.fr/~pnicolas/treemm/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | TREEMM+PWM | TF assignment soft | K-12 1/5 assigned; no gold | `docs/MOTIF_TF_ASSIGNMENT.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **10 opciones**: `max_fdr`, `min_auc`, `min_coverage`, `min_margin`, `null_replicates`, `seed`, `window`, `min_class_size`, `use_family_pwm`, `family_penalty`.
- Botón de ejecución: «Asignar motivos a TF»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
