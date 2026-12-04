# Corrección de los ciclos regulatorios incompletos

> **Fecha:** 2026-11-29
> **Módulo:** [`regulatory_cycles`](../modules/regulatory_cycles/README.md)
> **Código:** [`graph.py`](../modules/regulatory_cycles/graph.py) y
> [`module.py`](../modules/regulatory_cycles/module.py)
> **Pruebas:** [`tests/test_regulatory_cycles.py`](../tests/test_regulatory_cycles.py)

## Problema

La salida de K-12 publicaba **5 ciclos incompletos** con una reacción
equivocada para el efector:

| TF | Reacción usada | Por qué era incorrecta |
|---|---|---|
| AraC | `2.7.1.16` ribulokinasa | consume ribulosa; la arabinosa entra por transporte |
| CRP | `2.4.2.8` HPRT | produce hipoxantina/PRPP; cAMP lo produce CyaA `4.6.1.1` |
| TrpR | `4.1.3.27` antranilato sintasa | produce antranilato; triptófano lo produce `4.2.1.20` |

Además, el detector exigía que la enzima del **operón diana** produjera el
efector. Eso es demasiado restrictivo: el productor puede estar en otro gen
del genoma o el efector puede entrar por transporte.

## Cambios

1. **`reaction → metabolite` desde Rhea participants**
   - `rhea_participants.tsv`: se leen `substrates` y `products` con
     `DIRECTION_TYPE`, `CHEBI_ID` y `TRANSPORT`.
   - Se elige una dirección por maestro (`UN > LR > RL > BI`).
   - Solo los **productos** generan `reaction_metabolite`. Los sustratos se
     conservan para demostrar consumo y explicar por qué la reacción no
     produce el efector.
   - `rhea2ec.tsv`, `rhea2uniprot_sprot.tsv` y `chebiId_name.tsv` traducen
     Rhea ↔ EC ↔ accesión UniProt ↔ nombre ChEBI.

2. **Fuente global de metabolito**
   - Se indexan todos los genes del genoma con EC/Rhea, no solo los genes del
     operón diana.
   - `graph.metabolite_producers` guarda productor, reacción, EC/Rhea y si es
     transporte o metabolismo.
   - `graph.reaction_products`/`reaction_substrates` permiten construir el
     faltante exacto: `productos=...`, `sustratos=...`,
     `productor global=...`.

3. **Transporte/importe**
   - Se leen `data/metabolism/transport*.tsv`,
     `transport_t1/ref/chebi_transport_rhea.tsv`,
     `transport_t1/ref/rhea2acc_transport.tsv` y las filas
     `effector_type=condition/import`.
   - Si hay evidencia, se agrega `environment → metabolite`
     (`transport_metabolite`).
   - Si no hay tabla o no cubre el metabolito, el estado es `not_checked`; no
     se inventa un transportador.
   - Las reacciones Rhea con `TRANSPORT=true` se registran como transporte
     local y no como biosíntesis.

4. **Tipos de ciclo**
   - `feedback_metabolic`
   - `feedback_regulatory` (ciclo solo regulatorio)
   - `sensing_transport`
   - `sensing_environment`
   - `redox_sensing`
   - `incomplete`
   - `feedback_negative`/`feedback_positive` dejan de usarse como tipo; el
     signo queda en `sign_product`.

5. **Faltantes exactos**
   - `cycle_missing` incluye `reaction->metabolite` con productos, sustratos,
     si consume el efector, productor global y estado de transporte.
   - Añade `global_source` cuando el productor está fuera del operón,
     `transporte` cuando el efector entra desde `environment`, y
     `environment->condition` para sensado ambiental.

6. **Sin `CASES` ni GT como entrada**
   - No se agregó ninguna lista de casos.
   - RegulonDB GT sigue siendo solo un benchmark opcional (`benchmark_gt`).

## Evidencia Rhea de los casos

| Reacción | Rhea | Productos | Sustratos |
|---|---|---|---|
| `2.7.1.16` ribulokinasa | 17601/22072 | H(+), ADP, D-ribulose 5-phosphate | D-ribulose, ATP |
| `2.4.2.8` HPRT | 17973/25424 | hypoxanthine, PRPP, guanine | diphosphate, IMP, GMP |
| `4.1.3.27` antranilato sintasa | 21732 | anthranilate, pyruvate, L-glutamate, H(+) | chorismate, L-glutamine |
| `4.2.1.20` triptófano sintasa | 10532 | L-tryptophan, H2O, D-glyceraldehyde 3-phosphate | L-serine, IGP |
| `4.6.1.1` adenilato ciclasa | 15389 | 3',5'-cyclic AMP, diphosphate | ATP |
| `7.5.2.12` transportador arabinosa | 30007 | L-arabinose (transporte) | L-arabinose (transporte) |

`trpA`/`trpB` están anotadas como `4.1.2.8`/`4.2.1.122`, pero sus accesiones
UniProt (`C4ZTV3`, `A7ZL79`) mapean a Rhea 10532 → `4.2.1.20`. El módulo usa
esa evidencia sin modificar `genes.tsv`.

## K-12 antes/después

Antes (`out/regulatory_cycles/ecoli_k12/summary.json`):

| Métrica | Antes | Después |
|---|---:|---:|
| `n_rows` | 5 | 4 |
| `n_incomplete` | 5 | 1 |
| `n_feedback_metabolic` | 0 | 1 |
| `n_sensing_transport` | 0 | 1 |
| `n_sensing_environment` | 0 | 0 |
| `n_redox_sensing` | 0 | 1 |
| `n_feedback_negative` / `positive` | 0 / 0 | 0 / 0 |
| `n_missing` | 5 | 9 |
| nodos / aristas | 8099 / 6126 | 9647 / 10221 |
| `reaction` nodes | 980 | 1561 |
| `gene_reaction` | 1455 | 2337 |
| `reaction_metabolite` | 44 | 3219 |
| `transport_metabolite` | 0 | 44 |
| productores globales (metabolitos) | no calculado | 918 |

Los conteos "después" se obtuvieron con `build(...)` leyendo `data/` y `out/`
del proyecto, **sin sobrescribir** `out/regulatory_cycles/`. No se modificaron
resultados existentes.

### Caso por caso

**AraC / 2.7.1.16.** La reacción no produce arabinosa: Rhea 17601/22072 dan
`D-ribulose 5-phosphate`, `ADP`, `H(+)` y consumen `D-ribulose`/`ATP`. La
arabinosa entra por `araFGH` (7.5.2.12, Rhea 30007) y `araE` (RHEA:28951). El
ciclo queda `sensing_transport`; `cycle_missing` lista productos, sustratos,
transportadores y `otros_genes_operon` (`araA` 5.3.1.4 consume arabinosa;
`araD` 5.1.3.4 no la produce). No se inventa una biosíntesis de arabinosa.

**CRP / 2.4.2.8.** Las dos filas de efector (`cAMP`, `cyclic-AMP`) se fusionan
por normalización. HPRT produce `hypoxanthine` y
`5-phospho-alpha-D-ribose 1-diphosphate` (Rhea 17973/25424), no cAMP. El
productor global es `cyaA` (`4.6.1.1`, Rhea 15389), pero `cyaA` no está en el
operón `hpt`. El ciclo queda `incomplete` con
`global_source:cyaA (4.6.1.1) ... fuera del operón hpt`; no se conecta
artificialmente `hpt` con `cyaA`.

**TrpR / 4.1.3.27.** Las dos filas de triptófano se fusionan. La antranilato
sintasa produce `anthranilate`, `pyruvate`, `L-glutamate`, `H(+)`, no
triptófano. `trpA`/`trpB` llegan por accesión a Rhea 10532 → `4.2.1.20`, que
produce `L-tryptophan`; el ciclo cierra como `feedback_metabolic` con
`enzyme=4.2.1.20`. El consenso de efectores sigue en conflicto de signo
(`L-tryptophan -` vs `Tryptophan +`), así que `status=incomplete` y el
faltante es `conflicto:metabolite_tf:...`; no se fuerza el signo.

**FNR / oxígeno (nuevo, no era uno de los 5).** Se publica como
`redox_sensing` con `environment->condition` faltante. No se inventa una
arista gen→condición ni un transportador.

## Pruebas

```bash
python -m pytest tests/test_regulatory_cycles.py -q
python -m modules --selftest regulatory_cycles
python -m modules --describe regulatory_cycles
```

Cobertura añadida:

- fixture Rhea sintético con AraC/CRP/TrpR/FNR;
- `2.7.1.16` consume ribulosa y no produce arabinosa;
- `2.4.2.8` no produce cAMP y `cyaA`/`4.6.1.1` aparece como productor global;
- `trpA` llega a `4.2.1.20` por accesión y cierra `feedback_metabolic`;
- alias `cAMP`/`cyclic-AMP` y `Tryptophan`/`L-tryptophan`;
- transporte presente vs. ausente (`not_checked`, sin arista inventada);
- `redox_sensing`/`sensing_environment` no se etiquetan como
  `feedback_negative`;
- no hay `CASES` ni GT como entrada.

## Límites que se mantienen

- Un ciclo topológico no es un lazo demostrado.
- La tabla global `chebi_transport_rhea.tsv` no es específica de K-12; se marca
  `transport_reaction_only` y no sustituye una validación de importe.
- El conflicto de signo de TrpR viene del consenso de efectores; el módulo no
  elige un lado.
- Un productor global fuera del operón diana no cierra el lazo.
- La normalización de metabolitos no distingue estereoisómeros `L-`/`D-` para
  la identidad del nodo; la etiqueta/evidencia conserva la forma original.

## Archivos tocados

- `modules/regulatory_cycles/graph.py`
- `modules/regulatory_cycles/module.py`
- `modules/regulatory_cycles/README.md`
- `tests/test_regulatory_cycles.py`
- `docs/REGULATORY_CYCLES_FIXES.md` (nuevo)

No se modificaron otros módulos, webapp, docs existentes, créditos ni datos.
No se hizo commit.

---

_Última modificación: 2026-11-29._
