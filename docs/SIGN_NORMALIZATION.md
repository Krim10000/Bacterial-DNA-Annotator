# Normalización de signos regulatorios

> **Última modificación:** 2026-11-30
> **Módulo:** [`sign_normalization`](../modules/sign_normalization/README.md)
> **Código:** [`module.py`](../modules/sign_normalization/module.py)
> **Pruebas:** [`tests/test_sign_normalization.py`](../tests/test_sign_normalization.py)
> **Antecedente:** [`SIGN_SEMANTICS.md`](SIGN_SEMANTICS.md) (no se modifica).

## 1. Resumen

`sign_target` y `sign_effector` son dos relaciones distintas:

```text
sign_target:    TF -> operón       + activa   - reprime
sign_effector:  efector -> TF      + activa   - inhibe
```

El proyecto venía usando una sola columna `sign` para ambas. Eso produce
falsos conflictos (TrpR con `L-tryptophan -` y `Tryptophan +`) y ciclos con el
signo equivocado. Este módulo:

1. separa las semánticas;
2. normaliza alias de TF y efector;
3. usa `regulation=...` solo como regulación del **target**, nunca como signo
   del efector;
4. reutiliza `active_conformation` cuando la fuente dice explícitamente que el
   complejo TF-efector es la forma que une ADN;
5. acepta un `functional_prior` opcional y un prior mínimo revisable;
6. conserva `conflict=yes` si dos semánticas comparables discrepan;
7. deja `unknown`/`partial` cuando no hay evidencia suficiente.

El resultado es `normalized_prior`/`soft`: una normalización trazable, no un
lazo demostrado.

## 2. El contrato de salida

`out/sign_normalization/<genoma>/tf_sign_normalization.tsv` tiene 12 columnas:

```text
genome, tf, effector, sign_target, sign_effector, cycle_sign,
sign_semantics, sources, conflict, evidence, claim_level, status
```

`sign_semantics` es un texto fijo que declara la convención de cada fila:

```text
sign_target=TF->operon(+activates,-represses);
sign_effector=effector->TF(+activates,-inhibits);
cycle_sign=sign_target*sign_effector;
source_sign=regulation(rejected as target semantics)
```

`summary.json` agrega conteos, entradas, opciones, reglas, límites, benchmark y
advertencias. Las rutas y el contrato son parte de la API.

## 3. Flujo

```text
regulon.json ────────────────┐
effector_consensus ──────────┤
functional_prior (opcional) ─┼─> normalizar TF/efector
tf_ligand_evidence (opcional)┘   separar semánticas
CheBI (alias)                    resolver o conflictuar
                                      │
                                      ▼
                        tf_sign_normalization.tsv + summary.json
```

No hay red. No se lee `CASES`. No se usa RegulonDB GT como entrada. No se
escriben otros directorios.

## 4. Reglas de decisión

### 4.1 `sign_target`

- Se agrega de `regulon.json` por TF y por arista TF→operón.
- `bend` u otros signos no regulatorios se ignoran (`ignored` en la evidencia).
- `+` y `-` en el mismo TF ⇒ `unknown` + `conflict=yes`. No se vota.
- Si el regulón no da signo, se puede tomar `sign_target` del
  `functional_prior` como prior blando. La fila queda `soft` y la evidencia
  dice `target_source=soft_prior`; no se inventa un operón.

### 4.2 `sign_effector`

Solo se acepta evidencia con semántica efector→TF:

| Evidencia | Interpretación | Signo |
|---|---|---|
| `active_conformation=... TF-efector ...` con `DNA-binding`/`repressor`/`activator`/`dual regulator` | el complejo es la forma activa | `+` |
| `active_conformation=...` con `inactive`/`non-DNA-binding`/`apo` | el complejo no es activo | `-` |
| `functional_prior.sign_effector` explícito | prior funcional revisable | `+`/`-` |
| `mechanism=corepressor` + rol represor; `coactivator` + rol activador | mecanismo declarado | `+` |
| `mechanism=inhibitor`; `inducer` + rol represor | mecanismo declarado | `-` |
| `regulation=repressed/activated` | efecto sobre el **target** | **no se usa** |
| `tf_ligand_evidence` | ligando compatible | **no se usa como signo** |

Si no hay ninguna evidencia de efector→TF, `sign_effector=unknown`. Si dos
evidencias de efector→TF discrepan, `unknown` + `conflict=yes`.

### 4.3 `cycle_sign`

```text
cycle_sign = sign_target * sign_effector
```

Solo si ambos signos están resueltos y `conflict=no`. En cualquier otro caso,
`unknown`. Es el signo del lazo, no una prueba de que el lazo exista.

### 4.4 `status` y `claim_level`

| `status` | Significado |
|---|---|
| `normalized` | ambos signos resueltos, sin conflicto |
| `partial` | falta `sign_target` o `sign_effector` |
| `conflict` | contradicción entre semánticas comparables |
| `no_effector` | el TF aparece en el regulón pero no tiene efector |
| `binding_only` | solo hay un ligando compatible; no hay signo |

| `claim_level` | Significado |
|---|---|
| `normalized_prior` | ambos signos resueltos, `sign_target` desde el regulón y `sign_effector` sostenido por fuente explícita (no solo prior builtin) |
| `soft` | parcial, conflicto, `no_effector`, `binding_only`, o algún signo depende de un prior blando |

## 5. Alias

La comparación se hace sobre una clave compacta (minúsculas y alfanuméricos)
después de aplicar alias explícitos y, si existe, la tabla ChEBI local.

| Grafías | Canónico |
|---|---|
| `Tryptophan`, `L-tryptophan`, `L-Trp` | `L-tryptophan` |
| `cAMP`, `cyclic-AMP`, `3',5'-cyclic AMP` | `3',5'-cyclic AMP` |

Los alias se resuelven **antes** de comparar signos. Por eso TrpR no genera un
conflicto artificial entre `L-tryptophan -` y `Tryptophan +`: son el mismo
metabolito.

La tabla es conservadora. No se fuerza `Arabinose` → `L-arabinose` ni
`D-arabinose` → `L-arabinose`: ChEBI distingue esos nombres. Si dos grafías no
están inequívocamente unidas, quedan como filas separadas y la limitación se
declara.

## 6. `regulation=repressed` no es `sign_effector`

Este es el punto central. En `effector_consensus`, el `sign` puede venir de:

- `regulation=repressed/activated` de PRODORIC: efecto sobre el target;
- `active_conformation` de RegulonDB: forma activa del TF;
- una combinación de fuentes.

El módulo no copia ese signo. Lo conserva en `evidence` como
`semantics=target_regulation(rejected)` y cuenta cuántas filas lo tenían en
`summary.n_rejected_regulation_signs`.

Ejemplo real de K-12:

```text
araC + Arabinose: regulation=repressed (PRODORIC)
                  sign_effector = +  (prior funcional; arabinosa activa AraC)
```

Si se hubiera copiado `regulation=repressed`, AraC habría quedado con
`sign_effector=-` y el ciclo con el signo opuesto.

## 7. `active_conformation` y prior funcional

`active_conformation` se usa cuando la fuente nombra el complejo TF-efector y
lo describe como la forma que une ADN. Por ejemplo:

```text
DNA-binding transcriptional repressor TrpR-L-tryptophan
CRP-cyclic-AMP DNA-binding transcriptional dual regulator
```

En ambos casos el efector estabiliza la forma activa ⇒ `sign_effector=+`.

El `functional_prior` externo puede aportar `sign_effector` explícito. Además,
el módulo incluye un prior mínimo revisable:

```text
TrpR + L-tryptophan -> sign_effector = +   (correpresor de un represor)
AraC + Arabinose    -> sign_effector = +   (coactivador de un activador)
```

Ese prior está en `BUILTIN_FUNCTIONAL_PRIORS`, se documenta con
`source=UniProt/GO` y se puede desactivar con `use_builtin_prior=false`. Sin
él, AraC queda `unknown` si no hay otra evidencia; TrpR conserva `+` por
`active_conformation`. No es un `CASE` por genoma ni una conclusión forzada.

## 8. Conflictos

`conflict=yes` solo cuando hay contradicción entre semánticas comparables:

- `sign_target` con `+` y `-` para el mismo TF;
- dos `sign_effector` explícitos distintos;
- rol `activator`/`repressor` que choca con `sign_target`.

Un `conflict=yes` de `effector_consensus` por alias o por `regulation` del
target **no se hereda**: se cuenta en `summary.n_consensus_conflict_rows` y se
conserva en `evidence`. Heredarlo sería comparar signos de distinta semántica,
justo lo que el módulo evita.

## 9. Ejemplos canónicos

### TrpR

```text
TrpR reprime trpLEDCBA                         sign_target = -
L-tryptophan es correpresor de TrpR            sign_effector = +
lazo: triptófano alto -> más represión -> menos biosíntesis   cycle_sign = -
```

En K-12: `sources=effector_consensus;functional_prior;regulon`,
`claim_level=normalized_prior`, `status=normalized`, `conflict=no`.
`active_conformation` y el prior coinciden en `+`.

### AraC

```text
AraC activa araBAD en presencia de arabinosa   sign_target = +
arabinosa activa a AraC                        sign_effector = +
cycle_sign = +
```

En K-12: `sources=effector_consensus;functional_prior;regulon;tf_ligand_evidence`,
`claim_level=soft` (el `+` depende del prior builtin), `status=normalized`,
`conflict=no`. El `regulation=repressed` de PRODORIC queda rechazado en
`evidence`.

### CRP

```text
CRP activa operones catabólicos                sign_target = +
cAMP activa a CRP                              sign_effector = +
cycle_sign = +
```

`cAMP` y `cyclic-AMP` se unifican. La forma activa
`CRP-cyclic-AMP DNA-binding transcriptional dual regulator` sostiene el `+`.

### FNR

```text
FNR activa genes anaerobios                    sign_target = +
O2 inhibe a FNR                                sign_effector = - (si hay evidencia)
```

En K-12 actual, `Oxygen` tiene `regulation=repressed` pero no hay
`active_conformation` que nombre el complejo ni `functional_prior` con
`sign_effector`. El módulo no copia el `-`: deja `sign_effector=unknown`,
`status=partial`. Preferimos un faltante declarado a un signo forzado.

## 10. Resultados K-12 (2026-11-30)

Ejecución sobre `out/` del proyecto, con el `functional_prior` opcional
presente:

| Métrica | Valor |
|---|---:|
| TF | 104 |
| Filas (TF × efector) | 158 |
| `status=normalized` | 8 |
| `status=partial` | 148 |
| `status=conflict` | 0 |
| `status=no_effector` | 2 |
| `claim_level=normalized_prior` | 3 |
| `claim_level=soft` | 155 |
| `sign_target` `+` / `-` / `unknown` | 8 / 12 / 138 |
| `sign_effector` `+` / `-` / `unknown` | 31 / 2 / 125 |
| `cycle_sign` `+` / `-` / `unknown` | 5 / 3 / 150 |
| `sign_target` solo desde prior blando | 12 |
| Conflictos de `effector_consensus` conservados como evidencia | 69 |
| `sign` de `regulation` rechazados | 86 |
| Alias fusionados (transformaciones únicas) | 3 |

Sin el `functional_prior` opcional, el mismo código produce 134 filas, 93 TF,
3 `normalized` (TrpR, AraC, CRP), 128 `partial`, 3 `no_effector` y 0
`conflict`. Es la degradación esperada: no se inventan filas que la fuente no
publicó.

Filas `normalized` con el prior presente:

| TF | Efector | `sign_target` | `sign_effector` | `cycle_sign` | `claim_level` |
|---|---|---|---|---|---|
| AraC | Arabinose | + | + | + | soft |
| CRP | 3',5'-cyclic AMP | + | + | + | normalized_prior |
| LacI | lactose | - | - | + | normalized_prior |
| malI | maltose | - | - | + | soft |
| nikR | Ni2+ | - | + | - | soft |
| TrpR | L-tryptophan | - | + | - | normalized_prior |
| zntR | Zn2+ | + | + | + | soft |
| zur | Zn2+ | - | + | - | soft |

Las filas `soft` tienen ambos signos, pero `sign_target` viene de un prior
blando (`malI`, `nikR`, `zntR`, `zur`) o `sign_effector` viene del prior mínimo
(`AraC`). No se presentan como `normalized_prior`.

La ausencia de `conflict` en K-12 no significa que no haya desacuerdos: hay 69
filas donde `effector_consensus` marcó conflicto por alias o por `regulation`
del target. El módulo los conserva en `evidence` y los cuenta aparte, sin
reutilizar una semántica distinta.

## 11. Pruebas

```bash
python -m pytest tests/test_sign_normalization.py -q
```

12 pruebas sintéticas, sin red y sin leer `data/`/`out/` reales:

- contrato del módulo y columnas;
- TrpR, AraC, CRP y FNR;
- alias `Tryptophan`/`L-tryptophan` y `cAMP`/`cyclic-AMP`;
- `regulation=repressed` no reutilizado;
- prior builtin desactivado ⇒ AraC `unknown`;
- `sign_target` mixto ⇒ conflicto;
- `sign_effector` en desacuerdo ⇒ conflicto;
- choque de rol ⇒ ciclo `unknown`;
- TF sin efector y toggle `include_no_effector`;
- `functional_prior` externo y mecanismo;
- ligando solo-unión (`binding_only`);
- genoma inválido y ausencia total de entradas.

## 12. Benchmark

**Estado:** `partial` · **Gold:** `no_gold` · **Métrica:** cobertura, signos
resueltos y conflictos; **no F1**.

No hay un gold universal de semántica del signo. Las fuentes no comparten
convención y una misma palabra (`repressed`) puede referirse al target o al
efector. El módulo reporta cuánto pudo resolver y cuánto dejó como faltante o
conflicto. Un `normalized_prior` no es un lazo validado
experimentalmente.

## 13. Limitaciones

- No crea evidencia de unión, metabolismo ni regulación.
- `sign_target` se agrega por TF; un regulador dual puede necesitar una fila
  por operón (no implementado).
- El prior mínimo solo cubre TrpR y AraC.
- La tabla de alias es conservadora; sinonimias no inequívocas quedan
  separadas.
- `binding_only` no implica afinidad, unión in vivo ni dirección.
- Los conteos K-12 dependen del estado de `out/` y del `functional_prior`
  opcional; se documentan para trazabilidad, no como gold.

## 14. Créditos

Este módulo usa datos ya publicados por el proyecto y no descarga ni
redistribuye bases. Créditos completos:
[`CREDITOS.md`](../CREDITOS.md).

| Recurso | Uso | Licencia / crédito |
|---|---|---|
| **RegulonDB** | `regulon.json` y parte de `effector_consensus` | académico, no comercial · [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **PRODORIC** | efectores y `regulation` | académico, no comercial · [PRODORIC](https://www.prodoric.de/) · [Münch et al. 2003](https://doi.org/10.1093/nar/gkg037) |
| **ChEBI** | nombres canónicos | CC BY 4.0 · [ChEBI](https://www.ebi.ac.uk/chebi/) |
| **UniProt / GO** | prior funcional mínimo | CC BY 4.0 · [UniProt](https://www.uniprot.org/) · [GO](https://geneontology.org/) |
| **Python estándar** | implementación | PSF · [python.org](https://www.python.org/) |

No se modificaron `CREDITOS.md`, `DATA_NOTICE.md`,
`THIRD_PARTY_LICENSES.md`, `webapp/` ni otros módulos.

## 15. Reproducir

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("sign_normalization")
ctx = RunContext(
    data_root=Path("data"),
    out_root=Path("out"),
    config=mod.defaults(),
)
result = mod.run(ctx, "ecoli_k12")
print(result.ok, result.metrics)
```

Salidas:

```text
out/sign_normalization/ecoli_k12/tf_sign_normalization.tsv
out/sign_normalization/ecoli_k12/summary.json
```
