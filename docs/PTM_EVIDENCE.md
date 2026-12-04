# Evidencia de fosforilación en TFs (`ptm_evidence`)

> **Última modificación:** 2026-11-30
>
> **Módulo:** [`modules/ptm_evidence`](../modules/ptm_evidence/README.md)
> **Salida:** `out/ptm_evidence/<genoma>/ptm_evidence.tsv`
> **Nivel de afirmación:** `computational_prior`

## 1. Qué problema resuelve

Spo0A, AgrA y PhoP son factores de transcripción cuya actividad depende de
fosforilación en un aspartato (receptores de respuesta) o en una histidina
(quinasas sensoras). El proyecto ya detecta TFs candidatos, pero no tenía una
capa que separara:

- **dominio detectable** (REC/CheY/HisKA/HAMP/PAS/GAF);
- **residuo candidato** (Asp/His/Ser/Thr) dentro de un motivo;
- **quinasa y condición** de contexto.

Este módulo produce esa capa. **No demuestra fosforilación in vivo**, no mide
ocupancia y no asigna la Asp/His aceptora exacta. Su unidad de salida es un
*prior* para revisión.

## 2. Entradas

| Entrada | Ruta | Uso |
|---|---|---|
| Genes | `data/regulation/<genoma>/genes.tsv` | nombre, producto, orden |
| Proteínas | `data/regulation/<genoma>/proteins.faa` | secuencia |
| TFs candidatos | `data/tf_candidates/<genoma>/tf_candidates.tsv` | familia, dominio, contexto |
| Operones | `data/regulation/<genoma>/operon_genes.tsv` | quinasa en el mismo operón |
| Dominios | `data/regulatory/ptm/receiver_domains.tsv` | tabla curada de dominios |
| Panel HMM | `data/db/pfam/panel_domain_closure.hmm` | `Response_reg`, `HAMP`, `PAS_4`, `PAS_9`; opcional |
| GO local | `data/labels/go_*/<genoma>/…` | etiquetas de fosforilación; opcional |
| functional | `data/annotations_ab_initio/<genoma>/functional.tsv` | texto de evidencia; opcional |

**No hay red y no se descargan modelos.** Si faltan `hmmsearch` o el panel, el
módulo cae a motivos y anotación textual.

## 3. Tabla de dominios

`data/regulatory/ptm/receiver_domains.tsv` contiene solo dominios conocidos:

| `domain` | `family` | `residue` | `pfam` | Interpretación |
|---|---|---|---|---|
| `REC` | `response_regulator` | D | PF00072 | receptor de respuesta |
| `CheY` | `response_regulator` | D | PF00072 | receptor monocatenario |
| `HisKA` | `histidine_kinase` | H | PF00512 | DHp/HisKA, H-box |
| `HAMP` | `linker` | - | PF00672 | conector, sin aceptor |
| `PAS` | `sensor` | - | PF00989 | sensor, sin aceptor |
| `GAF` | `sensor` | - | PF01590 | sensor, sin aceptor |

Las filas HAMP/PAS/GAF se incluyen para arquitectura y contexto; no se usan
como aceptores de fosfato.

## 4. Método

1. **Selección de TFs.** Se evalúan filas con `tf_candidate=yes`, familia
   `response_regulator` o nombre con `~P`.
2. **Dominios por HMMER.** Si existen `hmmsearch` y el panel local, se buscan
   `Response_reg`, `HAMP`, `PAS_4` y `PAS_9` con `--cut_ga`.
3. **Respaldo por secuencia.** Sin HMMER, se aplica un patrón conservador de
   receptor de respuesta: parche ácido N-terminal, Asp en la ventana catalítica,
   Ser/Thr conservado y Lys; solo a TFs anotados como respuesta/`~P`.
4. **Motivos.** Se buscan `DxxD`, pares `DD/DE/ED` y H-box (`[LIVMF]…H[KR]`).
5. **Residuo candidato.** Se reporta la primera Asp del parche/motivo o, si no
   hay motivo, una Asp en la ventana del dominio. Es una **posición candidata**,
   no la asignación del sitio aceptor.
6. **Quinasa.** Se infiere, en este orden: mismo operón; nombres cognatos
   presentes en el genoma; prior de literatura; genes vecinos. Si no hay nada,
   `unknown`.
7. **Condición.** Priors para Spo0A/AgrA/PhoP y otros RR frecuentes; si no,
   producto/componente textual.
8. **Ser/Thr.** Solo se emiten si la anotación declara una quinasa Ser/Thr; no
   se infieren sitios S/T desde un dominio REC.

## 5. Salida

`out/ptm_evidence/<genoma>/`:

| Archivo | Contenido |
|---|---|
| `ptm_evidence.tsv` | todas las filas (`candidate` y `not_checked`) |
| `ptm_candidates.tsv` | solo `candidate` |
| `ptm_evidence_summary.json` | conteos, HMMER, benchmark y límites |

Columnas:

```text
genome  tf  protein_id  ptm_type  domain  residue  kinase  condition
evidence  claim_level  status  state
```

`state` se añade al final para hacer explícito el estado interno; las columnas
pedidas (`genome`…`status`) conservan su orden.

### Estados

| `status` | `state` | Significado |
|---|---|---|
| `candidate` | `phosphorylated_candidate` | dominio aceptor + residuo, o familia RR/`~P` sin dominio (`response_regulator_family`) |
| `not_checked` | `not_checked` | sin dominio/motivo evaluable o sin secuencia |

`not_checked` **no es un negativo**. `candidate` **no es fosforilado**.

### Ejemplo de fila

```text
subtilis  phoP  BSGatlas-gene-3411  phospho_aspartate  REC  D9
phoR (mismo operón)  limitación de Mg2+/fosfato
HMMER Response_reg score=112.4, i-Evalue=2.0e-34; par ácido DD 9-10;
residuo candidato; no se asigna el sitio aceptor exacto;
claim_level=computational_prior; no demuestra fosforilación in vivo
computational_prior  candidate  phosphorylated_candidate
```

## 6. Resultados K-12 y B. subtilis

Corrida local con panel HMMER y etiquetas GO; **no es validación biológica**:

| Genoma | TFs | `candidate` | `not_checked` | Hits HMMER | Tiempo |
|---|---:|---:|---:|---:|---:|
| *E. coli* K-12 | 298 | 30 | 268 | 29 | ~3–5 s |
| *B. subtilis* | 316 | 33 | 283 | 35 | ~3–5 s |

Distribución por dominio en la tabla:

| Genoma | REC | CheY | PAS (contexto) | Familia RR | `none` |
|---|---:|---:|---:|---:|---:|
| K-12 | 30 | 0 | 0 | 0 | 268 |
| B. subtilis | 30 | 1 | 2 | 2 | 281 |

`Familia RR` son TFs `response_regulator`/`~P` sin dominio detectable: se
reportan como `candidate` de familia (`domain=response_regulator_family`,
`residue=unknown`), no como un dominio encontrado.

Ejemplos:

| Genoma | TF | Dominio | Residuo | Quinasa | Condición |
|---|---|---|---|---|---|
| B. subtilis | Spo0A | REC | D10 | KinA/… (prior) | esporulación |
| B. subtilis | PhoP | REC | D9 | PhoR (mismo operón) | limitación de Mg2+/fosfato |
| B. subtilis | DctR | REC | D13 | DctS (mismo operón) | unknown |
| B. subtilis | ComA | REC | D8 | ComP (mismo operón) | competencia |
| B. subtilis | DegU | REC | D10 | DegS (mismo operón) | competencia/proteasas |
| K-12 | PhoP | REC | D8 | PhoQ (mismo operón) | limitación de Mg2+/fosfato |
| K-12 | PhoB | REC | D10 | PhoR (mismo operón) | limitación de fosfato |
| K-12 | NarL | REC | D13 | NarX (mismo operón) | nitrato/nitrito |
| K-12 | OmpR | REC | D11 | EnvZ (mismo operón) | osmolaridad |
| K-12 | ArcA | REC | D11 | ArcB (prior de contexto) | redox |

En estas corridas no se detectó ningún TF con HisKA; el soporte H-box está
implementado, pero no se fuerza un candidato de histidina sin dominio/contexto.

## 7. Benchmark: `partial/no_gold`

- **Estado:** `partial`.
- **Gold:** `no_gold`.
- No existe un gold de fosforilación in vivo para estos TFs en el proyecto.
- K-12 y *B. subtilis* son **referencia parcial de anotación**, no gold.
- No se reporta F1, accuracy, precision, recall ni AUC.
- Los conteos dependen de las tablas locales y del panel; sirven para
  reproducibilidad, no para afirmar precisión biológica.

## 8. Límites

- No demuestra fosforilación in vivo, ocupancia ni estequiometría.
- No asigna la Asp/His aceptora exacta.
- La quinasa puede ser un prior de literatura; no se verifica.
- Un dominio REC no demuestra unión a ADN ni regulación.
- `not_checked` no es un negativo.
- HMMER solo lee modelos locales; no se descargan Pfam ni estructuras.
- Las etiquetas GO y `functional.tsv` son evidencia indirecta.
- No se modificaron otros módulos, `webapp`, `docs` existentes, créditos ni
  datos preexistentes.

## 9. Reproducir

```bash
cd dna_poc
python -m pytest tests/test_ptm_evidence.py -q

python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext

mod = get("ptm_evidence")
for genome in ("ecoli_k12", "subtilis"):
    ctx = RunContext(data_root=Path("data"), out_root=Path("out"),
                     config=mod.config({}))
    result = mod.run(ctx, genome)
    print(genome, result.ok, result.metrics)
PY
```

## 10. Herramientas y créditos

| Recurso | Uso | Licencia |
|---|---|---|
| Python estándar | TSV/JSON, reglas, subprocess | PSF-2.0 |
| HMMER 3.x (`hmmsearch`) | panel local opcional | BSD-3-Clause |
| Pfam (panel local) | `Response_reg`, `HAMP`, `PAS` | CC0 |
| Gene Ontology local | etiquetas de fosforilación | CC BY 4.0 |
| UniProt/Swiss-Prot | texto precalculado | CC BY 4.0 |

Créditos completos: [`CREDITOS.md`](../CREDITOS.md). No se modificó.
