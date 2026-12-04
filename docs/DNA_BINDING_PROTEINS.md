# `dna_binding_proteins`: clasificación de proteínas de unión al ADN

> **Última modificación:** 2026-11-30
> **Módulo:** `modules/dna_binding_proteins/`
> **Salida:** `out/dna_binding_proteins/<genoma>/dna_binding_proteins.tsv`
> **Estado:** experimental, `claim_level=functional_prior`,
> `status=candidate`, benchmark `partial/no_gold`.

## 1. Propósito

La anotación bacteriana suele reducir «proteína de unión al ADN» a factores de
transcripción (TF) y factores sigma. Sin embargo, una fracción importante del
proteoma bacteriano interactúa con el ADN por otras vías: NAPs del nucleoide,
subunidades de RNA polimerasa, ADN polimerasas y ligasas, proteínas de unión a
ADN monocatenario, recombinasas/integrasas/transposasas, enzimas de reparación,
helicasas/topoisomerasas, sistemas de restricción-modificación, nucleasas y
otras proteínas de unión inespecífica.

Este módulo produce un inventario clasificado y conservador para un genoma,
con evidencia explícita y sin confundir «anotación textual» con «unión
demostrada». Es un **prior funcional**, no una validación.

## 2. Relación con TF y sigma

- `TF` se lee de `tf_candidates.tsv` y **solo** se acepta si hay evidencia de
  DBD.
- `sigma` se lee de `sigma_factors.tsv`; si la tabla falta, se acepta una
  anotación textual explícita de «sigma factor».
- `NAP` tiene prioridad sobre `TF` para H-NS/Fis/IHF/HU/StpA/Lsr2, que no son
  factores de transcripción clásicos.
- Un TF con `tf_candidate=yes` pero sin `hmm_dbd`, sin `diamond_tf=yes` y sin
  familia TF específica **no** se clasifica como TF. Si su producto declara
  «DNA-binding», puede caer en `nuclease_other_DNA_binding`; si no, en
  `unknown`.

## 3. Taxonomía de clases

| `class` | `subclass` típicas | Fuente de evidencia | Nota |
|---|---|---|---|
| `TF` | `HTH`, `winged_helix`, `LysR`, `LysR_substrate`, `LacI`, `TetR`, `response_regulator`, `GntR`, `MarR`, `DBD_unresolved` | `tf_candidates.tsv` | exige DBD; la familia específica gana sobre el HMM |
| `sigma` | `sigma70`, `sigma54`, `sigmaE`, `flagellar` | `sigma_factors.tsv` o texto | no se mezcla con TF |
| `NAP` | `H-NS`, `Fis`, `IHF`, `HU`, `StpA`, `Lsr2`, `other_nucleoid` | producto/función | no modela ocupación |
| `RNAP_subunit` | `alpha`, `beta`, `beta_prime`, `omega` | producto | sigma se resuelve antes |
| `DNA_polymerase` | `DNA_polymerase_I`, `DNA_polymerase_II`, `DNA_polymerase_III`, `DNA_polymerase_IV`, `DNA_polymerase_V` | producto/función/GO | no confundir con RNA polimerasa |
| `DNA_ligase` | `DNA_ligase`, `DNA_ligase_NAD`, `DNA_ligase_ATP` | producto/función/GO | `RNA ligase` no entra |
| `ssDNA_binding` | `SSB`, `ssDNA_binding` | producto/función/GO | unión a ADN monocatenario |
| `recombinase_integrase_transposase` | `transposase`, `integrase`, `recombinase`, `resolvase`, `invertase`, `excisionase` | producto/función | incluye elementos móviles |
| `DNA_repair` | `RecA`, `LexA`, `UvrA/B/C`, `MutS/L/H`, `photolyase`, `Holliday_junction` | producto/función/GO | RecA incluido |
| `helicase_topoisomerase_gyrase` | `DNA_helicase`, `DNA_gyrase`, `topoisomerase_I/III/IV` | producto/función | excluye RNA helicasas |
| `restriction_modification_methyltransferase` | `restriction_endonuclease`, `DNA_methyltransferase`, `restriction_modification` | producto/función | exige contexto DNA/restricción |
| `nuclease_other_DNA_binding` | `DNA_endonuclease`, `DNA_exonuclease`, `HNH_nuclease`, `other_DNA_binding`, `HTH_DNA_binding` | producto/función/GO | nucleasas DNA y unión inespecífica |
| `unknown` | `unresolved` | — | ambigüedad o falta de evidencia |

Las clases son estables y se usan como claves en el resumen JSON. Las
etiquetas en español viven en `CLASS_LABELS`.

### 3.1 Subclases TF

`subclass` de un TF se deriva en este orden:

1. `tf_family` específica (`LysR_substrate`, `LacI`, `TetR`,
   `response_regulator`, `GntR`, `MarR`, …): se conserva;
2. si la familia es genérica, se normaliza `hmm_dbd`:
   - `HTH_*` → `HTH`;
   - `wHTH`/`WHTH`/winged helix → `winged_helix`;
   - `LysR_*` → `LysR`; `LacI` → `LacI`; `TetR_*` → `TetR`;
3. si solo hay `diamond_tf=yes` sin dominio ni familia → `DBD_unresolved`.

Un HTH detectado solo por texto no crea un TF; la clase TF sigue exigiendo
DBD en `tf_candidates.tsv`.

## 4. Orden de decisión

El clasificador aplica reglas en este orden; la primera que dispara gana:

1. **Sigma**: tabla dedicada; si no, texto explícito de sigma factor.
2. **Anti-sigma / inhibidor**: se evita clasificar un regulador o inhibidor
   como si fuera el factor/enzima diana.
3. **Proteína que une la diana** (`X-binding protein`): no es la diana.
4. **NAP/nucleoide**: factores concretos con contexto de ADN/nucleoide; otros
   «nucleoid-associated» van a `other_nucleoid`.
5. **RNAP subunidad**: «RNA polymerase subunit», sin sigma.
6. **ADN polimerasa**: «DNA polymerase»/«DNA-directed DNA polymerase»;
   subclase I–V, sin confundir con RNA polimerasa.
7. **ADN ligasa**: «DNA ligase»; subclase NAD/ATP; `RNA ligase` no entra.
8. **ssDNA**: «single-stranded DNA-binding», «ssDNA-binding», SSB o
   GO:0003697; se resuelve antes de reparación.
9. **Reparación del ADN**: familias RecA/LexA/Uvr/Mut, reparación,
   recombinación, Holliday junction, fotoliasa.
10. **Recombinasas/integrasas/transposasas**.
11. **Helicasas/topoisomerasas/girasas** con contexto DNA; se excluyen RNA
    helicasas.
12. **Restricción-modificación/metiltransferasas** con contexto DNA o
    restricción; se excluyen metiltransferasas de rRNA/tRNA.
13. **Nucleasas DNA**; se excluyen ribonucleasas y nucleasas sin sustrato
    declarado.
14. **TF** con DBD declarado.
15. **GO local** específico (polimerasa, ligasa, ssDNA, reparación,
    helicasa, recombinasa, RM, nucleasa, unión al ADN).
16. **Otra unión al ADN** declarada en el texto («DNA-binding protein»,
    «HTH domain»).
17. **`unknown`**.

Este orden resuelve solapamientos frecuentes:

- `recA` es reparación, no recombinasa genérica.
- `gyrA` es girasa, no «DNA-binding» genérico.
- `hsdR` es restricción-modificación, no nucleasa genérica.
- `hns` es NAP, no TF, aunque `tf_candidates` lo marque como candidato.
- `ligA` es `DNA_ligase`, no reparación genérica; `ssb` es `ssDNA_binding`.
- `dnaE`/`polA` son `DNA_polymerase`, no `unknown` ni RNAP.
- `cnu` («H-NS- and StpA-binding protein») no es NAP: es una proteína que une
  NAPs.
- `recX` («RecA inhibitor») y `yacG` («DNA gyrase inhibitor») no son la enzima
  diana; «DNA polymerase III subunit beta-binding protein» no es la
  polimerasa.

## 5. Regla de DBD para TF

Evidencia aceptada:

1. `hmm_dbd` no vacío;
2. `diamond_tf=yes`;
3. `tf_family` específica (no `other`, `antitoxin`, `sensor_kinase`,
   `architectural`, `sigma`, `sigma_regulator`).

No se acepta:

- `tf_candidate=yes` solo;
- `architecture=tf_like` solo;
- `tf_family=other` sin dominio;
- un HTH móvil (`non_tf_mobile`, `HTH_Tnp_*`) sin homología TF fuerte.

La razón es evitar que una predicción externa (DeepTFactor/PredicTF) o una
arquitectura «tf_like» se conviertan en TF sin dominio de unión al ADN.

Una vez aceptado el TF, `subclass` prioriza `tf_family` cuando es específica
(`LysR_substrate`, `LacI`, `TetR`, `response_regulator`, …). Si la familia es
genérica, se normaliza `hmm_dbd`: `HTH_*` → `HTH`, `wHTH`/winged helix →
`winged_helix`, `LysR_*` → `LysR`, `LacI` → `LacI`, `TetR_*` → `TetR`. Sin
dominio ni familia, pero con `diamond_tf=yes`, la subclase es
`DBD_unresolved`.

## 6. «No usar solo nombres»

El nombre del gen se usa para unir tablas (`protein_id`/`gene`), nunca como
única evidencia. Las reglas leen:

- `product` de `genes.tsv`;
- `component_evidence`/`tf_family`/`hmm_dbd` de `tf_candidates.tsv`;
- `product`/`evidence` de `sigma_factors.tsv`;
- `product`/`function` de `functional.tsv`;
- `go_id`/`go_name` de GO local.

Ejemplo de control: un gen llamado `recA` con producto
`hypothetical protein` y sin GO/dominio queda en `unknown`. El test
`test_gene_name_alone_is_not_evidence` lo verifica con dos genes `recA`
sintéticos.

Tampoco se usa el nombre de un archivo PDB ni su `TITLE` para asignar una
estructura a un gen. `data/structures/pdb_contacts` se trata como dataset
global: si existe, se marca `structure_contact=available` con alcance
`dataset_level_no_gene_mapping`. No hay identidad proteína–estructura en las
tablas de entrada, así que no se inventa ese mapeo.

## 7. Entradas

### 7.1 `genes.tsv` (obligatoria)

`data/regulation/<genoma>/genes.tsv`

Columnas usadas: `gene_id` (proteína), `locus_tag`, `gene_name`, `product`.
Es el universo de salida: una fila por proteína.

### 7.2 `tf_candidates.tsv` (opcional)

`data/tf_candidates/<genoma>/tf_candidates.tsv` o
`out/tf_candidates/<genoma>/tf_candidates.tsv`.

Columnas usadas: `protein_id`, `gene`, `tf_candidate`, `tf_family`,
`architecture`, `hmm_dbd`, `diamond_tf`, `component_evidence`, `confidence`.
Se prefiere `out/` si existe.

### 7.3 `sigma_factors.tsv` (opcional)

`data/sigma/<genoma>/sigma_factors.tsv`

Columnas usadas: `gene_id`, `gene_name`, `product`, `sigma_type`,
`sigma_class`, `status`, `confidence`, `evidence`.

### 7.4 `functional.tsv` (opcional)

`data/annotations_ab_initio/<genoma>/functional.tsv`

Se aceptan dos formatos:

- con cabecera: `protein_id`/`gene_id`/`gene`/`product`/`function`/
  `description`/`stitle`;
- DIAMOND m8 sin cabecera: `query`, `target`, ..., `stitle` (la última
  columna se usa como descripción).

Si existe `protein_paths.tsv` junto a `functional.tsv`, se usa para mapear
`protein_id` → `gene`/`product`. La homología sola baja la confianza a `low`.

### 7.5 GO local (opcional)

`data/labels/go_mf_cc/<genoma>/gene_go.tsv`, `go_bp` o `go_cc`.

Columnas usadas: `gene_id`, `gene_name`, `go_id`, `go_name`.
No se descarga GO: solo se lee lo que ya está en `data/`.

### 7.6 `pdb_contacts` (opcional, solo presencia)

`data/structures/pdb_contacts/`

Se comprueba que exista el directorio. **No** se lee el contenido, no se
parsean cabeceras `TITLE`/`COMPND` y no se intenta asignar una estructura a
un gen o proteína. Si el dataset
existe, cada fila recibe:

```text
structure_contact=available; structure_scope=dataset_level_no_gene_mapping
```

Eso indica disponibilidad de dataset, no contacto de esa proteína. Por la
misma razón, la disponibilidad estructural no cuenta como canal de confianza.

## 8. Salidas

### 8.1 `dna_binding_proteins.tsv`

Una fila por proteína:

```text
genome	gene	protein_id	class	subclass	evidence	confidence	claim_level	status
```

- `evidence`: `clave=valor` separados por `; `, con las fuentes y la regla.
  Ejemplos:
  - `source=genes.tsv; product=DNA-binding protein H-NS;
    nap_factor=H-NS; rule=NAP_function_text; channels=text`
  - `source=genes.tsv; product=HTH domain protein; tf_candidate=yes;
    dbd=HTH_18; diamond_tf=yes; tf_family=other; tf_subclass=HTH;
    rule=DBD_present_in_tf_candidates; channels=text+domain`
  - `source=genes.tsv; product=DNA polymerase III subunit alpha;
    rule=DNA_polymerase_text; channels=text;
    structure_contact=available; structure_scope=dataset_level_no_gene_mapping`
  - `source=genes.tsv; go=GO:0006281; go_name=dna repair; channels=go`
- `confidence`: `high`/`medium`/`low` por canales (ver §9).
- `claim_level`: siempre `functional_prior`.
- `status`: siempre `candidate`.

### 8.2 `dna_binding_proteins_summary.json`

Incluye:

- `proteins_total`, `rows_written`, `classified`, `unknown`;
- `by_class` (todas las clases, incluidas las de conteo 0);
- `by_confidence`;
- `inputs` (rutas y presencia, incluido `pdb_contacts`);
- `structure_contact` (`available`/`absent`) y `structure_scope`;
- `classes` (etiquetas);
- `claim_level`, `status`;
- `benchmark` (`no_gold`, `partial_reference`, `gold=false`);
- `limits`.

## 9. Confianza por canales

La confianza se calcula con canales independientes, no con una única regla
textual:

| Canal | Cuenta como fuerte | Evidencia |
|---|---|---|
| `text` | sí | producto específico (no «hypothetical/uncharacterized») |
| `domain` | sí | DBD/familia TF en `tf_candidates.tsv` o tabla sigma |
| `structure` | sí, solo con identidad | contacto proteína–estructura declarado por el llamador |
| `go` | no (débil) | término GO local que coincide con una regla |

| Canales fuertes | Confianza |
|---|---|
| 0 | `low` (incluye GO solo y `unknown`) |
| 1 | `medium` |
| ≥2 | `high` |

La confianza es en la **clasificación**, no en la función biológica. Un
`high` sigue siendo `functional_prior`. `structure_contact=available` a nivel
de dataset no es un canal: sin identidad proteína–estructura no se puede
atribuir un contacto.

## 10. Benchmark `partial/no_gold`

No existe un gold completo de unión al ADN para todas las clases en estos
genomas. Por eso:

- el estado es `no_gold`;
- K-12/RegulonDB/DBTBS son `partial_reference`, no gold;
- no se calculan F1, accuracy, precision, recall ni AUC;
- los tests son sintéticos y verifican el contrato, no la biología.

### Ejemplo K-12 (descriptivo, no validación)

Ejecución local sobre `data/regulation/ecoli_k12/genes.tsv`:

| Métrica | Valor |
|---|---|
| proteínas | 4 534 |
| clasificadas | 507 |
| `unknown` | 4 027 |
| `TF` | 261 |
| `sigma` | 8 |
| `NAP` | 12 |
| `RNAP_subunit` | 4 |
| `DNA_polymerase` | 14 |
| `DNA_ligase` | 2 |
| `ssDNA_binding` | 3 |
| `recombinase_integrase_transposase` | 43 |
| `DNA_repair` | 22 |
| `helicase_topoisomerase_gyrase` | 14 |
| `restriction_modification_methyltransferase` | 10 |
| `nuclease_other_DNA_binding` | 114 |

Confianza: `high=274`, `medium=231`, `low=4 029`. El dataset
`data/structures/pdb_contacts` está presente, por lo que todas las filas
llevan la marca de disponibilidad estructural con alcance de dataset.

Controles observados:

- `hns`, `fis`, `ihfA/B`, `hupA/B`, `stpA` → NAP;
- `recA`, `lexA`, `uvrA/B/C`, `mutS/L/H` → `DNA_repair`;
- `ligA` → `DNA_ligase`; `ssb` → `ssDNA_binding`;
- `dnaE`, `polA` y otras ADN polimerasas → `DNA_polymerase`;
- `rpoA/B/C/Z` → `RNAP_subunit`; `rpoD/S/N/E/H`, `fliA` → `sigma`;
- TF con `hmm_dbd` HTH → subclase `HTH`; LacI/TetR/LysR/response_regulator
  normalizados;
- `gyrA/B`, `topA/B`, `parC/E` → helicasa/topoisomerasa/girasa;
- `dam`, `dcm`, `hsdM/R` → restricción-modificación/metiltransferasa;
- `cnu`, `recX`, `yacG`, `sbmC` → `unknown` (no son la proteína diana).

Estos conteos dependen de las tablas locales y no son una evaluación
supervisada.

## 11. API

```python
from modules.dna_binding_proteins import (
    CLASSES,
    FIELDS,
    MODULE,
    build_records,
    classify_protein,
    classify_records,
    load_functional,
    load_go,
    run_fn,
    selftest_fn,
    status_fn,
)
from modules.dna_binding_proteins.module import detect_structure_contacts
```

`classify_protein` es pura:

```python
from modules.dna_binding_proteins import classify_protein

result = classify_protein(
    gene="hns",
    product="DNA-binding protein H-NS",
)
assert result["class"] == "NAP"
assert result["subclass"] == "H-NS"
assert result["claim_level"] == "functional_prior"
assert result["status"] == "candidate"
assert "channels=text" in result["evidence"]
```

Para ADN polimerasa, ligasa y ssDNA:

```python
assert classify_protein(
    product="DNA polymerase III subunit alpha")["class"] == "DNA_polymerase"
assert classify_protein(
    product="NAD-dependent DNA ligase LigA")["class"] == "DNA_ligase"
assert classify_protein(
    product="single-stranded DNA-binding protein")["class"] == "ssDNA_binding"
```

La marca estructural es opt-in y de alcance de dataset:

```python
result = classify_protein(
    product="DNA polymerase III subunit alpha",
    structure_available=True,
)
assert "structure_contact=available" in result["evidence"]
assert "structure_scope=dataset_level_no_gene_mapping" in result["evidence"]
```

`run_fn` escribe las salidas:

```python
from pathlib import Path
from modules import get
from modules.base import RunContext

module = get("dna_binding_proteins")
ctx = RunContext(Path("data"), Path("out"), module.config({}))
result = module.run(ctx, "ecoli_k12")
```

## 12. Integración y no interferencia

- Solo lee tablas de `data/` y, si existe, `out/tf_candidates/`.
- Comprueba la presencia de `data/structures/pdb_contacts` (junto con
  `structure_catalog`), pero no lo modifica, no lee los PDB y no lo mapea a
  genes.
- No modifica `tf_candidates`, `sigma`, `dna_architectural`, `protein_class`,
  webapp, docs existentes, créditos ni datos.
- No crea aristas regulatorias ni modelos de ocupación.
- No usa red ni binarios externos.

## 13. Herramientas y créditos

- **Python estándar**: `csv`, `json`, `re`, `pathlib`, `collections`.
- **GO local** y **UniProt/Swiss-Prot** precalculados: evidencia opcional, no
  se descargan.
- **PDB local** (`data/structures/pdb_contacts`): solo se comprueba presencia;
  no se lee, no se descarga y no se mapea a genes.
- **RegulonDB/DBTBS**: referencia parcial declarada, no usada para puntuar.
- Créditos completos: [`CREDITOS.md`](../CREDITOS.md). No se modificaron.

## 14. Límites

- Un prior funcional no es una anotación validada.
- Un DBD no demuestra unión in vivo ni diana.
- GO y `functional.tsv` son homología/evidencia indirecta; por eso no suben
  la confianza por sí solos.
- `structure_contact=available` es disponibilidad de dataset; no demuestra
  contacto, no identifica la proteína y no se mapea a genes.
- La clasificación textual puede no resolver productos genéricos; `unknown`
  es preferible a forzar una clase.
- Sin gold no hay métricas supervisadas.
