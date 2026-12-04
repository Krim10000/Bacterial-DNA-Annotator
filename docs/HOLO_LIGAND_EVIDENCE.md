# Evidencia de ligando holo (`holo_ligand_evidence`)

> **Última modificación:** 2026-11-30
> **Fase:** estructura · **Estado:** implementado con benchmark `partial` /
> `no_gold`
> **Módulo:** [`holo_ligand_evidence`](../modules/holo_ligand_evidence/README.md)
> **Salida:** `out/holo_ligand_evidence/<genoma>/holo_ligand_evidence.tsv` y
> `summary.json`

## 1. Objetivo

Extraer, de estructuras **holo locales** (`PDB`/`mmCIF`), los ligandos
`HETATM` que están en contacto con un factor de transcripción del genoma
activo. El módulo responde una pregunta acotada:

> ¿qué residuo HETATM está a menos de una distancia de contacto de las cadenas
> proteicas de este TF en una estructura que ya está en disco?

No responde:

- ¿el TF une ese ligando in vivo?
- ¿cuál es la afinidad o el `Kd`?
- ¿el ligando es funcional, fisiológico o relevante?
- ¿qué ligando debería unir un TF sin estructura?

Tampoco hace docking, no pliega, no ejecuta AlphaFill/P2Rank/fpocket/BioMetAll
y no consulta la red. La salida es una **observación estructural con
procedencia**, no una predicción de unión.

## 2. Arquitectura

```text
data/tf_candidates/<genoma>/tf_candidates.tsv
        │  protein_id, gene, tf_candidate
data/regulation/<genoma>/genes.tsv
        │  protein_id/gene_id → acc (UniProt)
data/structures/**/*.pdb|.cif
        │  ATOM/HETATM, DBREF/_struct_ref, HETNAM/_chem_comp
data/structures/pdb_contacts/                 (si existe)
data/structures/*_tf_candidate_structures.tsv (opcional)
data/reference/ligand_names.tsv               (opcional, code,name,chebi)
out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv (opcional)
        │
        ▼
modules/holo_ligand_evidence
        │  parseo → mapeo estructura↔TF → clasificación HETATM →
        │  contacto mínimo → filas holo/no_ligand/not_checked
        ├─ out/holo_ligand_evidence/<genoma>/holo_ligand_evidence.tsv
        └─ out/holo_ligand_evidence/<genoma>/summary.json
```

`build()` es una función pura de lectura: no crea directorios ni escribe. Solo
`run_fn()` publica los dos artefactos bajo `out/`.

## 3. Contrato de salida

13 columnas exactas, en este orden:

```text
genome
tf
protein_id
pdb_id
ligand_code
ligand_name
chain
residue_count
contact_distance
source
evidence
claim_level
status
```

| Columna | Tipo | Regla |
|---|---|---|
| `genome` | texto | genoma solicitado |
| `tf` | texto | `gene`/`gene_name`; si falta, `protein_id` |
| `protein_id` | texto | identificador de proteína de `tf_candidates`/`genes` |
| `pdb_id` | texto | `HEADER`/`_entry.id` o nombre del archivo local |
| `ligand_code` | texto | código HETATM (`NPF`, `IPT`, `145`, `ZN`); vacío en estados sin ligando |
| `ligand_name` | texto | `ligand_names.tsv` > `HETNAM` > `_chem_comp.name`; fallback al código |
| `chain` | texto | cadena del HETATM |
| `residue_count` | entero | copias del código en esa cadena |
| `contact_distance` | decimal | distancia mínima en Å con dos decimales; vacío sin contacto |
| `source` | texto | origen (`local_pdb`, `local_mmcif`, `pdb_contacts`, `afdb`, `sigma_local`); `;tf_ligand_evidence` si consolida |
| `evidence` | texto | detalle verificable + límites explícitos |
| `claim_level` | texto | `holo_structure` en `holo_ligand`/`no_ligand`; vacío en `not_checked` |
| `status` | enum | `holo_ligand`, `no_ligand`, `not_checked` |

`evidence` incluye, cuando aplica:

```text
HETATM <code> (<name>); ruta=<...>; cadena=<...>; residuos=<n>;
contacto_min=<d> A; atomo_proteico=<RES chain seq atom>;
atomo_ligando=<atom>; tipo=ion|additive|water; mapeo=dbref|filename|structure_table;
uniprot=<acc>; chebi=<...>; <nota de consolidación>;
no demuestra afinidad, union funcional ni Kd.
```

No hay columna de afinidad, energía, score, docking ni `Kd` porque el módulo no
los calcula.

## 4. Estados

### 4.1 `holo_ligand`

Se cumple todo:

1. la estructura se mapeó a un TF del genoma;
2. hay átomos proteicos en las cadenas del TF;
3. al menos un `HETATM` incluido tiene un átomo pesado a
   `<= contact_cutoff` de un átomo proteico.

Una fila por `(TF, estructura, ligand_code, cadena)`. Si el mismo código
aparece en varias cadenas, se emiten filas separadas porque la cadena es parte
del contrato. `residue_count` cuenta todas las copias incluidas de ese código
en esa cadena; `contact_distance` es el mínimo entre las copias en contacto.

### 4.2 `no_ligand`

Se comprobó al menos una estructura del TF y no hay ningún `HETATM` incluido en
contacto. Motivos que aparecen en `evidence`:

- `sin HETATM`: la estructura no tiene HETATM;
- `solo agua/iones/aditivos excluidos`: todo lo que había se filtró;
- `HETATM fuera de contacto (min X Å)`: hay HETATM incluido pero lejos;
- `sin atomos proteicos para las cadenas del TF`: no se pudo medir.

Se emite **una fila por TF** con una estructura representativa en `pdb_id`
(ordenada) y todas las estructuras comprobadas listadas en `evidence`. No
demuestra ausencia in vivo.

### 4.3 `not_checked`

No hay estructura local utilizable para ese TF:

- el genoma no tiene estructuras;
- las estructuras existen pero no mapean a ese TF;
- la estructura mapeada no tiene átomos proteicos en las cadenas del TF.

Se emite una fila por TF con `pdb_id`, `ligand_code`, `chain`,
`contact_distance` y `claim_level` vacíos. **No es `no_data`**: la ausencia de
archivos locales no es una ausencia demostrada. `no_data` no existe en este
módulo.

## 5. Mapeo estructura ↔ TF

La accesión del TF se resuelve así:

1. columnas de `tf_candidates.tsv`: `acc`, `accession`, `uniprot`,
   `uniprot_acc`, `uniprot_accession`, `uniprot_id`, `swissprot`, `sp_acc`;
2. si falta, `genes.tsv`: `gene_id`/`protein_id` → `acc`;
3. si tampoco hay, se usa `protein_id` como identificador de búsqueda.

La estructura se atribuye al TF por:

| Fuente | Cómo | Cadenas |
|---|---|---|
| `DBREF` | `UNP`/`GB` + accesión + cadena | la cadena declarada |
| `DBREF1`/`DBREF2` | accesiones largas partidas | la cadena de `DBREF2` |
| `_struct_ref` | `db_code`, `pdbx_db_accession`, `pdbx_strand_id` | cadenas declaradas |
| `_struct_ref_seq` | `pdbx_db_accession`, `pdbx_strand_id` | fallback |
| nombre | `<acc>.<ext>`, `<protein_id>.<ext>` | todas las cadenas proteicas |
| tabla | `*_tf_candidate_structures.tsv` | todas o `chain` de la tabla |

Reglas:

- Si `DBREF` mapea la cadena A al TF1 y la B al TF2, cada TF se evalúa **solo
  con su cadena**. Un ligando cerca de A no se atribuye a TF2.
- Si el mapeo es por nombre o tabla sin cadena, se usan todas las cadenas
  proteicas.
- Una estructura de otro genoma se escanea, pero solo se atribuye si su
  accesión/proteína coincide con un TF del genoma activo. Si no, cuenta como
  `unassigned`.
- No se infiere genoma desde la ruta ni desde el organismo del `HEADER`.
- Una estructura puede mapear a varios TF (complejo); se evalúa por separado.

## 6. Filtros de HETATM

### 6.1 Clasificación

`classify_ligand(code, atoms, name)` devuelve:

| Clase | Regla | Default |
|---|---|---|
| `water` | `HOH`, `WAT`, `DOD`, `SOL`, `H2O`, nombre con «water» | excluido |
| `ion` | código en `COMMON_IONS`; metal monoatómico; metal pesado; organometálico pequeño; nombre con metal o «ion» | excluido |
| `additive` | código en `ADDITIVES` (`GOL`, `EDO`, `PEG`, `MPD`, `DMS`, `TRS`, `MES`, `SO4`, …) | excluido |
| `ligand` | el resto | incluido |

Los aminoácidos estándar y modificados (`MSE`, `SEC`, `PYL`, `SEP`, `TPO`,
`PTR`, …) se consideran proteína aunque vengan como `HETATM`; no se proponen
como ligando.

### 6.2 Agua, iones y metales

`exclude_water`, `exclude_ions` y `exclude_additives` son verdaderos por
defecto. Un metal monoatómico (`ZN`, `FE`, `MN`, …) o un organometálico pequeño
(`EMC`, etilmercurio) se clasifica como `ion` para **no confundirlo con un
ligando orgánico**. Si el usuario decide incluirlo (`exclude_ions=false` o
`keep_codes="ZN"`), la fila existe pero `evidence` dice `tipo=ion` y el resumen
lo cuenta en `metals_included`.

No se infiere el estado redox, la esfera de coordinación ni la presencia
celular del metal.

### 6.3 `keep_codes`

Lista de códigos separados por coma o espacio que se conservan aunque su clase
esté excluida. Es una decisión explícita del usuario; no cambia la
clasificación ni el `evidence`.

## 7. Contacto

- Átomos proteicos: `ATOM`/`HETATM` con `res_name` en aminoácidos estándar o
  modificados, de las cadenas del TF.
- Átomos de ligando: `HETATM` del grupo, sin hidrógenos/deuterios.
- Distancia: mínima euclídea entre cualquier par de átomos pesados.
- Umbral: `contact_cutoff` (4.0 Å por defecto). No es un criterio de unión
  química; un contacto de 4 Å puede ser van der Waals, puente de hidrógeno,
  coordinación o empaquetamiento.
- `contact_distance` se escribe con dos decimales; `evidence` identifica el
  átomo proteico y el átomo del ligando más cercanos.
- Si un HETATM incluido está fuera del umbral, se cuenta en
  `summary.ligands.out_of_contact` y no se propone.
- El cálculo usa NumPy si está disponible y, si no, un doble bucle en Python.
  No hay dependencia dura de NumPy.

## 8. Evidencia previa y consolidación

`out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` es opcional. Si existe y
declara `holo_structure` para el mismo TF y código/nombre:

- la fila local se conserva (tiene `pdb_id` y distancia propios);
- `source` pasa a `<origen>;tf_ligand_evidence`;
- `evidence` agrega «holo previo en out/tf_ligand_evidence: fila consolidada
  sin duplicar»;
- el resumen cuenta `prior.matched_local`.

Si la evidencia previa declara un código que la estructura local no reproduce,
el resumen lo lista en `prior.only_prior` y, si el TF queda `no_ligand`, el
`evidence` lo menciona como «holo previo no reproducido localmente». No se
crea una fila `holo_ligand` solo a partir de la evidencia previa: este módulo
no sustituye la lectura local.

## 9. `summary.json`

Campos principales:

```text
module, version, genome, status, contract
n_rows, n_tfs
by_status           filas por estado
tfs_by_status       TF por estado
tf_with_structure, tf_checked, tf_with_unusable_structure
inputs              rutas/estado de tf_candidates, genes, structure_tables,
                    structures_dir, pdb_contacts, ligand_names, prior_evidence
structures          discovered, scanned, with_target, with_ligand,
                    unassigned, errors, no_protein, by_source, by_format,
                    examples_unassigned, examples_errors
ligands             holo_rows, unique_tf_ligand, codes, excluded,
                    included, out_of_contact, metals_included
prior               rows, matched_local, only_prior
benchmark           status=partial, gold=false, no_gold=true, metric, note
warnings, limits
```

`status` global:

| Valor | Cuándo |
|---|---|
| `empty` | no hay TF utilizables |
| `not_checked` | ningún TF tiene estructura utilizable |
| `partial` | hay estructuras sin mapear/errores o TF `not_checked` |
| `ok` | todos los TF se comprobaron |

El `benchmark` es `partial`/`no_gold`: no existe un gold universal de unión
TF–ligando in vivo y el módulo no lo inventa.

## 10. Parseo PDB y mmCIF

### PDB

- Solo el primer modelo (`MODEL`/`ENDMDL`).
- `ATOM` y `HETATM`; se descartan hidrógenos, deuterios y ocupancia 0.
- `DBREF`, `DBREF1`, `DBREF2` para accesiones y cadenas.
- `HETNAM` para nombres (incluye líneas de continuación).
- `HEADER` para el `pdb_id`; fallback al nombre del archivo.
- Columnas PDB estándar; si falta el elemento, se infiere desde el nombre del
  átomo y el residuo.
- Se admite `.pdb`, `.ent`, `.pdb.gz`, `.ent.gz`.

### mmCIF

- Tokenizador propio: comillas, comentarios y bloques `;` multilínea.
- `_atom_site`: `group_PDB`, `type_symbol`, `auth/label_atom_id`,
  `auth/label_comp_id`, `auth/label_asym_id`, `auth/label_seq_id`,
  `Cartn_x/y/z`, `pdbx_PDB_model_num`, altloc.
- `_struct_ref` y `_struct_ref_seq`: `db_code`, `pdbx_db_accession`,
  `pdbx_strand_id`.
- `_chem_comp` y `_pdbx_entity_nonpoly`: nombres.
- `_entry.id`/`data_*` para el `pdb_id`.
- Solo el primer modelo.
- Se admite `.cif`, `.mmcif`, `.cif.gz`, `.mmcif.gz`.

Un archivo sin átomos no es un error fatal: genera una estructura vacía, cuenta
como `unassigned` o `no_protein` y el resumen lo reporta.

## 11. Ejemplo K-12 (2026-11-30)

Ejecución:

```python
from modules.holo_ligand_evidence.module import build
result = build("data", "ecoli_k12", "out")
```

Resultado con valores predeterminados:

| Métrica | Valor |
|---|---|
| filas | 318 |
| TF | 298 |
| `holo_ligand` | 21 filas · 1 TF (`lacI`) |
| `no_ligand` | 9 TF (`araC`, `crp`, `fnr`, `fur`, `lexA`, `rpoD`, `rpoS`, `trpR`, `zur`) |
| `not_checked` | 288 TF |
| estructuras descubiertas/leídas | 617 (35 `pdb_contacts`, 582 `afdb`) |
| estructuras mapeadas a TF de K-12 | 25 · 10 TF |
| estructuras con ligando | 7 |
| estructuras sin mapeo | 592 |
| TF ↔ ligando únicos | 3 |
| filas por código | `IPT` 10, `NPF` 8, `145` 3 |
| agua excluida | 849 residuos |
| iones/metales excluidos | 21 residuos (p. ej. Zn de `zur`; `EMC` de `lacI`) |
| aditivos excluidos | 0 |
| estado | `partial` |

Estructuras con ligando de `lacI`: `1EFA` (NPF, cadenas A/B/C), `1JWL` (NPF,
A/B/C), `2PAF` (NPF, A/B), `1LBH` (IPT, A/B/C/D), `1TLF` (IPT, A/B/C/D),
`2P9H` (IPT, A/B) y `2PE5` (145, A/B/C). `1TLF` también contiene `EMC`
(etilmercurio), que se excluye como ion. `zur` (`4MTD`, `4MTE`) solo tiene Zn,
por lo que queda `no_ligand`; no se interpreta el Zn como ligando orgánico.

Lectura: en K-12 la cobertura estructural local es mínima. Solo `lacI` tiene
ligandos HETATM en contacto en las estructuras disponibles; 9 TF con estructura
quedan `no_ligand`; 288 TF no tienen estructura local mapeada y quedan
`not_checked`. No se declara ausencia de ligando para ellos.

## 12. Pruebas

```bash
python3 -m pytest tests/test_holo_ligand_evidence.py -q
```

31 pruebas sintéticas, sin red, con PDB/mmCIF en `tmp_path`:

- contrato exacto y estados;
- `holo_ligand`, `no_ligand` y `not_checked`;
- agua, iones y aditivos;
- organometálicos (`EMC`) clasificados como metal;
- `contact_cutoff` y `out_of_contact`;
- múltiples copias y `residue_count`;
- cadenas específicas por `DBREF`;
- mapeo por nombre, tabla y mmCIF;
- consolidación de evidencia previa;
- `tf_only`, nombres/ChEBI;
- determinismo;
- `build()` no escribe y `run_fn()` escribe el contrato;
- registro del módulo y autoprueba.

## 13. Límites y honestidad

1. **Contacto ≠ unión.** La distancia mínima no mide afinidad, energía libre,
   `Kd`, estequiometría ni función.
2. **Holo local ≠ holo fisiológico.** Una estructura puede ser un complejo
   cristalográfico con un ligando de cristalización, un inhibidor sintético o
   un artefacto.
3. **AlphaFold/ESMFold no son experimentales.** Los modelos AFDB no tienen
   HETATM biológicos; solo aportan cobertura de “estructura sin ligando”.
4. **Agua/iones/aditivos.** Se excluyen por defecto; un metal puede ser
   fisiológico o de cristalización y el módulo no lo decide.
5. **Mapeo.** Sin `DBREF`/`_struct_ref`, nombre compatible ni tabla, la
   estructura queda `unassigned`; no se adivina el TF.
6. **Cobertura.** Un genoma sin estructuras produce `not_checked`; no es una
   ausencia de ligando.
7. **Sin red.** No se descargan PDB, AlphaFold ni anotaciones.
8. **Sin docking.** No se generan poses, no se calculan scores y no se
   trasplantan ligandos.

## 14. Créditos

- Estructuras y metadatos: RCSB PDB / wwPDB, PDBe.
- Modelos predictivos: AlphaFold DB.
- Accesiones: UniProt.
- Nombres químicos opcionales: ChEBI.
- Cálculo vectorial opcional: NumPy (BSD-3-Clause).

Ver [`CREDITOS.md`](../CREDITOS.md) para licencias y restricciones. El módulo
solo lee `data/` y no redistribuye estructuras.

## 15. Documentación relacionada

- [README del módulo](../modules/holo_ligand_evidence/README.md)
- [Evidencia de ligando TF](TF_LIGAND_EVIDENCE.md)
- [Catálogo de estructuras](STRUCTURE_CATALOG.md)
- [Arquitectura](ARCHITECTURE.md)
- [Créditos](../CREDITOS.md)
