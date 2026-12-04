# Evidencia de ligando holo (`holo_ligand_evidence`)

> **Última modificación:** 2026-11-30
> **Tipo:** módulo GUI · **Orden:** 47 · **Categoría:** estructura
> **Alcance:** `scope=catalog_species`, `modes=(species,)`
> **Fuente de verdad del comportamiento:** [`module.py`](module.py) y
> [`docs/HOLO_LIGAND_EVIDENCE.md`](../../docs/HOLO_LIGAND_EVIDENCE.md).

## Qué hace

Lee estructuras **holo locales** (`PDB` o `mmCIF`) y extrae los residuos
`HETATM` que están en contacto con las cadenas proteicas de un factor de
transcripción del genoma activo. Es una capa de **observación estructural
local**:

- no hace docking;
- no pliega ni ejecuta AlphaFold/ESMFold;
- no ejecuta P2Rank, fpocket, BioMetAll, AlphaFill ni LMetalSite;
- no consulta la red;
- no escribe en `data/`.

Un `HETATM` a menos de `contact_cutoff` ángstroms de la proteína es un
**contacto geométrico**. No es una afinidad, no es una unión funcional y no es
un `Kd`. El módulo nunca afirma esas cosas.

```text
data/tf_candidates/<genoma>/tf_candidates.tsv   proteína/TF
data/regulation/<genoma>/genes.tsv              protein_id ↔ accesión
data/structures/**/*.pdb|.cif                   estructuras locales
data/structures/pdb_contacts/                   caché holo (si existe)
data/structures/*_tf_candidate_structures.tsv   mapeo declarado (opcional)
data/reference/ligand_names.tsv                 code,name,chebi (opcional)
out/tf_ligand_evidence/<genoma>/...             evidencia holo previa (opcional)
        │
        ▼
modules/holo_ligand_evidence
        │
        ├─ out/holo_ligand_evidence/<genoma>/holo_ligand_evidence.tsv
        └─ out/holo_ligand_evidence/<genoma>/summary.json
```

## Entradas

| Entrada | Ruta | Obligatoria | Uso |
|---|---|---|---|
| Candidatos TF | `data/tf_candidates/<genoma>/tf_candidates.tsv` | sí | lista de TF, `protein_id` y/o accesión |
| Genes | `data/regulation/<genoma>/genes.tsv` | no | resuelve `protein_id ↔ acc` y `gene_name` |
| Estructuras | `data/structures/**/*.pdb`, `.cif`, `.mmcif` (también `.gz`) | sí para tener cobertura | átomos `ATOM`/`HETATM` |
| Caché holo | `data/structures/pdb_contacts/` | no | se añade aunque `structures_dir` sea otra |
| Tablas de mapeo | `data/structures/*_tf_candidate_structures.tsv` | no | `genome, protein_id, accession, structure` |
| Nombres | `data/reference/ligand_names.tsv` (`code,name,chebi`) | no | nombre/ChEBI del ligando |
| Evidencia previa | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | no | consolida filas `holo_structure` sin duplicar |

`structures_dir` es configurable (por defecto `structures`, relativo a
`data/`). Las estructuras de otros genomas que aparezcan bajo la carpeta se
escanean pero solo se atribuyen a un TF si su accesión/proteína coincide; si no,
cuentan como `unassigned` en el resumen.

## Contrato de salida

Exactamente 13 columnas, en este orden:

```text
genome, tf, protein_id, pdb_id, ligand_code, ligand_name, chain,
residue_count, contact_distance, source, evidence, claim_level, status
```

| Campo | Semántica |
|---|---|
| `genome` | genoma consultado |
| `tf` | nombre del TF (`gene`/`gene_name`); si falta, `protein_id` |
| `protein_id` | proteína local de `tf_candidates`/`genes` |
| `pdb_id` | identificador local: `HEADER`/`_entry.id` o nombre del archivo |
| `ligand_code` | código HETATM (`NPF`, `IPT`, `ZN`); vacío en `no_ligand`/`not_checked` |
| `ligand_name` | `ligand_names.tsv` > `HETNAM` > `_chem_comp.name`; si falta, el código |
| `chain` | cadena del residuo HETATM (no la cadena proteica) |
| `residue_count` | copias de ese código en esa cadena |
| `contact_distance` | distancia mínima ligando↔proteína en ángstroms (`%.2f`) |
| `source` | `local_pdb`, `local_mmcif`, `pdb_contacts`, `afdb`, `sigma_local`; `;tf_ligand_evidence` si consolida una fila previa |
| `evidence` | ruta, cadena, residuos, contacto mínimo, átomo proteico/ligando, mapeo, accesión, ChEBI y límites explícitos |
| `claim_level` | `holo_structure` cuando hay estructura local comprobada; vacío en `not_checked` |
| `status` | `holo_ligand`, `no_ligand` o `not_checked` |

`evidence` termina siempre con «no demuestra afinidad, union funcional ni Kd».

## Estados

| Estado | Significado |
|---|---|
| `holo_ligand` | hay al menos un HETATM incluido y en contacto con la proteína del TF |
| `no_ligand` | se comprobó al menos una estructura del TF y no hay HETATM incluido en contacto; **no demuestra ausencia in vivo** |
| `not_checked` | no hay estructura local utilizable para ese TF; **no es `no_data`** |

`no_data` no existe en este módulo. Un genoma sin estructuras produce
`not_checked` para todos sus TF, nunca `no_data`.

## Reglas

1. **Solo `HETATM`.** Los `ATOM` proteicos se usan para medir contacto, pero
   nunca se proponen como ligando. Los aminoácidos modificados (`MSE`, `SEC`,
   …) siguen siendo proteína.
2. **Agua fuera.** `HOH`, `WAT`, `DOD`, `SOL`, `H2O` y nombres con «water» se
   excluyen por defecto (`exclude_water=true`).
3. **Iones y metales fuera por defecto.** `NA`, `CL`, `K`, `MG`, `CA`, `ZN`,
   `MN`, `FE`, `CU`, `HG`, `SO4`, `PO4`, … se excluyen
   (`exclude_ions=true`). Un metal monoatómico, un metal pesado o un organometálico
   pequeño (por ejemplo `EMC`, etilmercurio) se clasifica como `ion`, **no** como
   ligando orgánico. Si se incluye con `keep_codes` o
   `exclude_ions=false`, `evidence` lo marca como `tipo=ion` y el resumen lo
   cuenta en `metals_included`.
4. **Aditivos fuera por defecto.** `GOL`, `EDO`, `PEG`, `MPD`, `DMS`, `TRS`,
   `MES`, `SO4`, … (`exclude_additives=true`). `keep_codes` puede forzar un
   código concreto.
5. **Contacto mínimo.** Se mide la distancia mínima entre cualquier átomo
   pesado del HETATM y cualquier átomo proteico de las cadenas del TF. Solo se
   emite `holo_ligand` si `distancia <= contact_cutoff` (4.0 Å por defecto).
   Un HETATM más lejano se cuenta como `out_of_contact` y no se propone.
6. **Mapeo explícito.** La estructura se atribuye a un TF por, en orden:
   `DBREF`/`_struct_ref` (UniProt/GenBank), nombre del archivo
   (`<acc>.pdb`, `<protein_id>.pdb`) o tabla
   `*_tf_candidate_structures.tsv`. Si no hay mapeo, la estructura queda
   `unassigned`; no se inventa el genoma ni el TF.
7. **Cadenas del TF.** Si el mapeo viene de `DBREF`, solo se usan las cadenas
   de ese TF para medir contacto. Un ligando en otra cadena no se le atribuye.
8. **Sin estructuras, `not_checked`.** La ausencia de archivos locales no es
   ausencia de ligando: no se emite `no_data`.
9. **Evidencia previa opcional.** Si `out/tf_ligand_evidence/<genoma>/` ya
   declara un `holo_structure` para el mismo TF y código, la fila local se
   consolida (`source=...;tf_ligand_evidence`) y `evidence` lo dice. No se crea
   una segunda fila idéntica; el resumen reporta `matched_local` y
   `only_prior`.
10. **Sin red y sin escritura en `data/`.** `build()` no escribe nada; solo
    `run_fn()` publica bajo `out/`.

## Mapeo estructura → TF

| Fuente | Ejemplo | Cadenas |
|---|---|---|
| `DBREF`/`_struct_ref` | `DBREF 1JWL A ... UNP P03023` | cadena declarada |
| `DBREF1`+`DBREF2` | accesiones largas partidas en dos líneas | cadena declarada |
| nombre de archivo | `P03023.pdb`, `NP_414879.3.pdb` | todas las cadenas proteicas |
| tabla declarada | `*_tf_candidate_structures.tsv` | todas, o `chain` si la tabla lo trae |
| `genes.tsv` | `protein_id → acc` | — |

La accesión se resuelve desde `tf_candidates.tsv` (`acc`, `accession`,
`uniprot`, …) o, si falta, desde `genes.tsv` (`acc`). Una estructura puede
mapear a varios TF (complejo); cada TF se evalúa con sus propias cadenas.

## API

```python
from modules.holo_ligand_evidence.module import build, CONTRACT_COLUMNS

result = build(
    data_root="data",
    genome="ecoli_k12",
    out_root="out",
    structures_dir="structures",
    contact_cutoff=4.0,
    exclude_water=True,
    exclude_ions=True,
    exclude_additives=True,
    keep_codes="",
    tf_only=True,
    use_structure_tables=True,
    use_prior_evidence=True,
)
result["rows"]       # list[dict] con las 13 columnas
result["summary"]    # dict serializable
result["paths"]      # estructuras descubiertas
```

`build()` no escribe. La ejecución GUI/CLI usa `MODULE.run(ctx, genome)` y
escribe:

```text
out/holo_ligand_evidence/<genoma>/holo_ligand_evidence.tsv
out/holo_ligand_evidence/<genoma>/summary.json
```

Funciones auxiliares exportadas:

| Función | Uso |
|---|---|
| `parse_pdb_text(text, path)` | parser PDB (primer modelo, `DBREF`, `HETNAM`) |
| `parse_mmcif_text(text, path)` | parser mmCIF (`_atom_site`, `_struct_ref`, `_chem_comp`) |
| `read_structure(path)` | lee PDB/mmCIF, admite `.gz` |
| `load_tf_entries(data_root, genome)` | índice TF ↔ proteína ↔ accesión |
| `load_structure_table_targets(...)` | mapeo desde `*_tf_candidate_structures.tsv` |
| `load_prior_evidence(data_root, genome, out_root)` | evidencia holo previa |
| `classify_ligand(code, atoms, name)` | `water`, `ion`, `additive` o `ligand` |
| `write_tsv(path, rows)` | escribe el contrato exacto |

## Opciones

| Opción | Default | Qué controla |
|---|---|---|
| `structures_dir` | `structures` | carpeta bajo `data/` a recorrer; admite ruta absoluta |
| `include_pdb_contacts` | `true` | añade `data/structures/pdb_contacts` si existe |
| `contact_cutoff` | `4.0` | distancia mínima ligando-proteína (Å) |
| `exclude_water` | `true` | descarta agua |
| `exclude_ions` | `true` | descarta iones/metales comunes |
| `exclude_additives` | `true` | descarta aditivos de cristalización/tampón |
| `keep_codes` | `""` | códigos HETATM a conservar aunque estén excluidos (`ZN,FE`) |
| `tf_only` | `true` | si hay `tf_candidate`, conserva solo los marcados como sí |
| `use_structure_tables` | `true` | usa `*_tf_candidate_structures.tsv` |
| `use_prior_evidence` | `true` | consolida `tf_ligand_evidence` previo |
| `include_no_ligand` | `true` | emite filas `no_ligand` |
| `include_not_checked` | `true` | emite filas `not_checked` |
| `max_structures` | `0` | 0 = todas; límite para pruebas/cachés enormes |
| `ligand_names` | `reference/ligand_names.tsv` | TSV opcional `code,name,chebi` |

## Cómo se ejecuta

```bash
python -m modules --selftest holo_ligand_evidence
python -m modules --describe holo_ligand_evidence
```

La autoprueba es sintética, no usa red y no toca `data/` ni `out/` reales.

## Herramientas y bases de datos

Este módulo **no ejecuta herramientas externas**. Solo lee archivos locales y
metadatos de las estructuras.

| Recurso | Uso en este módulo | Licencia / crédito |
|---|---|---|
| **RCSB PDB / wwPDB** | archivos PDB y metadatos `HETNAM`, `DBREF`, `HEADER` | datos de acceso público; ver [`CREDITOS.md`](../../CREDITOS.md) |
| **PDBe / mmCIF** | `_atom_site`, `_struct_ref`, `_chem_comp` | datos de acceso público; ver [`CREDITOS.md`](../../CREDITOS.md) |
| **AlphaFold DB** | modelos locales bajo `data/structures/afdb/` | modelos predictivos, **no** estructuras experimentales; ver créditos |
| **UniProt** | accesiones `UNP` de `DBREF`/`_struct_ref` y `genes.tsv` | CC BY 4.0 · ver [`CREDITOS.md`](../../CREDITOS.md) |
| **ChEBI** | columna opcional `chebi` de `ligand_names.tsv` | CC BY 4.0 · ver [`CREDITOS.md`](../../CREDITOS.md) |
| **NumPy** | cálculo vectorial opcional de distancias | BSD-3-Clause |

El detalle legal y las restricciones de redistribución están en
[`CREDITOS.md`](../../CREDITOS.md). El módulo no redistribuye estructuras: solo
las lee desde `data/`.

## Benchmark

**Estado:** `partial` · **Gold:** no (`no_gold`) · **Métrica:** cobertura por
estado y procedencia, sin F1.

No existe un gold universal de unión TF–ligando in vivo para bacterias. El
`summary.json` reporta cuántas estructuras se leyeron, cuántas se mapearon a un
TF, cuántos TF tienen contacto y qué códigos aparecen. `holo_ligand` es una
observación estructural local; no se convierte en accuracy ni en positivos de
benchmark.

Ejemplo K-12 (2026-11-30, `build("data", "ecoli_k12", "out")`, valores
predeterminados):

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
| estructuras sin mapeo | 592 (cachés de otros genomas) |
| TF ↔ ligando únicos | 3 (`lacI` × NPF, IPT, 145) |
| filas por código | `IPT` 10, `NPF` 8, `145` 3 |
| agua excluida | 849 residuos |
| iones/metales excluidos | 21 residuos (p. ej. Zn de `zur` y etilmercurio `EMC` de `lacI`) |
| aditivos excluidos | 0 |
| evidencia holo previa | existe `out/tf_ligand_evidence/ecoli_k12` con 0 filas holo |
| estado del resumen | `partial` (592 estructuras sin mapeo y 288 TF `not_checked`) |

Lectura: en K-12 la cobertura estructural local es mínima. `lacI` es el único
TF con ligandos HETATM en contacto en las estructuras disponibles; los demás TF
con estructura (17 modelos AFDB y `zur` con solo Zn) quedan `no_ligand`, y 288
TF no tienen ninguna estructura local mapeada (`not_checked`). No se declara
ausencia de ligando para esos 288 TF.

## Límites

- Un contacto HETATM–proteína no demuestra unión funcional, afinidad ni `Kd`.
- El agua, los iones y los aditivos se excluyen por defecto; un metal no se
  interpreta como ligando orgánico, pero el estado redox y la presencia celular
  no se infieren.
- Un modelo AlphaFold/ESMFold es un modelo, no una estructura experimental.
- El mapeo depende de `DBREF`/`_struct_ref`, del nombre del archivo o de las
  tablas `*_tf_candidate_structures.tsv`. Una estructura sin metadatos puede
  quedar `unassigned`.
- `residue_count` cuenta copias del código en esa cadena, no estequiometría
  funcional.
- La distancia mínima no distingue contacto cristalográfico, artefacto de
  empaquetamiento o contacto fisiológico.
- El módulo no hace docking, no trasplanta ligandos y no ejecuta AlphaFill.
- Si el genoma no tiene estructuras, el estado es `not_checked`, no `no_data`.

## Pruebas

```bash
python3 -m pytest tests/test_holo_ligand_evidence.py -q
```

31 pruebas sintéticas, sin red, con PDB y mmCIF generados en `tmp_path`:
contrato, `holo_ligand`/`no_ligand`/`not_checked`, agua/iones/aditivos,
organometálicos, `contact_cutoff`, copias múltiples, mapeo por `DBREF`, nombre,
tabla y mmCIF, consolidación de evidencia previa, `tf_only`, nombres/ChEBI,
determinismo, pureza de `build()` y escritura de `run_fn()`.

## Créditos

- Estructuras y metadatos: RCSB PDB / wwPDB, PDBe; modelos predictivos:
  AlphaFold DB.
- Accesiones y anotaciones: UniProt; nombres químicos opcionales: ChEBI.
- El proyecto y sus créditos: [`CREDITOS.md`](../../CREDITOS.md).
- Este módulo no modifica ni redistribuye `data/`; solo lee archivos locales.

## Documentación relacionada

- [Diseño y contrato detallado](../../docs/HOLO_LIGAND_EVIDENCE.md)
- [Evidencia de ligando TF](../tf_ligand_evidence/README.md)
- [Catálogo de estructuras](../structure_catalog/README.md)
- [Créditos](../../CREDITOS.md)
- [Arquitectura de módulos](../../docs/ARCHITECTURE.md)
- [Alcances de módulos](../../docs/MODULE_SCOPES.md)

<!-- auto:contract:start -->

## Contrato del módulo (generado)

> Generado por `tools/modules/docgen.py` a partir de `module.py`, `modules/artifacts.py`, `provenance/sources.tsv` y `benchmarks/registry.tsv`.
> No editar a mano: edita el contrato y ejecuta `python3 tools/modules/docgen.py --write`.

| Campo | Valor |
|---|---|
| `id` | `holo_ligand_evidence` |
| `name` | Evidencia de ligando holo |
| `version` | `1.0.0` |
| `scope` | `catalog_species` — especie activa + catálogo del proyecto. |
| `modes` | `species` (Especie) |
| `input_kind` | `genome` — id del genoma activo (lo elige la GUI). |
| `deliverable` | `holo_ligand_evidence` |
| `experimental` | no |
| `gpu` | no |

### Entradas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `tf_candidates` | `data/tf_candidates/{genome}/tf_candidates.tsv` | Candidatos de factor de transcripción. |
| `genes` | `data/regulation/{genome}/genes.tsv` | Genes normalizados con coordenadas, hebra y producto. |
| `structures` | `data/metabolism/targets/structures` | Directorio de estructuras seleccionadas/descargadas. |
| `tf_ligand_evidence` | `out/tf_ligand_evidence/<genoma>/tf_ligand_edges.tsv` | salida lógica bajo `out_root` (sin `ArtifactSpec`). |
| `ligand_names` | `out/<módulo>/<genoma>/ (id lógico)` | entrada lógica sin `ArtifactSpec` (deuda declarada). |

### Salidas

| Artefacto | Dónde vive | Nota |
|---|---|---|
| `holo_ligand_evidence` | `out/<módulo>/<genoma>/ (id lógico)` | artefacto lógico sin `ArtifactSpec`; deuda declarada en `modules/artifacts.py`. |

- **Principal** (`deliverable`): `holo_ligand_evidence`.
- **Carpeta de ejecución**: `out/holo_ligand_evidence/<genoma>/` (o `out/holo_ligand_evidence/` si la salida no es por genoma).
- **Manifiesto**: cada ejecución deja `run_manifest.json` con el contrato, las opciones, las entradas, las salidas, las métricas y los créditos (ver `modules/store.py`).
- **Deuda de registro**: `holo_ligand_evidence` son ids lógicos fuera de `data_root`; ver `docs/MODULE_CONTRACT.md`.

### Créditos

- **AlphaFold DB** (`SRC:afdb`) — estructuras y anotación (decorador `@credit`) · [https://alphafold.ebi.ac.uk/](https://alphafold.ebi.ac.uk/)
- **ChEBI** (`SRC:chebi`) — moléculas (decorador `@credit`) · [https://www.ebi.ac.uk/chebi/](https://www.ebi.ac.uk/chebi/)
- **PDB / wwPDB** (`SRC:pdb`) — estructuras y anotación (decorador `@credit`) · [https://www.wwpdb.org/](https://www.wwpdb.org/)
- **UniProt / Swiss-Prot** (`SRC:uniprot`) — estructuras y anotación (decorador `@credit`) · [https://www.uniprot.org/](https://www.uniprot.org/)

### Benchmark

| Estado | Dataset | Métrica | Valor | Fuente |
|---|---|---|---|---|
| partial | PDB/mmCIF HETATM | ligando holo | K-12 21 holo/9 no_ligand/288 not_checked | `docs/HOLO_LIGAND_EVIDENCE.md` |

### GUI

- Autodescubierto en la página **Módulos** (`modules/registry.py`); no hay registro central que editar.
- **14 opciones**: `structures_dir`, `include_pdb_contacts`, `contact_cutoff`, `exclude_water`, `exclude_ions`, `exclude_additives`, `keep_codes`, `tf_only`, `use_structure_tables`, `use_prior_evidence`, `include_no_ligand`, `include_not_checked`, `max_structures`, `ligand_names`.
- Botón de ejecución: «Extraer ligandos holo»; `input_kind=genome`.

### Enlaces

- [`module.py`](module.py) — contrato y ejecución.
- [`docs/MODULE_CONTRACT.md`](../../docs/MODULE_CONTRACT.md) — plantilla y ciclo de vida de un módulo.
- [`docs/MODULE_REGISTRY.md`](../../docs/MODULE_REGISTRY.md) — registro generado (contrato + DAG).
- [`docs/CREDITS_MODULES.md`](../../docs/CREDITS_MODULES.md) — créditos por módulo y cobertura.
- [`provenance/sources.tsv`](../../provenance/sources.tsv) — registro de fuentes.

<!-- auto:contract:end -->
