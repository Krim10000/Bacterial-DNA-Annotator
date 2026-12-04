# Plantilla custom EnzyMM para GH24 (T4 lisozima, EC 3.2.1.17) — prototipo

> **Alcance.** Prototipo de plantilla geométrica para la familia GH24, cuyo caso
> canónico es la lisozima de T4. **No es producción.** No se modificó el pipeline,
> `webapp/`, tests, `labels30.tsv` ni el benchmark v2. Todo se ejecutó en CPU
> (`nice -n 19`, `-j 1`); no se usó GPU.

Fecha: 2026-11-26. Entorno: EnzyMM 0.5.0 / PyJess 0.10.1, snapshot de plantillas
`jess_templates_20230210`.

## 1. Resumen ejecutivo

Se construyó una plantilla Jess/EnzyMM de 2 residuos con **Glu11 y Asp20** de
`102L` (T4 lisozima, cadena A). El parser de EnzyMM 0.5.0 la acepta y la búsqueda
produce hit en la estructura de origen y en otra entrada de la misma proteína:

| consulta | hit | RMSD (Å) | `log_evalue` | `predicted_correct` |
|---|---|---:|---:|---|
| `102L` (origen de la plantilla) | sí | **0.0** | −2.6283 | True |
| `103L` (T4 lisozima, misma UniProt) | sí | **0.11883** | −2.35585 | True |
| 5 negativos no enzima de v2 | **no** | — | — | — |
| `10EM` (sialidasa GH33, EC 3.2.1.18) | **no** | — | — | — |

Con `--unfiltered`, uno de los negativos (`GntR`) produce un match bruto
(RMSD 1.04222, `GntR` Glu147/Asp150) que **solo el filtro logístico descarta**.
Con el filtro activo (default), el panel da 0 falsos positivos.

**Decisión:** la plantilla **no es promovible a producción tal cual**. Sí es un
POC válido y reproducible: demuestra que la brecha GH24 es de *plantilla*, no de
parámetros, y fija el formato mínimo que una plantilla GH24 futura debe cumplir.
Los bloqueos concretos están en §10–§12.

## 2. Contexto: por qué falta GH24

`docs/MCSA_GAP_ANALYSIS.md` documenta que `102L` y las demás lisozimas T4
(`103L`, `104L`, `107L`, `108L`, `109L`) no tienen hit ni con `--unfiltered`,
`--match-small-templates` ni RMSD 3.0 Å. La causa es de familia: en el snapshot
hay 8 plantillas con EC 3.2.1.17, pero son

| MCSA | PDB | UniProt | familia / lectura |
|---|---|---|---|
| 203 | `6qqf` | P00698 | lisozima de gallina (GH22) |
| 774 | `1h09` | P15057 | lisozima del fago CP-1 |

No hay ninguna plantilla de **GH24 / T4 lisozima**. Por eso este prototipo no
compite con plantillas existentes: rellena un hueco de familia.

## 3. Formato de plantilla y campos obligatorios

El parser relevante es `enzymm/template.py::Template.load` (EnzyMM 0.5.0). Reglas
verificadas leyendo el código y probando ficheros reales del snapshot:

- **ATOM**: cada residuo son **3 líneas ATOM consecutivas** (`construct_residues_from_atoms`
  las agrupa de a 3). Las 3 deben compartir `(residue_name, chain_id, residue_number)`.
  No se permiten `HETATM` ni líneas ATOM duplicadas.
- **`REMARK TEMPLATE`**: es solo una marca convencional; el parser **no** la
  interpreta (no está en `_PARSERS`).
- **`REMARK PDB_ID`**: obligatorio *si* se quiere identificar la estructura;
  debe tener exactamente 4 caracteres o `_parse_pdb_id` lanza `ValueError`.
- **`REMARK EC`**: necesario para que el hit sea atribuible a una EC; se valida
  con regex. Sin EC la plantilla se carga, pero es inservible para F2.
- **`REMARK CLUSTER id_member_size`**: opcional. Si falta, `Template.id` queda
  `None`; se usó un cluster sintético `1_1_1` para tener un ID estable.
- **`REMARK MCSA_ID`**: opcional; su **presencia** activa la ruta
  `AnnotatedTemplate` (requiere `PDB_ID` + homólogos M-CSA). Ver §9.
- **`UNIPROT_ID`, `ORGANISM_*`, `RESOLUTION`, `EXPERIMENTAL_METHOD`, `ENZYME`,
  `REPRESENTING`**: opcionales; se copian a metadatos y a la tabla de salida.
- **`CATH`**: opcional; relevante solo con `-w` (ver §10).
- **Formato de cada ATOM**: se serializa con `pyjess.TemplateAtom.dumps()`, que
  es el serializador del propio PyJess. Campos: `match_mode` (0 = residuo
  específico; <100 cuenta para `effective_size`), nombre de átomo, nombre de
  residuo, cadena, `resSeq`, `x/y/z`, peso de distancia (`0.00`).

## 4. Numeración y átomos extraídos

Verificación de numeración en `data/benchmark/structural_filters/pdb30/pos/102L.pdb`:

- `SEQRES` posición 11 = GLU, posición 20 = ASP.
- `ATOM` cadena A `resSeq` 11 = **GLU**, `resSeq` 20 = **ASP**. Sin insertion
  code ni altloc en esos residuos.
- `DBREF 102L A 1 164 UNP P00720` confirma UniProt **P00720** para la cadena A.
- `SEQADV` registra una inserción en `40A` y conflictos en 54/97; los `ATOM`
  muestran THR54 y ALA97 (el 102L es un mutante C54T/C97A). **No afectan 11/20**,
  que son wild-type.
- Solo hay una cadena (A) y los residuos catalíticos no están duplicados.

Átomos de cadena lateral según `enzymm.utils.TEMPLATE_ATOM_SELECTIOM`:

| residuo | átomos | coordenadas (x, y, z) |
|---|---|---|
| GLU 11 | CD, OE1, OE2 | (39.651, 13.846, 10.902); (40.224, 14.997, 11.170); (38.594, 13.734, 10.303) |
| ASP 20 | CG, OD1, OD2 | (38.340, 22.048, 11.206); (38.305, 23.268, 10.836); (37.355, 21.394, 11.310) |

## 5. Plantilla generada

Fichero: `data/benchmark/structural_filters/custom_templates/gh24/gh24_E11-D20.102l.template.pdb`
(902 bytes, sha256 `f3258c86b3fec7466f422f922199f62c69531943de69adce61483ee0a279f5b9`).

```text
REMARK TEMPLATE
REMARK CLUSTER 1_1_1
REMARK REPRESENTING 1 CATALYTIC SITE
REMARK ID 102l_E11-D20
REMARK PDB_ID 102l
REMARK UNIPROT_ID P00720
REMARK EC 3.2.1.17
REMARK ENZYME Lysozyme (E.C.3.2.1.17), T4 lysozyme
REMARK EXPERIMENTAL_METHOD X-Ray Diffraction
REMARK RESOLUTION 1.74
REMARK ORGANISM_NAME Enterobacteria Phage T4
REMARK ORGANISM_ID 10665
REMARK CUSTOM_PROVENANCE 102L chain A Glu11/Asp20; generated by scripts/structure/build_gh24_template.py; no GH24 M-CSA entry in jess_templates_20230210
ATOM      0  CD  GLU A  11      39.651  13.846  10.902       0.00
ATOM      0  OE1 GLU A  11      40.224  14.997  11.170       0.00
ATOM      0  OE2 GLU A  11      38.594  13.734  10.303       0.00
ATOM      0  CG  ASP A  20      38.340  22.048  11.206       0.00
ATOM      0  OD1 ASP A  20      38.305  23.268  10.836       0.00
ATOM      0  OD2 ASP A  20      37.355  21.394  11.310       0.00
END
```

`REMARK CUSTOM_PROVENANCE` no está en `_PARSERS`: el parser la ignora, pero deja
la procedencia escrita en el propio fichero.

## 6. Aceptación por el parser

`enzymm.template.Template.loads(texto)` devuelve un `Template` (no
`AnnotatedTemplate`) con:

```text
id             2-residues-102l_E11-D20_cluster_1-1-1
pdb_id         102l
mcsa_id        None
ec             ('3.2.1.17',)
uniprot_id     P00720
effective_size 2
dimension      2
residuos       GLU11A (CD,OE1,OE2), ASP20A (CG,OD1,OD2)
```

La CLI también lo acepta: `Loading Template files...` y
`Templates by effective size: OrderedDict([(2, 1)])`. El `template_id` interno
que aparece en la tabla es el derivado del `REMARK ID` + `CLUSTER`;
`template_pdb_id=102l`, `template_cluster_id/member/size=1/1/1`,
`template_dimension=2`, `template_effective_size=2`, `template_mcsa_id` vacío,
`template_uniprot_id=P00720`, `template_cath` vacío.

## 7. Búsqueda EnzyMM: resultados

Comando (repetible; salida en `runs/102L_default.tsv`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 .venv/bin/enzymm \
  -i data/benchmark/structural_filters/pdb30/pos/102L.pdb \
  -t data/benchmark/structural_filters/custom_templates/gh24 \
  -o data/benchmark/structural_filters/custom_templates/gh24/runs/102L_default.tsv \
  -j 1 -v --match-small-templates
```

Resultado (fila completa relevante):

| campo | 102L (self) | 103L |
|---|---|---|
| `pairwise_distance` | 0.9 | 0.9 |
| `template_pdb_id` | 102l | 102l |
| `template_ec` | 3.2.1.17 | 3.2.1.17 |
| `matched_residues` | `GLU_A_11,ASP_A_20` | `GLU_A_11,ASP_A_20` |
| `rmsd` | **0.0** | **0.11883** |
| `log_evalue` | −2.6283 | −2.35585 |
| `orientation` | 0.0 | 0.13106 |
| `preserved_order` / `completeness` / `predicted_correct` | True / True / True | True / True / True |

`103L` es una estructura independiente, pero de la **misma proteína** (P00720):
sirve como control de transferencia, no como validación de generalidad GH24.

## 8. Controles negativos y especificidad

Panel pequeño y preexistente (no se descargó ni generó nada). Los 5 negativos no
enzima son los de `data/benchmark/structural_filters/v2/README.md`; `10EM` es un
positivo de otra EC usado como control cross-familia.

| consulta | procedencia | tipo | hit default |
|---|---|---|---|
| `Zur.pdb` | `data/allostery/work/af/` | TF, P0AC51, 171 aa | no |
| `SrlR.pdb` | `data/allostery/work/af/` | TF, P15082, 257 aa | no |
| `GntR.pdb` | `data/allostery/work/af/` | TF, P0ACP5, 331 aa | no |
| `LacI.pdb` | `data/allostery/work/af/` | TF, P03023, 360 aa | no |
| `A0A0M9ADP1.pdb` | `data/metabolism/targets/afdb25k/` | ribosomal uL6, 180 aa | no |
| `10EM.pdb` | `pdb30/pos/` | sialidasa GH33, EC 3.2.1.18 | no |

Comando: mismo `-t`, con los 7 PDB en una sola invocación (`runs/controls_default.tsv`).

**Hallazgo importante con `--unfiltered`:** `GntR` produce un match bruto
`GLU_A_147,ASP_A_150`, RMSD **1.04222**, `log_evalue` 0.54979, orientación
1.55368, `predicted_correct` vacío (False). El filtro logístico lo elimina y por
eso el default da 0 hits. Es decir, **la especificidad del panel depende del
filtro**, y el filtro está calibrado para plantillas de ≥3 residuos: para una de
2 residuos `ModelEnsemble.__call__` usa el modelo de 3 como proxy
(`template_effective_size < minimum_effective_size → 3`). No es una calibración
para dímeros.

Como proxy geométrico (RMSD Kabsch de 6 átomos sobre todo par GLU×ASP), la
proximidad bruta al par E11/D20 es alta incluso en negativos: Zur 0.444 Å,
SrlR 0.521 Å, GntR 0.898 Å, LacI 1.050 Å, 10EM 0.918 Å, uL6 1.311 Å. Es solo un
proxy, no el criterio de Jess; sirve para mostrar que 2 residuos dejan mucho
espacio a coincidencias casuales.

## 9. Aceptación de `REMARK MCSA_ID`

No hay M-CSA ID específico de GH24 en el snapshot. Se probaron las variantes con
`Template.load`:

| `MCSA_ID` | resultado |
|---|---|
| **ausente** | **OK**. `mcsa_id=None`; el parser devuelve `Template` plano y no intenta anotar. |
| `0` | **falla**: `KeyError: '0'` en `_add_ec_annotations` (`if self.mcsa_id is not None: self._EC_MAPPING[str(0)]`). `load_templates` lo envuelve en `ValueError: ... contained issues with some residues`; la CLI sale con código 1. |
| `999999` (custom) | **falla**: `KeyError: '999999'` por la misma ruta. |
| ID real de otra EC | no se ejecutó. Por código, además de anotar con metadatos ajenos, `derive_mcsa_annotations` buscaría `CATALYTIC_RESIDUE_HOMOLOGS[id]['102lA']` y fallaría porque 102L no es homólogo de esas entradas. Atribuir un ID real de otra EC sería procedencia falsa. |

**Conclusión:** el único modo aceptado es **omitir** `MCSA_ID`. Esto bloquea la
anotación M-CSA (`number_of_*`, `total_reference_residues`, roles) y deja
`template_mcsa_id` vacío en la salida. No se inventó un ID.

## 10. Flags: `--match-small-templates` y `-w`

- La plantilla tiene `effective_size=2`. EnzyMM **descarta por defecto** las
  plantillas con `<3` residuos de cadena lateral. Con `--match-small-templates`
  se busca y aparece el hit.
- **Sin** `--match-small-templates`, EnzyMM 0.5.0 **no** imprime "0 plantillas":
  falla con `ZeroDivisionError: integer division or modulo by zero` en
  `jess_run.py` (división por `job_batches=0`) y **no escribe TSV** (exit 1).
  Evidencia: `runs/102L_no_small_flag.log`.
- Con `-w` (warnings), `check_template` exige CATH; como `102lA` no está en
  `pdb_sifts.json`, avisa `Could not find CATH annotations`, descarta la
  plantilla y se produce el mismo `ZeroDivisionError` (exit 1, sin TSV).
  Evidencia: `runs/102L_warn.log`. Por eso las corridas se hicieron **sin `-w`**.
- `-u/--unfiltered` no es una alternativa: deja pasar el FP de `GntR`.

## 11. Límites

1. **2 residuos es el mínimo, no un sitio completo.** EnzyMM lo excluye por
   defecto; el filtro logístico no está calibrado para dímeros.
2. **Autoplantilla.** `102L` es la estructura de origen: RMSD 0.0 demuestra que
   el parser y el matching funcionan, no que la plantilla generalice.
3. **Transferencia limitada.** `103L` es la misma proteína (P00720). No se probó
   ninguna GH24 de otro organismo ni una lisozima T4 divergente.
4. **Panel de negativos pequeño** (5 no enzimas + 1 enzima de otra EC). No
   cuantifica el coste en FP de habilitar plantillas `<3` en la base completa;
   `MCSA_GAP_ANALYSIS.md` ya advertía que ese coste no estaba medido.
5. **El filtro hace trabajo pesado.** `GntR` pasa el matching geométrico; solo lo
   elimina el modelo logístico. Con otra muestra, el FP podría no ser filtrado.
6. **Sin anotación M-CSA.** `mcsa_id` vacío, sin roles ni comparación con la
   referencia; `template_mcsa_id` vacío aguas abajo.
7. **Sin CATH/UniProt de SIFTS.** `template_cath` vacío; `-w` no es usable.
8. **Cluster sintético.** `1_1_1` no es un cluster M-CSA; solo da un ID estable.
9. **`data/**` está en `.gitignore`.** La plantilla y las corridas existen en
   disco pero no se versionarían sin una política explícita.

## 12. Decisión: promover o descartar

**Descartar como plantilla de producción / entrada al pipeline en su forma
actual.** No cumple los requisitos mínimos de EnzyMM (≥3 residuos), no tiene
procedencia M-CSA válida y su especificidad depende de un filtro no calibrado
para 2 residuos.

**Promover como POC reproducible y como evidencia para la brecha GH24.** El
experimento demuestra, con un fichero mínimo, que:

- el formato de plantilla es aceptado por EnzyMM 0.5.0;
- E11/D20 de 102L producen hit en 102L y 103L;
- el panel pequeño de negativos no da FP con el filtro activo;
- el bloqueo real es de **plantilla/procedencia**, no de parámetros.

Para promoverla de verdad falta:

1. **Un tercer (o cuarto) residuo específico con evidencia** (M-CSA GH24,
   literatura o mutagénesis), para llegar a `effective_size>=3`. Sin eso, la
   plantilla no entra en el flujo default ni en el filtro calibrado.
2. **Procedencia legítima.** O aparece una entrada M-CSA de GH24 en el snapshot,
   o se acuerda un esquema de plantilla custom que no exija `MCSA_ID` y que
   aguas abajo tolere `template_mcsa_id` vacío. No usar `0` ni IDs de otra EC.
3. **Integración en pipeline** (fuera del alcance actual): `scan_pdbs` en
   `webapp/structural_annotation.py` no pasa `-t` ni `--match-small-templates`;
   añadir un directorio custom exige tocar código del pipeline. Además, un
   directorio con una plantilla `<3` haría fallar la invocación default.
4. **CATH verificado** (o política explícita de no usar `-w` con custom).
5. **Calibración de FP** en un panel de negativos más grande e independiente,
   con el filtro logístico activo y reporte de FP por plantilla.
6. **Una GH24 independiente** (otra UniProt/familia) para medir generalidad.
7. **Convención de ID/CLUSTER** para plantillas custom y política de versionado
   de `data/benchmark/structural_filters/custom_templates/`.

## 13. Reproducibilidad

Generar la plantilla (valida con el parser real; no sobrescribe si difiere):

```bash
nice -n 19 .venv/bin/python scripts/structure/build_gh24_template.py
# --force para sobrescribir; --print para verla; --pdb/--chain/--glu/--asp/--out para variantes
```

Correr la búsqueda (siempre con `--match-small-templates`, sin `-w`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 nice -n 19 .venv/bin/enzymm \
  -i data/benchmark/structural_filters/pdb30/pos/102L.pdb \
  -t data/benchmark/structural_filters/custom_templates/gh24 \
  -o /tmp/gh24_102L.tsv -j 1 -v --match-small-templates
```

Artefactos y hashes:

| fichero | sha256 |
|---|---|
| `gh24_E11-D20.102l.template.pdb` | `f3258c86b3fec7466f422f922199f62c69531943de69adce61483ee0a279f5b9` |
| `scripts/structure/build_gh24_template.py` | `3dcbf02aefab2cfda3e2652e9cee7fa55d57a7f7d11ee0eaafcbbcb5d91dafcc` |
| `runs/102L_default.tsv` | `34800f6c49be0906c42675761eb7354dc43a1bb8c0e2cf431592bf430050166b` |
| `runs/controls_default.tsv` | `c95cdc1279659a47794fa7d3f814edb8e7fe066f36e1633fab31fbb00f48613d` |
| `runs/controls_unfiltered.tsv` | `ae67a51d95b6385a3345210e5a87dec0698ebacbc618e2d6d092019d791eb296` |

Los logs `runs/102L_no_small_flag.log` y `runs/102L_warn.log` se capturaron con
la misma geometría/ID de la plantilla; la versión final solo añade
`UNIPROT_ID` y `CUSTOM_PROVENANCE`, que no intervienen en el fallo.

## 14. Archivos y no modificación

Creados:

- `data/benchmark/structural_filters/custom_templates/gh24/gh24_E11-D20.102l.template.pdb`
- `data/benchmark/structural_filters/custom_templates/gh24/runs/{102L_default.tsv, controls_default.tsv, controls_unfiltered.tsv, 102L_no_small_flag.log, 102L_warn.log}`
- `scripts/structure/build_gh24_template.py`
- `docs/CUSTOM_TEMPLATE_GH24.md` (este documento)

No modificados: `webapp/`, tests, pipeline, `labels30.tsv`, benchmark v2,
plantillas del snapshot. No se ejecutaron barridos masivos.

---

_Última modificación: 2026-11-26._
