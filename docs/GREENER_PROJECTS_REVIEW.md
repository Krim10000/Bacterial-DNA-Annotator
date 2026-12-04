# Revisión de otros proyectos de Joe Greener

> Autor de **AlloPred** (`jgreener64/allopred`), ya portado en
> `tools/allopred_py3/`. Esta revisión cubre el resto de su perfil público y
> evalúa qué encaja en el pipeline de caracterización de proteínas.
>
> Verificado el 2026-11-27 contra `github.com/jgreener64` (49 repositorios
> públicos). Estrellas, licencia y último commit leídos de la página y del feed
> de commits; no se usó la API de GitHub (límite agotado).

---

## 1. Resumen

La mayor parte del perfil son **forks o contribuciones** al ecosistema
Julia/BioJulia (CUDA.jl, OpenMM, Biopython, OrdinaryDiffEq.jl, `Jumos.jl`,
`ISOKANN.jl`, `Backboner.jl`, etc.), no proyectos propios. Sus proyectos
originales relevantes para proteínas son pocos:

| Proyecto | ★ | Lenguaje | Último commit | Licencia | Relevancia aquí |
|---|---:|---|---|---|---|
| **ProteinEnsembles.jl** (ExProSE) | 24 | Julia | 2023-10-30 | MIT | **Alta** (conformeros → alostería) |
| **mmterm** | 119 | Python 3 | 2020-08-08 | MIT | Baja-media (visor de terminal) |
| **pdb-benchmarks** | 43 | varios | 2020-12-27 | MIT | Baja (benchmark de parsers) |
| **allopred** | 15 | Python 2 | 2022-03-28 | MIT | **Ya integrado** (port py3) |
| **phd_thesis** | 2 | LaTeX | 2017 | — | Referencia metodológica |
| LennardJones.jl | 1 | Julia | 2018-01-16 | MIT | Ninguna (MD de juguete) |

Contribución destacada **fuera** de su perfil: **BioStructures.jl** (BioJulia),
que él mismo cita como su paquete de estructuras de proteínas. No es un repo
suyo, así que no se puede vendorizar aquí sin arrastrar Julia.

---

## 2. ProteinEnsembles.jl / ExProSE — el único con valor directo

**Qué hace.** Implementa **ExProSE** (Exploration of Protein Structural
Ensembles): a partir de **dos estructuras** de la misma proteína genera un
ensemble que muestrea el espacio conformacional; el propio README dice que
"sirve para predecir sitios alostéricos". Publicación: Greener, Filippis &
Sternberg, *Structure* 2017, 25:546-558.

**Por qué encaja.** Es el complemento natural de lo que ya corrimos:

```text
PASSer / AlloPred  -> prior por pocket sobre UNA conformación
ExProSE            -> ensemble de conformaciones
P2Rank/fpocket     -> pockets en cada conformero
consenso           -> ¿el pocket alostérico aparece en varias conformaciones?
```

Nuestro intento anterior de P2Rank sobre conformeros extrapolados se descartó
(`docs/ALOSTERIA_V1_CIERRE.md`), pero ExProSE genera conformeros con
restricciones de distancia, no una extrapolación lineal.

**El problema.** ExProSE necesita **dos conformaciones de la misma proteína**
(apo/holo o dos estados). En este proyecto la mayoría de los 275 blancos solo
tienen un modelo AlphaFold; no hay segundo estado. Solo sería aplicable a
accesiones con estructura experimental del **mismo** UniProt (no un homólogo
de Foldseek).

**Comprobación real (2026-11-27).** Consultando los cross-references PDB de
UniProt para las **33** estructuras con consenso alostérico top-1:

```text
con estructura PDB experimental del mismo UniProt: 1/33 (P67700, 2 entradas)
```

Es decir: ExProSE **no es aplicable a escala** con los datos actuales. Solo
tendría sentido para P67700 (y aun así habría que comprobar que las dos
entradas son estados conformacionales distintos, no dos copias del mismo
estado).

**Coste de integración.** Julia no está instalada y el paquete es Julia puro.
Opciones:

1. instalar Julia + `Pkg.add("ProteinEnsembles")` y llamarlo por CLI (~1
   dependencia pesada, pero aislada);
2. portar ExProSE a Python (geometría de distancias + optimización): semanas,
   no recomendado;
3. usar solo su utilidad de superposición/RMSD/PCA, que no aporta sobre
   Bio.PDB/ProDy.

**Veredicto.** Único proyecto que justifica un piloto, y solo si se consigue un
par de conformeros por proteína. No es un drop-in.

---

## 3. mmterm — visor de terminal

**Qué hace.** Visualiza PDB/mmCIF/MMTF/MAE en la terminal (curses), con
rotación/zoom. Python 3, MIT, ~119 ★.

**Validación.** Instalado desde GitHub en un venv desechable:

```bash
python -m venv --system-site-packages .scratch/mmterm_venv
.scratch/mmterm_venv/bin/pip install "git+https://github.com/jgreener64/mmterm"
.scratch/mmterm_venv/bin/mmterm -h   # OK
```

**Encaje.** Permitiría inspeccionar un pocket por SSH sin PyMOL. Pero la GUI ya
tiene visor 3D (`py3Dmol`) y descargas `.pml`/`.cxc`, así que el valor añadido
es marginal. No se integra.

---

## 4. pdb-benchmarks y BioFmtSpecimens — robustez de parsers

- **pdb-benchmarks**: scripts que comparan velocidad/corrección de parsers PDB,
  mmCIF y MMTF en varios lenguajes/paquetes. Útil como referencia si algún día
  se cambia de ProDy/Bio.PDB; no es una herramienta que se ejecute en el
  pipeline.
- **BioFmtSpecimens** (fork de BioJulia): corpus de ficheros válidos/inválidos
  con `index.yml`, pensado para tests de parsers. Podría alimentar tests de
  regresión de `parsePDB`/`Bio.PDB`, pero el proyecto ya validó que el 100 % de
  los residuos de los 12.371 pockets existen en los PDB locales.

**Veredicto.** Sin acción. Se citan como referencia si se toca el parser.

---

## 5. Lo que NO es suyo o está muerto

| Repo | Estado real |
|---|---|
| `Jumos.jl` | fork de `Luthaf/Jumos.jl`, **deprecado** por el autor original |
| `BioFmtSpecimens` | fork de `BioJulia/BioFmtSpecimens` (corpus de test de formatos) |
| `ISOKANN.jl` | fork de `axsk/ISOKANN.jl` (MSM/Koopman; interesante, pero ajeno) |
| `Backboner.jl` | fork de `MurrellGroup/Backboner.jl` (diseño de backbones) |
| `SimpleCrystals.jl` | fork de `ejmeitz/SimpleCrystals.jl` |
| `GeneticAlgorithms.jl` | fork de `WestleyArgentum/GeneticAlgorithms.jl` |
| `BiochemicalAlgorithms.jl` | fork de `hildebrandtlab/BiochemicalAlgorithms.jl` |
| `CUDA.jl`, `OpenMM`, `Biopython`, `OrdinaryDiffEq.jl`, … | contribuciones/forks |
| `LennardJones.jl` | MD de juguete, sin relación |
| `zoomy`, `files` | utilidades web / enlaces sueltos |

Ninguno se integra. El único con ideas transferibles es ISOKANN (estados
macroscópicos), pero exigiría Julia + OpenMM y no está en su autoría.

---

## 6. Recomendación para este proyecto

1. **No integrar nada más ahora.** AlloPred ya está portado y validado; PASSer
   cubre el prior; el consenso está hecho.
2. **ExProSE no compensa con los datos actuales.** Solo 1 de las 33 estructuras
   con consenso alostérico tiene estructura PDB experimental del mismo UniProt
   (P67700). Sin pares de conformeros, instalar Julia no aporta nada. Si en el
   futuro se incorporan estados holo/apo del mismo blanco, revisar esta
   decisión.
3. **Citar la tesis** (`phd_thesis`, 2017, "In-silico guided prediction of
   allosteric sites on proteins") en `docs/POCKET_ALLOSTERIC.md` como marco
   metodológico de AlloPred + ExProSE.
4. **mmterm/pdb-benchmarks/BioFmtSpecimens**: dejar como referencia, no
   instalar en el entorno del proyecto.

---

## 7. Archivos

```text
docs/GREENER_PROJECTS_REVIEW.md        # este documento
tools/allopred_py3/                    # AlloPred portado (MIT)
docs/POCKET_ALLOSTERIC.md              # prior alostérico ejecutado
```

Fuentes: <https://github.com/jgreener64>,
<https://github.com/jgreener64/ProteinEnsembles.jl>,
<https://github.com/jgreener64/mmterm>,
<https://github.com/jgreener64/pdb-benchmarks>,
<https://github.com/jgreener64/BioFmtSpecimens>,
<https://github.com/jgreener64/phd_thesis>.

---

_Última modificación: 2026-11-27._
