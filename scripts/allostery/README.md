# Alostería y bolsillos (componente)

> **Última modificación:** 2026-11-27
> **Tipo:** componente de pipeline (sin `module.py`) · **Categoría:**
> estructura/alostería
> **Entrada:** proteínas/estructuras PDB-AFDB · **Salida:** prior alostérico,
> acoplamiento de residuos y candidatos de bolsillo

## Qué hace

Responde si un bolsillo puede ser **alostérico** y no solo catalítico. Combina:

- **GBA (guilt-by-association)** retrospectivo: ¿la ruta que regula un
  represor rankea su efector?
- **PASSer** (API) y **AlloPred** (port local Python 3) para prior alostérico.
- **ANM / bisagras** para acoplamiento de residuos.
- **Boltz** (GPU, vía Modal) y **OpenMM/PDBFixer** para energía libre y
  preparación de receptores.
- **fpocket / P2Rank** como detectores geométricos.

El prior alto **no demuestra alostería**; la prueba es experimental
(ITC, NMR, mutagénesis, cryo-EM).

## Entradas y salidas

| Entrada | Uso |
|---|---|
| `data/metabolism/targets/` | candidatos y estructuras |
| PDB/AFDB | estructuras |
| `data/regulation/` | genes regulados y efectores (GBA) |
| PWM/TF | motivos (RegPrecise/RegulonDB) |

| Salida | Contenido |
|---|---|
| `data/allostery/` | scores, validación de literatura, tablas de afinidad |
| `data/pockets/` | pockets y features |
| `out/allostery/` | resultados por campaña |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **PASSer** | prior alostérico (API) | servicio académico | [PASSer](https://passer.smu.edu/) |
| **AlloPred** | prior alostérico (port local) | MIT | [Greener & Sternberg 2015](https://doi.org/10.1093/bioinformatics/btv307) |
| **fpocket** | detección de bolsillos | MIT | [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **P2Rank** | detección de bolsillos | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **Boltz** | predicción de estructura/complejo (GPU) | MIT | [Boltz-1](https://doi.org/10.1101/2024.11.19.624167) |
| **OpenMM / PDBFixer** | minimización y preparación | MIT | [Eastman et al. 2017](https://doi.org/10.1371/journal.pcbi.1005659) |
| **ASD / ASBench** | validación de sitios alostéricos | uso académico | [ASD](https://mdl.shsmu.edu.cn/ASD2019/) |

## Cómo se ejecuta

```bash
bash scripts/allostery/18_genome_pipeline.py --help
python scripts/allostery/00_c0_gba.py
python scripts/allostery/03_pocket_specificity.py
```

Los pasos con GPU usan **Modal** y están limitados a 10 jobs simultáneos; el
resto corre en CPU. Ver [`docs/MODAL.md`](../../docs/MODAL.md).

## Límites

- GPU no forma parte del equipo local: Boltz/ESMFold se ejecutan en Modal o no
  se ejecutan.
- Prior alostérico ≠ alostería demostrada.
- Un bolsillo puede ser interfaz, cavidad cristalográfica o artefacto.
- La literatura de alostería es escasa para especies no modelo; la
  transferencia por familia es una hipótesis.
- El agente de bolsillos metálicos trabaja en paralelo; esta ficha no duplica
  sus resultados.

## Documentación relacionada

- [Prior alostérico](../../docs/POCKET_ALLOSTERIC.md)
- [Bolsillos y tipos](../../docs/POCKET_DICTIONARY.md)
- [Alostería v1](../../docs/ALOSTERIA_V1_CIERRE.md)
- [Módulos](../../modules/README.md)
