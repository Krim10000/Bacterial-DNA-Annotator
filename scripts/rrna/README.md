# rRNA (componente)

> **Última modificación:** 2026-11-27
> **Tipo:** componente de pipeline (sin `module.py`) · **Categoría:** anotación
> **Entrada:** FASTA del genoma · **Salida:** features 16S/23S/5S y panel de
> modelos

## Qué hace

Llama rRNA con **Infernal/cmsearch** contra modelos Rfam locales y usa
**barrnap** como respaldo. La estrategia por defecto (`recall`) usa el modelo
CM completo para 5S y localización por HMM para 16S/23S, para no penalizar la
latencia de la GUI. Para bordes exactos en los tres tipos existe
`--strategy exact`.

El panel pequeño de ncRNA se construye con `00_build_ncrna_panel.sh` a partir
de un `Rfam.cm` local.

## Entradas y salidas

| Entrada | Uso |
|---|---|
| FASTA | secuencia |
| `Rfam.cm` | modelos completos (construcción del panel) |
| `rfam_models/bac_ncRNA.cm` | panel de ncRNA |
| `rfam_models/bac_rRNA.cm` | modelos de rRNA |

| Salida | Contenido |
|---|---|
| `data/rfam_models/bac_ncRNA.cm` | panel ncRNA |
| features `rRNA` en el GFF | coordenadas y producto |
| `data/rna_annotations/rna_annotations.json` | anotación agregada de ARN |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **Infernal / cmsearch** | búsqueda de rRNA | BSD-3-Clause | [Nawrocki & Eddy 2013](https://doi.org/10.1093/bioinformatics/btt509) |
| **Rfam** | modelos de rRNA/ncRNA | CC0 | [Rfam 15](https://doi.org/10.1093/nar/gkad1078) |
| **barrnap** | respaldo | GPL-3.0-or-later | [Seemann](https://github.com/tseemann/barrnap) |

## Cómo se ejecuta

```bash
bash scripts/rrna/00_build_ncrna_panel.sh Rfam.cm
python scripts/reference/reannotate_rrna.py --strategy exact
```

La llamada integrada vive en `webapp/rrna_calling.py` y la usa el módulo
[`annotation`](../../modules/annotation/README.md).

## Límites

- `barrnap` 0.9 puede no traer el modelo 23S y descarta copias de 5S; por eso
  se prefiere Infernal/Rfam.
- rRNA duplicado o parcial se marca `anomalous`; no se fuerza un conteo.
- La estrategia `recall` prioriza sensibilidad sobre bordes exactos.
- No se infiere función más allá del tipo de rRNA.

## Documentación relacionada

- [ARN y oriC](../../docs/RNA_AND_ORIC.md)
- [GO ARN](../../docs/NCRNA_GO.md)
- [Módulos](../../modules/README.md)
