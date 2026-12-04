# Genomas de referencia (componente)

> **Última modificación:** 2026-11-27
> **Tipo:** componente de pipeline (sin `module.py`) · **Categoría:** validación
> **Entrada:** manifiesto de referencia + NCBI · **Salida:** panel anotado y
> métricas de paridad

## Qué hace

Mantiene un **panel separado de genomas de referencia** (organismos modelo y
descritos) para comparar la anotación del sistema contra la anotación curada de
RefSeq/NCBI. Descarga FASTA/GFF, los anota con el pipeline y mide paridad de
coordenadas y conteos. No entrena el modelo ni cambia las métricas de los 400
genomas libres.

## Entradas y salidas

| Entrada | Uso |
|---|---|
| `data/reference_genomes.json` | manifiesto: id, especie, accession, rutas, estado |
| NCBI datasets | descarga de FASTA/GFF |
| genoma | anotación con el pipeline |

| Salida | Contenido |
|---|---|
| `data/reference_genomes/<id>/` | FASTA y GFF de referencia |
| `results/<id>/` | anotación del sistema y resumen |
| `data/regulation/<id>/` | vista mínima para el navegador |
| informes de paridad | conteos y coordenadas sistema vs referencia |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **NCBI RefSeq / datasets** | genomas y anotaciones curadas | datos públicos; políticas NCBI | [NCBI](https://www.ncbi.nlm.nih.gov/) |
| **pyrodigal** | anotación de CDS | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |
| **Infernal / Rfam** | rRNA con bordes exactos | BSD-3-Clause / CC0 | [Nawrocki & Eddy 2013](https://doi.org/10.1093/bioinformatics/btt509) |
| **barrnap** | respaldo rRNA | GPL-3.0-or-later | [Seemann](https://github.com/tseemann/barrnap) |

## Cómo se ejecuta

```bash
python scripts/reference/fetch_reference_genomes.py
python scripts/reference/annotate_reference_genomes.py
python scripts/reference/reference_parity.py
python scripts/reference/coordinate_parity.py
```

## Límites

- La paridad mide acuerdo con RefSeq, no verdad biológica absoluta: RefSeq
  también tiene errores y criterios distintos.
- Los genomas de referencia son un panel pequeño y sesgado a organismos
  modelo.
- `annotated` no implica que la anotación sea correcta; solo que el pipeline
  corrió.
- Las diferencias de criterio (p. ej. genes cortos, marcos alternativos) deben
  interpretarse, no contarse como error automático.

## Documentación relacionada

- [Genomas de referencia](../../docs/REFERENCE_GENOMES.md)
- [Paridad de anotación](../../docs/ANNOTATION_PARITY.md)
- [Paridad de referencia](../../docs/REFERENCE_PARITY.md)
- [Módulos](../../modules/README.md)
