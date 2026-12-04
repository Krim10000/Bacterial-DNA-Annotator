# Orígenes de replicación (oriC)

> **Última modificación:** 2026-11-27
> **Tipo:** componente de pipeline (sin `module.py`; la GUI lo expone en
> *Función y origen*) · **Categoría:** genómica
> **Entrada:** FASTA o GenBank · **Salida:** posición de oriC, estado y
> confianza
>
> **Qué hace:** predice el origen de replicación combinando ORCA (Random
> Forest), GC skew, cajas DnaA/iterones y dnaA/dnaN; usa DoriC como verdad
> curada cuando hay accession. **Qué no hace:** no confirma un oriC sin
> evidencia experimental ni inventa posición si los métodos discrepan.

Este componente predice la posición del origen de replicación (oriC) en
genomas bacterianos, resolviendo los problemas de ambigüedad de marcadores.
Detalle de estados y métricas: [`docs/ORIC.md`](../../docs/ORIC.md).

## Prerrequisitos
- Tener el entorno virtual activo.
- Haber corrido el pipeline de anotación (`scripts/annotation/`) para tener los GFF y FASTA crudos.
- Haber descargado y descomprimido la base de datos DoriC en `data/doric/`.

## Pasos del Flujo

### Paso 1: Validación de Marcadores (`01_validate_markers.py`)
Busca los genes `dnaA` y `dnaN` en las anotaciones de NCBI. Verifica unicidad, 
posición (no pegados a los bordes) y coherencia del operón. Resuelve casos 
ambiguos generando un reporte de candidatos.
* **Uso:** `python scripts/oric/01_validate_markers.py`
* **Salida:** `data/marker_validation/validated_genomes.txt`

### Paso 2: Cruce con DoriC (`02_doric_lookup.py`)
Lee la base de datos DoriC (curada experimentalmente) y extrae la posición 
real del oriC para los genomas que la tengan anotada. Esto sirve como 
"Ground Truth" para medir la precisión de ORCA.
* **Uso:** `python scripts/oric/02_doric_lookup.py`
* **Salida:** `data/doric_ground_truth.json`

### Paso 3: Predicción con ORCA (`03_orca_predict.py`)
Ejecuta ORCA (Machine Learning) sobre los genomas validados. 
Si el genoma estaba en DoriC, compara la predicción contra la verdad absoluta. 
Si era ambiguo, usa DoriC o heurísticas para elegir el mejor candidato.
* **Uso:** `python scripts/oric/03_orca_predict.py`
* **Salida:** `data/orca_predictions/{genoma}.json`

Ver estado, lecciones y traspaso en [`docs/ORIC.md`](../../docs/ORIC.md);
plan de integración en [`docs/INTEGRATIONS.md`](../../docs/INTEGRATIONS.md).

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **ORCA / orcapy** | predicción de oriC (Random Forest) | GPL-3.0 | [ORCA](https://github.com/linsalrob/orca) |
| **DoriC** | verdad curada de oriC | académico; licencia no explícita | [Dong et al. 2022](https://doi.org/10.1093/nar/gkab1040) |
| **pyrodigal** | CDS y genes de partida | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |
| **NumPy** | cálculo de GC skew y señales | BSD-3-Clause | [Harris et al. 2020](https://doi.org/10.1038/s41586-020-2649-2) |

Detalle legal: [`CREDITOS.md`](../../CREDITOS.md).
