# Herramientas para la meta final

> **Última modificación:** 2026-11-27
> **Meta:** caracterizar una bacteria nueva hasta deducir sus lazos de control
> metabólicos, con evidencia múltiple y, cuando sea posible, cinéticas.
> **Restricción:** CPU local; GPU solo en Kaggle/Modal y nunca como dependencia
> obligatoria.
> **Regla:** toda herramienta nueva se acredita en `CREDITOS.md` y declara su
> benchmark.

## 1. Lo que ya está resuelto

```text
anotación base        pyrodigal + tRNAscan-SE + Infernal/Rfam
función               DIAMOND + Swiss-Prot + Pfam/InterPro + GO
metabolismo           Rhea + brechas + evidencia homología+dominio
regulación            operones + sigma + TSS/TTS + etiquetas
estructura            2.187 estructuras con P2Rank; 12.371 bolsillos;
                      PDB/AFDB + ESMFold en Kaggle para las no disponibles
bolsillos             pockets / pocket_metals / pocket_allostery
complejos             ComplexPortal + STRING + vecindad
coste                 protein_cost
```

Lo que falta no es “más anotación”, sino **integrar, validar y cuantificar**.

## 2. Prioridad 0 — infraestructura

| Herramienta | Para qué | Coste | Nota |
|---|---|---|---|
| **DuckDB + Parquet** | catálogo analítico de 1,34 M proteínas y 12 k bolsillos | bajo | reemplaza globs; SQLite ya sirve para la GUI |
| **SQLite** | catálogo portátil | bajo | prototipo en `tools/catalog/` |
| **pandera / Great Expectations** | validar TSV/JSON y contratos | bajo | falla si falta una columna o un `source_id` |
| **Snakemake o Nextflow** | orquestar 400 genomas y reanudar | medio | no reemplaza los módulos; los encadena |
| **LinkML / JSON Schema** | esquema de evidencia y procedencia | medio | una sola definición para todos los módulos |
| **pytest + GitHub Actions** | benchmarks y contratos en CI | bajo | ya hay base |

## 3. Prioridad 1 — metabolismo y cinética

| Herramienta | Para qué | Coste | Licencia/nota |
|---|---|---|---|
| **CarveMe** | reconstrucción metabólica automática desde proteoma | medio | verificar licencia; compara con gapseq |
| **gapseq** | reconstrucción y gap-filling | medio | alternativa a CarveMe |
| **ModelSEED / KBase** | reconstrucción y FBA | medio | servicio/licenses variables |
| **cobrapy** | FBA, FVA, análisis de flujo | bajo | BSD; no estaba en requirements |
| **eQuilibrator** | ΔG de reacciones | bajo | API; ya hay datos en el proyecto |
| **SABIO-RK** | constantes cinéticas curadas | bajo | descarga; citar |
| **BRENDA** | Km, kcat, inhibidores | bajo | CC BY 4.0; no redistribuir descarga |
| **COPASI** | simulación y ajuste cinético | medio | GUI/CLI; Artistic License |
| **libRoadRunner / Tellurium** | simulación SBML programática | medio | Apache/BSD; ideal para pipeline |
| **PySCeS** | análisis de sistemas metabólicos | bajo | BSD |

Ruta recomendada:

```text
proteoma → CarveMe/gapseq → ModelSEED/cobrapy
        → eQuilibrator (dirección/ΔG)
        → SABIO-RK/BRENDA (Km/kcat)
        → COPASI/libRoadRunner (simulación)
        → comparar con crecimiento/expresión si existe
```

Sin cinéticas, el resultado es **capacidad metabólica**, no flujo. Hay que
declararlo.

## 4. Prioridad 2 — regulación y control

| Herramienta | Para qué | Coste | Nota |
|---|---|---|---|
| **RegPrecise** | regulones curados por TF | bajo | descarga; verificar licencia |
| **PRODORIC** | regulones bacterianos | bajo | descarga; verificar |
| **CollecTF** | sitios de unión de TF | bajo | descarga |
| **MEME Suite / FIMO** | motivos y escaneo | bajo | licencia MEME; no usar como verdad |
| **PyProBound** | modelos de afinidad | medio | GPU/CPU; experimental |
| **RegulonDB / DBTBS / BSGatlas** | gold de K-12/B. subtilis | bajo | ya integrados |
| **NetworkX** | grafos de regulón | bajo | ya integrado |

La meta de “lazos de control” requiere:

```text
TF → sitio → operón → gen → reacción → metabolito
```

y una prueba de que el sitio es funcional (conservación, expresión, mutagénesis).

## 5. Prioridad 3 — interpretación estructural (no adquisición)

La estructura 3D **ya está descargada** de PDB/AFDB y las que faltan se pliegan
con ESMFold en Kaggle. No es un cuello de botella pendiente. Lo que falta es
**mapear identidad estructura↔UniProt**, validar metales y separar alostería de
catálisis. Por eso esta sección no es “conseguir estructuras”, sino “interpretar
las que ya hay”.

| Herramienta | Para qué | Coste | Nota |
|---|---|---|---|
| **Foldseek** | homología estructural | bajo | ya integrado; 2.187 estructuras con P2Rank |
| **P2Rank / fpocket** | bolsillos | bajo | ya integrados |
| **BioMetAll** | sitio metálico por geometría | bajo | ya integrado; `metal_weak` |
| **LMetalSite** | sitio metálico por secuencia | medio | CC BY-NC-ND; CPU |
| **AlphaFill** | ligandos/cofactores | bajo | ya integrado |
| **AllMetal3D / Metal3D** | metales 3D | GPU | solo Kaggle/Modal |
| **ESMFold / Boltz** | plegado y complejos | GPU | Kaggle/Modal; no obligatorio |
| **OpenMM / PDBFixer** | minimización | bajo | ya integrado |
| **PASSer / AlloPred** | prior alostérico | bajo | ya integrados |
| **ASD / ASBench** | validación alostérica | bajo | gold eucariota; no bacteriano |

## 6. Prioridad 4 — complejos y validación

| Herramienta | Para qué | Coste | Nota |
|---|---|---|---|
| **ComplexPortal** | complejos curados | bajo | ya integrado |
| **STRING** | interacciones | bajo | ya integrado |
| **OrthoDB / eggNOG** | ortología para transferencia | bajo | descarga; verificar |
| **Foldseek-Multimer / Boltz** | complejo estructural | GPU | opcional |
| **CheckM2** | completitud/contaminación | bajo | imprescindible para genoma nuevo |
| **BUSCO** | completitud de genes | bajo | complementa CheckM2 |
| **GTDB-Tk / fastANI** | identidad taxonómica | bajo | ya hay fastANI |
| **antiSMASH** | BGCs | bajo | útil para metabolitos secundarios |

## 7. Prioridad 5 — modelos y ajuste

| Herramienta | Para qué | Coste | Nota |
|---|---|---|---|
| **scikit-learn** | modelos tabulares y calibración | bajo | ya integrado |
| **XGBoost / LightGBM** | modelos de evidencia | bajo | CPU |
| **PyTorch** | modelos de secuencia | medio | CPU; GPU solo Kaggle |
| **MLflow / DVC** | trazabilidad de experimentos | medio | opcional |
| **Optuna** | hiperparámetros | bajo | opcional |

No usar un modelo grande para “anotar”: la evidencia debe ser rastreable.

## 8. Lo que no recomiendo

- **Mega-módulos**: mejor módulos pequeños + procedencia + benchmark.
- **Postgres/MySQL** para una app local: DuckDB/SQLite bastan.
- **AlphaFold/Boltz locales**: GPU no disponible; usar Kaggle/Modal.
- **Depender de KEGG/MetaCyc/BRENDA redistribuidos**: licencias.
- **Un score único sin procedencia**: imposible de validar.
- **Entrenar con `unknown`**: contamina el benchmark.

## 9. Orden de adopción

```text
1. catálogo + procedencia + benchmarks (en curso)
2. CheckM2/BUSCO/GTDB-Tk para el genoma nuevo
3. CarveMe/gapseq + cobrapy + eQuilibrator
4. SABIO-RK/BRENDA + COPASI/libRoadRunner
5. RegPrecise/PRODORIC/CollecTF + MEME/FIMO
6. estructura/bolsillos/metales/alostería
7. complejos y BGCs
8. modelo de control y validación experimental
```

Cada paso debe producir una tabla con `source_id`, `evidence_code`,
`confidence`, `validation_status` y un benchmark.
