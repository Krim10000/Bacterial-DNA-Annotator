# Herramientas externas para control y rescate

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿estamos reinventando la rueda?
> **Respuesta:** en varias capas sí. Conviene integrar, no reimplementar.

## 1. Qué ya existe

| Capa | Herramienta | Qué aporta | Cómo la usaría |
|---|---|---|---|
| Brechas metabólicas | **GapMind** | candidatos por paso, HMMs curados + homología; variantes de ruta | evidencia de rescate, no verdad |
| Brechas y modelos | **gapseq** | predicción de rutas y gap-filling por LP | candidatos y consistencia de red |
| Modelos metabólicos | **CarveMe / ModelSEED / Pathway Tools** | reconstrucción y gap-filling | contraste de rutas |
| Regulación bacteriana | **RegulonDB** | gold K-12, TUs, promotores, TSS | benchmark/evidencia |
| Regulación comparativa | **RegPrecise / RegPredict** | regulones por ortología | evidencia para no-modelos |
| Redes meta-curadas | **Abasy Atlas** | redes regulatorias integradas de bacterias | benchmark y comparación |
| Operones | **DOOR / Operon-mapper** | predicción independiente | benchmark de operones |
| Motivos de red | **FANMOD / mfinder / PyMotifCounter** | enumeración de motivos | no escribir detección propia |

> **Fuera de alcance por indisponibilidad:** DOOR, GATE, GeConT, reaCTS,
> ProOpDB, PhyloString y Abasy. No se consideran pendientes.
| Visualización | **Cytoscape / iPath / KEGG Mapper** | grafos y rutas | exportar GraphML/TSV |
| Sigma/sitios | **RegulonDB / SigmoID** | promotores y sitios | evidencia K-12 |

## 2. Qué no haría

- No reimplementar HMMs de GapMind.
- No reimplementar gap-filling de gapseq.
- No reimplementar detección de motivos de FANMOD.
- No reimplementar un visor de redes si Cytoscape ya lo hace.
- No usar una predicción externa como gold.

## 3. Qué sí es nuestro

- Unir anotación, operón, sigma, TF, metabolito, estructura y brecha.
- Guardar **provenance, estado y límites** por arista.
- Generar frases con “sospecha fuerte/débil/incompleto”.
- Priorizar por autopoiesis.
- Proponer experimentos de rescate sin declarar cierre.

## 4. Plan de integración

1. **GapMind/gapseq**: adaptador de candidatos por reacción; estado `external_candidate`.
2. **Abasy/RegulonDB/RegPrecise**: benchmark de aristas de control.
3. **Operon-mapper/DOOR**: benchmark de operones.
4. **FANMOD/PyMotifCounter**: motivos de 3–4 nodos.
5. **Cytoscape/iPath**: exportación, no visor propio.
6. **Créditos**: cada herramienta nueva entra en `CREDITOS.md` y
   `provenance/sources.tsv`; revisar licencia antes de empaquetar.

## 5. Enlaces

- GapMind: [mSystems 2020](https://doi.org/10.1128/mSystems.00291-20)
- gapseq: [GitHub](https://github.com/jotech/gapseq) · [paper](https://doi.org/10.1186/s13059-021-02295-1)
- CarveMe: [GitHub](https://github.com/cdi-monash/carveme)
- RegulonDB: [web](https://regulondb.ccg.unam.mx/)
- RegPrecise: [web](https://regprecise.lbl.gov/)
- Abasy Atlas: [paper](https://doi.org/10.1093/database/baw089)
- DOOR: [web](http://csbl.bmb.uga.edu/DOOR/)
- Operon-mapper: [web](https://biocomputo.ibt.unam.mx/operon_mapper/) · web caído; usar Docker/imagen y salida cacheada, ver [`OPERON_MAPPER_INTEGRATION.md`](OPERON_MAPPER_INTEGRATION.md)
- FANMOD/PyMotifCounter: [GitHub](https://github.com/aanastasiou/pymotifcounter)
- Cytoscape: [web](https://cytoscape.org/)
- iPath: [web](https://pathways.embl.de/)
- KEGG Mapper: [web](https://www.kegg.jp/kegg/mapper/)

## 5.1 Herramientas del sitio biocomputo

Inventario: [`BIOCOMPUTO_TOOLS.md`](BIOCOMPUTO_TOOLS.md). Prioridad:
ProOpDB (operones), PhyloString (relaciones), GATE/GeConT (si vuelven),
reaCTS (reacciones).

## 6. Conclusión

No hay una sola herramienta que haga “genoma → anotación → lazo de control →
rescate → experimento” con procedencia y límites. Hay muchas que resuelven una
capa. La estrategia correcta es **orquestar y acreditar**, no reescribir.
