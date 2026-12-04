# Paisaje de herramientas: tipo de cavidad y función

> Revisión rápida de literatura/GitHub, no una revisión sistemática.
> Conclusión: existen detectores y predictores especializados; no encontré
> un único modelo abierto que clasifique cavidades bacterianas en
> catalítica / efectora / DNA-binding / interfaz.

## Herramientas relevantes

| Herramienta | Qué hace | Qué no hace | Disponibilidad |
|---|---|---|---|
| **P2Rank** | Detecta y rankea ligand-binding pockets con ML | No clasifica tipo funcional | [GitHub](https://github.com/rdk/p2rank) |
| **M-CSA** | Residuos catalíticos curados | No detecta pockets; no cubre todas las familias | [M-CSA](https://www.ebi.ac.uk/thornton-srv/m-csa/) |
| **COACH / COFACTOR** | Predicen sitios de unión a ligando/cofactor | No separan efector vs catalítico; sesgo a ligandos | [COACH](https://zhanggroup.org/COACH/) |
| **AlloSite / AlloPred / ALLO** | Predicen sitios alostéricos | No son clasificadores generales de tipo de pocket | Revisión [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12368853/) |
| **GraphSite** | Predice sitios de unión a ADN | No distingue catálisis ni efector | [GitHub](https://github.com/biomed-AI/GraphSite) |
| **PocketMaster** | Analiza, alinea y agrupa pockets | No asigna función | [Nature Sci Rep](https://www.nature.com/articles/s41598-026-47960-2) |
| **TF-MAPS** | Mapea función/alostería en proteínas DNA-binding | Experimental/especializado; no es un clasificador general | [Nature NSMB](https://www.nature.com/articles/s41594-026-01908-2) |
| **ProFunc** | Anotación funcional estructural | Servicio web listado en bio.tools; disponibilidad a verificar | [bio.tools/profunc](https://bio.tools/profunc) |

## Lo que sí existe

- **Detección de cavidades**: P2Rank, fpocket, PocketMaster.
- **Sitio catalítico**: M-CSA, CSA, COACH/COFACTOR.
- **Sitio alostérico**: AlloSite, AlloPred, ALLO.
- **DNA-binding**: GraphSite y predictores similares.
- **Comparación de pockets**: PocketMatch, PocketMaster.

## Lo que no encontré como producto único

Un modelo abierto que, para una cavidad bacteriana, devuelva:

```text
catalytic | effector | allosteric | DNA-binding | interface | unknown
```

con:

- multi-label;
- calibración por tipo;
- estructuras AF2;
- sigma/represores bacterianos;
- separación train/test por familia;
- probabilidad calibrada.

## Implicación para el proyecto

No hay que inventar el detector desde cero.

Hay que **integrar**:

```text
P2Rank       -> cavidad y score
M-CSA        -> residuos catalíticos
COACH        -> ligando/cofactor
AlloSite     -> prior alostérico
GraphSite    -> prior DNA-binding
PocketMaster -> comparación/alineamiento
```

y añadir lo que falta:

```text
pocket_type multi-label
features bacterianas
calibración por rama
etiquetas de efector/represor
```

## Estrategia recomendada

### Fase 1: meta-anotador por reglas

Para cada pocket P2Rank:

```text
si solapa M-CSA -> catalytic_candidate
si solapa contactos ADN -> dna_binding_candidate
si solapa efector conocido -> effector_candidate
si solapa interfaz PPI -> interface_candidate
si no -> unknown
```

Sin modelo entrenado. Solo intersección de evidencia.

### Fase 2: features

```text
score, residuos, volumen/profundidad, hidrofobicidad,
carga, metal, ADN, ligando, conservación, pLDDT
```

### Fase 3: modelo

Solo si hay etiquetas suficientes:

- multi-label;
- split por familia/proteína;
- calibración por tipo;
- sin reutilizar el mismo complejo.

## Regla

> **La contribución del proyecto no es “otro P2Rank”. Es la integración
> multi-evidencia y la calibración específica para sigma, represores y
> enzimas bacterianas.**

## Aclaración: herramienta vs base de datos vs servicio

| Nombre | Tipo | ¿En pipeline? | Estado local |
|---|---|---|---|
| **P2Rank** | Herramienta standalone (Java) | **Sí**, F3 | `.local/bin/p2rank` |
| **Foldseek** | Herramienta standalone | **Sí**, F1 | `.local/bin/foldseek` |
| **EnzyMM** | Herramienta standalone | **Sí**, F2 | `.venv/bin/enzymm` |
| **M-CSA** | **Base de datos** de residuos/plantillas | **Sí**, vía EnzyMM | plantillas `jess_templates_20230210` |
| **COACH / COFACTOR** | Servidor web/herramienta | No | No instalado |
| **AlloSite / AlloPred / ALLO** | Predictores web/herramientas | No | No instalado |
| **GraphSite** | Herramienta/modelo (GitHub) | No | No instalado |
| **PocketMaster** | Herramienta de análisis de pockets | No | No instalado |
| **PocketMatch** | Algoritmo/herramienta de comparación | No | No instalado |
| **fpocket** | Herramienta de detección | No | No instalado |
| **ProFunc** | Servicio web | No | Catalogado en bio.tools; no invocado |
| **CSA / M-CSA / ASBench** | Bases de datos/benchmarks | Parcial M-CSA | M-CSA vía EnzyMM |

## Lo que ya tenemos

```text
F1 Foldseek       -> tool
F2 EnzyMM         -> tool
   M-CSA          -> database/templates
F3 P2Rank         -> tool
```

No hay que reinstalar esas tres.

## Lo que sería nuevo

```text
COACH/COFACTOR    -> prior ligando/cofactor (opcional)
GraphSite         -> prior DNA-binding (opcional)
AlloSite          -> prior alostérico (opcional)
PocketMaster      -> comparación/alineamiento (opcional)
```

No son bases de datos; son herramientas/servicios.

## Decisión

No construir una pipeline genérica nueva.  
Construir una **capa de evidencia de pockets** que:

- consume P2Rank ya instalado;
- consume M-CSA vía EnzyMM;
- consume Foldseek ya instalado;
- añade opcionalmente herramientas externas;
- no reanota GO/EC/ortología/dominios.

Esto es una **extensión especializada**, no un reemplazo de la pipeline.

## Registro de integración

Código:

```text
webapp/external_services.py
```

Estados:

```text
installed   -> P2Rank, Foldseek, EnzyMM, M-CSA
cataloged   -> ProFunc, COACH, COFACTOR, AlloSite, AlloPred,
               GraphSite, PocketMaster, PocketMatch, fpocket
```

Regla:

> `cataloged` no significa usado. La GUI y los informes deben distinguir
> “disponible” de “ejecutado”.

Los créditos incluyen cada servicio en `webapp/credits.py` y una línea corta
en `SHORT`.

## Estado real de ProFunc (2026-11-27)

- bio.tools mantiene ficha: <https://bio.tools/profunc>
- Endpoint EBI: <https://www.ebi.ac.uk/thornton-srv/databases/profunc/>
- Respuesta HTTP: 200
- Contenido: “The service you have requested has been retired and is no longer available.”

Conclusión:

```text
bio.tools: ficha disponible
EBI endpoint: retirado
integración automática: bloqueada
```

Adaptador:

```text
webapp/profunc_adapter.py
scripts/structure/26_profunc_check.py
```

No envía PDB, no usa email y no simula resultados.  
Si aparece un espejo operativo, se cambia `PROFUNC_URL` y se valida de nuevo.

## ¿Hay que descargar algo de estos servicios?

| Servicio | Tipo | ¿Descargar base de datos? | Qué haría falta |
|---|---|---|---|
| ProFunc | Servicio web | No | Enviar PDB + email; endpoint EBI retirado |
| COACH | Servidor web | No para usarlo por web | Si se quiere local: código + plantillas/modelos |
| COFACTOR | Servidor web | No para usarlo por web | Si se quiere local: código + librerías |
| AlloSite | Servidor web | No | Consulta por estructura; sin API estable verificada |
| AlloPred | Servidor web | No | Consulta por estructura; sin API estable verificada |
| GraphSite | Herramienta/modelo | No es una base de datos | Clonar repo + pesos del modelo |
| PocketMaster | Herramienta | No es una base de datos | Instalar software |
| PocketMatch | Herramienta/algoritmo | No es una base de datos | Compilar/instalar |
| fpocket | Herramienta | No es una base de datos | Instalar binario |
| M-CSA | **Base de datos** | **Sí** | Ya viene en las plantillas de EnzyMM |
| P2Rank | Herramienta | No | Ya instalado |
| Foldseek | Herramienta | No | Ya instalado |
| EnzyMM | Herramienta | Usa M-CSA | Ya instalado |

## Regla

```text
web service  -> se consulta por estructura, no se descarga entero
tool         -> se instala; no necesariamente trae base de datos
database     -> sí se descarga/actualiza (M-CSA)
```

## Lo que hemos descargado

- metadatos de bio.tools para ProFunc; no resultados;
- ningún dato de COACH, COFACTOR, AlloSite, AlloPred, GraphSite,
  PocketMaster, PocketMatch ni fpocket.

## Integración realista

1. `fpocket` y `PocketMatch`: instalación local; no requieren DB.
2. `GraphSite`: repo + pesos; requiere validar.
3. `PocketMaster`: software; requiere validar.
4. `COACH/COFACTOR/AlloSite/AlloPred`: web o instalación pesada; no bloquear v4.
5. `ProFunc`: bloqueado por retiro del endpoint EBI.

No se descargan “resultados” de estos servicios sin ejecutar una consulta.
Si se ejecuta una consulta, el resultado se guarda con:

```text
source
evidence
with_from
fecha
url
versión
```

## Estado de instalación local (2026-11-27)

### fpocket: instalado y probado

```text
binario: ~/.local/bin/fpocket
prueba: 102L.pdb
salida: 102L_out/102L_info.txt
pockets: 3 (score 0.200, 0.132, 0.078)
volumen: 1623.394, 348.220, ...
```

No está integrado al pipeline todavía; solo instalado y validado.

### PocketMatch: no integrado

- Repo: `1337deepesh/PocketMatch_v2.0`.
- Compila en 64-bit.
- `pocketmatch-cabbage` y `pocketmatch` producen **segfault** con `Sample_pockets`.
- No se deja en `~/.local/bin`.
- Estado: `unavailable`.

No se declara integrado ni se usa para comparar pockets.

## fpocket: adaptador disponible

```text
webapp/fpocket_adapter.py
scripts/structure/27_fpocket_descriptors.py
```

Produce score, druggability, volumen, SASA, hidrofobicidad, carga y flexibilidad.
No extrae residuos todavía y no está conectado al scoring.

---

_Última modificación: 2026-11-26._
