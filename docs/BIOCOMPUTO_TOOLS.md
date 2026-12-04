# Herramientas de biocomputo.ibt.unam.mx

> **Última modificación:** 2026-11-28
> **Qué es:** inventario de herramientas del sitio y qué podríamos asimilar.
> **Estado:** el listado de Operon-mapper es un directorio Apache, no el CGI.

## 1. Operon-mapper

```text
https://biocomputo.ibt.unam.mx/operon_mapper/
```

Hoy devuelve:

```text
Index of /operon_mapper
```

No el formulario CGI. El formulario estático no procesa jobs.

Sí existe:

- imagen Docker `biocomputo/operon-mapper:v1.04`;
- salida cacheada de E. coli K-12 (`eco_normal_sin_gff`).

Ya se ejecutó Docker y se comparó:

```text
Operon-mapper intervalo F1 0.803
nuestro F1             0.810
```

No se adopta como superior.

## 2. Otras herramientas del sitio

| Herramienta | Tipo | Estado HTTP | Qué aporta | ¿Asimilar? |
|---|---|---|---|---|
| **ProOpDB** | base de datos | 200 página, endpoint 404 | operones predichos | **archivado: no disponible** |
| **PhyloString** | web | 200 | relaciones funcionales | **archivado: sin integración** |
| **GATE** | web | 404 | iniciación traduccional | **archivado: no disponible** |
| **GeConT** | web | 404 | contexto génico | **archivado: no disponible** |
| **reaCTS** | tool | 404 | patrones de reacción | **archivado: no disponible** |
| **ProtAlign3D** | web | 200/404 variable | comparación de estructuras 3D | después |
| **CGto2D** | web | variable | GC codificante vs estructura proteica | no prioritario |
| **RiRi-DT** | web | — | diseño de riboreguladores | no para anotación |
| **WebSRI** | web | — | sRNA | futuro ARN |
| **PGPG** | web | — | genomas/proteomas procariotas | datos |
| **Mutacurve** | web | — | mutaciones que eliminan curvatura | no prioritario |
| **Homograph** | tool | — | homología/ortología genómica | posible |
| **IRES** | tool | — | IRES en hongos | fuera de bacterias |

## 3. Decisión

Estas herramientas quedan **fuera del backlog** hasta que exista una instancia
estable y con salida verificable:

```text
ProOpDB      endpoint 404
PhyloString  sin API usada
GATE         404
GeConT       404
reaCTS       404
```

No se consideran pendientes ni se reintentan en esta versión.

## 4. Regla

```text
herramienta disponible ≠ herramienta mejor
herramienta externa → external_candidate
comparar en el mismo gold
```

## 5. Créditos

No se usó ninguna de estas herramientas nuevas todavía. Si se integran:

- ProOpDB;
- PhyloString;
- GATE;
- GeConT;
- reaCTS.

Cada una debe entrar en [`CREDITOS.md`](../CREDITOS.md) y
[`provenance/sources.tsv`](../provenance/sources.tsv).

## 6. Enlaces

- [Operon-mapper](https://biocomputo.ibt.unam.mx/operon_mapper/)
- [ProOpDB](https://biocomputo.ibt.unam.mx/proopdb/index.html)
- [PhyloString](https://biocomputo.ibt.unam.mx/phylostring/index.html)
- [ProtAlign3D](https://biocomputo.ibt.unam.mx/prot_align/index.html)
- [CGto2D](https://biocomputo.ibt.unam.mx/gcto2d/index.html)
