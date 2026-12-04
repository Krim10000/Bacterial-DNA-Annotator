# Literatura consolidada: factores sigma

> **Última modificación:** 2026-11-27
> **Estado:** revisiones cerradas (7 documentos, ~8.000 líneas, ~350 referencias
> verificadas); pendientes solo búsquedas dirigidas a huecos concretos.
> **Alcance:** biología, predicción, bases de datos, generalización,
> arquitecturas alternativas, contexto/regulón y estructura de factores sigma
> bacterianos.
> **Regla:** cada afirmación debe poder rastrearse a un DOI/PMID/URL. Si no está
> verificado, se marca como no verificado.

Esta carpeta es la fuente bibliográfica del módulo [`sigma`](../modules/sigma/README.md)
y de las decisiones de producto sobre conteo, orthogroup, promotores y
confianza. Los documentos largos conservan la revisión completa; este archivo
es la **síntesis y el índice**.

## Documentos

| Documento | Pregunta | Líneas | Referencias |
|---|---|---:|---:|
| [`literatura_sigma_biologia.md`](literatura_sigma_biologia.md) | familias, dominios, ortología, conteos | 960 | 52 + 11 Pfam |
| [`literatura_sigma_prediccion.md`](literatura_sigma_prediccion.md) | predictores de promotor/sigma | 910 | 37 |
| [`literatura_sigma_bases_datos.md`](literatura_sigma_bases_datos.md) | TSS/sigma curados y licencias | 696 | 15 bases |
| [`literatura_sigma_generalizacion.md`](literatura_sigma_generalizacion.md) | LOSO/LOCO, transferencia, negativos | 1.129 | 57 |
| [`literatura_sigma_alternativos.md`](literatura_sigma_alternativos.md) | arquitecturas y motivos alternativos | 1.016 | 48 |
| [`literatura_sigma_contexto.md`](literatura_sigma_contexto.md) | contexto y regulón | 2.150 | 74 |
| [`literatura_sigma_estructura.md`](literatura_sigma_estructura.md) | estructura, dominios, bolsillos | 1.127 | 66 |

## Lo que la literatura sostiene

1. No hay un panel universal de seis sigma.
2. Los nombres nativos no son ortología.
3. Los conteos varían: 1 en *M. genitalium*, 7 en *E. coli*, 17–18 en
   *B. subtilis*, 24 en *P. aeruginosa*, 65–66 en *S. coelicolor*.
4. PF04997 no es sigma; es Rpb1.
5. σ54 exige geometría −24/−12 y un activador.
6. σ38 se solapa con σ70.
7. ECF tiene subgrupos y una base puede cambiar el regulón.
8. Solo RegulonDB (K-12) y DBTBS (*B. subtilis*) tienen TSS+sigma; BSGatlas es
   derivado.
9. El “gold DBTBS” local es BSGatlas: 1.777/2.226 Nicolas-only; 430 estrictos.
10. Las 400 no tienen gold sigma-TSS; no se puede reportar accuracy.
11. El top-1 premia el prior; macro-F1 y cobertura son necesarios.
12. La generalización requiere LOSO/LOCO y negativos.
13. El contexto prioriza, no prueba. Predice mejor el módulo/condición que la
    identidad del sigma.
14. GBA está confundido por multifuncionalidad y densidad de anotación.
15. La cobertura de contexto es limitada: ~37–50 % de genes en el benchmark de
    *M. genitalium*; operones con sensibilidad 30–50 % en *E. coli*.
16. RegulonDB y EcoCyc no son independientes: comparten curación y códigos ECO.
17. La circularidad tiene al menos 10 formas; hace falta provenance holdout.
18. En nuestros datos, K-12 no gana (escala 0); *B. subtilis* sube +13,70 pp,
    pero gold y tablas comparten BSGatlas/DBTBS.
19. La estructura informa familia/dominios/integridad/interfaz, no promotor.
20. Los bolsillos de sigma son de DNA/interfaz o metales/ADP en
    anti-sigma/RNAP; no son ligandos funcionales que decidan el promotor.
21. AlphaFold/PDB sirven para validar arquitectura y truncamientos; pLDDT/PAE
    no son evidencia de función.
22. Foldseek/pockets no asignan función por sí solos.

## Lo que no se puede afirmar

- Que un número de sigma coincida con la literatura.
- Que un nombre local equivalga a una familia global.
- Que una PWM única modele todos los promotores.
- Que una asociación contextual sea función.
- Que una estructura/bolsillo decida el promotor.
- Que haya precisión en las 400 sin gold.

## Implicaciones para el producto

El producto no es “contar sigma como la literatura”. Es:

```text
inventario por especie
+ orthogroup
+ estado conocido/desconocido
+ evidencia de promotor
+ contexto/regulón
+ hipótesis funcional
+ confianza
+ abstención
```

Por eso el módulo `sigma` reporta evidencia separada, confianza y
`unresolved`, en vez de un número único por especie.

## Huecos de literatura todavía abiertos

Solo búsquedas dirigidas; no hace falta otra revisión amplia:

- ECF por subgrupo;
- σ38 vs σ70;
- σ54 y activadores;
- gold TSS multi-especie;
- provenance holdout y validación LOSO/LOCO.

## Cómo citar y actualizar

- Cada documento contiene DOI/PMID verificados. Para una afirmación del
  producto, cita el documento y la sección; no cites de memoria.
- Al añadir una referencia, actualiza la tabla de este índice y la fecha.
- Si una revisión contradice otra, no se borra: se añade una nota de
  discrepancia y se decide con la evidencia más fuerte.
- Los datos y herramientas citados aquí se acreditan en
  [`CREDITOS.md`](../CREDITOS.md).

## Documentación relacionada

- [Módulo sigma](../modules/sigma/README.md)
- [Conjunto sigma](../docs/SIGMA_SET.md)
- [Créditos de sigma](../docs/SIGMA_CREDITS.md)
- [Índice de documentación sigma](../docs/SIGMA_DOCS_INDEX.md)
