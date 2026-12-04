# Autopoiesis: la bacteria como red que se produce a sí misma

> **Última modificación:** 2026-11-28
> **Qué es:** principio orientador de la última etapa. No es una metáfora
> decorativa: cambia qué brecha se prioriza y qué se considera “cierre”.
> **Regla:** una brecha en el límite, la información, la energía o un cofactor
> puede romper la autopoiesis; una reacción catabólica periférica, no
> necesariamente.

## 1. Definición

En la formulación de Maturana, Varela y Uribe (1974), un sistema autopoiético
es una **red de procesos** que:

1. produce continuamente los componentes que la constituyen;
2. mantiene un **límite** que la separa del entorno;
3. se reproduce como red, no como una copia de moléculas aisladas;
4. está acoplado estructuralmente a su entorno sin que el entorno especifique
   su organización.

La **organización** es la red de relaciones; la **estructura** es la
realización concreta (enzimas, lípidos, genoma). La bacteria puede cambiar de
estructura —mutar, perder genes, adquirir plásmidos— y conservar la
organización autopoiética.

## 2. Traducción operativa para el anotador

```text
límite          membrana, peptidoglicano, LPS, teichoico, lípidos
catálisis       enzimas, chaperonas, proteasas, cofactores
información     DNA, RNA, nucleótidos, aminoácidos, ribosoma, tRNA
energía/redox   ATP, NAD(P), quinonas, citocromos, Fe-S, hemo
cofactores      biotina, tiamina, riboflavina, piridoxal, cobalamina,
                SAM, molibdopterina, lipoato
reparación      respuesta a estrés, reparación de DNA, proteostasis
```

Una red es autopoiética si, dado un conjunto de nutrientes, puede producir los
componentes de esas capas que necesita para seguir funcionando. Si falta una
enzima de una de esas capas, la red no se cierra.

## 3. Qué cambia en el análisis de brechas

No todas las brechas son equivalentes:

| Capa | Ejemplo | Prioridad autopoiética |
|---|---|---|
| Límite | lípido de membrana, peptidoglicano | alta |
| Información | nucleótido, aminoácido, tRNA | alta |
| Energía | ATP, quinona, citocromo | alta |
| Cofactor | biotina, Fe-S, hemo, SAM | alta/ media |
| Redox | glutatión, tiorredoxina | media |
| Central | acetil-CoA, succinato | media |
| Catabolismo periférico | degradación de un azúcar raro | baja |

Pero **alta prioridad no es cierre confirmado**. Una brecha de límite puede
estar cubierta por un transportador, una enzima homóloga o un precursor del
hospedador.

## 4. Rutas de cierre

Para cada brecha, el pipeline reporta una pista:

```text
enzyme_homolog                 homólogo fuerte
transport_or_import           transportador o importación
thermo_direction              dirección/ΔG no resuelta
cofactor_biosynthesis_or_scavenging
unknown
```

Cerrar requiere, según el caso:

- enzima con actividad medida;
- transportador funcional;
- dirección termodinámica resuelta;
- biosíntesis o captación del cofactor;
- complementación/experimento.

Ninguna tabla actual convierte una pista en `confirmed`.

## 5. Black Queen y dependencia

La autopoiesis no implica que cada bacteria fabrique todo. La **Black Queen
Hypothesis** (Morris et al. 2012) explica la pérdida adaptativa de funciones
cuando el producto está disponible en la comunidad. Una “brecha” puede ser:

- una pérdida real que se compensa por el entorno;
- una dependencia del hospedador;
- un gen no detectado;
- una ruta alternativa no modelada.

Por eso una brecha de cofactor o de límite no siempre es letal: puede ser una
**dependencia ecológica**.

## 5.1 Evidencia curada para rellenar vacíos

Dos productores nuevos alimentan la priorización autopoiética sin cerrar
brechas:

```text
go_orthology      GO transferida por ortología con ISS/IEA y taxón fuente
curated_pathways  pasos de rutas P1/P2/P3 evaluados por especie
```

Reglas:

- `curated_pathways` usa plantillas de K-12/B. subtilis y otras bacterias
  conocidas, pero **no copia** la ruta;
- un paso `no_homolog` no prueba ausencia;
- `partial` no prueba ruta funcional;
- `go_orthology` transfiere función, no reacción;
- la autopoiesis decide **prioridad**, no cierre;
- un vacío solo se rellena con evidencia experimental, transportador,
  homólogo fuerte o complementación.

Ver [`RNA_GO_CURATED_PATHWAYS.md`](RNA_GO_CURATED_PATHWAYS.md).

## 6. Cómo lo usa el proyecto

```bash
python scripts/metabolism/50_autopoietic_gap_score.py
```

Salidas:

```text
reports/autopoietic_gap_scores.tsv
reports/autopoietic_gap_summary.json
docs/AUTOPOIETIC_GAP_ANALYSIS.md
```

Resumen generado: [`AUTOPOIETIC_GAP_ANALYSIS.md`](AUTOPOIETIC_GAP_ANALYSIS.md).
Hotspots recurrentes: [`AUTOPOIETIC_HOTSPOTS.md`](AUTOPOIETIC_HOTSPOTS.md).

Campos:

```text
layer              boundary | information | energy | cofactor | redox | central | repair | other
status             estado de la brecha
open_gap           sí/no
closure_hint       enzima | transporte | termodinámica | cofactor | unknown
autopoietic_score  peso de la capa × prioridad alta
risk               high | medium | low
```

No modifica `gap_interpretation.tsv`; solo lee.

## 7. Cómo leer el resultado

Resultado actual: de 1.467 brechas de riesgo alto, **1.186** apuntan a
dirección termodinámica no resuelta, **188** a ruta desconocida, **49** a
transporte y **44** a cofactor. El cuello no es solo “falta un homólogo”.

1. Filtrar `risk=high` y `open_gap=yes`.
2. Ordenar por `autopoietic_score`.
3. Mirar `closure_hint`:
   - `enzyme_homolog` → validar homólogo/dominio;
   - `transport_or_import` → buscar transportador;
   - `thermo_direction` → resolver dirección;
   - `cofactor...` → biosíntesis/captación.
4. Cruzar con `evidence`, `complexes` y `pockets`.
5. Declarar `candidate`, nunca `confirmed`.

## 8. Límites

- Un modelo metabólico es una aproximación; la biomasa no es una lista fija.
- La dirección de Rhea puede ser arbitraria (`UN`).
- La autopoiesis no identifica la enzima: solo dice qué capa es crítica.
- No todos los cofactores son esenciales en todas las condiciones.
- Una brecha puede ser una dependencia ecológica, no un defecto.
- El cierre real es experimental.

## 9. Referencias

- Varela, F. J., Maturana, H. R., & Uribe, R. (1974). *Autopoiesis: the
  organization of living systems, its characterization and a model*.
  BioSystems 5(4):187–196. DOI:
  [10.1016/0303-2647(74)90031-8](https://doi.org/10.1016/0303-2647(74)90031-8).
- Maturana, H. R., & Varela, F. J. (1980). *Autopoiesis and Cognition: The
  Realization of the Living*. D. Reidel.
- Rosen, R. (1991). *Life Itself: A Comprehensive Inquiry into the Nature,
  Origin, and Fabrication of Life*. Columbia University Press.
- Hutchison, C. A. et al. (2016). *Design and synthesis of a minimal bacterial
  genome*. Science 351:aad6253. DOI:
  [10.1126/science.aad6253](https://doi.org/10.1126/science.aad6253).
- Morris, J. J., Lenski, R. E., & Zinser, E. R. (2012). *The Black Queen
  Hypothesis: evolution of dependencies through adaptive gene loss*. mBio
  3:e00036-12. DOI:
  [10.1128/mBio.00036-12](https://doi.org/10.1128/mBio.00036-12).
- Feist, A. M. et al. (2007). *A genome-scale metabolic reconstruction for
  Escherichia coli K-12 MG1655*. Molecular Systems Biology 3:121. DOI:
  [10.1038/msb4100155](https://doi.org/10.1038/msb4100155).

## 10. Frase

**La bacteria no es una lista de genes: es una red que se produce. Anotar es
preguntar qué componentes de esa red faltan para que la red siga produciéndose.**

## Reconstrucción y conservación

Ver [`RECONSTRUCTION_FROM_DNA.md`](RECONSTRUCTION_FROM_DNA.md):
GO es pista, no cierre; conservación de materia; faltantes explícitos.
