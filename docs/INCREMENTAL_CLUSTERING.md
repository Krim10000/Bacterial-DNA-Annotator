# Clustering incremental al agregar proteínas

## Regla

No rehacer todo por cada lote.

```text
nuevas proteínas
→ buscar contra el conjunto existente
→ asignar a familia
→ las que no asignan crean familia nueva
→ revisión periódica global
```

## Dos niveles

### Asignación provisional

Cada proteína nueva se busca contra:

- todas las proteínas existentes, o
- los representantes + miembros.

Si supera el umbral:

- se asigna a `FAM_xxxx`;
- estado `provisional`.

Si no:

- crea `FAM_new`;
- estado `provisional`.

### Reclustering global

Cada cierto volumen:

- se vuelve a clusterizar todo;
- se reconcilian IDs;
- se consolidan familias.

## Umbrales

Secuencia:

```text
identidad ≥30–50%
cobertura ≥80%
```

Estructura:

```text
Foldseek evalue ≤1e-3
o TM-score ≥0,5
```

## Por qué no confiar solo en asignación

El clustering global puede cambiar:

- una proteína nueva puede unir dos familias;
- una familia puede dividirse;
- un representante puede cambiar.

Por eso:

- `provisional` no es `stable`;
- se reconcilia antes de publicar.

## IDs estables

- `FAM_0001` se mantiene si la familia persiste.
- Si hay fusión: conservar el ID más antiguo y crear alias.
- Si hay división: sufijos `FAM_0001a`, `FAM_0001b`.
- Guardar tabla `old_id → new_id`.

## Caché

No repetir:

- P2Rank por PDB ya calculado;
- M-CSA por representante ya calculado;
- AlphaFill por estructura ya calculada;
- vecindad por genoma ya procesado.

Solo recalcular:

- proteínas nuevas;
- familias cuyo representante cambió.

## Frecuencia

Recluster global:

- al terminar las 2.570;
- antes de publicar;
- cada +500 proteínas;
- si muchas nuevas quedan sin asignar.

## Esquema

```text
family_id
protein_id
method
score
assignment_status   provisional|stable
cluster_version
representative
```

## Ventaja

- no se pierde trabajo;
- se puede publicar una versión;
- se corrige con nueva evidencia;
- el costo es incremental.

## Regla

> **Asignación incremental para avanzar; reclustering global para publicar.**

---

_Última modificación: 2026-11-26._
