# Cobertura de pockets de sigma: estado real

> **Hallazgo:** la tabla de P2Rank actual **no contiene sigmas**.
> Kaggler solo tiene blancos desconocidos; los sigma son proteínas conocidas.

---

## 1. Números

| Métrica | Valor |
|---|---:|
| Sigma factors del proyecto | **5.993** |
| Sigma contables | **2.135** |
| Genomas | 401 |
| Sigma con match exacto en Kaggler | **0** |
| Sigma con pocket P2Rank propio | **2.790** |
| Sigma contables con pocket | **1.439** |
| Accesiones sigma con PDB/AFDB | **209/211** |
| Pockets de sigma | **7.895** |

El match contra Kaggler fue 0 porque Kaggler no contiene sigma; el pocket
propio se generó bajando AFDB y corriendo P2Rank sobre 209 accesiones únicas.

## 2. Por qué

Kaggler no pliega “todas las proteínas”: pliega **blancos desconocidos**
seleccionados (`UNCHAR_UNIQUE_3931`). Los sigma factors son proteínas ya
anotadas, así que no están en ese conjunto.

```text
Kaggler: 2.436 estructuras de blancos desconocidos
Sigma:   5.993 factores conocidos
Intersección: 0
```

## 3. Consecuencia

Ahora sí se puede responder:

- **2.790/5.993** sigma genes tienen pocket;
- **1.439/2.135** sigma contables tienen pocket;
- **7.895** pockets en total;
- **2** accesiones sin AFDB (`P43344`, `Q26544`).

La tabla `sigma_pockets.tsv` es de **monómeros sigma**, no de complejos.

## 4. Qué hace falta

1. Manifest de estructuras de sigma:
   - AFDB;
   - PDB;
   - ESMFold propio;
   - AlphaFold-Multimer si hay complejo.
2. P2Rank sobre esas estructuras.
3. Mapeo `sigma_id` → `gene_id` → estructura.
4. Separar:
   - pocket del sigma;
   - pocket del complejo sigma–ADN;
   - pocket del complejo sigma–anti-sigma.

## 5. Prioridad

- K-12/Subtilis: sigma conocidos; buscar AFDB/PDB.
- 401 genomas: 2.135 contables; priorizar por familia y contexto.
- No plegar 5.993 de una; empezar por contables.

## 6. Frase

**La cobertura de pockets de sigma es 0/5.993, no porque P2Rank falle, sino
porque Kaggler no contiene sigma. Para pockets de sigma hace falta un manifest
de estructuras de sigma y correr P2Rank sobre ellas.**

---

_Última modificación: 2026-11-27._
