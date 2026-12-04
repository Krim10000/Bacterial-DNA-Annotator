# Qué significa tier A/B/C (y qué no)

> **Corrección:** tier C **no** es “proteína mala” ni “cobertura”. Es un
> **pliegue propio de Kaggler** porque el catálogo no calzaba, y el modelo tiene
> **baja confianza** (pLDDT < 0,70). El origen y la confianza son ejes
> distintos. Plegarla desde cero es la respuesta correcta.

---

## 1. Cuatro ejes distintos

| Eje | Pregunta | Dónde vive |
|---|---|---|
| `catalog_match` | ¿hay homólogo/estructura cercana? | Foldseek/DIAMOND/catálogo |
| `model_confidence` | ¿el modelo es confiable? | pLDDT/pTM |
| `site_evidence` | ¿hay ligando/pocket/sitio? | P2Rank/AlphaFill/UniProt |
| `origin` | ¿de dónde salió el modelo? | `self_folded_kaggle` / `catalog` |

Tier A/B/C describe **solo** `model_confidence`.

No dice:

- si la proteína es importante;
- si es novel;
- si tiene función;
- si el pocket es real.

---

## 2. Tier C

C = pLDDT < 0,70, y en este set su origen es **pliegue propio de Kaggler** porque
no había un molde cercano. No es una etiqueta de calidad biológica.

En el corte actual:

| Tier | n | pLDDT mediano |
|---|---:|---:|
| A | 616 | 0,85 |
| B | 597 | 0,75 |
| C | 500 | **0,62** |

C puede ser:

- proteína sin molde cercano;
- familia con homólogos lejanos;
- región intrínsecamente desordenada;
- modelo ESMFold que todavía se puede mejorar.

**C es una cola de prioridad para plegar/mejorar, no un descarte.**

---

## 3. Qué hacer con C

1. **Plegar de nuevo** con mejor modelo/plantilla.
2. Recalcular pLDDT/pTM.
3. Reasignar tier: si sube a B/A, se promueve.
4. Calcular pLDDT **local** del pocket.
5. Usar C solo para presencia/fold/cobertura mientras no mejore.

---

## 4. Qué no hacer

- No decir “C no sirve” como si la proteína no existiera.
- No usar C para residuos catalíticos.
- No usar C para interfaz/ipTM/PAE.
- No meter C en la misma tabla que A/B sin marcar `low_confidence`.
- No confundir “sin molde” con “sin función”.

---

## 5. Regla práctica

```text
A: modelo confiable → sitios/pockets/interfaz
B: modelo razonable → hipótesis
C: modelo de baja confianza → plegar/mejorar/priorizar
C_local_alto: pocket con pLDDT local alto → hipótesis acotada
```

---

## 6. Frase

**C no es basura: es el conjunto de proteínas que el catálogo no explica bien y
que estamos plegando para mejorar. Mientras el modelo siga en 0,62, no alcanza
para residuos; cuando el nuevo plegado suba pLDDT/pTM, se promueve.**

---

_Última modificación: 2026-11-26._
