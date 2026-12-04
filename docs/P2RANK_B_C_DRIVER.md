# Driver P2Rank: terminar B y seguir con C

> **Objetivo:** cuando termine tier B, arrancar tier C automáticamente, sin
> esperar intervención. C se usa para **cobertura/baja confianza**, no para
> sitios finos.

---

## 1. Uso

```bash
bash scripts/sigma/107_run_b_then_c.sh
```

Log:

```text
/tmp/p2rank_B_C_driver.log
```

El driver:

1. corre B en bloques de 20, `--missing`, 8 workers;
2. cuenta cuántas B tienen `predictions.csv`;
3. cuando B ≥597, pasa a C;
4. corre C en bloques de 20;
5. termina cuando C ≥500.

---

## 2. Estado esperado

| Tier | Estructuras |
|---|---:|
| A | 616 (completo) |
| B | 597 |
| C | 500 |

---

## 3. Qué significa C

C = pLDDT < 0,70. No es “proteína mala”: es **baja confianza / posible falta
de molde**. Se generó plegándolo nosotros; sus pockets no se usan para
residuos catalíticos hasta que el modelo mejore.

---

## 4. Salidas

```text
data/sigma/structures/p2rank_tier_b/pockets.tsv
data/sigma/structures/p2rank_tier_c/pockets.tsv
```

La GUI descubre `p2rank_tier_*` y muestra el tier; los pockets C quedan
etiquetados como C.

---

## 5. Límites

- C no valida función.
- C no sirve para interfaz/ipTM/PAE.
- C puede tener pockets artefactuales por baja confianza.
- El driver es reanudable, pero si se corta hay que relanzarlo.
- No reemplaza el modelado GPU.

---

## 6. Frase

**B y C corren solos con el driver; C es pliegue propio con baja confianza, no una conclusión
de residuo. La GUI los muestra con su tier para que nadie confunda un pocket C
con un sitio confiable.**

---

_Última modificación: 2026-11-26._
