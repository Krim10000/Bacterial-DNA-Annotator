# Reguladores intermedios: proteínas que se unen al regulador

> **Pregunta:** ¿podemos identificar proteínas que se unen a un represor o
> activador (anti-sigma, anti-activador, sensor, chaperona)?
>
> **Respuesta:** sí, como **candidatos priorizados**. No como unión confirmada.
> El ADN solo no alcanza; hay que cruzar STRING, operón, dominio y estructura.

---

## 1. Qué tipos de partner hay

| Tipo | Ejemplo | Efecto |
|---|---|---|
| Anti-sigma | FlgM–FliA (σ28) | secuestra el sigma |
| Anti-sigma | RseA/RseB–RpoE (σE) | mantiene el sigma inactivo |
| Anti-activador | proteína que bloquea un activador | impide activación |
| Sensor quinasa | sensor→response regulator | fosforila y activa |
| Response regulator | RR–DNA | activa/reprime |
| Chaperona/cofactor | estabiliza el TF | modula plegado/actividad |
| Proteína pequeña | modula TF | efecto contexto |

No todos son “reguladores” en el sentido de unir ADN. Son **intermediarios**.

---

## 2. Fuentes que ya tenemos

| Fuente | Uso |
|---|---|
| `data/complexes/raw/string_511145_full.txt.gz` | interacción funcional/física K-12 |
| `genes.tsv` | producto/anti-sigma/sensor/chaperona |
| `operon_genes.tsv` | mismo operón/vecindad |
| `regulators_inventory.tsv` | sigma/TF |
| `data/metabolism/targets` | estructuras AFDB |
| `RegulatorSet.tsv` | familia/efector |

---

## 3. Resultado K-12

`98_partner_candidates.py` con STRING ≥700:

| Métrica | Valor |
|---|---:|
| Pares candidatos | **2.254** |
| Anti-sigma detectados | **10** |
| Reguladores | sigma/TF |

Pares conocidos recuperados:

| Regulador | Partner | Tipo | STRING | Mismo operón |
|---|---|---|---:|---|
| FliA (σ28) | FlgM | anti-sigma | 999 | no |
| RpoE (σE) | RseA | anti-sigma | 999 | sí |
| RpoE (σE) | RseB | anti-sigma | 998 | sí |

Eso valida el método: los anti-sigma canónicos aparecen arriba.

---

## 4. Cómo se usa en el ensamblaje

Un partner cambia el estado del lazo:

```text
FlgM secuestra FliA → σ28 no disponible → genes flagelares apagados
RseA/RseB retienen RpoE → σE no disponible hasta estrés de envelope
```

Aristas nuevas:

```text
anti_sigma → inhibe → sigma
sensor_kinase → fosforila → response_regulator
chaperone → estabiliza → TF
anti_activator → bloquea → activador
```

Eso es lo que faltaba para no asumir que un sigma/TF está siempre disponible.

---

## 5. Límites

- **STRING no prueba unión directa:** puede ser funcional, texto o base de datos.
- **No hay estructura/co-folding** en esta tabla.
- **No hay condición:** un partner puede unirse solo en una fase/estrés.
- **Para genomas no anotados no hay STRING:** usar operón/dominio/ortología.
- **No hay gold negativo:** no se mide precisión real.
- **Un partner candidato no cambia el lazo hasta validar interfaz.**

---

## 6. Para bacterias no anotadas

El mismo concepto, sin STRING:

1. **Mismo operón/vecindad** del sigma/TF.
2. **Dominio** de anti-sigma/sensor/chaperona.
3. **Sintenía** con el regulador.
4. **Ortología** del partner.
5. **Estructura** de interfaz.
6. **Conservación** del par.

Se reporta `partner_candidate`, no `confirmed`.

---

## 7. Reproducir

```bash
python scripts/sigma/98_partner_candidates.py --genome ecoli_k12
```

Salidas:

```text
data/sigma/partners/ecoli_k12/partner_candidates.tsv
data/sigma/partners/ecoli_k12/partner_summary.json
data/sigma/partners/ecoli_k12/partner_report.md
```

---

## 8. Prueba en 441 genomas

Corrida global: **9.328 pares**, **66 anti-sigma**, **1.659 chaperonas**, **396
genomas** con al menos un par. K-12 usa STRING; el resto, operón/vecindad.
Detalle y límites: [`SIGMA_PARTNERS_ALL.md`](SIGMA_PARTNERS_ALL.md).

## 9. Frase

**Sí podemos identificar reguladores intermedios, pero como candidatos: STRING
+ operón + dominio. Los anti-sigma canónicos aparecen; lo que falta es la
estructura de la interfaz y la condición. Sin eso, un partner es una hipótesis
de modulación, no una unión confirmada.**

---

_Última modificación: 2026-11-26._
