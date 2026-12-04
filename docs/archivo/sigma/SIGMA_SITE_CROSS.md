# Segundo cruce: TF-RISet → CASES posicionados

> **Qué es:** el segundo cruce, anclado en **sitios curados** de RegulonDB
> (`TF-RISet.tsv`), no en un promedio de PWM+sigma+función.
>
> **Qué agrega:** posición real, signo, sigma del promotor y diana.
>
> **Qué no es:** confirmación funcional. No hay expresión/condición ni gold
> negativo.

---

## 1. Entrada

`TF-RISet.tsv`: 5.785 sitios TF con:

- `regulatorName` y `targetTuOrGene`;
- `riFunction`: activador/represor;
- `sigmaF`;
- `tfrsDistToPm` y `tfrsDistTo1Gene`;
- `tss`, `tfrsSeq`, evidencia y confianza.

Mapeo a operones: `firstGene → operon_genes.tsv`.

---

## 2. Resultado

| Métrica | Valor |
|---|---:|
| Sitios TF | **5.785** |
| Con operón mapeado | **5.517** (95,4 %) |
| Con sigma asignado | **3.431** (59,3 %) |
| Sigma edge support (sigma→gen/TU) | **3.422** |
| Sin sigma | 2.354 |

### Por CASE

| CASE | n |
|---|---:|
| Represor estérico | **2.538** |
| Activador otro | 1.195 |
| Activador clase II | 941 |
| Represor aguas arriba | 592 |
| Activador clase I | **497** |
| Sin signo | 22 |

### Por sigma

| Sigma | n |
|---|---:|
| σ70 | 2.600 |
| Sin sigma | 2.354 |
| σ38 | 542 |
| σ54 | 125 |
| σ32 | 92 |
| σ24 | 39 |
| σ28 | 27 |
| σ19 | 6 |

---

## 3. Qué funciona

1. **La posición ya es real**, no inferida por distancia al inicio del gen.
2. **El signo es curado** (activador/represor), no una suposición.
3. **El sigma del promotor** viene de `sigmaF`.
4. **La mayoría de los sitios con sigma tienen apoyo** en
   `NetworkSigmaGene`/`NetworkSigmaTU` (3.422/3.431).
5. Se pueden separar clases:
   - activador clase I (497);
   - activador clase II (941);
   - represor estérico (2.538);
   - represor aguas arriba/posible looping (592).

Eso es exactamente lo que faltaba para no promediar PWM+sigma+función.

---

## 4. Qué no funciona / límites

- **36,9 % de los sitios no tienen sigmaF**: el CASE queda sin promotor
  asignado.
- **Clasificación heurística:** `activator_other` (1.195) incluye sitios con
  distancia > −30 o fuera de los rangos; no todos son clase II.
- **`sigma_edge_support` no prueba que el sitio sea el promotor del sigma**:
  solo que RegulonDB tiene una arista sigma→gen/TU.
- **No hay expresión/condición:** el CASE es estructural, no funcional.
- **No hay gold negativo:** no se puede medir falsos positivos.
- **Los sitios son curados:** no se descubre un sitio nuevo; se posiciona uno
  conocido.
- **El mapeo gen→operón pierde 268 sitios** (4,6 %).

---

## 5. Comparación con el primer cruce

| Aspecto | Primer cruce | Segundo cruce |
|---|---|---|
| Ancla | PWM scan | **sitio curado TF-RISet** |
| Posición | no | **sí** |
| Signo | no | **sí** |
| Sigma | prior débil | **sigmaF** |
| Resultado | empeora ranking | **CASE posicionado** |
| Cobertura | 208.608 pares | 5.785 sitios |

El primero sirve para expandir; el segundo para **leer** lo que ya está curado.

---

## 6. Reproducir

```bash
python scripts/sigma/95_site_cases.py --genome ecoli_k12
```

Salidas:

```text
data/sigma/site_cases/ecoli_k12/site_cases.tsv
data/sigma/site_cases/ecoli_k12/site_cases_summary.json
data/sigma/site_cases/ecoli_k12/site_cases_report.md
```

---

## 7. Frase

**El segundo cruce funciona porque no promedia: ancla en el sitio curado y lee
signo, posición, sigma y diana. Da 5.785 CASES posicionados, 3.422 con apoyo
sigma→gen/TU. Lo que todavía no puede decir es si el CASE se ejecuta en vivo:
para eso faltan expresión y condición.**

---

_Última modificación: 2026-11-26._
