# Auditoría de gold sets de TF

> **Última modificación:** 2026-11-27
> **Pregunta:** ¿cuántas especies tienen verdad curada para TF?
> **Respuesta:** **tres** con TF completos o parciales; el resto no tiene gold.

## 1. TF

| Especie | Fil | Fuente | Positivos | Estado |
|---|---|---|---:|---|
| *E. coli* K-12 | Pseudomonadota | RegulonDB `TFSet` | 243 | gold |
| *B. subtilis* 168 | Bacillota | PRODORIC | 79 únicos (60 mapeados) | gold parcial |
| *P. aeruginosa* PAO1 | Pseudomonadota | PRODORIC | 40 | gold parcial |
| 400 genomas | varios | — | — | sin gold |

## 2. Sigma

Hay TSS–sigma curados en:

```text
ecoli_k12, subtilis, paeruginosa, saureus, scoelicolor, cglutamicum, mtb_h37rv
```

Pero eso es **sigma/promotor**, no un catálogo de TF. No se usa como gold de TF.

## 3. RegPrecise

`regprecise_effectors.tsv` tiene **19 organismos / 102 TF / 325 pares TF–efector**.
Es útil para priorizar efectores, no para un benchmark de TF completo: no trae
el conjunto completo de TF del genoma.

## 4. Consecuencia

No hay cuarta especie con gold de TF suficiente en el repositorio. Por eso:

- no se calibra por filo sin gold;
- `family_rescue` solo está activo en Pseudomonadota y Bacillota;
- 400 genomas se usan para **cobertura**, no para precisión/recall.

## 5. Para ampliar el gold

1. PRODORIC: más especies con matrices/sitios.
2. RegPrecise: TFs por regulón, no solo efectores.
3. CollecTF: sitios curados por TF.
4. DBTBS: *B. subtilis*.
5. Literatura: TFs caracterizados en especies no modelo.

Sin una de estas, una cuarta especie sería un set de candidatos, no un gold.
