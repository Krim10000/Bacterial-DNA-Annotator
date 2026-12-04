# Sigma pockets en la GUI

> **Pestaña:** Sigma → 🧫 Sigma: 3D y bolsillos. Se abre desde la **especie
> activa** y filtra los pockets de ese genoma; el visor 3D se carga en la misma
> vista. Además, al pulsar un **gen sigma** en el navegador, su ficha incluye
> automáticamente el modelo 3D del monómero y la tabla de pockets de ese
> factor.
>
> **Qué es:** pockets P2Rank del **monómero sigma**; no del promotor ni del
> complejo sigma–ADN.

---

## 1. Contenido

- tabla filtrable de `sigma_pockets_enriched.tsv`;
- filtros por genoma activo, tipo sigma y pLDDT local;
- búsqueda por gen/accesión/residuo;
- visor 3D del AFDB del sigma;
- pocket resaltado en naranja;
- dominios HMMER por accesión;
- panel de validación de literatura.

## 2. Datos

```text
data/sigma/structures/sigma_pockets_enriched.tsv
data/sigma/structures/sigma_hmmer_domains.tsv
data/sigma/structures/sigma_afdb/<acc>.pdb
data/allostery/literature_validation.tsv
```

## 3. Números

| Métrica | Valor |
|---|---:|
| Pockets | 7.895 |
| Accesiones con pocket | 163 |
| pLDDT high | 6.076 |
| pLDDT medium | 1.468 |
| pLDDT low | 351 |
| HMMER con dominio | 135/163 |
| HMMER sin hit | 28 |

## 4. Límites

- Es un monómero AFDB, no un complejo.
- No hay promotor.
- No hay ADN.
- `no_hit` no descarta sigma.
- La validación de literatura es recuperación geométrica, no función.

## 5. Frase

**La pestaña muestra el sigma en 3D con su pocket y dominios; sirve para
inspeccionar geometría, no para afirmar que ese pocket regula un promotor.**

---

_Última modificación: 2026-11-27._
