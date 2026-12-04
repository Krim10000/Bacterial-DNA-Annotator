# Clustering de las 2.223 plegadas

## Método

Secuencia:

```text
DIAMOND cluster --approx-id 30
```

Estructura:

```text
Foldseek cluster -c 0.8 -e 1e-3 --cluster-mode 0
```

## Resultados

| tipo | clusters | singletons | mayor |
|---|---:|---:|---:|
| Secuencia 30% | **2.006** | 1.858 | 9 |
| Estructura | **1.383** | 1.133 | **49** |

Distribución:

| tamaño | secuencia | estructura |
|---|---:|---:|
| 1 | 1.858 | 1.133 |
| 2 | 109 | 124 |
| 3–5 | 37 | 77 |
| 6–10 | 2 | 28 |
| 11–20 | 0 | 16 |
| 21–50 | 0 | 5 |

## Concordancia

Pares de proteínas:

- ambos: 282;
- solo secuencia: 63;
- solo estructura: 4.892;
- Jaccard: **0,054**.

Familias robustas:

- **1.141** clusters de secuencia son 1:1 con estructura;
- cubren 1.182 proteínas;
- 31 clusters de secuencia se dividen entre estructuras;
- 212 clusters estructurales agrupan varias secuencias.

## Top clusters estructurales

| cluster | miembros | clusters secuencia | genomas | pLDDT | lectura |
|---|---:|---:|---:|---:|---|
| O07609 | 49 | 38 | 38 | 0,866 | sugar epimerase YhfK |
| Q49WV8 | 32 | 27 | 28 | 0,782 | N-acetiltransferasa |
| P9WG84 | 30 | 26 | 27 | 0,858 | transportador MFS |
| Q04835 | 25 | 22 | 22 | 0,866 | proteína de membrana |
| P96688 | 24 | 21 | 22 | 0,850 | carboxilesterasa |
| P9WLY8 | 20 | 18 | 19 | 0,824 | proteína desconocida |
| P0ACR7 | 19 | 17 | 16 | 0,835 | regulador HTH |
| Q7WY76 | 17 | 16 | 14 | 0,846 | regulador HTH |
| P47306 | 16 | 16 | 15 | 0,793 | glicosiltransferasa |
| O31564 | 13 | 13 | 12 | 0,713 | regulador HTH |

## Cómo se visualiza

- `figures/cluster_sizes.png`: muchas secuencias son singletons; la estructura agrupa.
- `figures/top_struct_clusters.png`: familias estructurales más grandes.
- `figures/pair_agreement.png`: pocos pares coinciden en ambos métodos.
- `figures/size_vs_plddt.png`: clusters grandes suelen tener mejor pLDDT.

## Interpretación

1. **La secuencia es conservadora**: 1.858 singletons.
2. **La estructura recupera homólogos remotos**: 1.133 singletons y clusters de hasta 49.
3. **Jaccard bajo no es error**: los criterios miden cosas distintas.
4. **Los clusters grandes son candidatos fuertes de familia**:
   - YhfK;
   - N-acetiltransferasa;
   - MFS;
   - carboxilesterasa;
   - HTH.
5. **Cluster estructural ≠ familia funcional**:
   - puede ser fold compartido;
   - puede haber convergencia;
   - hay que cruzar dominio, contexto y conservación.
6. **Las anotaciones siguen siendo desconocidas**: el clustering agrupa, no nombra.

## Salidas

- `seq_membership_30.tsv`
- `struct_membership.tsv`
- `protein_clusters.tsv`
- `struct_cluster_summary.tsv`
- `figures/`

## Siguiente

- cruzar con Pfam/DUF;
- contexto génico;
- P2Rank en representantes;
- matriz A/B/C/D;
- clustering incremental.

## Regla

> **Secuencia define familias cercanas; estructura define folds y homólogos remotos. La familia funcional necesita ambas + contexto.**

---

_Última modificación: 2026-11-26._
