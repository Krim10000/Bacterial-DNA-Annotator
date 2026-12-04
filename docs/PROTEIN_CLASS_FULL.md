# Clasificador completo: 442 genomas

## Ejecución

```text
genomas: 442
genes únicos: 1.524.918
archivos: data/labels/protein_class/<genome>.tsv
```

Salida consolidada:

```text
data/labels/protein_class/summary.json
```

## Clases

| clase | genes | % |
|---|---:|---:|
| unknown | 931.507 | 61,1 |
| enzyme_like | 372.170 | 24,4 |
| transporter | 128.092 | 8,4 |
| other_regulator | 42.366 | 2,8 |
| ribosomal | 37.976 | 2,5 |
| structural_accessory | 6.579 | 0,4 |
| sigma_regulator | 6.228 | 0,4 |

## Cobertura

| cobertura | genes | % |
|---|---:|---:|
| full | 557.763 | 36,6 |
| partial | 107.623 | 7,1 |
| no_data | 859.532 | 56,4 |

## Lectura

- El clasificador consumió `gene_evidence.tsv` en streaming.
- No reanotó GO/EC/ortología/dominios.
- No usó el gold de sigma.
- No emitió probabilidades.
- La mayoría sigue `unknown` o `no_data`.

## Límite

`unknown` no significa “no enzima”; significa que la evidencia disponible no
alcanza para asignar clase.

`no_data` no es negativo.

## Siguiente

1. Añadir dominios/Pfam por genoma.
2. Añadir contexto de operón.
3. Medir precisión de las clases mayoritarias.
4. No calibrar con `unknown`.

---

_Última modificación: 2026-11-27._
