# Comparación con herramientas externas

> **Última modificación:** 2026-11-28
> **Regla:** una herramienta externa **no se asume mejor**. Se compara en el
> mismo gold, con las mismas claves y el mismo filtro.

## 1. Comando

```bash
python scripts/validation/113_compare_external.py \
  --kind edges \
  --ours data/regulation/ecoli_k12/regulon.json \
  --external external_edges.tsv \
  --gold reports/control_gold_edges.tsv
```

Tipos:

```text
edges    TF + operón
operons  conjunto de genes
gaps     genoma + metabolito
```

## 2. Salida

```text
ours_metrics
external_metrics
union_metrics
intersection_metrics
both / ours_only / external_only / jaccard
verdict
```

Veredictos:

```text
ours_better_on_this_gold
external_better_on_this_gold
complementary
tie_or_inconclusive
cannot_rank_without_gold
```

`complementary` solo si la unión mejora el F1 de ambas por ≥0.01.

## 3. Ejemplo interno: regulón vs PWM

Para probar el comparador, no una herramienta externa:

```text
gold filtrado: 715 aristas GT (8 TF del panel)
ours_regulon:   65 aristas
PWM:            82 aristas
```

Resultado:

```text
ours F1       0.059
PWM F1        0.073
unión F1      0.114
veredicto     complementary
```

Esto **no** dice que PWM sea mejor que el regulón en general. Dice que, en este
gold y con este filtro, la unión conserva más aciertos que cualquiera sola.

## 4. Qué no hacer

- No copiar la salida externa como `trusted`.
- No comparar herramientas con gold distinto.
- No comparar un subconjunto de TF con un gold de todos los TF.
- No concluir “externa mejor” por un solo gold.
- No eliminar nuestra capa si es complementaria.

## 5. Fase 2

Cuando se integre una herramienta real:

```text
data/regulation/<genoma>/external_edges.tsv
status = external_candidate
```

Después se ejecuta este comparador. Solo si gana o complementa de forma
consistente se considera para una decisión.

## 6. Herramientas

- GapMind / gapseq: brechas y rescate.
- Abasy Atlas / RegulonDB / RegPrecise: control.
- Operon-mapper / DOOR: operones.
- FANMOD / PyMotifCounter: motivos.
- Cytoscape / iPath: visualización.

Ver [`EXTERNAL_CONTROL_RESCUE_TOOLS.md`](EXTERNAL_CONTROL_RESCUE_TOOLS.md).

## 7. Límite

Un gold incompleto favorece a la capa que se parece a ese gold. La comparación
mide acuerdo con el gold, no verdad biológica.
