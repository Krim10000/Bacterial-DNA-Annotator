# F3 v4 en paralelo

El runner secuencial iba 30/200 en ~37 min; para cerrar el objetivo se
paralelizó solo P2Rank con 2 workers, reutilizando F1/F2.

Script:

```text
scripts/structure/run_v4_p2rank_parallel.py
```

- lee `labels.tsv`;
- reutiliza `foldseek/hits.m8`;
- reutiliza `enzymm/enzymm.tsv`;
- corre P2Rank con `ThreadPoolExecutor(max_workers=2)`;
- escribe `filters.tsv` y `metrics.tsv`.

No duplica F1/F2.

---

_Última modificación: 2026-11-26._
