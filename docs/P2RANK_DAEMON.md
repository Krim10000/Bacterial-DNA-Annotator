# P2Rank de baja prioridad

## Proceso

```text
scripts/sigma/114_p2rank_lowcpu.py
nice 19
1 hilo
arranca solo si CPU < 90 %
reanudable
```

## Cola

```text
1.972 estructuras AFDB/PDB sin P2Rank
data/sigma/structures/p2rank_lowcpu/queue.tsv
```

No incluye Kaggler ya procesadas ni los 169 sigma ya cubiertos.

## Salida

```text
data/sigma/structures/p2rank_lowcpu/<acc>/
data/sigma/structures/p2rank_lowcpu/status.json
data/sigma/structures/p2rank_lowcpu/daemon.log
```

## Reanudar

```bash
nice -n 19 .venv/bin/python scripts/sigma/114_p2rank_lowcpu.py --daemon
```

## Supervisión

Tarea programada cada 45 minutos:

```text
p2rank-supervisor
revisa status.json y daemon.log
si está atascado, relanza
```

No lanza P2Rank manualmente ni satura CPU.

## Regla

```text
pocket ≠ función
pocket ≠ promotor
```

Es un feature estructural, no una anotación.

## Resultado final

```text
estructuras: 1.972 / 1.972
con pocket: 1.781
sin cavidad: 191   (CSV solo con cabecera: P2Rank no halló pocket)
pockets: 7.683
media: 4,31 pockets por estructura (máx. 33)
origen: AFDB
```

Archivo agregado:

```text
data/sigma/structures/p2rank_lowcpu/p2rank_lowcpu_pockets.tsv
data/sigma/structures/p2rank_lowcpu/p2rank_lowcpu_summary.json
```

## Validar y agregar

```bash
.venv/bin/python scripts/sigma/115_aggregate_lowcpu.py
.venv/bin/python scripts/sigma/122_validate_lowcpu_pockets.py
```

El validador sólo lee texto (no lanza P2Rank) y comprueba: cobertura de la
cola, 11 columnas por fila, `rank` consecutivo, `probability` en [0,1],
`sas_points`/`surf_atoms` positivos, `surf_atom_ids` == `surf_atoms`,
residuos `chain_seqnum` bien formados, y que el TSV coincide fila a fila con
los CSV y con el resumen. Informe:

```text
data/sigma/structures/p2rank_lowcpu/p2rank_lowcpu_validation.json
```

Sale con código 1 si hay errores. Pruebas sintéticas:

```bash
.venv/bin/python -m pytest tests/test_p2rank_lowcpu_aggregate.py -q
```

El supervisor cada 45 min fue eliminado porque el daemon terminó.

---

_Última modificación: 2026-11-27._
