# Casos de sustratos: pipeline multi-caso

## Objetivo

Ejecutar `substrate_scan` para varios candidatos sin hardcodear Q68XF0.

## Tabla de casos

`data/cases/substrate_cases.tsv`:

```text
case_id  accession  pocket_rank  genome  pwm  top  adapter  skip_motif  status  notes
```

Cada fila es un caso independiente. Añadir una fila = añadir un caso.
`skip_motif=yes` se usa para PWMs que no son M16 (p. ej. S1).

## Runner

```bash
python scripts/sigma/145_substrate_cases.py --cases data/cases/substrate_cases.tsv
python scripts/sigma/145_substrate_cases.py --limit 1
python scripts/sigma/145_substrate_cases.py --dry-run
python scripts/sigma/145_substrate_cases.py --force
```

Salidas en `data/sigma/structures/cases/<case_id>/`:

- tarjeta 144;
- funnel 141;
- refinamiento 142;
- cola de docking;
- `substrate_scan_summary.json`.

`cases_status.tsv` registra `done`/`failed`/`blocked`/`skipped`.

Casos de ejemplo: `Q68XF0_p4` (M16), `M13_O31596_p1` (M13), `S1_O07937_p1` (S1), `SMALL_B3DUF9_p1` (small molecule), `M20_P43941_p1` (M20 C-terminal).

## Reglas

- Reanudable: no repite casos `done` salvo `--force`.
- Un caso con identidad remota queda `exploratory_remote_annotation`.
- No ejecuta docking ni peptidómica.
- La especie del caso debe coincidir con el genoma; si no, no se mezcla.

## Varios casos

1. Añadir filas a la tabla.
2. Ejecutar el runner.
3. Revisar `cases_status.tsv`.
4. Priorizar casos con identidad posicional/homología y evidencia catalítica.
5. Pasar los mejores a plan experimental.

## Plan experimental

`docs/Q68XF0_EXPERIMENTAL_PLAN.md` define E0–E4 y criterios go/no-go.
No es un protocolo de laboratorio; es un plan de decisión.

---

_Última modificación: 2026-11-29._
