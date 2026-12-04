#!/usr/bin/env bash
# Termina tier B y sigue con tier C, en bloques reanudables.
# Uso: bash scripts/sigma/107_run_b_then_c.sh
set -u
cd "$(dirname "$0")/../.." || exit 1
PY="${PY:-.venv/bin/python}"
LOG="${LOG:-/tmp/p2rank_B_C_driver.log}"
echo "[$(date -Is)] start B" >> "$LOG"
for i in $(seq 1 40); do
  "$PY" scripts/sigma/102_p2rank_batch.py --tier B --jobs 8 --missing --limit 20 >> "$LOG" 2>&1 || true
  done_b=$("$PY" - <<'PY'
from pathlib import Path
from scripts.sigma.structure_store import StructureStore
s=StructureStore(); root=Path('data/sigma/structures/p2rank')
print(sum(1 for a in s.tier_members('B') if (root/a/f'{a}.pdb_predictions.csv').exists()))
PY
)
  echo "[$(date -Is)] B $done_b/597" >> "$LOG"
  [ "$done_b" -ge 597 ] && break
done
echo "[$(date -Is)] start C" >> "$LOG"
for i in $(seq 1 35); do
  "$PY" scripts/sigma/102_p2rank_batch.py --tier C --jobs 8 --missing --limit 20 >> "$LOG" 2>&1 || true
  done_c=$("$PY" - <<'PY'
from pathlib import Path
from scripts.sigma.structure_store import StructureStore
s=StructureStore(); root=Path('data/sigma/structures/p2rank')
print(sum(1 for a in s.tier_members('C') if (root/a/f'{a}.pdb_predictions.csv').exists()))
PY
)
  echo "[$(date -Is)] C $done_c/500" >> "$LOG"
  [ "$done_c" -ge 500 ] && break
done
echo "[$(date -Is)] done" >> "$LOG"
