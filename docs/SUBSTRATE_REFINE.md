# Refinamiento de sustratos 142

**Versión:** 2026-11-29. **Estado:** filtros baratos + cola de docking.

## Cadena

```text
141 PWM top 50
 → 142 dominio (hmmscan panel)
 → localización (heurística)
 → exposición (heurística)
 → top 5–20
 → cola de docking
```

## Dominio

- `hmmscan` contra `data/db/pfam/panel_domain_closure.hmm` (144 HMMs).
- **No es Pfam-A**; es un panel local.
- Se anota si un dominio solapa la ventana P4–P4′.
- Resultado Q68XF0: **0/50** con solape de dominio del panel.

## Localización

Heurística:

- N-terminal hidrofóbico → `secreted_candidate`;
- tramo hidrofóbico ≥18 → `membrane_candidate`;
- resto → `cytosolic_candidate`.

No sustituye SignalP/DeepLoc/PSORTb.

## Exposición

Heurística por composición de la ventana:

- ≥50 % polar/cargada → `exposed_candidate`;
- ≥75 % hidrofóbica → `buried_candidate`;
- resto → `unknown`.

No es SASA. No usa estructura.

## Resultado Q68XF0

- 50 candidatos PWM.
- **31/50** pasan `cytosolic_candidate` + `exposed_candidate`.
- **20** en cola de docking.
- Todos con `domain_overlap=none` (panel no cubre).
- `docking_status=queued_not_run`.

## Docking

Se intentó un piloto con AutoDock Vina 1.2.7 (CPU):

- receptor: `mk_prepare_receptor.py --allow_bad_res` (4 residuosproblemáticos);
- ligando: RDKit `MolFromSequence` + ETKDGv3 + meeko;
- péptido 8-mer `LRLRLSSL`, 147 átomos;
- caja 30 Å centrada en H72/E75/H76;
- `exhaustiveness=4` no terminó en **>10 min**; se canceló.

No hay poses. Además:

- falta Zn en el PDB local;
- sin Zn, un docking M16 sería engañoso;
- 8-mer con 147 átomos es demasiado flexible para Vina CPU.

La cola está en `docking_queue_Q68XF0_p4.tsv`; `docking_status=queued_not_run`.

## Límites

1. Dominio = panel, no Pfam-A.
2. Localización/exposición = heurísticas, no predictores.
3. Sin estructura para la mayoría de las proteínas diana.
4. Docking: piloto cancelado por tiempo; no “docking hecho”.
5. El top 20 sigue siendo hipótesis, no sustrato validado.

---

_Última modificación: 2026-11-28._
