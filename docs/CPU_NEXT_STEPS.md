# Próximos pasos sin GPU

## Mientras Kaggle termina

No esperar idle.

## Prioridad 1 — calibrar la confianza

Problema:

- `confidence` y `overall_confidence` son heurísticas;
- no hay benchmark grande;
- el benchmark actual es pequeño.

Hacer:

1. 100–300 enzimas conocidas con M-CSA/PDB.
2. 100–300 no enzimas/transportadores.
3. Medir precisión/recall de F1–F5.
4. Calibrar:
   - high/medium/low;
   - R1/R2/R3.

Sin esto, “medium” no está calibrado.

## Prioridad 2 — cerrar los Tier A

| cluster | siguiente |
|---|---|
| O07609 | resolver HGT/contaminación |
| Q49WV8 | P2Rank 32; buscar M-CSA/dominio |
| P9WG84 | MFS; bolsillos, sin sustrato |
| Q04835 | poca señal; revisar TM |
| P96688 | 11 P2Rank + 4 M-CSA; candidato enzima |

Solo usar caché; no recalcular P2Rank existente.

## Prioridad 3 — catálogo v0.1

Congelar:

- 2.223 estructuras;
- 1.383 clusters;
- 5 Tier A;
- procedencia y confianza;
- límites.

No esperar a las 2.570 para tener una versión interna.

## Prioridad 4 — ingestión incremental

Cuando lleguen las 347 restantes:

- asignar a familias existentes;
- no repetir clustering global;
- global al terminar las 2.570.

## Prioridad 5 — plan de largas

169 >600 aa:

- 96 de 601–800;
- 45 de 801–1024;
- 28 >1024.

No es Kaggle T4 para todas.

## Prioridad 6 — grant

Usar O07609 como piloto:

- familia;
- estructura;
- bolsillos;
- HGT;
- plan experimental.

Antes de enviar:

- resolver contaminación;
- calibrar confianza;
- elegir representante.

## Lo que no haría

- Recalcular P2Rank de 1.819.
- Repetir M-CSA de 1.440.
- Rehacer Foldseek/clusters.
- Correr AlphaFill masivo.
- Lanzar 169 largas en T4.

## Regla

> **Kaggle pliega; CPU calibra, interpreta y publica.**

---

_Última modificación: 2026-11-26._
