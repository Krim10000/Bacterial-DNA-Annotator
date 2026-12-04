# P2Rank por lotes: pockets reutilizables

> **Objetivo:** pasar de 14 pockets heredados a pockets calculados sobre tier
> A/B, con una tabla reusable por accesión.

---

## 1. Qué hace

`102_p2rank_batch.py`:

- selecciona tier A o B del `StructureStore`;
- extrae el PDB a cache;
- corre `p2rank predict`;
- parsea `*_predictions.csv`;
- agrega `accession, rank, score, probability, sas_points, surf_atoms, residues`.

Salida:

```text
data/sigma/structures/p2rank_tier_a/pockets.tsv
data/sigma/structures/p2rank_tier_a/summary.json
```

---

## 2. Prueba de humo

8 estructuras tier A:

| Métrica | Valor |
|---|---:|
| Estructuras | 8 |
| Pockets | 48 |
| Tiempo aproximado | ~2–3 min |

Ejemplo:

```text
A0PMY7  pocket 1  score 85.89  prob 0.995
residuos: A_1 A_107 A_108 ...
```

Eso demuestra que el lote funciona sin esperar Kaggler.

---

## 3. Corrida completa

```bash
# 616 tier A, 4 workers (reanudable)
python scripts/sigma/102_p2rank_batch.py --tier A --jobs 4

# solo las que faltan, por bloques
python scripts/sigma/102_p2rank_batch.py --tier A --jobs 4 --missing --limit 40

# 597 tier B, después de A
python scripts/sigma/102_p2rank_batch.py --tier B --jobs 4 --missing
```

Es reanudable: si `*_predictions.csv` ya existe, no repite.

---

## 4. Qué funciona

1. **Reusable:** una fila por pocket.
2. **Reanudable:** salta estructuras ya procesadas.
3. **Trazable:** accesión, rank, score, residuos.
4. **No depende de AlphaFill.**
5. **Compatible con `StructureStore`.**

---

## 5. Qué no funciona

- P2Rank da **cavidades geométricas**, no función.
- Score alto no significa ligando correcto.
- No hay ligandos ni validación experimental.
- Tier B puede tener peor geometría.
- Todavía no se cruzó con UniProt/PDB templates.
- No hay gold negativo de pockets.

---

## 6. Próximo paso

1. Correr tier A completo.
2. Cruzar pockets con ligandos AlphaFill/PDB.
3. Mapear residuos a UniProt features.
4. Priorizar pockets con ligando + dominio + ruta.
5. No llamar “peroxidasa” a un pocket.

---

## 7. Frase

**P2Rank ya corre por lotes sobre tier A/B y deja pockets reutilizables. La
prueba de 8 estructuras dio 48 pockets; la corrida completa es cuestión de
tiempo, no de código. Lo que falta después es darle función a esos pockets, no
inventarla.**

## Estado rápido

```bash
cd /home/camilo/Documentos/GitHub/DNA_TOKEN_BAC/dna_poc
.venv/bin/python scripts/sigma/112_p2rank_status.py
```

Imprime:

```text
CPU: 8 cores · load ...
tier  hechas  total  faltan  lock
A        972    972       0  libre
B        714    714       0  libre
C        519    537      18  ocupado
ALL     2205   2223      18
cobertura: 99.2 %
```

- `lock ocupado` = hay un batch de ese tier corriendo.
- `lock libre` = no hay proceso o terminó.
- Los logs recientes salen al final.

También:

```bash
tail -f /tmp/p2rank_C_last37.log
fuser -v data/sigma/structures/p2rank/.tier_C.lock
```

---

_Última modificación: 2026-11-26._
