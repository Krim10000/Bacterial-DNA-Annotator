# Partners de reguladores en 441 genomas anotados

> **Prueba:** correr el inventario de partners sobre todos los genomas con
> `genes.tsv`/`operon_genes.tsv`.
>
> **Resultado:** 9.328 pares candidatos; 66 anti-sigma; 1.659 chaperonas; 396
> genomas con al menos un par. No son uniones confirmadas.

---

## 1. Cómo se corrió

```bash
python scripts/sigma/98_partner_candidates.py --all
```

- **K-12:** STRING (`string_511145_full.txt.gz`) ≥700 + operón/producto.
- **Resto:** sin STRING; se usa:
  - mismo operón;
  - vecindad ≤10 kb en el mismo contig;
  - producto del partner (anti-sigma, sensor, chaperona, etc.).

---

## 2. Resultado global

| Métrica | Valor |
|---|---:|
| Genomas | **441** |
| Pares candidatos | **9.328** |
| Anti-sigma | **66** |
| Chaperonas | **1.659** |
| Otros | **7.603** |
| Genomas con ≥1 par | **396** |

K-12 aporta **2.254** pares por STRING; el resto son **7.074** por
operón/vecindad.

---

## 3. Pares conocidos recuperados

| Regulador | Partner | Tipo | Genomas |
|---|---|---|---:|
| FliA (σ28) | FlgM | anti-sigma | K-12 |
| RpoE (σE) | RseA | anti-sigma | K-12 + 2 |
| RpoE (σE) | RseB | anti-sigma | K-12 |
| SigF | SpoIIAB | anti-sigma | 11 genomas |
| SigF | SpoIIAA | anti-anti-sigma | varios |
| SigK | RskA | anti-sigma | 1 |
| SigB | RsbV | anti-anti-sigma | varios |

Eso valida que el método recupera los casos canónicos.

---

## 4. Qué funciona

1. **K-12 con STRING** recupera FliA–FlgM y RpoE–RseA/B.
2. **Operón/vecindad** encuentra `sigF–spoIIAB` en varios genomas.
3. **Producto** distingue anti-sigma, chaperona y sensor.
4. **Sin STRING** se generan candidatos, no vacío.
5. **Trazabilidad:** genoma, regulador, partner, producto, evidencia.

---

## 5. Qué no funciona

- **Sin STRING en no-K-12**, la evidencia es solo vecindad/producto.
- **Anti-sigma genéricos** (“anti-sigma factor antagonist”) pueden parear con
  cualquier sigma; baja especificidad.
- **Vecindad ≤10 kb** no prueba interacción; puede ser solo contexto.
- **No hay estructura/co-folding**.
- **No hay condición** (estrés, fase, espora).
- **No hay gold negativo**.
- **441 genomas** incluye genomas con anotaciones redundantes; no es una
  filogenia independiente.
- **Partner candidato ≠ unión confirmada.**

---

## 6. Lectura biológica

Los anti-sigma aparecen en contextos esperables:

- `sigF–spoIIAB` / `spoIIAA`: esporulación;
- `sigK–rskA`: esporulación;
- `rpoE–rseA/rseB`: estrés de envelope;
- `fliA–flgM`: flagelo.

Eso no prueba que el par esté activo en una condición, pero sí que el motor
encuentra las piezas correctas.

---

## 7. Próximo refinamiento

1. **Especificidad anti-sigma:** exigir nombre de sigma en el producto o
   dominio HMM.
2. **Dominio:** anti-sigma, STAS, HAMP, sensor kinase.
3. **Estructura/co-folding:** interfaz.
4. **Ortología/sintenía:** transferir el par.
5. **Condición:** integrar estrés/fase.
6. **Gold negativo:** medir precisión.

---

## 8. Frase

**El inventario corre en 441 genomas y recupera los anti-sigma canónicos. En
K-12 usa STRING; en el resto, operón/vecindad/producto. Eso da 9.328 candidatos,
no 9.328 uniones: la diferencia es exactamente el siguiente paso.**

---

_Última modificación: 2026-11-26._
