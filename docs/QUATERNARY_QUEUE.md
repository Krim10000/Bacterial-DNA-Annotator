# Cola de complejos cuaternarios

> **Qué es:** un manifiesto priorizado para la instancia que revisará
> estructuras cuaternarias. No modela complejos; prepara el trabajo.

---

## 1. Resultado

| Estado | Pares |
|---|---:|
| Ambos monómeros con estructura | **8** |
| Falta plegar un partner | **268** |
| Sin estructura | **9.052** |
| Total | **9.328** |

**Lectura:** la cola está lista, pero la cobertura estructural de partners es
muy baja. Solo 8 pares tienen los dos monómeros; 268 tienen uno.

---

## 2. Por qué tan bajo

- `structure_features` cubre blancos desconocidos, no todos los TF/sigma.
- K-12 no tiene estructuras de FliA, FlgM, RpoE, RseA/B en este catálogo.
- La mayoría de los partners no están plegados todavía.
- Kaggler sigue en bloques.

Eso **no** invalida la cola: dice qué falta plegar.

---

## 3. Qué funciona

1. Une `partners_all.tsv` con `structure_features.tsv`.
2. Mapea gen → accesión.
3. Marca `ready_both`, `needs_fold_partner`, `no_structure`.
4. Prioriza anti-sigma y pares con una estructura.
5. Genera `next_step` por fila.

---

## 4. Qué no funciona

- No modela el complejo.
- No calcula interfaz ni ΔΔG.
- 8 pares listos no prueban interacción.
- Los controles positivos (FliA–FlgM, RpoE–RseA/B) no están en el catálogo
  estructural actual.
- No hay gold de complejos.
- La mayoría de pares no tiene estructura.

---

## 5. Próximo paso

1. Plegar los 268 partners faltantes (prioridad anti-sigma).
2. Modelar los 8 `ready_both`.
3. Incorporar AFDB/PDB de K-12 para controles.
4. Cuando Kaggler termine, rerun `99` + `100` + `101`.
5. Medir interfaz (ipTM/PAE) y comparar con controles.

---

## 6. Reproducir

```bash
python scripts/sigma/101_quaternary_queue.py
```

Salidas:

```text
data/sigma/quaternary/quaternary_queue.tsv
data/sigma/quaternary/quaternary_summary.json
data/sigma/quaternary/quaternary_report.md
```

---

## 7. Frase

**La cola cuaternaria ya existe, pero es delgada: 8 pares con dos monómeros, 268
con uno y 9.052 sin estructura. El siguiente paso no es modelar todo: es plegar
los 268 prioritarios y conseguir controles positivos antes de mirar lo
desconocido.**

---

_Última modificación: 2026-11-26._
