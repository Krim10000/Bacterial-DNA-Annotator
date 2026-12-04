# Controles negativos para complejos

> **Qué es:** pares A–B que **no** deberían interactuar, para calibrar ipTM/PAE.
> No modela: deja FASTA y manifiesto listos para GPU.

---

## 1. Resultado

| Positivo | Negativos |
|---|---:|
| FliA–FlgM | 3 |
| RpoE–RseA | 3 |
| RpoE–RseB | 3 |
| **Total** | **9** |

Criterios:

- mismo genoma K-12;
- B no es partner conocido del regulador;
- distinto operón;
- longitud 30–600 aa;
- selección determinista por hash.

---

## 2. Uso

```bash
python scripts/sigma/106_prepare_negative_controls.py
```

Salidas:

```text
data/sigma/quaternary/negative_controls.tsv
data/sigma/quaternary/negative_controls_summary.json
data/sigma/quaternary/negative_inputs/*.fasta
```

---

## 3. Qué funciona

1. Determinista.
2. Excluye partners conocidos.
3. Excluye mismo operón.
4. FASTA A/B listo.
5. Manifiesto con `expected=no_interaction`.

---

## 4. Qué no funciona

- No prueba que no interactúen in vivo.
- No usa estructura.
- No cubre otros genomas.
- No incluye pares de especies distintas.
- No modela nada.

---

## 5. Criterio

| Caso | Esperado |
|---|---|
| Control positivo | ipTM alto |
| Control negativo | ipTM bajo |
| Candidato | entre ambos |

Sin separar positivos de negativos, ipTM/PAE no se interpreta.

---

## 6. Frase

**Los 9 negativos no son “no interactúan” biológicamente: son el conjunto de
calibración para que ipTM/PAE tenga una línea base. Sin negativos, cualquier
score parece bueno.**

---

_Última modificación: 2026-11-26._
