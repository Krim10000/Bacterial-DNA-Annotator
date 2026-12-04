# Inputs para modelado de complejos y controles positivos

> **Estado:** no hay AlphaFold-Multimer/Boltz local. Se prepararon los FASTA A/B
> y el manifiesto para que otra instancia modele.

---

## 1. Resultado

| Métrica | Valor |
|---|---:|
| Pares preparados | 11 |
| `ready_for_modeler` | **10** |
| `missing_sequence` | 1 |
| Controles positivos | **3** |

Controles:

| ID | A | B | Tipo |
|---|---|---|---|
| `control_flia_flgm` | FliA (σ28) | FlgM | anti-sigma |
| `control_rpoe_rsea` | RpoE (σE) | RseA | anti-sigma |
| `control_rpoe_rseb` | RpoE (σE) | RseB | anti-sigma |

FASTA:

```text
data/sigma/quaternary/inputs/control_flia_flgm.fasta
data/sigma/quaternary/inputs/control_rpoe_rsea.fasta
data/sigma/quaternary/inputs/control_rpoe_rseb.fasta
```

Manifiesto:

```text
data/sigma/quaternary/complex_inputs.tsv
```

---

## 2. Qué se preparó

Cada FASTA tiene dos cadenas:

```text
>A|fliA|NP_416432.3
...
>B|flgM|NP_415589.1
...
```

Y el manifiesto incluye:

- `complex_id`, genoma, partner A/B;
- `partner_kind`;
- `source` (`control_positivo`/`candidate`);
- accesiones y longitudes;
- ruta al FASTA;
- `status`;
- `expected` (modelar, ipTM/PAE, interfaz).

---

## 3. Cómo se modela

AlphaFold-Multimer/Boltz/ColabFold:

```bash
# ejemplo conceptual
modeler --fasta inputs/control_flia_flgm.fasta --out out/control_flia_flgm
```

Salida esperada:

```text
out/control_flia_flgm/
  model.pdb
  scores.json   # ipTM, pTM, PAE
  pae.json
```

---

## 4. Criterios

| Métrica | Umbral |
|---|---|
| ipTM | ≥0,60 |
| PAE interfaz | ≤10 Å |
| pLDDT interfaz | ≥70 |
| Control positivo | debe recuperarse |
| Control negativo | no debe recuperarse |

Sin control positivo, el modelado de desconocidos no se interpreta.

---

## 4.1 ¿ipTM/PAE en CPU?

Sí, **si el modelador soporta CPU**. Pero:

- no hay AlphaFold-Multimer/Boltz/ColabFold instalado;
- no hay pesos/modelos descargados;
- CPU es 1–2 órdenes de magnitud más lento que GPU;
- 10 complejos pueden tardar días;
- ipTM/PAE no salen de P2Rank ni de ESMFold monómero.

Para esta sesión, lo práctico es GPU externa (Kaggle/instancia) y luego
ingestar los `scores.json`/PAE.

## 5. Qué funciona

1. FASTA A/B listo.
2. Controles K-12 incluidos.
3. Manifiesto reusable.
4. No requiere extraer PDB ni depender de Kaggler.
5. Candidatos `ready_both` también preparados.

---

## 6. Qué no funciona

- **No se modeló ningún complejo:** no hay modelador local.
- `ipTM/PAE` no existen todavía.
- Los FASTA son secuencias, no estructuras.
- Un complejo modelado no prueba interacción in vivo.
- Los controles son K-12; para otros genomas faltan secuencias/modelos.
- El candidato de `GCF_055694045` no tiene secuencia A en el catálogo.

---

## 7. Próximo paso

1. Correr el modelador externo sobre los 10 FASTA.
2. Ingestar `ipTM/PAE` y residuos de interfaz.
3. Comparar controles positivos vs candidatos.
4. Agregar controles negativos (pares no interactuantes).
5. Integrar interfaz con `partners_all`/`pathway_loops`.

---

## 8. Frase

**Ya están los inputs y los controles: 10 FASTA A/B listos, incluidos FliA–FlgM
y RpoE–RseA/B. Lo que falta es el modelador; sin ipTM/PAE no se puede decir que
el complejo exista. El siguiente paso es externo, no de código.**

---

_Última modificación: 2026-11-26._
