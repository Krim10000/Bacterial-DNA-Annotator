# Grafo de control candidato: cruzar capas para inferir más

> **Qué es:** un grafo σ/TF/operón construido cruzando sigma→operón,
> TF→operón, genes→operón y módulos. Detecta ciclos topológicos y motivos de
> control (cascada, FFL, co-regulación).
>
> **Qué no es:** una red de lazos confirmados. Sin signo y condición se reporta
> `structural_motif_candidate` o `structural_cycle_candidate`.

---

## 1. Qué se cruzó

| Fuente | Uso |
|---|---|
| `sigma_promoters.tsv` | sigma→operón |
| `regulon.json` | TF→operón y signo curado |
| `operon_genes.tsv` | gen TF/sigma → operón |
| `sigma_modules.tsv` | evidencia funcional (cuando existe) |
| `regulon` signs | `+`, `-`, `unknown` |
| confianza | `high`/`medium`/`low` |

No se inventó ninguna arista: todas vienen de una tabla existente. El cruce
aporta **nodos de gen TF/sigma** y **motivos** que no se ven en una capa sola.

---

## 1.1 La tabla TF→gen sigma

Detalle, método y límites: [`TF_SIGMA_EDGES.md`](TF_SIGMA_EDGES.md).

## 2. Resultado K-12

| Métrica | Valor |
|---|---:|
| Nodos | 2.590 |
| Aristas | 2.658 |
| sigma→operón | 2.544 |
| TF→operón | 65 |
| sigma→gen TF | 6 |
| TF→gen sigma | **49** |
| Ciclos σ/TF | **1 firmado** |
| Co-regulación σ+TF | 60 |
| Motivos | 31 |
| FFL coherente | 2 |
| FFL incoherente | 3 |
| Cascada σ→TF→operón | 26 |

### Qué cambió: TF→gen sigma

El regulón de `regulon.json` solo modela 8 TF y no incluía genes sigma como
diana. Se añadió la tabla curada `data/regulatory/tf_sigma_edges.tsv`
(RegulonDB `NetworkRegulatorGene` + `TF-RISet` + PRODORIC), con **49 aristas
TF→sigma** y signo cuando existe.

Con esa arista de vuelta aparece **un ciclo firmado**:

```text
LexA --| sigma70
sigma70 --+ LexA
```

Es un candidato de retroalimentación negativa: LexA reprime el gen de σ70 y
σ70 transcribe LexA. La confianza es baja porque la arista σ70→LexA viene de
un promotor ambiguo; se reporta como `signed_cycle_candidate`, no como lazo
validado.

Aun así, la mayoría del regulón sigue sin arista de vuelta: 49 aristas no
alcanzan para los 8 TF de K-12 ni para las otras especies.

---

## 3. Motivos encontrados

| Tipo | Sigma | TF | Signo TF | Confianza |
|---|---|---|---|---:|
| FFL coherente | σ24 | CRP | + | low |
| FFL coherente | σ24 | CRP | + | low |
| FFL incoherente | σ32 | TrpR | − | low |
| FFL incoherente | σ70 | LexA | − | low |
| FFL incoherente | σ70 | LexA | − | low |

**Todos los FFL son de confianza baja** porque el borde sigma→gen TF viene de
un promotor sigma ambiguo (`sospecha_baja`/`sin_sospecha`). No se presentan como
regulación validada.

Ejemplo:

```text
σ24 → CRP → operón
σ24 ─────────→ operón   (FFL coherente, low)
```

---

## 4. Qué agrega el cruce

Sin cruzar capas, se veía:

- 2.544 promotores sigma;
- 65 aristas TF;
- 8 TF.

Al cruzar:

- 6 genes TF tienen promotor sigma candidato;
- 60 operones tienen sigma y TF;
- 31 motivos σ→TF→operón;
- 5 FFL candidatos, todos low.

Eso es información nueva, pero **no** es un lazo confirmado.

---

## 5. Qué cruzar después

| Cruce | Qué permitiría | Disponibilidad |
|---|---|---|
| Ortología de TF | transferir TF→operón a 400 genomas | parcial |
| Conservación de módulos | subir confianza de sigma→operón | sí (`genomes_support`) |
| Expresión pública | signo/condición | no en el repo |
| RegulonDB/DBTBS | más TF y signos | K-12/Subtilis |
| ChIP-seq/Reg-Seq | unión directa | público, no integrado |
| Comparación de ciclos | feedback conservado | requiere TF ortólogos |

La prioridad es **TF→gen sigma**: sin esa arista no hay ciclos.

---

## 6. Reproducir

```bash
python scripts/sigma/90_build_control_graph.py --genome ecoli_k12
```

Salidas:

```text
data/sigma/control/ecoli_k12/control_graph.json
data/sigma/control/ecoli_k12/control_edges.tsv
data/sigma/control/ecoli_k12/control_cycles.tsv
data/sigma/control/ecoli_k12/control_motifs.tsv
data/sigma/control/ecoli_k12/control_co_regulation.tsv
data/sigma/control/ecoli_k12/control_report.md
```

---

## 7. Límites

- 0 ciclos no significa 0 bucles biológicos.
- Los FFL son low confidence.
- La co-regulación no implica interacción física.
- El signo del sigma se asume `+` por mecanismo; el del TF viene de
  `regulon.json`.
- Sin condición/expresión no se puede decir cuándo se activa el motivo.
- Sin laboratorio no se confirma el lazo.

---

## 8. Frase

**El cruce de capas ya produce 31 motivos y 60 co-regulaciones, pero ningún
ciclo cerrado y ningún FFL de confianza alta. El siguiente cruce que falta es
TF→gen sigma y conservación de TF; sin eso seguimos en topología, no en
control.**

---

_Última modificación: 2026-11-26._
