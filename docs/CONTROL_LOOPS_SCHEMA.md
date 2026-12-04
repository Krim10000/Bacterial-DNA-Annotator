# Esquema de nodos, aristas y lazos de control

> **Última modificación:** 2026-11-28
> **Qué es:** contrato de la capa `control_loops`. No es una lista de genes:
> es un grafo causal tipado, con evidencia y límites.

## 1. Nodos

| Tipo | id | Ejemplo |
|---|---|---|
| operón | `operon:<genoma>:<contig>:<start>:<strand>` | `operon:ecoli_k12:NC_000913.3:361249:-` |
| gen | `gene:<gene_id>` | `gene:NP_414878.1` |
| proteína/TF | `tf:<nombre>` | `tf:LacI` |
| sigma | `sigma:<tipo>` | `sigma:sigma70` |
| metabolito | `metabolite:<nombre>` | `metabolite:allolactose` |
| condición | `condition:<nombre>` | `condition:lactose_present` |
| complejo/proteína auxiliar | `protein:<nombre>` | `protein:RecA` |

## 2. Aristas

| Tipo | Desde → hacia | Signo | Significado |
|---|---|---|---|
| `tf_regulon` | TF → operón | + / − / unknown | TF regula el operón |
| `sigma_promoter` | sigma → operón | + | sigma reconoce el promotor |
| `metabolite_modulates` | metabolito → TF | + / − / unknown | efector cambia actividad |
| `protein_modulates` | proteína → TF | + / − / unknown | auxiliar, anti-sigma, sensor |
| `operon_encodes` | operón → gen/proteína | — | composición |
| `enzyme_produces` | enzima → metabolito | — | producto de la ruta |
| `condition_enables` | condición → arista/nodo | — | contexto |

## 3. Campos de una arista

```text
source, target, type, sign
condition
status       documented | motif | candidate | structural | unknown
confidence   high | medium | low
evidence     lista de capas: documented, motif, sigma, operon, effector
source_ref   archivo/fuente
citation
mechanism    binding | allostery | modification | transport | unknown
```

Sin `sign` no se declara activación/represión. Sin `condition` no se afirma un
lazo funcional.

## 4. Regla de lazo

Un lazo es un camino cerrado:

```text
TF → operón → enzima → metabolito → TF
```

o:

```text
TF → operón → proteína auxiliar → TF
```

Estados:

```text
documented_loop_candidate   todas las aristas documentadas
signed_loop_candidate       signos conocidos, evidencia parcial
structural_loop_candidate   ciclo topológico sin signo/condición
incomplete                  falta una pieza
```

Sospecha:

```text
strong_suspicion        todas las aristas son documented/curated_case
weak_suspicion          hay motif/candidate
incomplete_components   falta efector, enzima o dirección
```

Nunca `confirmed`.

## 5. Frase

La frase se genera desde aristas:

```text
<operón> tiene promotor <sigma>.
<TF> <reprime|activa> el operón (<fuente>).
<TF> es modulado por <metabolito> (<fuente>).
<metabolito> es producido por <enzima> del operón.
Por tanto, <lazo>.
```

Cada cláusula debe mapear a una arista. Si falta, se dice “sin evidencia”.

## 6. Límites

- Operón: hipótesis de transcripción.
- Sigma: asignación por promotor, no TSS medido.
- TF→operón: documentado o motivo; nunca por homología sola.
- Efector: curado; no se infiere de la ruta sin evidencia.
- Lazo: hipótesis causal, no validación experimental.
- Validación K-12: `control_validation.tsv` contra RegulonDB GT; 134/227
  aristas apoyadas, 93 no (61 PWM, 30 IHF, 2 mapeo). Detalle:
  [`CONTROL_LOOPS_K12_VALIDATION.md`](CONTROL_LOOPS_K12_VALIDATION.md).
