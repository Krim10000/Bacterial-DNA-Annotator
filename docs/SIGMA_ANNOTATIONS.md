# Anotación de sigma con especie y fuentes

> **Qué es:** una fila por sigma (5.993) con especie, evidencia de inventario,
> estructura/pocket, HMMER y referencia de literatura.
>
> **No inventa referencias por gen.** La referencia es de **familia**.

---

## 1. Cobertura

| Métrica | Valor |
|---|---:|
| Sigma | **5.993** |
| Especies | **401** |
| Con especie | **5.993** |
| Con estructura | **3.901** |
| Con pocket | **2.790** |
| Con HMMER | **2.602** |

## 2. Fuentes explícitas

| Columna | Fuente |
|---|---|
| `inventory_source` | `data/sigma/<genoma>/sigma_factors.tsv` |
| `species_source` | `data/taxonomy/full/<genoma>.json` |
| `structure_source` | `sigma_structure_manifest.tsv` / AFDB |
| `pocket_source` | `sigma_pockets_enriched.tsv` |
| `hmmer_source` | `sigma_hmmer_domains.tsv` |
| `literature_source` | documento de literatura |
| `literature_reference` | referencia de familia |
| `reference_scope` | `family-level` o `none` |

## 3. Ejemplo

```text
genoma:      GCF_000006685.1_ASM668v1
especie:     Chlamydia muridarum
gen:         rpoN
tipo:        sigma54
estructura:  P24255
pocket:      2
HMMER:       no_hit
referencia:  Yang et al. 2015
fuente:      literatura/literatura_sigma_contexto.md
```

`no_hit` en HMMER no descarta sigma: el panel `panel_regulation.hmm` no contiene
Sigma54.

## 4. Reglas

- `species` viene del taxón o de una etiqueta curada para K-12/Subtilis.
- `literature_reference` es de familia, no de gen.
- `reference_scope=family-level` lo declara.
- `missing_reason` indica `no_structure`, `no_pocket` o `no_hmmer_hit`.
- No asigna función ni promotor.

## 5. Frase

**Los 5.993 sigma quedaron anotados con especie, inventario, estructura, pocket,
HMMER y referencia de familia. La fuente y el alcance están explícitos; no se
inventó una referencia por gen.**

---

_Última modificación: 2026-11-27._
