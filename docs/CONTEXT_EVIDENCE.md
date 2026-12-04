# Evidencia contextual por proteína y sigma

> **Qué es:** operón, vecinos, promotor sigma y partners. Es contexto, no
> prueba de función ni de regulación.

---

## 1. Salidas

```text
data/sigma/structures/protein_context_evidence.tsv
data/sigma/structures/sigma_context_evidence.tsv
data/sigma/structures/context_evidence_summary.json
```

## 2. Cobertura

| Tabla | Filas | Con operón | Con promotor | Con partner |
|---|---:|---:|---:|---:|
| Proteínas | **2.436** | 2.436 | 2.436 | 0 |
| Sigma | **5.993** | 5.993 | 5.992 | **1.363** |

- Todos los Kaggler tienen operón y una fila de promotor.
- `partner_count=0` en proteínas desconocidas: `partners_all` es de sigma/TFs,
  no de blancos.
- 1 sigma sin promotor.

## 3. Columnas

Proteína:

```text
genome
protein_id
gene_id
gene_name
operon_id
operon_size
operon_position
neighbor_left
neighbor_right
sigma_promoters
partner_count
partner_kinds
is_sigma_gene
context_status
missing_reason
```

Sigma:

```text
genome
gene_id
gene_name
sigma_type
countable
operon_id
operon_size
operon_position
promoter_sigma
promoter_confidence
partner_count
partner_kinds
neighbor_left
neighbor_right
context_status
missing_reason
```

## 4. Límites

- `sigma_promoters` es una **hipótesis PWM**, no un promotor validado.
- `low`/`medium` no es confirmación.
- `no_partner` no significa que no exista partner.
- `operon_id` viene del motor de operones, no de experimentos.
- No asigna función.

## 5. Frase

**El contexto conecta cada proteína con su operón, vecinos y promotor
hipotético; sirve para priorizar, no para afirmar regulación.**

---

_Última modificación: 2026-11-27._
