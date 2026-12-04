# `protein_evidence.tsv` y `sigma_protein_evidence.tsv`

> **Qué son:** features por proteína para el clasificador. No son etiquetas.
> No incluyen GO/EC/ortología ni dominios del clasificador.

---

## 1. `protein_evidence.tsv`

Una fila por accesión Kaggler (2.436).

Identidad:

```text
accession
genome
protein_id
description
```

Estructura:

```text
tier
origin
plddt
ptm
length
has_structure
```

Pocket:

```text
n_pockets
best_pocket_rank
best_pocket_score
best_pocket_probability
best_pocket_local_plddt
best_pocket_local_class
```

Evidencia:

```text
ligand_template
ligand_review_class
foldseek_top
uniprot_feature_types
evidence_status
missing_reason
evidence_version
```

## 2. `sigma_protein_evidence.tsv`

Una fila por sigma (5.993).

```text
genome
gene_id
gene_name
sigma_type
countable
accession
has_structure
n_pockets
best_pocket_rank
best_pocket_score
best_local_plddt
best_local_class
hmmer_domains
evidence_status
missing_reason
evidence_version
```

## 3. Números

| Tabla | Filas | Con pocket | Con estructura |
|---|---:|---:|---:|
| Proteínas | **2.436** | **2.187** | 2.436 |
| Sigma | **5.993** | **2.790** | **3.901** |

Proteínas con ligando/template: **26**.

## 4. Reglas

- No usar `0` para “sin dato”; usar `not_available`.
- `missing_reason` obligatorio.
- No incluir GO/EC/ortología.
- No entrenar con esta tabla como etiqueta.
- Split por genoma/filo, no por fila.

## 5. Frase

**Las tablas entregan features con procedencia y ausencia explícita. El
clasificador decide; nosotros no reanotamos GO/EC ni usamos el gold de sigma.**

---

_Última modificación: 2026-11-27._
