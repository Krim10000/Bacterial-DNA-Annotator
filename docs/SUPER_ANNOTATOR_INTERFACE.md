# Super anotador: contrato de evidencia

> **Objetivo:** anotar cualquier genoma bacteriano de punta a punta:
> ADN → genes → proteínas → función/GO → rutas → operones → reguladores →
> sigma → bucles de control.
>
> Este documento define qué aporta la capa estructural y cómo se conecta con
> el clasificador de proteínas/ARN y con la capa regulatoria.

---

## 1. Principio

La estructura **no es una etiqueta de función**.

```text
P2Rank pocket     → feature geométrica
ligando template  → feature de evidencia
tier A/B/C        → confianza del modelo
pLDDT local       → confianza local del pocket
HMMER/Pfam        → familia/dominio
Foldseek          → fold/template
```

El clasificador decide función/GO. La capa regulatoria decide sigma/operón/
bucle. Ninguna capa debe leer “pocket = enzima X”.

---

## 2. Capas y responsables

| Capa | Responsable | Salida |
|---|---|---|
| Genes/CDS/tRNA/rRNA | pipeline base | `genes.tsv`, `proteins.faa` |
| Features estructurales | este trabajo | `protein_evidence.tsv` |
| Clasificador proteína/ARN + GO | agente clasificador | predicciones GO/EC |
| Sigma y promotores | pipeline sigma | `sigma_factors.tsv`, `sigma_promoters.tsv` |
| Operones/rutas | pipeline metabolismo | `operons.tsv`, rutas |
| Bucles regulatorios | capa regulatoria | aristas firmadas + ciclos |
| Validación | gold K-12/Subtilis + negativo | métricas |

Una sola tabla de features, muchos modelos.

---

## 3. Contrato `protein_evidence.tsv`

Una fila por `genome + protein_id + accession`.

### Identidad

```text
genome
protein_id
accession
gene_name
description
```

### Secuencia/contexto

```text
length
operon_id
pathway_ids
sigma_context
partner_genes
```

### Estructura

```text
has_structure
structure_source        # afdb | kaggler | pdb | none
origin                  # self_folded_kaggle | catalog | experimental
tier                    # A | B | C
plddt
ptm
local_plddt_pocket      # si tiene pocket
```

### Dominios/fold

```text
pfam_domains
domain_count
foldseek_top
foldseek_prob
fold_cluster
```

### Pocket/ligando

```text
n_pockets
best_pocket_score
best_pocket_local_plddt
ligand_template
ligand_review_class      # prioritario_cofactor | candidato_sustrato | ...
ligand_mapping_status    # overlap | no_overlap | low_alignment | ...
```

### Metadatos

```text
evidence_version
computed_at
missing_reason
```

### Reglas

- `missing_reason` obligatorio si falta un campo.
- No usar `0` para “sin dato”: usar `not_available`.
- No escribir “función” en esta tabla.
- GO/EC van en tablas separadas, con `evidence_code`.
- La tabla no debe contener etiquetas de entrenamiento.

---

## 4. LO/GO y evaluación

- Las etiquetas GO viven en `data/labels/go_bp_direct`,
  `go_bp`, `go_mf_cc`, `ncrna_go`, `go_indirect`.
- El clasificador debe separar:
  - features;
  - etiquetas;
  - split.
- Split por **genoma** y por **cluster**; no por fila.
- Reportar:
  - precision/recall por aspecto GO;
  - cobertura;
  - abstención;
  - calibración;
  - baseline.
- No entrenar con la misma evidencia que se usa para evaluar.

---

## 5. Sigma

Para detectar tipo de sigma, las features más útiles son:

1. HMMER/Pfam de dominios sigma;
2. homología con sigma conocidos;
3. contexto de operón;
4. promotores;
5. partners/anti-sigma.

La estructura aporta:

- soporte para partner/anti-sigma;
- fold de dominios;
- interfaz si hay complejo GPU.

La estructura **no** decide el tipo de sigma por sí sola.

---

## 6. Bucles regulatorios

Un bucle necesita:

```text
nodo regulatorio
arista dirigida
signo (+/-)
evidencia
confianza
condición
```

La estructura puede aportar:

- partner/anti-sigma;
- complejo TF–TF;
- soporte de dominio de unión a ADN;
- vecindad en operón.

No alcanza para decir “hay un bucle”: hacen falta aristas y, idealmente,
datos de expresión/perturbación.

---

## 7. Qué está listo

| Pieza | Estado |
|---|---|
| P2Rank A/B/C | 2.223/2.223 |
| Pockets | 10.255 |
| pLDDT local | 7.635 high / 1.143 medium / 1.476 low |
| C_local_alto | 310 |
| Ligando/template | 138 pockets / 25 proteínas |
| Mapeo UniProt/PDB | 54 filas; 0 solapamiento confiable |
| HMMER | K-12, paneles foco/TF |
| Foldseek | muestra |
| Controles negativos | 9 |
| Complejos | 10 FASTA + 3 controles; GPU pendiente |

---

## 8. Qué falta para el super anotador

1. `protein_evidence.tsv` unificado.
2. Acordar schema con el agente clasificador.
3. Etiquetas GO/EC separadas y splits por genoma/cluster.
4. Sigma: HMMER + contexto + partners.
5. Bucles: aristas firmadas + gold negativo.
6. Validación por genoma held-out.
7. Interfaz de salida única por genoma.

---

## 9. Frase

**La estructura es una capa de features, no la anotación. El clasificador y la
capa regulatoria pueden consumir `protein_evidence.tsv`; GO/EC van aparte.
P2Rank ya está completo, pero el cuello del super anotador es integrar
evidencia, calibrar y validar, no generar más pockets.**

---

_Última modificación: 2026-11-26._
