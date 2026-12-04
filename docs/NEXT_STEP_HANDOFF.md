# Handoff: siguiente calibración por rama

## Listo

```text
v4 AF2-only: 92 pos / 97 neg
features AF2: 816 pockets / 175 PDBs
features PDB: 106 pockets / 8 PDBs
catalytic_candidate: 55 pockets
protocolo: CALIBRATION_PROTOCOL.md
plan por rama: BRANCH_CALIBRATION_PLAN.md
```

## Falta

### ADN

- contactos ADN-PDB;
- estructuras con ADN;
- etiquetas `dna_binding` por pocket.

No usar `10BE`: tiene ARN.

### Efector

- residuos del sitio efector;
- accesión UniProt del TF;
- `pocket_type=effector`.

El agente de represores debe entregar:

```text
protein_id
structure_id
residues
pocket_type
source
evidence
confidence
```

### PDB-only

- negativos PDB curados;
- hoy: 8 positivos, 0 negativos.

## Comandos listos

### Regenerar features AF2

```bash
python scripts/structure/29_pocket_features_batch.py \
  --labels data/benchmark/structural_filters/v4/labels.tsv \
  --source AFDB \
  --out data/benchmark/structural_filters/v4/run/pocket_features_af2.tsv \
  --workers 2
```

### Regenerar features PDB

```bash
python scripts/structure/29_pocket_features_batch.py \
  --labels data/benchmark/structural_filters/v4/labels.tsv \
  --source PDB \
  --out data/benchmark/structural_filters/v4/run/pocket_features_pdb.tsv \
  --workers 1
```

### Unir etiquetas catalíticas

```bash
python scripts/structure/30_pocket_type_labels.py
```

### Métricas AF2-only

```bash
python scripts/structure/benchmark_stratified.py \
  --labels data/benchmark/structural_filters/v4/run/af2_only_labels.tsv \
  --filters data/benchmark/structural_filters/v4/run/af2_only_filters.tsv \
  --out data/benchmark/structural_filters/v4/run/af2_only_stratified.tsv
```

## Criterio para entrenar

No entrenar hasta tener:

```text
>=30 pockets catalytic
>=30 pockets dna_binding
>=30 pockets effector
>=30 pockets unknown/interface
```

con split por proteína/familia.

## Criterio para calibrar

No calibrar por rama hasta tener:

```text
>=30 positivos
>=30 negativos
fuente controlada
etiquetas auditadas
```

## Regla

> **La calibración está bloqueada por etiquetas, no por CPU ni por falta de features.**

## Actualización: PDB parcial

Ya hay 5 PDB con contactos ADN/ligando:

```text
4MTD, 4MTE, 1EFA, 1LBG, 1JWL
36 pockets
13 dna_binding
15 effector
```

Falta mapearlos a AF2 o usarlos como set PDB separado.

---

_Última modificación: 2026-11-27._
