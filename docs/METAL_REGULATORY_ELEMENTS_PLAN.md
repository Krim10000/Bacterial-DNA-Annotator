# Elementos reguladores de metal: Fur, FNR, MerR y otros

> **Última modificación:** 2026-11-29
> **Estado:** diseño; no implementado.
> **Objetivo:** separar metal en proteína de sitio de ADN regulado por metal.

## 1. Aclaración

`pocket_metals` identifica **bolsillos metálicos en proteínas**. No identifica
un **sitio de ADN** dependiente de metal.

```text
proteína → bolsillo → metal        ≠ ADN → elemento regulador → metal
```

## 2. Familias

| Sistema | TF | Señal | DNA |
|---|---|---|---|
| Fur | Fur | Fe²⁺ | Fur box |
| Zur | Zur | Zn²⁺ | Zur box |
| NikR | NikR | Ni²⁺ | NikR site |
| MerR | MerR | Hg²⁺ | mer promoter |
| CueR | CueR | Cu⁺/Ag⁺ | cue promoter |
| ArsR | ArsR | As³⁺ | ars promoter |
| DtxR/IdeR | DtxR/IdeR | Fe²⁺ | DtxR box |
| FNR | FNR | O₂ / Fe-S | FNR box |

FNR no es estrictamente “metal-responsive”: es redox/oxígeno. MerR y Fur sí
tienen una relación directa con metal.

## 3. Módulos propuestos

### `metal_regulatory_elements`

Productor principal:

```text
inputs:
  genoma
  operones
  promotores
  inventario de TF
  PWMs/motivos de familias
  pocket_metals (solo como apoyo de efector)

outputs:
  metal_tfbs_candidates.tsv
  metal_effector_candidates.tsv
  metal_cycle_candidates.tsv
```

Estados:

```text
curated_motif
de_novo_motif
predicted_occupancy
no_evidence
not_checked
```

Nunca:

```text
ChIP
unión demostrada
metal unido demostrado
```

### `tf_dna_interface` (opcional)

Ranking estructural de una secuencia candidata:

```text
motivo corto
→ modelo TF–ADN (AlphaFold3/RoseTTAFold2NA/PDB template)
→ compatibilidad de interfaz
```

No sustituye ChIP.

### `tss_inference` (opcional)

```text
RNA-seq / dRNA-seq → TSS
sin RNA-seq        → promotor candidato
```

### `footprint_inference` (opcional)

```text
TF–ADN estructura/modelo
→ bases protegidas candidatas
```

No es footprinting experimental.

## 4. `ChIP` no se deduce

ChIP-seq/ChIP-exo es un experimento:

```text
anticuerpo
inmunoprecipitación
secuenciación
```

No se puede reconstruir solo desde secuencia y estructura 3D.

Lo máximo que se puede producir es:

```text
predicted_occupancy
```

con evidencia:

```text
motivo
conservación
estructura
contexto de operón
expresión
```

## 5. Regla

```text
metal en proteína ≠ sitio de ADN
motivo ≠ ocupación
ocupación predicha ≠ ChIP
footprint in silico ≠ footprint experimental
Fur box ≠ bolsillo de Fur
```

## 6. Benchmark

- K-12: Fur/CRP/FNR como referencia parcial.
- B. subtilis: PerR/Fur/Zur si hay datos.
- Negativos: shuffles, regiones codificantes, promotores sin metal.
- Sin gold de sitios: reportar cobertura y enriquecimiento, no F1 universal.
