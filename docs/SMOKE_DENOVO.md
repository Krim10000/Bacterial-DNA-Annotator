# Smoke test real de de novo (LMetalSite)

**Fecha:** 2026-11-29. **Módulo:** `pocket_metals` modo `species`.
**Objetivo:** verificar la ruta completa sin usar cache de metales.

## Caso

- Genoma sintético aislado: `GCF_000021565.1_ASM2156v1`.
- ORF: `NC_012440.1__NC_012440.1_1619` (Q68XF0 local).
- Un pocket catalítico: rank 4, residuos `A_72 A_75 A_76`.
- `pocket_metal_curated.tsv` contenía solo otro genoma, para forzar cache miss.
- `allow_denovo=True`, `max_proteins=1`.

## Resultado

```text
OK True
rows: 1
metal_weak: 1
source: de_novo_lmetalsite
```

Pocket etiquetado:

```text
Q68XF0 p4
metal_label: metal_weak
lmetalsite_site: True
lmetalsite_residues: A_72;A_75;A_76
lmetalsite_metals: MN;ZN
lmetalsite_prob: 0.9922
```

## Qué demuestra

- El wrapper construye el FASTA, llama a LMetalSite y a 129.
- El mapper produce residuos y etiqueta `metal_weak`.
- `source=de_novo_lmetalsite` y `denovo_used=true`.
- No se usó el cache de metales.

## Qué NO demuestra

- No valida la función M16.
- No valida el ion in vivo.
- No valida sustratos.
- No prueba PASSer/AlloPred ni target_map de novo.
- No es un benchmark de precisión; es un smoke test de integración.

## Reproducir

El caso vive en `.scratch/smoke_denovo/` (no versionado). Para reproducirlo:

1. Crear un data root mínimo con `pocket_catalytic_cross.tsv`,
   `pocket_candidates_enriched.tsv`, `pocket_metal_curated.tsv` (otro genoma)
   y `proteins.faa`.
2. Ejecutar `pocket_metals` con `mode=species`, `allow_denovo=True`,
   `max_proteins=1`.
3. Revisar `out/pocket_metals/<genome>_pocket_metal_labels.tsv`.

---

_Última modificación: 2026-11-29._
