# Los 25 genomas sin aristas TF

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿por qué 25 genomas no tienen `TF → operón`?
> **Respuesta:** su `regulon.json` tiene 0 aristas; no hay TF del panel de
> motivos ni sitios que pasen el escaneo.

## Lista

```text
GCF_000008625.1_ASM862v1
GCF_000017865.1_ASM1786v1
GCF_000023325.1_ASM2332v1
GCF_000024905.1_ASM2490v1
GCF_000025605.1_ASM2560v1
GCF_000215975.1_ASM21597v1
GCF_000235405.2_ASM23540v3
GCF_000239475.1_ASM23947v1
GCF_000504085.1_ASM50408v1
GCF_000512735.1_ASM51273v1
GCF_000767275.3_ASM76727v4
GCF_001027025.1_ASM102702v1
GCF_001547735.1_ASM154773v1
GCF_002804025.1_ASM280402v1
GCF_013177655.1_ASM1317765v1
GCF_018069705.1_ASM1806970v1
GCF_022846135.1_ASM2284613v1
GCF_023035795.1_ASM2303579v1
GCF_023035875.1_ASM2303587v1
GCF_030438115.2_ASM3043811v2
GCF_030439285.2_ASM3043928v2
GCF_032595795.2_ASM3259579v2
GCF_033969665.2_ASM3396966v2
GCF_042033325.1_ASM4203332v1
GCF_055385515.1_ASM5538551v1
```

## Por qué

`13_build_regulon.py` solo escanea:

```text
CRP, FNR, Fur, LexA, LacI, TrpR, ArcA, IHF
```

Si el genoma no tiene esos TF, o no tiene sitios que pasen la ventana/score:

```text
regulon.json → edges = 0
control_loops → sigma edges, pero 0 TF edges
```

No es un fallo de `control_loops`: es falta de evidencia TF→operón.

## Qué hacer

1. Buscar TF candidatos con `tf_candidates`.
2. Asignar familia DBD.
3. Buscar PWM de esa familia, solo si existe un motivo citable.
4. Sin sitio, no crear arista.
5. Reportar el genoma como “sin evidencia TF” en la UI.

## Límite

No tener aristas no significa que no haya regulación. Significa que el panel
actual no la detecta.
