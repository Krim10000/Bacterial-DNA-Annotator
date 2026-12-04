# gapseq contra nuestras brechas

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿gapseq encuentra algo para nuestras brechas?
> **Respuesta:** en el genoma de prueba, 0 coincidencias directas por
> EC→Rhea→ChEBI. No es F1: no hay gold de brechas.

## 1. Comando

```bash
python scripts/validation/116_compare_gapseq_gaps.py \
  --genome GCF_000006985.1_ASM698v1 \
  --gapseq-reactions data/regulation/GCF_000006985.1_ASM698v1/external_gapseq_reactions.tsv
```

## 2. Mapeo

```text
gapseq EC
→ rhea2ec.tsv
→ RHEA
→ rhea_participants.tsv
→ CHEBI
→ gap_interpretation.chebi
```

Cobertura del mapeo:

```text
1.291 EC distintas en gapseq
1.106 con Rhea (85,7 %)
```

## 3. Resultado

```text
brechas nuestras en el genoma: 9
coincidencias reacción-brecha: 0
```

Esto no significa que gapseq sea malo. Significa:

- nuestras brechas son metabolitos de reacciones **ausentes**;
- gapseq reporta candidatos de reacciones **presentes**;
- no tienen por qué solaparse;
- el mapeo EC→Rhea→ChEBI no resuelve la dirección ni la ruta.

## 4. Comparación honesta

No hay gold de brechas por metabolito. Por eso no se calcula F1.

Se puede comparar:

```text
cobertura de rutas
número de pasos con candidato
coincidencia de reacciones
```

No:

```text
precisión/recall de brechas
```

## 5. Límite

- gapseq `Prediction=TRUE` no es cierre.
- Una reacción candidata no demuestra actividad.
- Nuestro `status` de brecha no es gold.
- Hace falta un gold de brechas por especie.

## 6. Fuente

gapseq 2.1.0, GPL-3.0, Zimmermann et al. 2021. Ver
[`GAPSEQ_INTEGRATION.md`](GAPSEQ_INTEGRATION.md).
