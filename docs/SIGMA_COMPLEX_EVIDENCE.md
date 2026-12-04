# Evidencia de complejos sigma–ADN/RNAP

> **Corrección:** “no hay complejo sigma–ADN” se refería al **dataset de
> pockets actual**, no a la literatura. Sí hay documentación y ejemplos
> publicados; lo que falta es un manifest machine-readable.

---

## 1. Lo que sí existe

### Documentación

```text
literatura/literatura_sigma_biologia.md
literatura/literatura_sigma_contexto.md
literatura/literatura_sigma_alternativos.md
docs/REVIEW_PIPELINE_MAESTRO.md
docs/archivo/sigma/SIGMA_CASES.md
literatura/literatura_sigma.md
```

Cubren:

- σ70, σ54, σE, σB y factores alternativos;
- holoenzima RNAP–σ;
- dominios σ y contacto con ADN;
- promotores –10/–35 y –24/–12;
- competencia por RNAP;
- casos de activación/represión.

### Ejemplos publicados citados

- Murakami 2013: estructura de RNAP–σ70 de *E. coli*.
- Yang et al. 2015: estructuras RNAP–σ54.
- Campbell et al. 2002: subunidad sigma y ADN.
- Feklistov & Darst 2011: reconocimiento del elemento –10.
- Literatura de σE, σB y σ54 en los documentos anteriores.

### PDB locales

`data/structures/pdb_contacts/` contiene complejos **TF–ADN**, por ejemplo:

```text
1CJG, 1JWL, 1L1M, 1LBG, 1LBH ...
```

Son LacI/TF–ADN, **no sigma–ADN**. No confundir.

## 2. Lo que falta

Un manifest:

```text
sigma_id
pdb_id
chains (sigma, RNAP, ADN)
promoter_sequence
organism
resolution
method
reference
mapping_confidence
```

No existe hoy como tabla del pipeline.

## 3. Consecuencia

- `sigma_pockets.tsv` es de **monómeros AFDB**, no de complejos.
- La literatura sí tiene ejemplos; no están integrados como estructuras.
- No se puede calcular interfaz sigma–ADN ni choque con RNAP sin ese manifest.

## 4. Próximo paso

1. Elegir 5–10 PDB de complejos sigma–ADN/RNAP.
2. Descargar y anotar cadenas.
3. Mapear `sigma_id` → estructura.
4. Correr análisis de interfaz, no P2Rank de monómero.
5. Separar evidencia de contacto de evidencia PWM.

## 5. Frase

**Sí hay documentación y ejemplos de complejos sigma–ADN/RNAP; lo que no hay es
un manifest machine-readable ni estructuras integradas al pipeline. El pocket
de monómero no es un complejo.**

---

_Última modificación: 2026-11-27._
