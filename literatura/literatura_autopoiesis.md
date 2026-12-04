# Autopoiesis y cierre metabólico

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿cómo se entiende una bacteria como red que se produce?
> **Uso:** marco para priorizar brechas, no una prueba de función.

## Idea

La organización autopoiética es una red de procesos que produce los componentes
que la mantienen y un límite que la separa del entorno. La estructura cambia;
la organización se conserva.

En una bacteria:

```text
límite          membrana, peptidoglicano, LPS
información     DNA, RNA, nucleótidos, aminoácidos, ribosoma
energía/redox   ATP, NAD(P), quinonas, hemo, Fe-S
catálisis       enzimas, chaperonas, cofactores
```

Una brecha en esas capas puede romper el cierre. Una reacción catabólica
periférica no necesariamente.

## Lectura operativa

- Brecha de límite → membrana/pared.
- Brecha de información → nucleótido/aminoácido/tRNA.
- Brecha de energía → ATP/quinona/citocromo.
- Brecha de cofactor → biotina/Fe-S/hemo/SAM.
- Brecha de transporte → importar el precursor.
- Brecha de dirección → resolver ΔG.
- Brecha sin homólogo → gen no detectado, ruta alternativa o dependencia.

## Límites

- La autopoiesis no identifica la enzima.
- Un modelo metabólico es una aproximación.
- La pérdida de una ruta puede ser adaptativa (Black Queen).
- El cierre real es experimental.

## Referencias

- Varela et al. 1974, BioSystems 5:187–196.
  [doi:10.1016/0303-2647(74)90031-8](https://doi.org/10.1016/0303-2647(74)90031-8)
- Maturana & Varela 1980, *Autopoiesis and Cognition*.
- Rosen 1991, *Life Itself*.
- Hutchison et al. 2016, Science 351:aad6253.
  [doi:10.1126/science.aad6253](https://doi.org/10.1126/science.aad6253)
- Morris et al. 2012, mBio 3:e00036-12.
  [doi:10.1128/mBio.00036-12](https://doi.org/10.1128/mBio.00036-12)
- Feist et al. 2007, Mol Syst Biol 3:121.
  [doi:10.1038/msb4100155](https://doi.org/10.1038/msb4100155)

## En el proyecto

- [`docs/AUTOPOIESIS.md`](../docs/AUTOPOIESIS.md)
- [`docs/AUTOPOIETIC_GAP_ANALYSIS.md`](../docs/AUTOPOIETIC_GAP_ANALYSIS.md)
- [`docs/AUTOPOIETIC_HOTSPOTS.md`](../docs/AUTOPOIETIC_HOTSPOTS.md)
- [`scripts/metabolism/50_autopoietic_gap_score.py`](../scripts/metabolism/50_autopoietic_gap_score.py)
