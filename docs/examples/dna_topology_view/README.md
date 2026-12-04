# Ejemplo de visor 2D de topología

Generado por `python -m modules.dna_topology.view2d --demo`.

- `index.html`: tres casos (sintético, LacI de un sitio y LacI con loop documentado).
- `demo_case.svg`: detalle lineal del caso sintético.
- `demo_case_circular.svg`: vista circular general.
- `demo_case_twist.svg`: esquema de torsión/plectonema.
- `scale_ladder.svg`: escala logarítmica loop/región/cromosoma.
- `laci_states.svg`: tres estados de LacI (unión, loop, inductor).
- `loop_geometry_scale.svg`: comparación a escala de O1–O2 y O1–O3.
- `loop_fold_*.svg`: sub-ventanas con promotor/RNAP, TSS, LacI y loop plegado.
- `cases.json`: datos de entrada del ejemplo.

**Límites:** esquema 2D; no es bending/twisting físico; la vista circular es un mapa genómico, no un cromosoma doblado; el plectonema es ilustrativo, no una simulación; presencia de NAP no es unión; loop candidato no es loop demostrado. LacI O1 tiene coordenada verificada; en el caso de un solo sitio O2/O3 quedan `not_checked`; en el caso de loop, O2/O3 se derivan de offsets documentados y se marcan como `derived`.

**Créditos:** Prototipo inspirado en el navegador 2D del proyecto (webapp/browser.py), sin copiar su código. LacI O1: coordenada verificada en docs/INTERGENIC_MOTIF_SCAN.md (PDB 1JWL); O2/O3 no se inventan. Sin código de terceros. Herramientas evaluadas: webapp/browser.py (navegador 2D del proyecto), JBrowse 2, IGV, Circos, pyCirclize, py3Dmol / stmol, NGL, Mol*, DNAshapeR, Curves+ / 3DNA / DSSR, MACS2 / HOMER / deepTools / IDR, HiC-Pro / cooler / Juicer / Mustache, oxDNA / cgDNA / 3SPN2.

---

_Última modificación: 2026-11-29._
