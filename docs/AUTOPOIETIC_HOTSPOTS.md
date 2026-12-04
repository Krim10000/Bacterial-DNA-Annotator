# Hotspots de brechas autopoiéticas

> **Última modificación:** 2026-11-28
> **Qué es:** agrupación de brechas de riesgo alto que aparecen en varios
> genomas. No es un cierre; es una lista de revisión.

## Top 25 por número de genomas

| Gap | Genomas | Capa | Pista | Core | Cond. | Soporte mediano |
|---|---:|---|---|---:|---:|---:|
| 5-amino-6-(5-phospho-D-ribitylamino)uracil | 167 | cofactor | thermo_direction | 0 | 0 | 78.0 |
| ADP-D-ribose | 101 | information | thermo_direction | 0 | 0 | 42.0 |
| dUTP | 91 | information | thermo_direction | 0 | 0 | 120.0 |
| cytidine | 82 | information | thermo_direction;transport_or_import | 0 | 0 | 47.0 |
| L-allo-threonine | 71 | information | thermo_direction | 0 | 0 | 100.0 |
| dCTP | 71 | information | thermo_direction | 0 | 0 | 94.0 |
| S-methyl-5'-thioadenosine | 67 | information | thermo_direction;unknown | 0 | 0 | 197.0 |
| O-phospho-L-serine | 65 | information | thermo_direction | 0 | 0 | 144.0 |
| 5-oxo-L-proline | 63 | information | thermo_direction | 0 | 0 | 19.0 |
| O-phospho-L-homoserine | 62 | information | unknown | 0 | 0 | 226.0 |
| N-acetyl-L-glutamate 5-semialdehyde | 47 | information | thermo_direction | 0 | 0 | 10.0 |
| N-succinyl-(2S,6S)-2,6-diaminopimelate | 44 | boundary | thermo_direction | 0 | 0 | 73.0 |
| 2'-deoxyadenosine | 40 | information | thermo_direction | 0 | 0 | 61.0 |
| dTTP | 34 | information | thermo_direction | 0 | 0 | 290.0 |
| Fe-coproporphyrin III | 31 | cofactor | thermo_direction | 0 | 0 | 94.0 |
| uridine | 31 | information | thermo_direction;unknown | 0 | 0 | 235.0 |
| (6S)-5-methyl-5,6,7,8-tetrahydrofolate | 26 | cofactor | cofactor_biosynthesis_or_scavenging | 0 | 0 | 245.0 |
| dUMP | 23 | information | thermo_direction | 0 | 0 | 245.0 |
| N-acetyl-L-glutamate | 19 | information | unknown | 0 | 0 | 247.0 |
| adenosine | 19 | information | unknown | 0 | 0 | 268.0 |
| a 1,2-diacyl-sn-glycero-3-phospho-L-serine | 18 | information | transport_or_import | 0 | 0 | 214.0 |
| glycine betaine | 18 | information | thermo_direction | 0 | 0 | 65.0 |
| O-acetyl-L-homoserine | 15 | information | thermo_direction;unknown | 0 | 0 | 208.0 |
| dATP | 15 | information | thermo_direction | 0 | 0 | 20.0 |
| L-homoserine | 14 | information | unknown | 0 | 0 | 280.0 |

## Hotspots que priorizaría

Hipótesis de revisión, no cierres:

- **5-amino-6-(5-phospho-D-ribitylamino)uracil** (167 genomas, cofactor): riboflavina: buscar ribA/ribB/ribD/ribH y transporte.
- **ADP-D-ribose** (101 genomas, information): salvamento de NAD: ADP-ribosa pirofosfatasa o importación.
- **dUTP** (91 genomas, information): nucleótido: dUTPasa/kinasa o transporte; revisar dirección.
- **O-phospho-L-serine** (65 genomas, information): serina: fosfatasa/transporte; no asumir biosíntesis completa.
- **N-succinyl-(2S,6S)-2,6-diaminopimelate** (44 genomas, boundary): pared: ruta del DAP y aciltransferasas; cruzar con peptidoglicano.

## Cómo leerlo

- `n_genomes` alto: el gap es recurrente; puede ser una ruta central
  mal modelada o una dependencia ecológica.
- `closure_hints` indica la primera vía a revisar: enzima, transporte,
  dirección o cofactor.
- `median_support_400` alto: muchos genomas de referencia tienen
  productor; el gap puede ser específico de un linaje.
- Un gap recurrente **no** es automáticamente esencial.

## Salida

```text
reports/autopoietic_gap_hotspots.tsv
```

Script: `scripts/metabolism/51_autopoietic_hotspots.py`.

Contexto de operón/complejo: [`GAP_OPERON_COMPLEX_CONTEXT.md`](GAP_OPERON_COMPLEX_CONTEXT.md).
