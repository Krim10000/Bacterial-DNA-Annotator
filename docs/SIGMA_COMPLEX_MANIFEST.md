# Manifest de complejos sigma–ADN/RNAP

> **Qué es:** 6 PDB verificados con cadena sigma, RNAP, ADN/ARN, especie,
> método, resolución y fuente.
>
> **No es un docking:** son estructuras experimentales.

---

## 1. Entradas

| PDB | Sigma | Especie del ensamblado | Sigma especie | ADN | ARN | Método | Resolución |
|---|---|---|---|---|---:|---|---|---:|
| 4YG2 | σ70/RpoD | *E. coli* O157:H7 | *E. coli* K-12 | no | no | X-ray | 3,7 Å |
| 5NWT | σ54/RpoN | *E. coli* K-12 | *K. pneumoniae* | no | no | X-ray | 3,76 Å |
| 8REA | σ54/RpoN | *E. coli* K-12 | *K. oxytoca* | sí | sí | cryo-EM | 3,4 Å |
| 6N4C | σ70/RpoD | *E. coli* K-12 | *E. coli* K-12 | sí | no | cryo-EM | 17 Å |
| 4JK1 | σ70/RpoD | *E. coli* | *E. coli* | no | no | X-ray | 3,9 Å |
| 1KU7 | σA | *T. aquaticus* | *T. aquaticus* | sí | no | X-ray | 2,4 Å |

## 2. Mapeo

```text
ecoli_k12:rpoD  ← 4YG2 (homolog), 6N4C (exact), 4JK1 (exact)
ecoli_k12:rpoN  ← 5NWT (heterologous_sigma), 8REA (heterologous_sigma)
external:Taq:sigA ← 1KU7
```

`5NWT` y `8REA` tienen **sigma heteróloga**: el core es *E. coli*, pero la
cadena sigma es de *Klebsiella*. No son un mapeo exacto K-12.

## 3. Uso

- Interfaz sigma–ADN.
- Interfaz sigma–RNAP.
- Comparar promotores.
- Validar que un pocket de monómero no es interfaz.

## 4. Límites

- 6N4C tiene resolución 17 Å: baja.
- 4YG2/5NWT no tienen ADN.
- Las sigma heterólogas requieren cautela.
- 1KU7 es un fragmento σA–ADN de *T. aquaticus*.
- No hay complejo de *B. subtilis* ni de sigma alternativo ECF.

## 5. Archivos

```text
data/sigma/complexes/sigma_complex_manifest.tsv
data/sigma/complexes/sigma_complex_manifest_summary.json
data/sigma/complexes/pdb/*.pdb
```

## 6. Frase

**Seis PDB reales, con cadena sigma, RNAP, ADN/ARN, especie y resolución. El
manifest distingue mapeo exacto, homólogo y sigma heteróloga; no es docking.**

---

_Última modificación: 2026-11-27._
