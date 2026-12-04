# Expansión de contactos PDB

## Cobertura

```text
35 PDB experimentales
98 filas proteína-cadena
28 filas con contacto ADN
49 filas con ligando orgánico (excluyendo iones/aditivos)
```

Los PDB provienen de los 100 negativos de v4 y de sus crossrefs UniProt.

## Ligandos frecuentes

```text
IPT 10
NPF  8
NAG  8
EMC  4
QEL  4
HYS  4
AGS  4
```

No todo ligando es efector:

- `NAG` es un carbohidrato;
- `IOD`, `EMC`, `HYS` pueden ser aditivos/iones;
- `IPT`/`NPF` son análogos de IPTG en LacI, más plausibles como efector.

## Etiquetas

```text
data/benchmark/structural_filters/v4/run/pdb_site_labels_expanded.tsv
```

Campos:

```text
pdb, protein_chain, uniprot,
dna_contact_residues, dna_binding,
ligands, ligand_contact_residues, effector_candidate,
source, evidence, notes
```

## Negativos PDB

```text
data/benchmark/structural_filters/v4/run/pdb_negative_candidates_expanded.tsv
```

35 candidatos, no 30 validados.

## Corrección de parser

El primer parser guardaba residuos del ligando por error.
El parser corregido (`39_fast_pdb_contacts.py`) guarda los residuos **proteicos**
que contactan el ligando.

## Límite

- Contacto a ≤4 Å no es función.
- No hay mapeo a numeración AF2.
- Los ligandos requieren curación: no todo HETATM es efector.
- No se calibró nada.

## Siguiente

1. Curar ligandos efectores vs aditivos.
2. Correr pockets P2Rank/fpocket sobre los 35.
3. Cruzar pockets con contactos ADN/ligando.
4. Añadir a un set PDB-only.

## Versión verificada

La versión canónica corregida está en:

```text
data/benchmark/structural_filters/v4/run/pdb_expansion_checked/
```

- 30 PDB nuevos;
- 35 PDB combinados;
- 98 filas;
- 28 con ADN;
- 49 con ligando orgánico;
- 43 con efector biológico;
- 11 PDB con ADN;
- 18 PDB con ligando.

Diferencias con el parser inicial:

- contactos ADN: 97/98 idénticas;
- `1LCD` cadena A tenía un contacto `NA` (sodio) contado como ADN;
- contactos de ligando: 98/98 idénticos;
- etiquetas: 0 diferencias en filas compartidas.

Archivos canónicos:

```text
pdb_site_labels_combined98.tsv
pdb_negative_candidates_combined35.tsv
pdb_contacts_expanded.tsv
```

No se corrió P2Rank sobre los 30 nuevos.

---

_Última modificación: 2026-11-27._
