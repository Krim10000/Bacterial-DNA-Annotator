# v4 — preparación de etiquetas por tipo

## Catálisis

Listo:

```text
938 pockets P2Rank
59 catalytic_candidate
52 en enzimas
7 en negativos
```

Fuente: EnzyMM `matched_residues` + M-CSA.

Límite: candidato geométrico, no confirmación.

## ADN

No listo.

Razones:

- los AF2 no traen ADN;
- los 8 PDB positivos no aportan un set de negativos PDB;
- `10BE` es ARN, no ADN;
- no hay contactos ADN-PDB curados en v4.

No se inventan etiquetas `dna_binding`.

## Efector

No listo.

Razones:

- `uniprot_effectors.tsv` tiene 1 fila;
- `regprecise_effectors.tsv` tiene nombre de TF, no accesión UniProt;
- no hay residuos del sitio efector;
- el agente de represores todavía no entregó residuos.

No se inventan etiquetas `effector`.

## Interfaz

No listo: no hay contactos PPI curados.

## Lo que sí se puede hacer

- usar `catalytic_candidate` como etiqueta débil;
- usar `unknown` para el resto;
- no entrenar un modelo multi-tipo con 3 clases vacías;
- esperar residuos de represores y contactos ADN.

## Próximo

1. Ejecutar batch de features P2Rank/fpocket cuando CPU libre.
2. Incorporar residuos de represores.
3. Incorporar contactos ADN de PDB.
4. Entrenar/evaluar solo con etiquetas positivas y negativas por tipo.

## Actualización: PDB parcial

Se integraron 5 PDB experimentales:

```text
4MTD, 4MTE       Zur + ADN
1EFA, 1LBG, 1JWL LacI + ADN; 1EFA/1JWL con NPF
```

Resultado:

```text
36 pockets
13 dna_binding
15 effector
 8 unknown
```

Esto **no cubre v4 AF2**: son PDB separados, sin mapeo a numeración AF2.
ADN/efector siguen ausentes para las 189 estructuras AF2.

---

_Última modificación: 2026-11-27._
