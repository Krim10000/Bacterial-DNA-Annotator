# Etiquetas de contacto PDB (ADN / efector)

## PDBs integrados

| PDB | UniProt | proteína | ADN | ligando |
|---|---|---|---|---|
| 4MTD | P0AC51 | Zur | sí | Zn |
| 4MTE | P0AC51 | Zur | sí | Zn |
| 1EFA | P03023 | LacI | sí | NPF |
| 1LBG | P03023 | LacI | sí | — |
| 1JWL | P03023 | LacI | sí | NPF |

## Contactos

Definición:

```text
residuo proteico a <= 4 Å de ADN o ligando
```

No es una prueba de función; es un contacto geométrico.

## Pockets

```text
36 pockets P2Rank
13 dna_binding
15 effector
 8 unknown
```

Varios pockets comparten los mismos contactos; no son 36 ejemplos independientes.

## Ligandos

`NPF` es el análogo de IPTG en LacI; se usa como evidencia de sitio efector.
`Zn` en Zur se excluye como ion, no como efector.

## PDB negatives

Los 5 PDB son no enzimas experimentales:

```text
4MTD, 4MTE, 1EFA, 1LBG, 1JWL
```

Se añaden como candidatos a negativos PDB, no al benchmark v4 principal.

## Límite

- 5 PDB, no 30.
- Sin negativos PDB que no sean TFs.
- Los contactos no están mapeados a la numeración AF2.
- No se puede calibrar PDB-only todavía.

---

_Última modificación: 2026-11-27._
