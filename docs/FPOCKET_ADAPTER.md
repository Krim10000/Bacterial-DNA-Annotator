# Adaptador fpocket

## Estado

- `fpocket` instalado en `~/.local/bin/fpocket`.
- Probado en `102L.pdb`.
- Adaptador: `webapp/fpocket_adapter.py`.
- CLI: `scripts/structure/27_fpocket_descriptors.py`.
- No está conectado al scoring de función.

## Salida

Por pocket:

```text
pdb
pocket_id
score
druggability
volume
sasa_total
sasa_polar
sasa_apolar
hydrophobicity
charge
flexibility
alpha_spheres
```

## Prueba

```bash
nice -n 19 .venv/bin/python scripts/structure/27_fpocket_descriptors.py \
  --pdb data/benchmark/structural_filters/pdb30/pos/102L.pdb \
  --out /tmp/fpocket_desc.tsv
```

Resultado:

```text
8 pockets
pocket 1: score 0.200, druggability 0.133, volume ~1548
pocket 2: score 0.132, druggability 0.184, volume ~347
```

## Limitaciones

- No extrae residuos del pocket todavía; eso requiere procesar `*_out.pdb`/PQR.
- El volumen varía ligeramente entre ejecuciones por el muestreo de esferas.
- `fpocket` no asigna función; solo geometría.
- No reemplaza P2Rank; es un descriptor alternativo.

## Próximo

- Extraer residuos por proximidad a esferas alfa.
- Comparar volumen fpocket vs residuos P2Rank.
- Usar como feature en el modelo de tipo de cavidad.

## Residuos del pocket

Añadido `parse_pocket_atoms()`:

- lee `pockets/pocketN_atm.pdb`;
- devuelve residuos únicos como `GLU11:A`;
- el CLI exporta `residues` separados por `;`.

Prueba 102L:

```text
pocket 1: 33 residuos, incluye GLU11, TRP138, ARG137...
pocket 2: 10 residuos, incluye ASN2, TYR88...
```

Esto permite cruzar fpocket con:

- residuos catalíticos M-CSA;
- contactos ADN;
- pockets P2Rank;
- sitios de represores.

## Cruce con P2Rank

`webapp/pocket_compare.py` normaliza residuos y calcula Jaccard.

Prueba 102L:

```text
P2Rank pocket1 <-> fpocket 1
Jaccard 0.3939
```

No se interpreta como función; es comparación geométrica.

## Control negativo: Zur

```text
Zur.pdb -> 12 pockets
pocket 1: score 0.254, volume ~917, 21 residuos
pocket 2: score 0.098, volume ~278, 11 residuos
```

Lectura:

> Un represor sin sitio catalítico también tiene cavidades.
> fpocket detecta geometría, no función.

Esto refuerza la necesidad de tipar el pocket, no de usar su presencia como
prueba de enzima.

---

_Última modificación: 2026-11-26._
