# Evidencia contextual: varias señales, una dirección

> **Principio:** un pocket no se valida con un score. Se valida con evidencia
> independiente que apunta al mismo sitio y al mismo ligando.
>
> **Regla:** no sumar fuentes correlacionadas; declarar evidencia y ausencia.

---

## 1. Familias de evidencia

### Estructura

| Evidencia | Qué aporta | Fuente |
|---|---|---|
| P2Rank rank/score | cavidad | local |
| pLDDT local | confianza geométrica | PDB B-factor |
| Volumen/SAS | tamaño | P2Rank |
| Carga/hidrofobicidad | química | residuos |
| Distancia al DBD | ¿alostérico? | estructura |
| ANM/bisagra | acoplamiento | allostery |

### Ligando/template

| Evidencia | Qué aporta |
|---|---|
| UniProt binding site | sitio curado |
| PDB holo | pose experimental |
| Foldseek template | homología estructural |
| AlphaFill | ligando transferido |
| Docking | pose candidata, débil |

### Contexto genómico

| Evidencia | Qué aporta |
|---|---|
| Efector producido por el genoma | disponibilidad |
| Gen del efector cerca del TF/operón | co-localización |
| Ruta/operón regulado | coherencia funcional |
| Transporte del efector | accesibilidad |
| Expresión/condición | relevancia |

### Regulación

| Evidencia | Qué aporta |
|---|---|
| RegulonDB estado activo/inactivo | etiqueta funcional |
| Efector anotado | ligando conocido |
| Operones diana | contexto |
| Red TF–gen | dirección |
| Literatura/PMID | validación |

### Negativos

- ligando barajado;
- pocket barajado;
- TF de otra familia;
- aditivo/ion ubicuo;
- estructura de baja confianza.

---

## 2. Tabla de candidatos

```text
candidate_id
tf
pocket_id
ligand
p2rank_rank
p2rank_score
local_plddt
volume
charge
dbd_distance
uniprot_site
pdb_holo
foldseek_template
effector_known
operon_context
regulon_target
literature
negative_control
evidence_count
confidence
next_step
```

---

## 3. Agregación

No usar una suma ingenua.

### Nivel 1: hard constraints

- sin estructura/pocket;
- ligando no cabe;
- metal sin coordinación;
- aditivo/ion ubicuo.

### Nivel 2: evidencia independiente

Contar familias distintas, no filas:

```text
estructura
ligando/template
contexto genómico
regulación/literatura
```

### Nivel 3: consistencia

- todas apuntan al mismo pocket;
- todas apuntan al mismo ligando;
- el contexto no contradice.

### Nivel 4: confianza

```text
alta   = ≥3 familias independientes y sin contradicción
media  = 2 familias
baja   = 1 familia
abstención = sin evidencia
```

---

## 4. Calibración actual

Casos publicados:

| Caso | P2Rank | Sitio real | Resultado |
|---|---|---|---|
| PurR/hipoxantina | rank 1 | 11 residuos | top-1, 8/11 |
| LacI/IPTG | rank 4 | 19 residuos | top-4, 17/19 |

Lectura:

- PurR: estructura + ligando + literatura coinciden.
- LacI: top-1 falla, pero top-4 recupera el sitio.
- El filtro debe usar **top-k**, no solo top-1.

---

## 5. Contexto que falta

- ¿el efector se produce en el genoma?
- ¿hay transportador?
- ¿el gen del efector está cerca del TF?
- ¿el operón diana tiene sentido con el efector?
- ¿se expresa en la condición correcta?
- ¿hay soporte de literatura/PMID?

Sin esto, el score es solo geométrico.

---

## 6. Cómo seguir

1. Extender casos: TreR, BirA, NemR, CueR, MarR, ArsR.
2. Calcular sitio real por PDB/UniProt.
3. Correr P2Rank top-k.
4. Agregar evidencia contextual de genoma/regulón.
5. Medir recall@1, recall@5 y falsos positivos.
6. Reportar por caso, no accuracy global.

---

## 7. Frase

**La respuesta no es un score: es un conjunto de evidencias independientes que
apuntan al mismo pocket y al mismo ligando. P2Rank da la cavidad; UniProt/PDB
dan el sitio; el genoma da el contexto; la literatura da la validación. El
filtro descarta lo imposible y ordena lo demás.**

---

## 8. Casos acumulados (2026-11-27)

| Caso | P2Rank | Sitio | Overlap |
|---|---|---|---|
| PurR/hipoxantina | top-1 | 11 | 8/11 |
| LacI/IPTG | top-4 | 19 | 17/19 |
| TreR/trehalosa-6-P | top-1 | 16 | 12/16 |
| BirA/biotina | top-1 | 8 | 3/8 |

BirA es soporte parcial: recupera el sitio, pero pocos residuos.

---

_Última modificación: 2026-11-27._
