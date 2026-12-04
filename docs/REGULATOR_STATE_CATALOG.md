# Catálogo de reguladores con estados y co-reguladores

> **Pregunta:** ¿tenemos un catálogo curado de TFs que se unen al ADN,
> represores/activadores, con conformaciones alternativas unido/no unido y
> dependencia de al menos un co-regulador?

**Respuesta corta:** para *E. coli* K-12 hay un catálogo **parcial** (RegulonDB);
para los 401 genomas del proyecto **no**.

---

## 1. K-12: RegulonDB

| Archivo | Contenido | Filas |
|---|---|---:|
| `data/regulondb/RegulatorSet.tsv` | reguladores: TF + sRNA + compuesto | **292** |
| `data/regulondb/TFSet.tsv` | TFs | **243** |
| `data/regulondb/NetworkRegulatorConfGene.tsv` | aristas estado-específicas | **7.477** |

Tipos en `RegulatorSet`:

| Tipo | n |
|---|---:|
| `transcriptionFactor` | 243 |
| `srna` | 49 |
| `compound` | 1 |

## 2. Estados

`TFSet` tiene:

```text
tfActiveConformations
tfInactiveConformations
tfActiveConformationsEffector
tfInactiveConformationsEffector
```

| Criterio | TFs |
|---|---:|
| Con estado activo **e** inactivo | **51** |
| Con ambos estados **y** al menos un efector | **51** |
| Sin ambos estados | **192** |
| Represores (por nombre) | 83 |
| Activadores (por nombre) | 52 |
| Sin rol explícito/dual | 108 |

De los 51 con ambos estados:

| Rol | n |
|---|---:|
| Represor | 31 |
| Activador | 2 |
| Sin rol explícito/dual | 18 |

## 3. Qué significa “conformación”

En RegulonDB es una **conformación funcional** (activa/inactiva), no una
conformación 3D atómica.

Ejemplo:

```text
NemR              → activo
NemR-methylglyoxal → inactivo; efector: methylglyoxal
```

No implica que tengamos las coordenadas de ambos estados.

## 4. Criterio estricto

El criterio:

```text
≥2 estados (unido/no unido)
+ ≥1 co-regulador/efector
```

lo cumplen **51 TFs de K-12**, no los 243.

Los otros 192:

- tienen un solo estado anotado;
- o no tienen efector;
- o no tienen conformación inactiva.

No se puede inventar el segundo estado.

## 5. Todos los genomas

`data/regulation/<genoma>/regulators_inventory.tsv`:

| Métrica | Valor |
|---|---:|
| Filas | **5.993** |
| Genomas | 401 |
| `role` | **`sigma_factor` en todas** |
| Estados activo/inactivo | no |
| Co-regulador | no |

No hay un `TFSet` equivalente para los 401 genomas.

## 6. Implicación

Para el super anotador:

- K-12 puede usar `TFSet` como **semilla curada**;
- los 401 genomas necesitan **ortología + evidencia**, no transferencia ciega;
- el objeto regulatorio debe declarar:

```text
regulator_id
state_active
state_inactive
effector
evidence
source
confidence
```

- `NetworkRegulatorConfGene` puede alimentar bucles estado-específicos, pero
  solo en K-12.

## 7. Frase

**Sí hay catálogo curado de estados/efectores para K-12, pero es parcial: 51 de
243 TFs tienen ambos estados y efector. Para los 401 genomas no hay catálogo TF
con estados; solo inventario de sigma. No confundir conformación funcional con
conformación 3D.**

---

_Última modificación: 2026-11-26._
