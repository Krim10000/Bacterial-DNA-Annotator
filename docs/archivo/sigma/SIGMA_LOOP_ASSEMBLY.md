# Ensamblaje de lazos por piezas: primera prueba

> **Objetivo:** probar si el enfoque de “piezas + roles + interfaces” permite
> ensamblar un lazo en K-12 y, sobre todo, **no inventarlo** en una bacteria no
> anotada.

---

## 1. Qué se probó

Ruta piloto: **lactosa**.

Piezas buscadas:

| Pieza | Rol |
|---|---|
| `lacZ` | β-galactosidasa |
| `lacY` | transportador de lactosa |
| `lacI` | represor familia LacI |
| `crp` | activador CRP-cAMP |
| `sigma70` | sigma del promotor |

El prototipo detecta por **producto génico/nombre** y asocia a operón.

---

## 2. Resultado K-12

`complete_parts_candidate`:

| Pieza | Gen | Operón |
|---|---|---|
| lacZ | `lacZ` | `lacZYA` |
| lacY | `lacY` | `lacZYA` |
| lacI | `lacI` | `mhpR-lacI` |
| crp | `crp` | `crp-yhfK` |
| sigma70 | `rpoD` | `rpoD` |

Aristas ensambladas:

```text
lactosa → LacY → lactosa interna
lactosa interna → LacZ → alolactosa
alolactosa → libera LacI
LacI → reprime lacZYA
CRP-cAMP → activa lacZYA
sigma70 → habilita lacZYA
```

Eso es el lazo canónico, con piezas explícitas.

---

## 3. Resultado en bacteria no anotada

Genoma: `GCF_007990505.1_ASM799050v1`.

Resultado: `partial_missing_lacY_lacI_crp_sigma70`.

Piezas encontradas:

| Pieza | Gen | Operón |
|---|---|---|
| lacZ | `lacZ` | `araN-lacZ` |
| lacZ | `ebgA` | `ebgA-yqaB` |

Faltantes: `lacY`, `lacI`, `crp`, `sigma70`.

**Lo importante:** el motor **no inventó** un lazo completo. Dijo: hay una
β-galactosidasa, pero faltan transportador, represor, activador y sigma. Eso es
lo correcto.

---

## 4. Qué funciona

1. **Piezas por rol**, no por nombre exacto.
2. **Faltantes explícitos**: `missing=[...]`.
3. **No hay falso “lazo completo”** cuando faltan piezas.
4. **Trazabilidad**: cada pieza tiene gen, producto y operón.
5. **Aristas con signo y creencia**, no solo flechas.

---

## 5. Qué no funciona

- **Detección por producto génico**, no por dominio/interfaz. Es un proxy.
- `crp` puede matchear parálogos (`sxy`) por producto similar.
- `sigma70` no se detecta si el producto no dice “sigma70”; hay que usar
  `regulators_inventory.tsv`.
- **No hay posición de sitio** en esta prueba; solo piezas.
- **No hay condición/expresión**.
- **`complete_parts_candidate` no significa lazo activo**.
- **No hay transferencia por ortología/sintenía** todavía.
- En K-12, `sigma70` del promotor `lacZ` puede ser `sin_sospecha`; el lazo de
  piezas es completo, pero la evidencia de promotor es débil.

---

## 6. Por qué esta prueba importa

Antes, el cruce podía decir:

```text
hay lacZ → ruta de lactosa
```

Ahora dice:

```text
hay lacZ
faltan lacY, lacI, crp, sigma70
→ NO se puede armar el lazo
```

Eso evita el error de confundir **una enzima** con **una ruta regulada**.

---

## 7. Próximo refinamiento

1. Detectar piezas por **HMM de dominio** (LacI, CRP, LacY, β-galactosidasa).
2. Usar `regulators_inventory.tsv` para sigma.
3. Exigir **interfaz**:
   - bolsillo LacI compatible con alolactosa;
   - DBD LacI contra operador;
   - CRP contra promotor.
4. Incorporar **sintenía/ortología** para transferir piezas.
5. Agregar **condición** y estado de creencia.
6. Validar que el lazo no sea solo topología.

---

## 8. Reproducir

```bash
python scripts/sigma/96_assemble_loops.py --genome ecoli_k12
python scripts/sigma/96_assemble_loops.py \
  --genome GCF_007990505.1_ASM799050v1
```

Salidas:

```text
data/sigma/loops/<genoma>/loop_assembly.json
data/sigma/loops/<genoma>/loop_pieces.tsv
data/sigma/loops/<genoma>/loop_report.md
```

---

## 9. Frase

**La prueba funciona porque el motor se niega a completar el rompecabezas con
piezas que no están. En K-12 arma el lazo de lactosa; en la bacteria no anotada
encuentra `lacZ` y declara faltantes. Eso es más valioso que un falso positivo
completo.**

---

_Última modificación: 2026-11-26._
