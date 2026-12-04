# Caracterización de reguladores: la otra mitad del puzzle

> **Idea:** el ADN fija el **repertorio** de reguladores y los sitios posibles;
> el contexto selecciona cuáles se usan. Anotamos el repertorio y el CASE
> condicional, no el estado activo.
>
> **Estado K-12:** 261 candidatos a TF, 105 represores, 68 con efector
> heredado; 6 sigma; 8 TF modelados en el regulón. La brecha es enorme y es la
> siguiente frontera.

---

## 1. Qué hay en el genoma

K-12, pipeline `18_genome_pipeline.py` (HMM de dominios + DIAMOND + herencia de
efector):

| Métrica | Valor |
|---|---:|
| Genes | 4.319 |
| Candidatos a TF | **261** |
| Represores reportados | **105** |
| Con efector heredado | 68 |
| Con prior de familia | 5 |
| Sin efector | 32 |
| Sigma factors | 6–8 |
| TF modelados en regulón | 8 |
| PWM de TF disponibles | 82 |

Familias de represores K-12:

| Familia | n |
|---|---:|
| GntR | 21 |
| LacI/GalR | 14 |
| TetR | 12 |
| LysR | 9 |
| PadR | 9 |
| MarR | 5 |
| AsnC | 3 |
| DeoR | 3 |
| Fur | 3 |
| Otras | 26 |

Esto es la “otra mitad”: no 8 TFs, sino **105 represores candidatos** con
familia, dominio y efector heredado.

---

## 2. Activadores: lo que falta

El pipeline actual filtra `--find-repressors`; por eso reporta represores y
deja los activadores fuera. No es que no existan: es que el filtro no los
enumera.

Para caracterizar activadores hace falta:

1. mismo panel HMM de DBD, sin filtro de familia represora;
2. familia/dominio (LysR, AraC, CRP, NarL, etc.);
3. efector heredado;
4. sitio y posición relativa al promotor;
5. signo curado o inferido por arquitectura.

Muchas familias son **duales** (LysR, AraC, CRP): el mismo dominio puede activar
o reprimir según posición/efector. Por eso no alcanza con “familia = represor”.

---

## 2.1 Tres ejes que no hay que mezclar

| Eje | Valores | Ejemplo |
|---|---|---|
| Rol en ADN | activador / represor / dual | CRP activa `lacZYA` |
| Modo del efector | inductor / correpresor | LacI con lactosa |
| Familia | LysR, TetR, GntR… | prior, no decisión |

`modo=correpresor` en el pipeline de represores significa **efector
correpresor**, no “TF represor”. Son ejes distintos. Por eso la tabla debe
llamarse **familia regulador + rol ADN + modo efector**, no solo “represor”.

La familia sola no decide: F1a con familia da balanced accuracy 0,423; ESM-2
0,585 (nulo 0,502 ± 0,109). Es un prior, no una etiqueta.

## 3. La clasificación no es solo posición

La posición relativa ayuda, pero no decide sola:

| Evidencia | Para qué |
|---|---|
| Signo curado | activador/represor |
| Posición del sitio | clase I/II, estérico, posible looping |
| Dominio/familia | tipo de DBD y modo probable |
| Efector | correpresor/coactivador |
| Estructura 3D | plegado, interfaz, bolsillo |
| Contexto (sigma/ruta) | coherencia |

Un sitio aguas arriba no siempre es activador; un sitio que solapa el promotor
no siempre es represor. La combinación es la que habla.

---

## 4. Estructura 3D: qué sirve y qué no

Hay estructuras AFDB en `data/metabolism/targets/afdb25k/` y análisis de
bolsillo en `data/allostery/`.

**Sirve:**

- confirmar plegado/familia (HTH, LysR, TetR);
- localizar interfaz DNA-binding;
- identificar bolsillo de efector conservado;
- priorizar co-folding proteína–ADN o proteína–efector como hipótesis.

**No sirve (con los datos actuales):**

- docking ciego para decidir efector: F2 top-1 **0,308** vs azar **0,250**;
  Δ medio 0,071 kcal/mol; no separa.
- predecir afinidad absoluta sin validación.

Conclusión: la estructura es **evidencia de familia/interfaz**, no un oráculo de
afinidad.

---

## 5. Cruce que habilita

Con 6 sigma + 105 represores + 82 PWM:

```text
sigma (6) × TF (105) × operón (2.544) × ruta
```

No se cruza todo contra todo: se usan:

- dominio/familia para restrictar PWMs;
- sitio/posición para arquitectura;
- efector para condición;
- sigma para promotor;
- módulo/ruta para coherencia;
- estructura para familia/interfaz.

Eso reduce el espacio y produce CASES candidatos, no una explosión combinatoria.

---

## 6. Brecha actual

| Pieza | Estado |
|---|---|
| Inventario sigma | ✅ |
| Inventario TF candidatos | 🟡 261 K-12 |
| Represores | 🟡 105 K-12 |
| Activadores | ⛔ no enumerados |
| Efector | 🟡 68/105 |
| PWM de TF | 🟡 82 |
| Sitios genómicos | 🟡 bug corregido; falta escaneo operón-diana |
| Estructura 3D | 🟡 AFDB; docking no útil |
| CASES locales | 🟡 65 K-12 (solo 8 TF) |
| CASES curados RegulonDB | ✅ 4.098 K-12 (318 TF) |

**Bug corregido:** `18_genome_pipeline.py` solo escaneaba sitios si la familia
tenía >8 PWM; ahora escanea siempre y `represores.tsv` devuelve sitios. Aun así,
esos sitios son del promotor del propio TF, no de todas las dianas.

### Regulón completo curado

`NetworkRegulatorGene.tsv` (RegulonDB) tiene 7.351 aristas, 318 TF. Al mapearlas
a operones:

| Métrica | Valor |
|---|---:|
| Aristas crudas | 7.351 |
| TF únicos | 318 |
| CASES únicos TF→operón | **4.098** |
| Activadores | **1.796** |
| Represores | **2.080** |
| Duales | **214** |
| Sin signo | 8 |
| Operones diana | 1.585 |

Esto **no** sale del genoma solo: es conocimiento curado de RegulonDB. Pero es
la mitad que faltaba para no mirar solo 8 TF. La posición del sitio no está en
esta tabla: `position_status=not_available` para la mayoría.

Detalle: `data/sigma/cases/ecoli_k12/regulondb_cases.tsv` y
`regulondb_summary.json`.

---

## 7. Próximo paso correcto

1. **Enumerar activadores** con el mismo panel, sin filtro represor.
2. **Escanear los 82 PWM** contra promotores de operones, no solo contra el
   promotor del TF.
3. **Asignar CASE** con signo/familia/posición/efector.
4. **Cruzar con sigma y ruta**.
5. **Usar estructura** solo para familia/interfaz/bolsillo, no para afinidad.
6. **Validar in silico** contra RegulonDB/DBTBS y conservación.

---

## 8. Rutas como estado

La regulación no se entiende sin estado de ruta: default, señal, sensor,
activación/desrepresión y feedback. Ver
[`PATHWAY_STATE_MODEL.md`](PATHWAY_STATE_MODEL.md) y el piloto
`data/sigma/pathways/pathways.tsv`.

## 9. Frase

**El código genético fija el repertorio; el contexto fija el CASE. Tenemos 105
represores candidatos y 6 sigma, pero solo 8 TF cruzados en CASES. La otra mitad
del puzzle no es más secuencia: es enumerar activadores, escanear sus sitios en
las dianas y cruzar posición, efector, sigma y ruta. La estructura 3D ayuda a
familia/interfaz, no a inventar afinidades.**

---

_Última modificación: 2026-11-26._
