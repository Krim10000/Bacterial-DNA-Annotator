# Predicción de sitios metálicos en CPU: BioMetAll y pilotos descartados

> Subagente **B (`specialized-tools`)**, Fase 2 (§8–§11 de
> `docs/POCKET_LITERATURE_COORD.md`). Fecha: 2026-11-27.
> Restricción respetada: **solo CPU**, sin CUDA/ROCm, sin `torch.cuda`.
> Instalaciones aisladas en `dna_poc/.scratch/venvs/<tool>/`; `.venv` y el código
> del proyecto intactos.

---

## 1. Qué se ejecutó y qué se descartó

| tool | estado | veredicto |
|---|---|---|
| **BioMetAll 1.0** | instalado (PyPI) y ejecutado en 72 estructuras | **entra al pipeline** (con reservas, §6) |
| **AllMetal3D 0.7.3** | instalado + parcheado para CPU; **>17 min/estructura** | **descartado** para 275 |
| **LMetalSite** | no instalado (no autorizado; requiere py3.8 + ProtT5 5,3 GB) | **no viable hoy**, §5 |
| **MIB2 / IonCom / COACH** | web-only | **no se envían 275**; solo validación manual, §5 |

### 1.1 BioMetAll

```text
paquete:   BioMetAll 1.0 (PyPI), dependencias numpy 2.2.6 + psutil 7.2.2
venv:      dna_poc/.scratch/venvs/biometall        (87 MB)
binario:   .scratch/venvs/biometall/bin/biometall
comando:   biometall <ACC>.pdb --cores 3
salida:    results_biometall_<ACC>.txt  (sitios + residuos + centro + nº sondas)
```

Instalación: `python3 -m venv .scratch/venvs/biometall && pip install biometall`
(16,9 MB de descarga, 1 dependencia pesada: numpy). **No** requiere compilar ni
modelos. La licencia del repo es **LGPL-3.0** mientras que el metadata de PyPI
dice BSD-3: usar en local no plantea problema, redistribuir sí (§9).

### 1.2 AllMetal3D: instalable, pero no ejecutable en CPU

```text
torch 1.12.1+cpu  (CPython 3.10, +750 MB con deps)
allmetal3d 0.7.3  + gradio 4.20, moleculekit 1.9.4, sklearn, scipy, biopython
venv: 1,4 GB     pesos: 374 MB (2 x 192 MB + 7 MB, descargados de HuggingFace)
```

El paquete **falla al importarse sin CUDA**:

```python
# allmetal3d/__init__.py:19
if torch.cuda.is_available()==False:
    raise ImportError("No CUDA detected by PyTorch, please install a CUDA compatible PyTorch build")
```

Para medirlo hubo que aplicar **3 parches en el venv** (nunca en el proyecto):

1. `__init__.py`: el `raise` pasa a `warnings.warn`.
2. `utils/voxelizationNew.py:167`: `device="cuda"` → `"cuda" if disponible else "cpu"`.
3. `utils/main.py`: `torch.load(...)` sin `map_location` (12 llamadas) → se añade
   `map_location=_MAPLOC`; los checkpoints están guardados desde CUDA y sin esto
   no se pueden leer en CPU.

Resultado del piloto (`-a allmetal3d -m fast`, estructura **más pequeña** del set,
O06715, 64 KB): **>17 min sin producir salida**; se abortó. Extrapolación: >78 h
para 275 estructuras. **Descartado.**

Corolario para el catálogo `TOOL:allmetal3d`: su `relevance=high` de la Fase 1
era correcto como *método*, pero con esta restricción de hardware es
`not_usable`. Que el `__init__` bloquee CPU es una decisión del autor, no un bug
del entorno.

---

## 2. Conjunto de estructuras (72)

| rol | n | origen |
|---|---:|---|
| `metal` | **24** | `pocket_catalytic_cross.tsv`, columna `ligand` (AlphaFill) con código HET metálico |
| `control_no_metal` | **33** | `allosteric_consensus.tsv` con `agreement_top=True` y sin solape catalítico |
| `validation_ref` | **15** | estructuras con residuos metálicos curados en `metal_reference.tsv` (del subagente A) |
| **total** | **72** | 0 solapamientos entre roles |

**Discrepancia con el encargo:** el encargo decía "las 18 estructuras con metal
en AlphaFill"; la columna `ligand` produce **24** accesiones con al menos un HET
metálico (Zn, Mg, Ca, Mn, Ni, Co, Na, Cu, K). Se usaron las 24. Los controles son
**33**, no 30, porque ese es el tamaño exacto del conjunto
`agreement_top=True ∧ sin solape catalítico` (recortarlo a 30 habría sido
arbitrario).

---

## 3. Coste real en CPU (72 estructuras)

| métrica | valor |
|---|---|
| wall por estructura | media **191 s** · mediana **101 s** · p90 485 s · máx **1.076 s** |
| RAM pico por estructura | media **2,29 GB** · mediana 2,52 GB · máx **3,14 GB** |
| tiempo agregado | **13.725 s ≈ 3,81 h** de CPU-trabajo |
| reloj real del lote | ~1 h 45 min con 3 workers × 3 cores |
| sitios predichos | **2.644** (media 36,7/estructura) |

Por rol: `metal` mediana 126 s · `control` 173 s · `validation_ref` 39 s (las de
validación son proteínas más pequeñas).

### 3.1 Lo que hay que saber para no repetir el error

- **El coste es de RAM, no de CPU.** Un proceso se lleva ~2,5 GB porque
  voxeliza el hueco con una rejilla de 1 Å sobre toda la proteína. Con 3 workers
  hacen falta ~7,5 GB libres; con 4 se roza el límite de la máquina (23 GB
  totales, ~11 GB disponibles).
- **BioMetAll es BLAS-bound**: `--cores` reparte el trabajo en procesos, pero
  cada uno usa OpenBLAS multi-hilo. La primera corrida con 3 workers y BLAS por
  defecto disparó el load a ~40 y bajó el rendimiento. La configuración estable
  es **3 workers × 3 cores**; forzar `OMP_NUM_THREADS=1` multiplica por ~4 el
  tiempo por estructura (253 s medidos en un caso que con BLAS tardó 30 s).
- **`--center/--radius` no sirve para restringir a un pocket.** Se probó en 16
  casos (`.scratch/metal/out/runs_pocket_probe.jsonl`): con el sitio conocido
  **dentro** de la esfera de búsqueda, la corrida restringida devolvió **0
  sitios** en 13 de 16 casos (p. ej. P0AG85 pocket 3, 9 sitios del modo completo
  dentro del radio, 0 en modo restringido). El modo restringido no es un
  subconjunto fiel del completo. **Por eso se corrió la estructura completa y el
  mapeo a pockets se hace después** (§4).

---

## 4. Resultados

### 4.1 Volumen

| magnitud | valor |
|---|---:|
| estructuras con ≥1 sitio | **72/72** |
| sitios | 2.644 |
| filas residuo (`pocket_metal_predictions.tsv`) | **8.870** |
| sitios mapeados a un pocket P2Rank | **1.505 (56,9 %)** |
| pockets evaluados | 423 |
| pockets con ≥1 sitio | **182 (43,0 %)** |

Regla de mapeo (documentada, mismo umbral que PASSer/AlloPred): se asigna el
pocket con mayor **Jaccard de residuos** si ≥ 0,30; si no, el pocket cuyo
residuo esté a **≤ 5 Å** del centro del sitio; si tampoco, queda sin pocket.

### 4.2 Metal vs control: sin diferencia apreciable

| rol | pockets | con ≥1 sitio |
|---|---:|---:|
| `metal` (24 estructuras) | 129 | 58 (**45,0 %**) |
| `control_no_metal` (33) | 252 | 108 (**42,9 %**) |

Diferencia de 2,1 puntos sobre 381 pockets: **no es señal**. BioMetAll no
distingue una proteína que une metales de una que no, a nivel de pocket P2Rank.

### 4.3 ¿Recupera los metales conocidos? (validación contra `metal_reference.tsv`)

20 estructuras con residuos metálicos curados (86 residuos: 68 Zn, 9 Mg, 5 Ca,
4 Ni; fuentes UniProt 75 / MetalPDB 11):

| métrica | valor |
|---|---|
| recall por residuo | **33/86 = 38,4 %** |
| línea base (azar: residuos cubiertos por alguna predicción) | **10,1 %** (368/3.636) |
| **enriquecimiento** | **≈3,8×** |
| estructuras con ≥1 acierto | **9/20 (45 %)** |
| recall usando solo sitios `high` (≥8 sondas) | 13/86 = 15,1 % |
| precisión (residuos predichos que son curados) | 33/368 = **9,0 %** |
| recall por fuente | UniProt 24/75 (32 %) · MetalPDB **9/11 (82 %)** |

Lectura honesta: **hay señal, pero es modesta y muy dependiente de la fuente.**
Sobre residuos con anotación estructural (MetalPDB) acierta 9 de 11; sobre
features UniProt —que en muchos casos están anotadas "por homología" y no en la
estructura del modelo— baja a un tercio. Es exactamente lo esperable de un
método geométrico: acierta cuando el sitio está preorganizado en la estructura
que se le da.

**No se puede afirmar que "recupera los metales de las 18"**: solo 5 de las 24
estructuras con metal AlphaFill tienen residuos curados en `metal_reference.tsv`;
por eso se añadieron 15 estructuras extra con referencia (rol `validation_ref`).
La comparación directa metal-vs-control del §4.2 es negativa; la comparación
contra residuo curado es positiva pero con n=86.

---

## 5. Los que no entran: MIB2, IonCom, COACH, LMetalSite

- **MIB2 / IonCom / COACH**: siguen vivos (HTTP 200) y son los mejores métodos
  *por caso*, pero son formularios con cola y sin API. **No se enviaron 275
  estructuras.** Quedan para validar **10–20 casos** elegidos a mano en una fase
  posterior (preferible: las 9 estructuras donde BioMetAll acierta y 9 donde
  falla, para medir el sesgo del método geométrico).
- **LMetalSite**: **no instalado** (no había autorización y el modelo pesa
  5,3 GB). Viabilidad comprobada:
  - requiere **Python 3.8.5** (la máquina solo tiene 3.10/3.11 y no hay conda) y
    **torch 1.7.1** (sin wheels para 3.10) → haría falta un intérprete nuevo;
  - ProtT5-XL-UniRef50 ≈ **5,3 GB** de descarga (21× el presupuesto de la fase);
  - coste declarado: 20 min CPU por 500 secuencias ⇒ **~11 min para 275**;
  - **licencia NOASSERTION** (repo sin licencia): uso interno admisible, pero
    hay que pedir permiso al autor antes de redistribuir o publicar derivados.
  - **Conclusión:** es el único que daría tipo de metal + residuo en lote, pero
    el coste de arranque (intérprete + 5,3 GB + licencia) exige decisión del
    lead. Coste estimado de habilitarlo: ~2 h de setup + 11 min de cómputo.

---

## 6. Veredicto: qué entra al pipeline

**BioMetAll entra como evidencia geométrica de baja confianza, no como
predictor de metales.**

- **Sí entra** porque: corre en CPU, es determinista, no necesita modelos ni
  licencias raras, cubre 72/72 estructuras, deja 8.870 residuos mapeables y
  aporta **3,8× de enriquecimiento** sobre residuos curados. Es la única señal
  metálica que el proyecto puede generar hoy sin GPU ni descargas grandes.
- **No entra como clasificador** porque: no predice el ion, su precisión es 9 %,
  no distingue metal de control (45,0 % vs 42,9 %) y el "recall high" cae a
  15,1 %. Usarlo para decir "este pocket une zinc" sería inventar confianza.
- **Cómo debe usarse en `pocket_multievidence.tsv`:** columna `biometall_site`
  (booleano por pocket) + `biometall_n_probes` + `confidence_type=none`, y
  **sin** contarlo como evidencia alostérica ni catalítica. El score por defecto
  del ranking no debe subir por tener un sitio BioMetAll; como mucho, desempatar.

### Coste de replicar

| tarea | coste |
|---|---|
| instalar | 2 min, 87 MB |
| 275 estructuras | ~14 h de CPU-trabajo (a 191 s de media) ⇒ **~4 h de reloj con 3 workers** |
| RAM | 2,5 GB por worker; no correr más de 3 en esta máquina |
| riesgo | proteínas grandes (>700 residuos) llegan a 17 min y 3,1 GB |

Si el lead quiere las 275 completas: lanzar en 2 tandas de ~140 con `nohup`,
3 workers, y monitorizar RAM. Es viable pero conviene hacerlo de noche.

---

## 7. Procedencia y confianza de las tablas (§9)

Todas las filas de `pocket_metal_predictions.tsv` llevan:

```text
source=biometall
source_url=https://github.com/insilichem/biometall
source_version=biometall 1.0 (PyPI, 2026-11-27)
retrieved_at=2026-11-27
evidence_level=predicted
confidence=                       (vacío: BioMetAll no publica probabilidad)
confidence_type=none
confidence_raw=n_probes            (nº de sondas de la rejilla en el cluster)
score=n_probes   score_type=n_grid_probes
```

`confidence_rank` (high/medium/low) es **categórica y del piloto**, no de la
fuente; el criterio va escrito en cada fila
(`n_probes>=8 high; 5-7 medium; <5 low`) y en la columna
`confidence_rank_criterion`. Reparto: 2.464 high / 1.398 medium / 5.008 low.

Columnas extra respecto al encargo, para que la unión con A sea posible sin
releer el PDB: `resname`, `site_idx`, `cluster_radius_a`, `pocket_jaccard`,
`pocket_min_dist_a`, `structure_role`, `alphafill_metal_ions`, `run_wall_s`,
`run_rss_mb`, `score_type`.

---

## 8. Reproducir

```bash
cd dna_poc
python3 -m venv .scratch/venvs/biometall
.scratch/venvs/biometall/bin/pip install biometall

# 57 estructuras (24 metal + 33 control) y 15 de validación
.scratch/venvs/biometall/bin/python .scratch/metal/run_biometall.py 3
BM_SET=$PWD/.scratch/metal/set2.txt BM_CORES=3 \
  .scratch/venvs/biometall/bin/python .scratch/metal/run_biometall.py 3

# tablas + estadística + validación contra la referencia curada
.scratch/venvs/biometall/bin/python .scratch/metal/build_predictions.py
.scratch/venvs/biometall/bin/python .scratch/metal/analyze.py
.scratch/venvs/biometall/bin/python .scratch/metal/validate.py
```

Artefactos intermedios (no versionados, en `.scratch/metal/`): `out/runs.jsonl`
(una línea por corrida, con sitios, tiempo y RAM), `set_roles.tsv`,
`runs_pocket_probe.jsonl` (evidencia del fallo de `--center/--radius`).

---

## 9. Limitaciones declaradas

1. **BioMetAll solo busca ASP/CYS/GLU/HIS por defecto** (y backbone opcional
   desactivado). Metales coordinados por Met, Asn, Gln o el carbonilo del
   backbone se pierden: parte del 62 % de recall perdido es eso, no ruido.
2. **No predice el ion.** La columna `ion` va vacía a propósito.
3. **El recall se mide sobre 86 residuos de 20 estructuras**, no sobre las 275.
   El subagente A tiene 421 filas de referencia; cuando su tabla esté cerrada,
   esta validación se puede repetir sin volver a correr BioMetAll (basta
   reejecutar `validate.py`).
4. **El mapeo a pockets usa Jaccard y distancia**, no alineamiento; un sitio
   puede quedar sin pocket (43,1 %) y eso no significa que no exista.
5. **Los tiempos dependen de la carga del host**: en esta máquina el load llegó
   a 40 con 3 workers y los mismos casos tardaron entre 21 s y 1.076 s.
6. **No se modificó código del proyecto.** Los únicos parches fueron dentro de
   `site-packages` del venv de AllMetal3D, documentados en §1.2.

---

## 10. Archivos

```text
docs/POCKET_METAL_TOOLS_RUN.md                                  # este documento
data/sigma/structures/pocket_metal_predictions.tsv              # 8.870 filas residuo
data/sigma/structures/pocket_metal_predictions_by_pocket.tsv    # 423 filas pocket
```

Scripts del piloto (fuera del árbol versionado, en `.scratch/metal/`):
`run_biometall.py`, `build_predictions.py`, `analyze.py`, `validate.py`.


---

## Nota de actualización (2026-11-27, smoke test LMetalSite)

LMetalSite **sí se instaló y se probó** después de este informe, con autorización
del usuario:

- Python 3.8.20 + torch 1.7.1 + transformers 4.17; ProtT5 11,28 GB.
- 5 secuencias en 221 s, pico 19,7 GB RAM, sin swap.
- `P77539`: **7/7 residuos Zn curados** recuperados.
- `O32133`: recupera los residuos catalíticos de la metalofosfoesterasa
  (14, 48, 81, 179, 202).
- `P0AF57`: ninguna predicción (control).

Esto **supera** el veredicto "no viable hoy" de §5: es viable en CPU, aunque
caro (275 secuencias ≈ 2,5-3,5 h) y con RAM justa. Licencia: **CC BY-NC-ND
4.0** (no comercial, sin derivados), no NOASSERTION. Detalle en
`docs/POCKET_METAL_STATUS.md` §6.

---

_Última modificación: 2026-11-27._

### Actualización: validación de 57 (2026-11-27)

Se corrieron 57 secuencias (24 con metal AlphaFill + 33 controles) en 998 s,
18,65 GB pico. Resultado:

- Pockets con ≥1 sitio: **14,0 % metal vs 18,7 % control** (p=0,31).
- Estructuras con ≥1 sitio: **54,2 % metal vs 87,9 % control** (p=0,0063, en
  contra de la hipótesis).
- Referencia curada: **0 estructuras posicionales** en ese set; las 5 con filas
  UniProt tienen identidad 0,27–0,45 y se excluyen. El 46 % de recall inicial
  era artefacto y **no se usa**.
- Única validación posicional válida: `P77539` (smoke test, 7/7 Zn).

Conclusión: LMetalSite funciona, pero el set AlphaFill no es un positivo limpio
ni el control un negativo real. No correr 275 como validación; solo como mapa de
candidatos (evidencia débil).

---

_Última modificación: 2026-11-27._


### Validación posicional limpia (2026-11-27)

`P77539` + 9 `strict` negativos (todos identidad posicional), 10 secuencias en
202 s:

- `P77539`: **7/7** Zn curados, precisión 87,5 %, enriquecimiento 44,8×.
- Negativos: 2/9 estructuras con sitio; 4/64 pockets.
- Pockets metal 20,0 % vs control 6,2 % (p=0,32, n=1 positivo).

Es el test válido; el de 57 no lo era por falta de identidad posicional.

---

_Última modificación: 2026-11-27._


### Corrida completa de LMetalSite (2026-11-28)

1.900 secuencias nuevas en 20 chunks (100 cada uno), 14 h, prioridad baja
(`nice 19`, 2 hilos, tope 150 %). Total: **2.187 secuencias**, merge en
`data/sigma/structures/lmetalsite_all_predictions.csv`.

- **1.326/12.371 pockets (10,72 %)** con ≥1 residuo predicho.
- Por ion: Zn 958, Mn 994, Ca 515, Mg 456.
- Multievidencia: `metal_weak` 1.438 (BioMetAll 182 ∪ LMetalSite 1.326).
- Candidatos: 1.326; **high 129** (el mismo subset catalítico/alostérico),
  medium 469, low 728.

---

_Última modificación: 2026-11-27._
