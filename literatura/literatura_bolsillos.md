# Literatura consolidada: bolsillos, metales y alostería

> **Última modificación:** 2026-11-27
> **Estado:** revisión cerrada (34 bases de datos y 48 herramientas
> verificadas); el piloto de metales sigue en curso con otro agente.
> **Alcance:** qué recursos curados existen para caracterizar bolsillos,
> metales y sitios alostéricos, cuáles están vivos y cuáles no, y qué se puede
> usar sin GPU.
> **Regla:** una URL solo cuenta si responde y si el recurso es el que dice ser;
> los recursos retirados se declaran como retirados, no se citan como válidos.

> **Lead:** agente raíz.
> **Método:** dos subagentes con alcances disjuntos, coordinados por
> `literatura/literatura_bolsillos_coordinacion.md`.
>
> - **A — bases de datos curadas:** 34 DBs verificadas →
>   [`literatura_bolsillos_bases_datos.md`](literatura_bolsillos_bases_datos.md) +
>   `data/sigma/literature/databases.tsv`.
> - **B — herramientas especializadas:** 48 tools verificadas (18 de metales) →
>   [`literatura_bolsillos_herramientas.md`](literatura_bolsillos_herramientas.md) +
>   `data/sigma/literature/tools.tsv`.
>
> **Verificación del lead:** 10 URLs críticas comprobadas con `curl -L`
> (M-CSA, M-CSA API, MetalPDB, BioLiP, ASD, ASBench, MIB2, AllMetal3D,
> LMetalSite, BioMetAll): **10/10 HTTP 200**.

---

## 0. Resumen ejecutivo

1. **El recurso estrella para metales es MetalPDB** (sitios curados con
   geometría, donantes, EC y UniProt; descarga de 40 MB + 32 MB de esferas de
   coordinación). BioLiP3 (85,5 MB, actualizado 2026-11-08) es el complemento a
   nivel de residuo y con subconjunto explícito de iones.
2. **No existe una herramienta que diga "este pocket es sitio metálico".** Hay
   predictores de residuos/iones, pero el mapeo a los pockets P2Rank hay que
   construirlo (Jaccard/overlap), igual que se hizo con EnzyMM y PASSer.
3. **Veredicto metal para 275 estructuras:** el único camino realista sin GPU
   es **BioMetAll** (pip, segundos, funciona en apo/AF2 y admite restringir el
   escaneo al pocket) + **LMetalSite** en local (sequence-based, ProtT5-XL
   ~11,3 GB fp32 en HF (el README cita 5,3 GB comprimido), ~20 min CPU para 500 secuencias). **AllMetal3D** es la fase 2 si hay
   GPU y se quieren coordenadas 3D. MIB2/IonCom/COACH son formularios web con
   cola: sirven para validar 20–30 casos a mano, no para 275.
4. **El campo está más muerto de lo que parece:** 10 herramientas no
   operativas, varias de metales (CHED, MetalDetector, MeCOM, GASS-Metal,
   MetaPocket, PocketFinder, PocketDepth, SPACER, EFICAz, ProFunc) y 5 DBs
   clásicas retiradas (CSA, FireDB, SFLD, IntEnz, PDBsum).
5. **Para alostería**, ASD 2023 (2.422 dianas, 100.320 moduladores) y ASBench
   (235 + 147 sitios) son la única verdad curada disponible, pero son
   **eucariota/farmacológica**: no hay gold alostérico bacteriano. AlloMAPS 2
   cubre AlphaFold DB con mapas precalculados, útil como contraste predicted.
6. **Cobertura real de metales en el proyecto:** **24 de 275** estructuras con
   pocket catalítico tienen un ion metálico en AlphaFill (corrección: el conteo
   inicial de 18 era un error de script; el conjunto verificado por BioMetAll es de
   24), y **0 de las 33** con consenso alostérico. Por eso un predictor de
   metales es útil sobre todo **de novo**, no para confirmar metales ya vistos.
7. **Nada de lo revisado sustituye** a P2Rank/fpocket/EnzyMM/M-CSA/PASSer/
   AlloPred. La revisión añade capas: metales, validación curada y benchmark.

---

## 1. Cobertura actual (no se re-investiga)

| Pieza | Estado | Dónde |
|---|---|---|
| P2Rank | ejecutado: 12.371 pockets / 2.187 estructuras | `pocket_candidates_enriched.tsv` |
| fpocket | instalado; descriptores, no en scoring | `webapp/fpocket_adapter.py` |
| EnzyMM + M-CSA | ejecutado: 386 pockets catalíticos | `pocket_catalytic_cross.tsv` |
| Foldseek | ejecutado (F1) | `docs/FOLDSEEK_LOCAL.md` |
| AlphaFill | ligando a nivel proteína | `docs/POCKET_DICTIONARY.md` |
| PASSer | ejecutado en 275 | `pocket_allosteric_prior.tsv` |
| AlloPred | portado y ejecutado en 275 | `tools/allopred_py3/` |
| Consenso PASSer × AlloPred | ejecutado: 141 top-1, 33 distintos | `allosteric_consensus.tsv` |
| AlloSite / AlloPred web / ProFunc | web-only / 404 / retirado | `webapp/allosteric_adapter.py`, `profunc_adapter.py` |
| COACH/COFACTOR, GraphSite, PocketMaster, PocketMatch | catalogados, no usados | `webapp/external_services.py` |

**Regla:** cualquier recurso de esta revisión que ya aparezca arriba se cita
como "ya cubierto", no como hallazgo.

---

## 2. Metales (prioridad del encargo)

### 2.1 Denominador real en el proyecto

| Conjunto | n | Con metal (AlphaFill) |
|---|---:|---:|
| Estructuras con pocket catalítico | 275 | **18** |
| De ellas, con consenso alostérico distinto | 33 | **0** |
| Entradas metal (puede haber varias por estructura) | — | MG 24 · NA 17 · ZN 8 · MN 4 · NI 3 · CO 3 · CA 2 |

Lectura: la evidencia curada de metales cubre poco; el valor de un predictor
está en **extender** la anotación a las 257 estructuras sin metal observado y en
**tipar** el metal probable (Mg/Mn/Zn/Ca son los más frecuentes en bacterias).

### 2.2 Bases de datos (A)

| DB | Qué aporta | Acceso | Tamaño |
|---|---|---|---|
| **`DB:metalpdb`** | Sitios metálicos curados: geometría, donantes, EC, UniProt | REST `/api` + flat XML.gz | 40,0 MB + 32,2 MB esferas |
| **`DB:biolip`** (BioLiP3) | Sitios de unión a ligando a nivel de residuo; subconjunto de iones | descarga | 85,5 MB |
| **`DB:m-csa`** | Residuos catalíticos curados; ya integrado | API + descarga | 1.003 entradas |
| **`DB:uniprot`** | Features `Metal binding`, `Binding site`, `Active site` | API + descarga | release 2026_04 |
| **`DB:medba`** | Metaloenzimas M-I/M-II/M-III | web | — |
| **`DB:ccd`** | Diccionario químico; separa ion de aditivo (Na, SO4, glicerol) | descarga | — |

Total del piloto de metales: **~160 MB** sin registro ni instalación.

### 2.3 Herramientas (B)

| Tool | Tipo | Residuo-level | Batch | Coste real | Veredicto |
|---|---|---|---|---|---|
| **`TOOL:biometall`** | geométrico (backbone) | sí | sí | pip, segundos/estructura | **suelo sin coste** |
| **`TOOL:lmetalsite`** | secuencia (ProtT5) | sí | sí | ~11,3 GB modelo fp32 + torch; ~20 min CPU/500 seq | **mejor cobertura** |
| **`TOOL:allmetal3d`** | 3DCNN | sí | sí | pip, GPU recomendada | **fase 2** |
| `TOOL:mib2` | web | sí | no | formulario, cola | validación manual |
| `TOOL:ioncom` | web | sí | no | cola I-TASSER | validación manual |
| `TOOL:coach` | web | sí | no | cola | validación manual |
| `TOOL:metalnet` | coevolución | sí | sí | MSA pesada | proteoma, no 275 |
| `TOOL:metaltrans` | mutaciones | sí | — | — | no predice sitios |

**Veredicto:** para 275 estructuras, **BioMetAll + LMetalSite en local**;
AllMetal3D si hay GPU; MIB2/IonCom para una submuestra de contraste.

Requisitos y riesgos:

- **BioMetAll**: licencia dudosa (PyPI dice BSD-3, repo LGPL-3.0; verificar),
  pip, sin dependencias pesadas, admite restringir a los residuos del pocket.
- **LMetalSite**: repo con licencia CC BY-NC-ND 4.0 (no comercial, sin derivados) → **no redistribuir**; uso interno no comercial; torch 1.7 + Python 3.8; ProtT5-XL ~11,3 GB fp32; cubre Ca/Mg/Mn/Zn;
  requiere mapear `resnum` secuencia→estructura.
- **AllMetal3D**: MIT (código) y CC-BY-4.0 (pesos); torch 1.12; devuelve
  coordenadas 3D → mapeo directo a P2Rank.

---

## 3. Alostería (más allá de PASSer/AlloPred)

| Recurso | Qué aporta | Límite |
|---|---|---|
| **`DB:asd`** (ASD 2023) | 2.422 dianas, 100.320 moduladores, 66.589 sitios potenciales | eucariota/farmacológica; a nivel proteína-modulador |
| **`DB:asbench`** | 235 sitios únicos + 147 diversos | benchmark pequeño, eucariota |
| **`DB:allomaps`** | Mapas alostéricos precalculados sobre AlphaFold DB | *predicted*, no curado |
| `TOOL:allosigma` | Análisis de señal alostérica por estructura | requiere instalación; no es un prior por pocket |

**Uso realista:** ASBench/ASD sirven para **validar** el consenso actual
(PASSer/AlloPred) en las pocas proteínas eucariotas homólogas; no hay gold
bacteriano. AlloMAPS puede contrastar structures que estén en AFDB.

---

## 4. Catálisis (más allá de M-CSA)

- **Vivas:** `DB:m-csa` (ya usada), `DB:brenda` (función/EC, no residuo),
  `DB:merops` (peptidasas), `DB:cazy` (carbohidrato-activas), `DB:explorenz`
  (EC).
- **Muertas:** `DB:csa` (retirada, absorbida por M-CSA), `DB:firedb` (503),
  `DB:sfld` (401), `DB:intenz`.
- **Herramientas:** EnzyMM ya cubierta; ProFunc/EFICAz retiradas. No hay un
  sustituto local claro de M-CSA para residuos catalíticos.

---

## 5. Pockets, ligandos y druggability

- **`DB:biolip`** es la mejor fuente residuo-level para ligando/ion;
  `DB:pocketome` está en mantenimiento; `DB:probis` sigue vivo (HTTP).
- **`DB:pdbbind`** (registro) y `DB:bindingdb` (3,25 M medidas, dump 567 MB)
  son de afinidad a nivel de complejo, no de residuo de pocket.
- **Druggability:** DoGSiteScorer, FTMap/FTMap+ y PockDrug vivos (requieren web/API);
  SiteMap no usable por licencia. Sirven para priorizar, no para función.
- **Comparación:** PocketMaster (instalable) y ProBiS (web/API) vivos;
  PocketMatch está `not_usable` (el binario falla, ver `external_services`).

---

## 6. Muertos y trampas de verificación

1. **HTTP 200 no significa vivo:** CSA, PDBsum y el viejo endpoint M-CSA
   devuelven 200 con "service retired"; Pocketome 200 con "Under Maintenance".
2. **HEAD 404 con GET 200:** AlphaFill, PDB-REDO, MIB2 (host antiguo).
3. **TLS roto o solo HTTP:** MeDBA, Pocketome, ProBiS.
4. **Nombres fantasma:** "AlloDB" es alias de ASD (el otro `allodb` es un
   paquete R de biomasa); "meco", "SPACeball", "CatSite" no resolubles;
   "MetalMiner" es un workflow de entornos de coordinación, no una DB de sitios.
5. **10 herramientas muertas, varias de metales** (CHED, MetalDetector, MeCOM,
   GASS-Metal, MetaPocket, PocketFinder, PocketDepth, SPACER, EFICAz, ProFunc).

---

## 7. Huecos

| Hueco | Consecuencia |
|---|---|
| No hay DB de sitios metálicos con granularidad **pocket** ni foco bacteriano | el mapeo residuo→pocket hay que construirlo |
| No hay **gold alostérico bacteriano** | el consenso PASSer/AlloPred no tiene verdad contra la que calibrar |
| No hay DB curada de **interfaces** (PISA calcula; PDBsum murió) | la interfaz queda fuera de esta ronda |
| No hay **afinidades bacterianas** (PDBbind/BindingDB sesgadas a humano) | el prior no se puede volver ΔΔG |
| Ningún predictor de metales tiene API | todo batch es local o manual |

---

## 8. Piloto propuesto: sitios de unión metálica (2 días, sin GPU)

### Fase 0 — verdad de referencia (0,5 día, sin instalar)

1. Descargar **CCD** (lista de iones), **MetalPDB** flat + esferas y
   **BioLiP** filtrado por metales; consultar **UniProt** `Metal binding` de
   las 275 accesiones.
2. Normalizar a `(accession, pdb, chain, resnum, ion, source)`.
3. Join con `pocket_catalytic_cross.tsv` por `(accession, (chain,resnum))` y
   escribir `data/sigma/structures/pocket_metal_reference.tsv`.
4. Control de numeración: ya validado (100 % de residuos de pockets existen en
   el PDB local; 0 discrepancias de nombre en 1.061 solapamientos).

### Fase 1 — BioMetAll sobre pockets P2Rank (0,5 día, pip)

1. Instalar BioMetAll en venv aislado (no en el del proyecto).
2. Correr sobre **24 estructuras con metal** + **33 controles** (el conjunto de
   consenso), restringido a los residuos de cada pocket P2Rank.
3. Salida por pocket: `biometall_site`, `motif`, `n_residues`, `score`.
4. **Go/no-go:** recuperar el sitio metálico conocido en ≥12/18. Si no, parar y
   no gastar en LMetalSite.

### Fase 2 — LMetalSite sobre las 275 secuencias (1 día, install pesado)

1. Venv Python 3.8 + torch 1.7 + ProtT5-XL (~11,3 GB fp32).
2. Predecir residuos para Ca/Mg/Mn/Zn; mapear `resnum` secuencia→estructura
   (los AFDB son full-length desde 1; validar con la secuencia del PDB).
3. Salida: `lmetalsite_residues.tsv` (accession, resnum, ion, prob).

### Fase 3 — cruce y validación (0,5 día)

1. Cruzar residuos predichos con pockets P2Rank (overlap/Jaccard).
2. Escribir `pocket_metal_cross.tsv` con `metal_candidate`, `ion`,
   `evidence`, `source` (BioMetAll/LMetalSite/MetalPDB/BioLiP).
3. Validar 20–30 casos a mano con **MIB2** (formulario) y con MetalPDB.
4. Añadir columna `metal` a la pestaña Pockets y doc
   `docs/POCKET_METAL_CROSS.md`.

### Entregables y criterio de éxito

```text
data/sigma/structures/pocket_metal_reference.tsv   # Fase 0
data/sigma/structures/pocket_metal_cross.tsv       # Fase 3
data/sigma/structures/lmetalsite_residues.tsv      # Fase 2
docs/POCKET_METAL_CROSS.md                         # método y límites
tests/test_pocket_metal_cross.py                   # parser + join
```

Éxito: ≥12/18 metales conocidos recuperados por BioMetAll; ≥70 % de acuerdo
con MIB2 en 20–30 casos; el resto se reporta como `unknown`, no como negativo.

---

## 9. Priorización (impacto / esfuerzo)

| Acción | Impacto | Esfuerzo | Decisión |
|---|---|---|---|
| Fase 0 MetalPDB + BioLiP + UniProt | alto | bajo | **hacer ya** |
| BioMetAll en 18+30 | alto | bajo | **hacer ya** |
| LMetalSite en 275 | alto | medio (~11,3 GB) | **hacer si Fase 1 pasa** |
| AllMetal3D | medio | alto (GPU) | fase 2 |
| ASD/ASBench como validación | medio | bajo | hacer en paralelo |
| AlloMAPS | medio | bajo | solo si hay AFDB |
| PDBbind/BindingDB | bajo | alto (registro) | no ahora |
| Interface (PISA) | medio | medio | siguiente ronda |

---

## 10. IDs reconciliados y límites

- **`DB:biolip`** es el id canónico; BioLiP2/BioLiP3 son versiones. En notas de
  B aparece `DB:biolip2`: se acepta como alias.
- **`DB:allomaps`** es una DB; `TOOL:allomaps` es un duplicado de referencia con
  `not_usable`. No se cuenta como herramienta en las cifras.
- **`TOOL:metalminer`** es un workflow de entornos de coordinación
  (`github.com/harinduRM/Metalminer`), **no** una DB de sitios metálicos.
  `DB:metalmine` no existe; queda como nombre no resuelto.
- **`DB:m-csa`** ya está integrado; se mantiene como referencia, no como nuevo.
- Las cifras de disponibilidad son del 2026-11-27 y cambian: los estados
  `web_only`/`dead` deben re-verificarse antes de un piloto.

---

## 11. Referencias principales

- MetalPDB: <https://metalpdb.cerm.unifi.it/> · BioLiP: <https://zhanggroup.org/BioLiP/>
- M-CSA: <https://www.ebi.ac.uk/thornton-srv/m-csa/>
- ASD: <https://mdl.shsmu.edu.cn/ASD2019/module/mainpage/mainpage.jsp> · ASBench: <http://mdl.shsmu.edu.cn/asbench/>
- BioMetAll: <https://github.com/insilichem/biometall> (Sánchez-Aparicio et al., *JCIM* 2021, DOI 10.1021/acs.jcim.0c00827)
- LMetalSite: <https://github.com/biomed-AI/LMetalSite> (Yuan et al., *Brief Bioinform* 2022, DOI 10.1093/bib/bbac444)
- AllMetal3D: <https://github.com/lcbc-epfl/allmetal3d> · MIB2: <https://combio.life.nctu.edu.tw/MIB2/>
- Catálogos completos: [`literatura_bolsillos_bases_datos.md`](literatura_bolsillos_bases_datos.md) y
  [`literatura_bolsillos_herramientas.md`](literatura_bolsillos_herramientas.md).
