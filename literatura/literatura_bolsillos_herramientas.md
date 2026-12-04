# Herramientas y servicios para caracterización de pockets

> Subagente **B (herramientas especializadas)**. Fecha: 2026-11-27.
> Contrato: `literatura/literatura_bolsillos_coordinacion.md` §2–§3.2.
> Entrega: este documento + `data/sigma/literature/tools.tsv` (48 filas, esquema §3.2).
>
> **Frontera:** aquí solo hay `TOOL:<slug>`. Las bases de datos (`DB:*`) son del
> otro subagente; cuando una herramienta se calibra o valida con una DB, el TSV
> lleva `db: DB:<slug>` en `notes`. No se cataloga ninguna DB como herramienta.

---

## 0. Resumen ejecutivo

| métrica | valor |
|---|---:|
| Herramientas catalogadas | **48** |
| De ellas, metales (prioridad) | **18** |
| `available` (URL responde) | 34 |
| `dead` (404 / DNS muerto / retirado) | 10 |
| `unknown` (nombre no resoluble) | 4 |
| `usable_now` | 5 (todas ya cubiertas por el proyecto) |
| `needs_install` | 10 |
| `needs_api` | 16 (web viva pero sin API ⇒ envío manual) |
| `not_usable` | 17 |

Lectura en una línea: **el campo de metales está vivo, pero casi todo es
web-only.** De los 18 recursos de metales, 13 responden, 4 están muertos y 1 no
es resoluble; y de esos 13 solo **tres** permiten predecir sitios en 275
estructuras sin enviar 275 formularios: **LMetalSite**, **AllMetal3D** y
**BioMetAll**. Todo lo demás (MIB2, IonCom, COACH) es un formulario con cola,
por bueno que sea el método.

---

## 1. Metales (prioridad del encargo)

### 1.1 Vivos y con batch real

| id | acceso | ¿residuo? | licencia | qué cuesta usarlo |
|---|---|---|---|---|
| `TOOL:lmetalsite` | local (Python) + web | sí | CC BY-NC-ND 4.0 (no comercial, sin derivados) | ProtT5-XL (~11,3 GB fp32) + torch; 20 min CPU / 2 min GPU por 500 secuencias |
| `TOOL:allmetal3d` | pip + ChimeraX + HF | sí | MIT | Python 3.10 + torch 1.12 fijado; GPU recomendable (1–5 s/estructura) |
| `TOOL:biometall` | local (pip, PyPI 1.0) | sí | LGPL-3.0 (metadata PyPI dice BSD-3: verificar) | segundos por estructura, sin dependencias pesadas |

Detalle:

- **LMetalSite** (`TOOL:lmetalsite`) — predictor *sequence-based* con ProtT5 y
  multi-task; supera a métodos structure-based en su propio benchmark
  (Yuan et al., *Brief Bioinform* 2022, `10.1093/bib/bbac444`). Los datos y el
  checkpoint publicados en el repo cubren **Ca²⁺, Mg²⁺, Mn²⁺ y Zn²⁺**, que son
  justamente los cuatro iones más frecuentes en proteínas bacterianas (el
  servidor web puede cubrir un panel mayor). Es el único que da **tipo de metal
  + residuo** en lote y en minutos. No da coordenadas 3D del ion.
  Repo: <https://github.com/biomed-AI/LMetalSite>.
- **AllMetal3D** (`TOOL:allmetal3d`) — 3DCNN sobre entorno voxelizado; localiza
  el ion, clasifica identidad y geometría de coordinación. Es el sucesor
  mantenido de Metal3D (`TOOL:metal3d`, entrenado solo en Zn²⁺, sin repo ni
  PyPI propio). PyPI `allmetal3d 0.7.3`, MIT, torch 1.12, CUDA/ROCm.
  Docs: <https://lcbc-epfl.github.io/allmetal3d>. **Devuelve coordenadas**, lo
  que permite mapear el sitio a los pockets P2Rank por Jaccard de residuos.
- **BioMetAll** (`TOOL:biometall`) — no es ML: detecta sitios por
  preorganización del backbone, sin metal y sin entrenamiento. Funciona en apo y
  en modelos AF2, admite fijar motivo (`HIS,HIS,ASP/GLU`), mínimo de residuos y
  **restringir el escaneo a una región** (se le puede pasar el pocket P2Rank).
  Sánchez-Aparicio et al., *JCIM* 2021, `10.1021/acs.jcim.0c00827`.
  Es el suelo geométrico: cero instalación pesada, cero GPU.

### 1.2 Vivos pero web-only (sirven para validar, no para 275)

| id | URL | HTTP | por qué no en lote |
|---|---|---|---|
| `TOOL:mib2` | <https://combio.life.nctu.edu.tw/MIB2/> | 200 | formulario, 1 job/estructura, email obligatorio, registra IP |
| `TOOL:ioncom` | <https://zhanggroup.org/IonCom/> | 200 | cola I-TASSER, horas, sin API ni descarga local |
| `TOOL:coach` | <https://zhanggroup.org/COACH/> | 200 | meta-server con cola; incluye el módulo de metales de IonCom |
| `TOOL:cofactor` | <https://zhanggroup.org/COFACTOR/> | 200 | EC/GO + ligando; no separa ion metálico de otro cofactor |
| `TOOL:metalizer` | zbh (vía Proteins.Plus) | 200 | caracteriza metales **ya presentes**, no predice |

Notas que importan:

- **MIB2**: 18 iones (Zn²⁺, Fe²⁺/³⁺, Mn²⁺, Mg²⁺, Ca²⁺, Cu⁺/²⁺, Ni²⁺, Co²⁺,
  Cd²⁺, Hg²⁺, Ba²⁺, Pb²⁺, Pt²⁺, Au⁺, Sm³⁺, Sr²⁺); acepta PDB ID, upload,
  UniProt, AlphaFold ID o FASTA; modela el sitio por homólogos contra plantillas
  de la PDB (`db: DB:metalpdb`). Hay **dos hosts con la misma página**
  (`bioinfo.cmu.edu.tw/MIB2/` y `combio.life.nctu.edu.tw/MIB2/`, md5 idéntico):
  el canónico es el de NYCU `combio.life.nctu.edu.tw`; el viejo de CMU sigue
  respondiendo por GET aunque devuelve 404 a `HEAD` (comprobar con GET, no con
  `curl -I`). Es el mejor contraste independiente para una submuestra.
- **IonCom** es el único Zhang que es *ligand-specific* de verdad (incluye
  iones y radicales ácidos) y devuelve score por tipo de ion; COACH lo envuelve
  en consenso.
- **METALizer** no es un predictor: es un caracterizador de geometría de
  coordinación. Vale para anotar las estructuras **holo** del set de 275.

### 1.3 Muertos, retirados o no resolubles

| id | nombre | HTTP | estado real |
|---|---|---|---|
| `TOOL:ched` | CHED | 000 | DNS sin resolver; servidor retirado, sin código |
| `TOOL:metaldetector` | MetalDetector | 404 | ruta `v2.0` inexistente; bio.tools aún la lista |
| `TOOL:mecom` | MeCOM | 000 | `ddtmlab.org` caído (arrastra MeLAD y MeDBA) |
| `TOOL:gassmetal` | GASS-Metal | 000 | DNS sin resolver; sin repo |
| *(no es TOOL)* | MetalMine / MetallMine | — | **es una DB** de sitios metálicos de la PDB ⇒ `DB:metalmine` (otro subagente); no se cataloga aquí |

### 1.4 Nombres fantasma (registrados como hueco, no como hallazgo)

- **`TOOL:meco` "Metal COfactor"** — no se pudo resolver el 2026-11-27 a ningún
  repo, PyPI ni servidor. El paquete PyPI `meco` es un compresor multiobjetivo,
  sin relación. Candidatos a confusión: `TOOL:mecom` (caído) y MeLAD (caído).
- **`TOOL:metalminer` "MetalMiner"** — el único localizable es un workflow de
  minería de entornos de coordinación en la **Cambridge Structural Database**
  (chemrxiv 2025; <https://github.com/harinduRM/Metalminer>, MIT): **no trabaja
  con proteínas**. El recurso proteico homónimo es una **base de datos**
  (MetalMine, sitios metálicos de la PDB) ⇒ `db: DB:metalmine`, del otro
  subagente. Se cataloga el workflow con `relevance=low` para dejar constancia
  de la ambigüedad, no porque sirva al proyecto.
- **`TOOL:metaltrans` "MetalTrans"** — existe y está vivo (MIT), pero **no
  predice sitios**: puntúa patogenicidad de mutaciones *en* sitios ya conocidos
  (`10.1021/acs.jcim.4c00739`). `relevance=low`.
- **Master-of-metals** (`TOOL:master-of-metals`, Apache-2.0) — script de
  investigación sin pesos: exige descargar el trainingset de MetalPDB y
  reentrenar. `needs_install`, `relevance=low`.

---

## 2. Alostería

| id | nombre | acceso | HTTP | estado | qué añade |
|---|---|---|---|---|---|
| `TOOL:allopred` | AlloPred (port local) | local | 200 | `usable_now` | **ya cubierto**: 275/275, 3.798 pockets |
| `TOOL:passer` | PASSer | API | 200 | `usable_now` | **ya cubierto**: 275/275, 5.570 pockets |
| `TOOL:allosite` | AlloSite / AlloSitePro 2.0 | web | 200 | `needs_api` | **ya cubierto**: ExtJS sin API, no ejecutado |
| `TOOL:allosigma` | AlloSigMA 2 | web | 200 | `needs_api` | comunicación alostérica **por residuo** + efecto de mutaciones |
| `TOOL:allomaps` | AlloMAPS 2 | web | 200 | `not_usable` | mapas precalculados; **es DB** (`db: DB:allomaps`) |
| `TOOL:allofinder` | AlloFinder | web | 200 | `needs_api` | bolsillo + virtual screening de moduladores |
| `TOOL:spacer` | SPACER (citado como "SPACeball") | — | 000 | `not_usable` | servidor caído |

- **Lo único realmente nuevo aquí es AlloSigMA 2.** PASSer y AlloPred dan un
  *prior por pocket* (¿es alostérico?), pero ninguno dice **qué residuos
  transmiten la señal**. AlloSigMA hace exactamente eso: se le define el sitio
  efector (un HETATM o un conjunto de residuos) y devuelve señal alostérica por
  residuo y efecto de mutaciones, con modelo sequence-dependent (JCP 2023). Es
  el complemento natural del consenso PASSer × AlloPred ya calculado, pero es
  1 envío por estructura: aplicable a las 33–39 estructuras del subconjunto
  interesante, no a las 275.
- **AlloMAPS no es una herramienta para nuestras estructuras**: solo sirve
  mapas precalculados (PDB/PDBselect/Pfam/proteomas AFDB/GPCRs). Si alguna de
  las 275 está en AFDB, se puede consultar; si no, no hay forma de subirla.
- **"SPACeball" no existe.** El recurso real es **SPACER** y su servidor
  (`allostery.bii.a-star.edu.sg`) no resuelve DNS. Su linaje sobrevive solo como
  motor de AlloMAPS. Conviene corregir el nombre en el encargo.

---

## 3. Detección y druggability

| id | nombre | acceso | HTTP | estado | nota |
|---|---|---|---|---|---|
| `TOOL:p2rank` | P2Rank | local | 200 | `usable_now` | **ya cubierto**: 12.371 pockets / 2.187 estructuras |
| `TOOL:fpocket` | fpocket | local | 200 | `usable_now` | **ya cubierto**: instalado + adaptador |
| `TOOL:proteinsplus` | Proteins.Plus (ZBH) | API/REST | 200 | `needs_api` | **un solo endpoint REST** para DoGSiteScorer, METALizer, PoseView… |
| `TOOL:dogsitescorer` | DoGSiteScorer / DoGSite3 | web | 200 | `needs_api` | druggability sin licencia comercial; servidor viejo muerto |
| `TOOL:pockdrug` | PockDrug-Server | web | 200 | `needs_api` | druggability de un pocket **definido por el usuario** |
| `TOOL:castp` | CASTp 3.0 / CASTpFold | web | 200 | `needs_api` | área/volumen/residuos por alpha-shape |
| `TOOL:ghecom` | GHECOM | web + fuente | 200 | `needs_api` | morfología multi-escala; redundante |
| `TOOL:ftmap` | FTMap / FTMap+ | web | 200 | `needs_api` | hot spots; cola de horas-días ⇒ solo para 5–10 casos |
| `TOOL:sitemap` | SiteMap (Schrödinger) | binario | 200 | `not_usable` | **comercial**; la versión web gratuita ya no existe |
| `TOOL:metapocket` | MetaPocket 2.0 | — | 404 | `not_usable` | retirado |
| `TOOL:pocketfinder` | PocketFinder | — | 000 | `not_usable` | Leeds retirado |
| `TOOL:pocketdepth` | PocketDepth | — | 000 | `not_usable` | host muerto; la profundidad ya la da fpocket |
| `TOOL:mdpocket` | MDpocket | — | 200/404 | `not_usable` | solo ficha bio.tools; binario histórico 404; requiere MD |

- El par **`TOOL:proteinsplus` + `TOOL:pockdrug`** es la vía realista para añadir
  druggability por pocket sin licencia comercial: ambos aceptan el pocket como
  input, así que encajan con los `pocket_residues` de P2Rank.
- **`TOOL:sitemap`** se cataloga solo para justificar por qué NO se usa (es la
  referencia que citan los papers, pero es de pago).
- Ninguno de estos detectores aporta **especificidad de metal**: son geometría
  o hidrofobicidad. Para metales hay que ir a §1.

---

## 4. Comparación y conservación

| id | nombre | acceso | HTTP | estado | nota |
|---|---|---|---|---|---|
| `TOOL:pocketmaster` | PocketMaster | local | 200 | `needs_install` | **ya catalogado, nunca ejecutado**; agrupa/alinea/visualiza pockets |
| `TOOL:probis` | ProBiS (+Fold/+Dock) | web + REST | 200 | `needs_api` | compara superficie local contra la PDB; anuncia REST |
| `TOOL:pocketmatch` | PocketMatch v2.0 | local | 200 | `not_usable` | **ya cubierto**: compila pero hace segfault |
| `TOOL:consurf` | ConSurf | web + código | 200 | `needs_api` | conservación por residuo |

- **PocketMaster** es el candidato más claro de esta sección: el proyecto tiene
  12.371 pockets y ninguna forma de agruparlos por forma. El paper es *Sci Rep*
  2026 (`10.1038/s41598-026-47960-2`) y el repo está activo (push 2026-02) pero
  **sin LICENSE explícita**: revisar antes de redistribuir.
- **PocketMatch** sigue en `not_usable` (segfault con `Sample_pockets`, último
  push 2015). No se declara integrado.
- **ConSurf** es la evidencia que falta para separar un sitio metálico real de
  una cavidad casual: conservación por residuo mapeada a la estructura. Sin API,
  pero el código está en GitHub (`Rostlab/ConSurf`).

---

## 5. Enzimas / catalítico

| id | nombre | acceso | HTTP | estado | nota |
|---|---|---|---|---|---|
| `TOOL:enzymm` | EnzyMM | local | 200 | `usable_now` | **ya cubierto**: 386 pockets catalíticos |
| `TOOL:profunc` | ProFunc | web | 200 | `not_usable` | **retirado**: 200 con "service retired" |
| `TOOL:eficaz` | EFICAz2.5 | — | 000 | `not_usable` | host Georgia Tech caído; predice EC, no residuos |
| `TOOL:enzdp` | EnzDP | — | n/a | `not_usable` | sin servidor ni repo; predice EC a nivel proteína |
| `TOOL:catsite` | CatSite | — | n/a | `not_usable` | nombre no verificable |

- **ProFunc es el caso trampa**: devuelve **HTTP 200** pero el cuerpo dice
  "The service you have requested has been retired". Por eso el TSV anota el 200
  real con `availability=dead` y `status=not_usable`: el código HTTP sola no
  distingue vivo de retirado.
- EFICAz y EnzDP son **anotación EC a nivel de proteína**, no predictores de
  residuos: aunque revivieran, no responden la pregunta de pockets.

---

## 6. Ya cubierto por el proyecto (no es descubrimiento)

Estas ya estaban en `webapp/external_services.py` y/o en
`docs/POCKET_TYPE_LANDSCAPE.md` / `docs/POCKET_ALLOSTERIC.md`. Se listan para
que la fusión del lead no las cuente dos veces:

| id | estado real hoy | dónde estaba |
|---|---|---|
| `TOOL:p2rank` | instalado, ejecutado (12.371 pockets) | `external_services.py`, landscape §“installed” |
| `TOOL:fpocket` | instalado + adaptador, no en scoring | `webapp/fpocket_adapter.py` |
| `TOOL:enzymm` | instalado, ejecutado (386 pockets) | `.venv/bin/enzymm` |
| `TOOL:passer` | ejecutado 275/275 (API) | `docs/POCKET_ALLOSTERIC.md` §3 |
| `TOOL:allopred` | port Python 3, ejecutado 275/275 | `tools/allopred_py3/` |
| `TOOL:allosite` | web 200, sin API, **no ejecutado** | `docs/POCKET_ALLOSTERIC.md` §1 |
| `TOOL:pocketmatch` | compila, segfault, **no integrado** | landscape §“PocketMatch” |
| `TOOL:pocketmaster` | catalogado, **no ejecutado** | landscape §“cataloged” |
| `TOOL:coach` / `TOOL:cofactor` | catalogados, **no invocados** | `external_services.py` |
| `TOOL:profunc` | endpoint EBI **retirado** | `webapp/profunc_adapter.py` |

Lo **nuevo** de este catálogo es: metales (18 filas), AlloSigMA, AlloFinder,
Proteins.Plus/DoGSiteScorer/PockDrug/CASTp/FTMap/GHECOM, ProBiS, ConSurf y los
10 recursos muertos documentados (para no volver a intentarlos).

---

## 7. Top-10

| # | id | por qué entra |
|---|---|---|
| 1 | `TOOL:lmetalsite` | único predictor de metales **residuo-level y batch**; Ca/Mg/Mn/Zn con modelos publicados; 20 min/500 seq |
| 2 | `TOOL:allmetal3d` | mejor structure-based open source; da coordenadas ⇒ mapeable a P2Rank |
| 3 | `TOOL:biometall` | único con **cero fricción** (pip, segundos, funciona en apo/AF2) |
| 4 | `TOOL:mib2` | contraste independiente por plantillas; 18 iones; web-only |
| 5 | `TOOL:ioncom` | predicción ligand-specific con score; web-only, cola |
| 6 | `TOOL:proteinsplus` | una sola API REST para druggability + geometría metálica |
| 7 | `TOOL:metalizer` | anota la geometría de los sitios metálicos ya presentes |
| 8 | `TOOL:pockdrug` | druggability sobre los pockets P2Rank, sin licencia comercial |
| 9 | `TOOL:pocketmaster` | lo único que agruparía los 12.371 pockets por forma |
| 10 | `TOOL:consurf` | conservación por residuo: filtra cavidades casuales |
| — | `TOOL:allosigma` | *mención*: el único que da señal alostérica **por residuo** |

---

## 8. Veredicto: ¿cuál es hoy la mejor herramienta usable para sitios de unión de iones metálicos en 275 estructuras?

**LMetalSite, ejecutado en local (`TOOL:lmetalsite`).**

Razones, en orden de peso:

1. Es el único que da **residuo + tipo de metal** para 275 casos en **~20 min de
   CPU** (o 2 min con GPU) sin enviar un solo formulario.
2. Es *sequence-based*: no depende de que la coordenada del modelo AF2 sea
   buena, que es exactamente el riesgo del set de 275.
3. Está publicado y comparado (`10.1093/bib/bbac444`) y el código es pequeño.

**Qué necesita exactamente:**

| requisito | coste |
|---|---|
| Entorno Python 3.8 + torch 1.7 + transformers 4.17 | ~1 h |
| ProtT5-XL-UniRef50 (~11,3 GB de descarga) | ~30 min según red |
| Revisar la licencia: el repo es **NOASSERTION** (sin licencia declarada) | consulta al autor si se redistribuye; uso local no requiere permiso |
| Mapear predicción de secuencia → residuos de la estructura | el `residue_id` debe resolverse contra la numeración del PDB/AF2 (offset); ~medio día de script |
| Contraste | MIB2 sobre **20–30 estructuras elegidas**, a mano (no 275) |

**Segunda pierna (si hay GPU): `TOOL:allmetal3d`.** Es el único que devuelve
**coordenadas 3D del ion**, que es lo que permite decir "este pocket P2Rank
contiene un sitio metálico" con la misma lógica Jaccard que ya se usó para
PASSer/AlloPred. Coste: 1 día de entorno (torch 1.12 fijado) + GPU.

**Suelo sin coste: `TOOL:biometall`.** Si el entorno GPU no aparece, BioMetAll
en segundos da sitios por preorganización de backbone sobre las 275 estructuras.
No predice el metal ni usa ML, pero es evidencia geométrica real y compatible
con apo/AF2. Con eso ya se puede hacer el cruce pocket × sitio metálico.

**Lo que NO haría:** mandar 275 PDB a MIB2, IonCom o COACH. Son mejores
métodos por caso, pero 275 envíos manuales con cola de horas no es un pipeline;
además rompe la reproducibilidad (resultados atados a la sesión web).

---

## 9. Huecos (3)

1. **Ningún predictor de metales tiene API.** MIB2, IonCom, COACH y COFACTOR
   son formularios con cola; no hay endpoint documentado ni límite publicado.
   Todo lo batch es local (LMetalSite, AllMetal3D, BioMetAll) o no existe.
2. **No hay herramienta que diga "este pocket *es* un sitio metálico".** Todas
   predicen residuos o coordenadas; el mapeo a los pockets P2Rank (Jaccard) hay
   que construirlo, igual que se hizo con PASSer/AlloPred.
3. **Casi todo lo específico de metales está huérfano**: CHED, MetalDetector,
   MeCOM, GASS-Metal muertos; MIB original absorbido por MIB2; "meco",
   "MetalMiner" y "SPACeball" no resolubles. El campo vive en 3–4 proyectos
   mantenidos, no en 10.

---

## 10. Qué necesito del subagente de DBs

| necesito | para qué |
|---|---|
| `DB:metalpdb` (ids y residuos de sitios metálicos) | **verdad de referencia** para calibrar LMetalSite/AllMetal3D/BioMetAll en las 275 |
| `DB:biolip2` | plantillas con las que COACH/COFACTOR predicen; sin ellas no se puede interpretar su salida |
| `DB:mcsa` | línea base catalítica ya usada por EnzyMM; cruzar metal × catalítico |
| `DB:pocketome` | comparar los pockets de las 275 contra pockets holo conocidos |
| `DB:allomaps` | mapas alostéricos precalculados para las estructuras que estén en AFDB |
| `DB:metalmine` | aclarar si el ítem "MetalMiner" del encargo era esta DB (mi hipótesis) |

Formato: basta el `id` `DB:<slug>` + si tiene `pdb`/`uniprot`/`residue` como
join key. Con eso cierro el mapeo predicción ↔ verdad sin duplicar su trabajo.

---

## 11. Siguiente paso recomendado

**Piloto de 2 días, sin GPU, sin tocar el scoring:**

1. **Día 1 (mañana):** instalar `biometall` (pip, 5 min) y correr las 275
   estructuras restringiendo el escaneo a los `pocket_residues` de P2Rank.
   Salida: `pocket_metal_geometric.tsv` (pocket_id, sitio, residuos, geometría).
   Es determinista y no depende de licencias.
2. **Día 1 (tarde):** montar LMetalSite en un venv aparte, bajar ProtT5 y correr
   las 275 secuencias. Salida: `residue_metal_lmetalsite.tsv` (acc, resnum,
   prob, ion).
3. **Día 2:** mapear residuo → pocket P2Rank (Jaccard ≥ 0,30, mismo umbral que
   PASSer/AlloPred), calcular el cruce con `pocket_catalytic_cross.tsv` y
   validar 20–30 casos contra MIB2 a mano + `DB:metalpdb`.
4. **Criterio de parada:** si <10 % de los pockets con metal geométrico tienen
   también predicción ML, el problema es de calibración y no de herramienta: se
   para y se revisa el mapeo antes de añadir AllMetal3D.

Coste total: ~2 días de una persona, 0 € de licencias, ~6 GB de descarga.
AllMetal3D queda como fase 2 **solo si** el piloto muestra señal.

---

## 12. Reproducir la verificación

```bash
# estado HTTP real (sigue redirecciones, no confía en la URL del paper)
curl -sS -o /dev/null -w '%{http_code} %{url_effective} redirs=%{num_redirects}\n' \
     -L -m 20 https://zhanggroup.org/IonCom/

# los que dan 000 son DNS muerto, no "timeout": comprobar con
getent hosts ched.csie.ncku.edu.tw    # sin salida = no resuelve

# licencia y actividad real de un repo (no la del paper)
curl -sS https://api.github.com/repos/lcbc-epfl/allmetal3d \
  | python3 -c 'import sys,json;d=json.load(sys.stdin);print(d["license"],d["pushed_at"])'

# paquete y versión real en PyPI
curl -sS https://pypi.org/pypi/allmetal3d/json \
  | python3 -c 'import sys,json;print(json.load(sys.stdin)["info"]["version"])'
```

Ningún resultado de este documento proviene de ejecutar las herramientas: solo
de comprobar URL, leer documentación, README, licencias y metadatos de repo.

---

## 13. Archivos

```text
literatura/literatura_bolsillos_herramientas.md                  # este documento
data/sigma/literature/tools.tsv           # 48 filas, esquema §3.2 del contrato
```

No se modificó ningún otro archivo del proyecto.


> **Nota de tamaño (2026-11-27):** el blob `pytorch_model.bin` de
> `Rostlab/prot_t5_xl_uniref50` en Hugging Face pesa **11,28 GB**; el README de
> LMetalSite cita 5,3 GB de descarga (comprimido). El disco necesita ~12 GB
> libres para el modelo, no 5,3.

---

_Última modificación: 2026-11-27._
