# Bases de datos curadas para caracterizar pockets

> **Fecha:** 2026-11-27. Subagente `curated-dbs` (unidad `DB:<slug>`).
> **Alcance:** catálogo de datos y anotaciones curadas (catálisis, alostería,
> metales, ligandos, interfaz, estructura). **No** evalúa ni instala software.
> **Entregables:** este documento + `data/sigma/literature/databases.tsv`
> (34 filas, 15 columnas, esquema §3.1 de `literatura/literatura_bolsillos_coordinacion.md`).
>
> **Regla de lectura:** el TSV es la fuente autoritativa; aquí se explica qué
> aporta cada DB, qué no aporta y qué se puede descargar sin fricción.

---

## 0. Resumen y método

### 0.1 Qué hay

| Métrica | Valor |
|---|---:|
| DBs catalogadas | **34** |
| `status=available` | 26 |
| `status=restricted` | 2 (`DB:pocketome`, `DB:pdbbind`) |
| `status=dead` | 5 (`DB:csa`, `DB:firedb`, `DB:sfld`, `DB:intenz`, `DB:pdbsum`) |
| `status=unknown` | 1 (`DB:esther`, 404 en la ruta histórica) |
| `relevance=high` | 12 |
| `relevance=medium` | 13 |
| `relevance=low` | 9 |

### 0.2 Cómo se verificó

- `curl -sS -I -L -m 20/30` sobre **todas** las URLs; cuando `HEAD` no es
  fiable (SPA/JS) se hizo `GET` y se inspeccionó el cuerpo.
- Se descargó el texto de las páginas de inicio, `about`, `download`, `terms`
  y `license` para anotar licencia, última actualización y tamaño.
- Se comprobaron endpoints concretos: `M-CSA /api/entries/` (JSON 1,5 MB),
  `MetalPDB /api?query=pdb:12ca`, descargas de MetalPDB por `Content-Length`,
  `PDBe /api/pdb/entry/summary/1crn`, `files.rcsb.org` y la cabecera
  `x-uniprot-release` de UniProt.
- **No** se descargó ninguna base grande; solo se leyó documentación y
  cabeceras. Los tamaños anotados son `Content-Length` o texto del sitio.

### 0.3 Trampas de verificación encontradas

1. **HTTP 200 no significa vivo.** `DB:csa`, `DB:pdbsum` y el viejo
   `/databases/M-CSA/` devuelven 200 con el texto "The service you have
   requested has been retired". `DB:pocketome` devuelve 200 con "Under
   Maintenance". Por eso el estado se decide por el **cuerpo**, no por el código.
2. **HEAD 404 con GET 200.** `AlphaFill` y `PDB-REDO` son SPAs: `curl -I`
   devuelve 404 y `curl` normal devuelve 200. No dar por muerta una URL por un
   HEAD.
3. **TLS roto o ausente.** `medba.ddtmlab.org` tiene certificado caducado;
   `www.pocketome.org` no coincide con el certificado; `probis.cmm.ki.si` solo
   sirve HTTP (443 rechazado).
4. **Servicios retirados que la literatura sigue citando.** CSA, IntEnz,
   PDBsum, FireDB, SFLD y ESTHER se citan en papers recientes y ya no están
   operativos en la URL histórica.

---

## 1. Top-10 por relevancia para pockets bacterianos

| # | DB | Por qué | Granularidad | Acceso real |
|---:|---|---|---|---|
| 1 | **`DB:metalpdb`** | Único catálogo exhaustivo de sitios metálicos con geometría, donantes, EC y UniProt; descarga de 40 MB | site (MFS) | download + REST + web |
| 2 | **`DB:biolip`** | Sitios de unión a ligando **a nivel de residuo**, con subconjunto explícito de iones metálicos; `BioLiP.txt.gz` 85,5 MB | residue | download |
| 3 | **`DB:m-csa`** | 1.003 entradas curadas, 895 EC, residuos catalíticos + mecanismo; ya integrado vía EnzyMM | residue | API + download |
| 4 | **`DB:uniprot`** | Features `Metal binding`, `Binding site`, `Active site`; eje de joins accesión↔PDB↔residuo | residue | API + download |
| 5 | **`DB:rcsb-pdb`** / **`DB:pdbe`** | Eje PDB del piloto; mmCIF, ligandos, ensamblados; CC0 | complex | API + download |
| 6 | **`DB:asd`** | ASD 2023: 2.422 dianas, 100.320 moduladores, 66.589 sitios potenciales; única DB alostérica amplia | site | web |
| 7 | **`DB:asbench`** | 235 sitios alostéricos únicos + 147 diversos; benchmark pequeño y directo para validar un prior | site | download |
| 8 | **`DB:medba`** | Metaloenzimas curadas M-I/M-II/M-III con sitios, ligandos y farmacóforos | protein/site | web |
| 9 | **`DB:pdbe-pisa`** | Única fuente práctica de interfaces/ensamblados con energía; calculada, no curada | complex | web |
| 10 | **`DB:ccd`** | Diccionario químico del PDB; imprescindible para separar ion metálico de aditivo (Na, SO4, glicerol) | ligand | download |

**Fuera del top-10 pero decisivas si se quiere afinidad:** `DB:pdbbind`
(restricted, registro) y `DB:bindingdb` (3,25 M medidas, dump 567 MB). Ambas son
**a nivel de complejo/afinidad**, no de residuo de pocket.

---

## 2. Metales (sección prioritaria)

### 2.1 `DB:metalpdb` — MetalPDB

- **URL:** <https://metalpdb.cerm.unifi.it/> · HTTP **200**.
- **Qué es:** sitios metálicos de proteínas y ácidos nucleicos representados
  como *Minimal Functional Sites* (MFS): entorno local del metal,
  independiente de la estructura que lo contiene. Los MFS se agrupan en
  equivalentes/equiestructurales.
- **Cobertura observada (página de estadísticas):** Mg 186.717 sitios;
  Zn 54.759; Ca 39.686; Fe 33.628; Na 29.761; Mn 13.245; K 11.464; Ni 4.346;
  Cu 5.980; Co 3.916. Decenas de miles de estructuras PDB.
- **Acceso:**
  - **Descarga directa, sin registro:** `flat_db_file.xml.gz` **40,0 MB** y
    `coordination_sphere.tar.gz` **32,2 MB** (tamaños por `Content-Length`).
  - **REST:** `https://metalpdb.cerm.unifi.it/api?query=pdb:12ca` y
    `.../api?query=uniprot:P00918`, con `&columns=pfam,uniprot,ec_number,metal,ligands,donors`.
  - Búsqueda por PDB, UniProt, EC, organismo, metal y secuencia.
- **Campos clave:** `site_id`, `pdb`, `uniprot`, `metal`, `donors`
  (residuo+cadena+número), `geometry`, `ec`, `pfam`, `physiological_relevance`,
  `function`.
- **Licencia:** **unknown**. El sitio no publica licencia; el paper
  (Putignano et al., NAR 46:D459, 2018) es CC BY-NC. **Advertencia:** no
  redistribuir el flat file sin permiso; para uso interno de análisis no hay
  restricción declarada.
- **Límites:** no expone "pocket" ni coordenadas de cavidad; expone el sitio
  metálico. El ensamblado MFS↔pocket hay que hacerlo por residuos donantes.
  No publica fecha de release: `last_update=unknown` es literal.
- **Herramientas asociadas (de B):** `TOOL:mib`, `TOOL:metal3d`.

### 2.2 `DB:medba` — MeDBA

- **URL:** <https://medba.ddtmlab.org/> · HTTP 200 **con TLS caducado**
  (hay que usar `-k` o aceptar la excepción; `http://` redirige a `https://`).
- **Qué es:** banco de metaloenzimas con clasificación curada **M-I** (metal en
  el sitio activo, unido fuerte), **M-II** (en catálisis, unido débil) y
  **M-III** (importante para la actividad, fuera del sitio activo), más
  estructura, modos de unión, ligandos, fármacos y farmacóforos.
- **Cita:** Yu et al., *NAR* 51:D593–D602 (2023), doi:10.1093/nar/gkac860.
- **Acceso:** web; sin API ni descarga masiva verificada. `restricted` de facto
  para automatización (habría que scrapear o pedir datos).
- **Encaje:** complementa a MetalPDB en la parte **funcional/farmacológica**
  (qué metaloenzimas son dianas, qué ligandos se les conocen), no en la parte
  geométrica.

### 2.3 `DB:biolip` — subconjunto de metales

BioLiP tiene una vista "Browse all metal ions" y el campo de tipo de ligando
distingue iones metálicos de ligandos orgánicos. Es la vía más directa para
obtener **residuos de unión a metal a nivel de sitio** sin pasar por la API de
MetalPDB. Ver §5.1 para el detalle de descarga y licencia.

### 2.4 Qué **no** existe (o no se encontró vivo)

| Nombre | Estado | Conclusión |
|---|---|---|
| "Metal Ion-Binding site Database" (MIB) | **No es una DB**: MIB es un predictor/servidor con su propio set de entrenamiento | Referenciar como `TOOL:mib`; no catalogar |
| IonCom | Herramienta/servidor | `TOOL:ioncom` |
| Metal3D | Herramienta | `TOOL:metal3d` |
| "MIB database" | No localizada con URL propia | El activo curado equivalente es MetalPDB |

---

## 3. Alostería

### 3.1 `DB:asd` — AlloSteric Database

- **URL:** <https://mdl.shsmu.edu.cn/ASD2019/module/mainpage/mainpage.jsp> ·
  HTTP **200**.
- **Cobertura (portada, "ASD 2023"):** 2.422 dianas alostéricas, 100.320
  moduladores, 109.050 interacciones, 66.589 sitios potenciales, 748
  regulaciones PPI, registros hit-to-lead.
- **Acceso:** web (JSP). Hay menú **Download**, pero no encontré una API REST
  documentada ni un fichero plano servido sin sesión: tratar como **web** y
  planificar consultas manuales o scraping acotado.
- **Licencia:** unknown (sin ficha de licencia visible).
- **Límites para este proyecto:** ASD es mayoritariamente **eucariota y
  farmacológica** (modulador + diana). No trae etiqueta "este residuo es el
  sitio alostérico de esta cavidad P2Rank". El cruce con pockets bacterianos
  exige mapear sitio→PDB→residuos→pocket y aceptar cobertura baja.

### 3.2 `DB:asbench` — benchmark

- **URL:** <http://mdl.shsmu.edu.cn/asbench/> · HTTP **200**.
- **Contenido:** *Core set* con **235** sitios alostéricos únicos y
  *Core-Diversity* con **147** sitios estructuralmente diversos; descarga por
  menú Download.
- **Cita:** Huang et al., *Bioinformatics* 31:2598–2600 (2015).
- **Uso:** es el gold estándar pequeño para medir si un prior alostérico
  (PASSer/AlloPred) acierta. 235 sitios se revisan a mano.
- **Límites:** 2015, sin actualizar; sesgo a proteínas con modulador conocido.

### 3.3 `DB:allomaps` — AlloMAPS 2

- **URL:** <http://allomaps.bii.a-star.edu.sg/> · HTTP **200**.
- **Contenido:** mapas de señalización alostérica (ASM) y de sondeo por
  mutación (APM) sobre **AlphaFold DB** y dominios Pfam; incluye proteomas de
  *E. coli*, *S. aureus*, *P. aeruginosa*, *M. tuberculosis*, entre otros.
- **Evidencia:** `predicted` (calculada sobre estructuras predichas).
- **Encaje:** no es un catálogo de sitios curados; es un prior de acoplamiento
  residuo-residuo. Útil como *feature*, no como etiqueta.

### 3.4 "AlloStericDB / AlloDB": no existe como tal

Buscado explícitamente. Resultados:

- **ASD** es la "AlloSteric Database"; el alias `AlloDB` no tiene URL ni paper
  propio.
- El único "allodb" encontrado es un **paquete R de biomasa forestal**
  (ropensci/allodb), sin relación.
- **Conclusión:** no se crea `DB:allodb`. Si el lead ve el nombre en algún
  prompt, es un alias de `DB:asd` y debe anotarse como `alias:` en `notes`,
  no como fila nueva.

### 3.5 Ya cubierto (no re-presentar como hallazgo)

PASSer y AlloPred ya se ejecutaron sobre 275 estructuras; AlloSite está
catalogado sin API. Ver `docs/POCKET_ALLOSTERIC.md`. Este catálogo solo añade
las **DBs** que permitirían calibrar esos priors (`DB:asd`, `DB:asbench`,
`DB:allomaps`).

---

## 4. Catálisis y enzimas

| DB | Estado | Aporta | Límite |
|---|---|---|---|
| `DB:m-csa` | available, CC BY 4.0 | residuos catalíticos + mecanismo detallado, EC, CATH | 1.003 entradas; cobertura de familias incompleta; ya usado vía EnzyMM |
| `DB:csa` | **dead** | CSA histórico | URL retirada; absorbido por M-CSA |
| `DB:firedb` | **dead** (503) | residuos funcionales mapeados | sin espejo |
| `DB:sfld` | **dead** (401 en /archive/) | superfamilias estructura-función | congelado |
| `DB:brenda` | available, CC BY 4.0 | cinética (Km, kcat), sustratos, inhibidores, organismos | no residuos; descarga 71,6 MB con aceptación de licencia |
| `DB:merops` | available, EBI terms | familias/clanes de peptidasas y residuos de sitio activo | solo peptidasas |
| `DB:cazy` | available, licencia unknown | familias CAZy con EC y estructura | licencia comercial aparte |
| `DB:esther` | **unknown** (404) | α/β-hidrolasas, 175 subfamilias | host histórico caído |
| `DB:explorenz` | available | lista EC oficial IUBMB | sin UniProt/PDB |
| `DB:intenz` | **dead** (404) | EC | retirada |

**Decisión de no duplicar:** `Mechanism` y `CSA` son las dos mitades de M-CSA
("Mechanism and Catalytic Site Atlas"). Por eso hay **una** fila `DB:m-csa`
(granularidad `residue`, con `mechanism_step` en `key_fields`) y **no** una
`DB:mechanism` separada. `DB:csa` sí se conserva como `dead` para trazabilidad
de citas antiguas.

**Nota bacteriana:** M-CSA incluye enzimas bacterianas (p. ej. el ejemplo de
portada, glutamate racemase de *Aquifex pyrophilus*, P56868/1b73), pero su
cobertura está sesgada a familias con mecanismo resuelto. En el proyecto,
314 de 2.436 estructuras tienen hit de plantilla
(`docs/POCKET_CATALYTIC_CROSS.md`); eso mide la cobertura real, no M-CSA.

---

## 5. Ligandos y pockets

### 5.1 `DB:biolip` — BioLiP (BioLiP3)

- **URL:** <https://zhanggroup.org/BioLiP/> · HTTP **200**.
- **Versión:** el sitio sirve **BioLiP3** (NAR 2026, gkag1141); la referencia
  que cita el prompt, BioLiP2, es NAR 52:D404 (2024). Mismo recurso, linaje
  distinto: alias `DB:biolip2`.
- **Descarga:** `BioLiP.txt.gz` **85,5 MB** (modificado **8-nov-2026**),
  `BioLiP_nr.txt.gz` no redundante, FASTA de proteína/DNA/RNA/péptido.
- **Contenido:** una línea por **sitio de interacción ligando-proteína**, con
  residuos de unión, tipo de ligando (incluye **iones metálicos**), y datos de
  afinidad.
- **Aviso legal interno:** en enero-2025 se retiraron **24.809** datos de
  afinidad procedentes de PDBbind-CN "due to licensing issue". Es decir: BioLiP
  ya no es una vía para afinidades PDBbind.
- **Licencia:** el sitio declara "freely available" pero no publica texto de
  licencia → `unknown` con advertencia.
- **Herramientas:** `TOOL:coach`, `TOOL:cofactor` (consumen/validan este tipo
  de dato).

### 5.2 `DB:pocketome` — Pocketome

- **URL:** <http://pocketome.org/> · HTTP **200** con la portada
  "**Pocketome is Under Maintenance**" y anuncio de versión mayor en
  desarrollo.
- **Estado:** `restricted` — no hay descarga usable el 2026-11-27. El TLS de
  `www.pocketome.org` está mal configurado.
- **Qué era:** enciclopedia de ensembles conformacionales de sitios
  druggables extraídos de co-cristales PDB; una entrada por sitio.
- **Herramienta asociada:** `TOOL:pocketmatch` (comparación de pockets).
- **Acción:** reintentar en 1-2 meses; no bloquear el piloto por esto.

### 5.3 `DB:probis` — ProBiS-DB

- **URL:** <http://probis.cmm.ki.si/> · HTTP **200** (solo HTTP).
- **Contenido:** base de sitios de unión similares; el servidor declara
  comparación contra **42.270 estructuras**, dato de 2015 → corpus congelado.
- **Riesgo:** mantenimiento nulo; útil como comparador histórico, no como
  fuente de anotación actual.

### 5.4 `DB:pdbbind` — PDBbind+

- **URL:** <https://www.pdbbind-plus.org.cn/> · HTTP 200 (SPA Vue).
- **Estado:** `restricted` — registro obligatorio, descarga de decenas de GB.
- **El dominio clásico `www.pdbbind.org.cn` no responde** (curl 52/000,
  2026-11-27): el acceso es por PDBbind+.
- **Uso realista:** solo si se necesita un set de afinidad para calibrar; no
  para anotar residuos de pocket.

### 5.5 `DB:bindingdb` — BindingDB

- **URL:** <https://www.bindingdb.org/rwd/bind/index.jsp> · HTTP **200**.
- **Cobertura (dump 202611):** 3.251.108 medidas, 1.451.627 compuestos,
  11.527 dianas; TSV 567 MB, SDF 1,49 GB, MySQL 248 MB.
- **Límite:** afinidades ligando-diana; no residuos ni geometría de pocket.
  Sesgo farmacológico (dianas humanas). Para σ/represores bacterianos, el
  rendimiento esperado es bajo.

### 5.6 `DB:alphafill` — AlphaFill

- **URL:** <https://alphafill.eu/> · GET **200**, HEAD 404 (SPA).
- **Qué es:** trasplante de ligandos/cofactores/iones desde PDB homólogos a
  modelos AlphaFold (criterio ≥25 % identidad y ≥85 residuos; >2.694
  compuestos).
- **Acceso:** API `POST v1/aff` con una estructura; **sin descarga masiva**
  visible en la web.
- **Ya cubierto:** el proyecto usa AlphaFill/FIVE_FILTERS para ligando a nivel
  de proteína (`docs/POCKET_DICTIONARY.md`). Aquí solo se documenta la DB.

---

## 6. Estructura, interfaz y anotación

| DB | Estado | Aporta | Límite / licencia |
|---|---|---|---|
| `DB:pdbe` | available, CC0 | todo el PDB, API y ficheros | — |
| `DB:pdbe-kb` | available, licencia mixta | anotaciones agregadas por proteína/entrada | licencia por fuente |
| `DB:pdbe-pisa` | available, calculada | interfaces, ensamblados, ΔG, área enterrada | es cálculo, no curación; portada legacy → pdbe.org/pisa |
| `DB:pdbe-fold` | available | alineamiento estructural (SSM) | reemplazable por Foldseek local |
| `DB:pdb-redo` | available | re-refinamiento semanal del PDB | HEAD 404 (SPA); licencia unknown |
| `DB:pdbsum` | **dead** | resúmenes por entrada | "likely to remain so"; solo PDBsum Generate |
| `DB:uniprot` | available, CC BY 4.0 | features de sitio de unión, metal, modificación | mapeo posicional en el proyecto |
| `DB:interpro` | available, licencia unknown | Pfam/PROSITE/etc. | Pfam integrado: alias `DB:pfam` |
| `DB:cath` | available, CC BY 4.0 | dominios y superfamilias | fijar versión (la web dice 4.0.0 + daily release) |
| `DB:scop` | available, "free for all users" | SCOPe 2.08 | sin CC explícita; sin API |
| `DB:scop2` | available | SCOP2 | página vacía en texto plano; prototipo |
| `DB:rcsb-pdb` | available, CC0 | archivo PDB + search API | — |
| `DB:ccd` | available, CC0 | química de ligandos/iones | imprescindible para normalizar metales |

**Interfaz:** no existe una DB **curada** de interfaces bacterianas. PISA es
la única fuente práctica y es **calculada**; PDBsum, que daba resúmenes de
interfaz, está caído. Si se quiere evidencia curada de interfaz hay que ir a
PDBe-KB (agregada) o a la literatura caso por caso.

---

## 7. Ya cubierto por el proyecto (no vender como nuevo)

| Recurso | Estado en el proyecto | Dónde |
|---|---|---|
| **`DB:m-csa`** | instalado y usado vía EnzyMM; 386 pockets catalíticos | `docs/POCKET_CATALYTIC_CROSS.md`, plantillas `jess_templates_20230210` |
| **`DB:alphafill`** | usado para ligando a nivel de proteína | `docs/POCKET_DICTIONARY.md`, `ALPHAFILL_HITS.tsv` |
| **`DB:uniprot`** | features cruzadas contra residuos del pocket | `uniprot_sites.json` |
| **`DB:rcsb-pdb`** / PDB local | 2.436 PDB cacheados; 12.371 pockets | `data/sigma/structures/pdb/` |
| PASSer / AlloPred / AlloSite | ejecutados o catalogados (herramientas) | `docs/POCKET_ALLOSTERIC.md` |
| P2Rank / Foldseek / EnzyMM / fpocket | instalados (herramientas) | `docs/POCKET_TYPE_LANDSCAPE.md` |

Los 12.371 pockets y las 2.187 estructuras ya existen: **no hace falta
redetectar pockets para explotar estas DBs**, solo mapear residuos.

---

## 8. Huecos

1. **No hay DB curada de sitios metálicos con foco bacteriano ni granularidad
   pocket.** MetalPDB es la mejor y es la única exhaustiva, pero su unidad es
   el MFS (entorno del metal), no la cavidad. MeDBA es funcional/farmacológica
   y no ofrece descarga. `DB:metalpdb` + `DB:biolip` + `DB:ccd` cubren el 80 %
   del caso, con trabajo de mapeo propio.
2. **No hay gold alostérico bacteriano.** ASD y ASBench son
   mayoritariamente eucariota/humano y están a nivel de diana+modulador, no de
   "residuo alostérico de esta cavidad". Cualquier validación alostérica en
   bacterias será, como mucho, a nivel de proteína.
3. **No hay DB curada de interfaces** (PISA calcula, PDBsum murió) **ni de
   ligandos bacterianos con afinidad** (PDBbind/BindingDB están sesgados a
   dianas humanas y fármacos). Para σ/represores, el ligando funcional
   esperado es DNA o proteína, no una molécula pequeña.
4. **Huecos de licencia:** `DB:metalpdb`, `DB:cazy`, `DB:asd`, `DB:bindingdb`,
   `DB:biolip`, `DB:interpro` no publican licencia explícita. Se puede
   analizar, pero **no redistribuir** sin permiso.
5. **DBs muertas que la literatura sigue citando:** CSA, FireDB, SFLD, IntEnz,
   PDBsum, ESTHER (404), Pocketome (mantenimiento). Cualquier revisión que las
   cite como fuente viva está desactualizada.

---

## 9. Qué descargar / consultar primero (piloto de metales)

Orden pensado para el corte actual (2.187 estructuras con pocket, 2.436 PDB
locales, sin registro, en una tarde):

| Paso | Recurso | Qué hacer | Tamaño | Salida |
|---:|---|---|---:|---|
| 1 | `DB:ccd` | bajar el CCD (o el subconjunto de iones) y fijar la lista de iones metálicos vs aditivos | ~ decenas de MB | `ion_list.tsv` |
| 2 | `DB:metalpdb` | `flat_db_file.xml.gz` + `coordination_sphere.tar.gz`; parsear `site_id, pdb, uniprot, metal, donors` | **72 MB** | `metalpdb_sites.tsv` |
| 3 | `DB:metalpdb` API | verificar 20 accesiones al azar con `/api?query=uniprot:...` | — | control de parseo |
| 4 | `DB:biolip` | `BioLiP.txt.gz` filtrado por ligando metálico | **85,5 MB** | `biolip_metal_sites.tsv` |
| 5 | local | join por `pdb` y `uniprot` contra `pocket_candidates_enriched.tsv`; solape por `(chain,resnum)` | — | `pocket_metal_cross.tsv` |
| 6 | `DB:uniprot` | features `Metal binding` como segunda fuente y control de numeración | API | `uniprot_metal_features.tsv` |
| 7 | `DB:asbench` | descargar 235+147 sitios para el piloto alostérico (no metales) | pequeño | `asbench_sites.tsv` |

**Por qué este orden:** el CCD evita el error clásico de contar Na⁺, K⁺, SO₄²⁻
o glicerol como "metal funcional"; MetalPDB da la geometría y los donantes;
BioLiP da residuos de unión a metal independientes (validación cruzada);
UniProt da la anotación canónica. Todo se une por `pdb`/`uniprot`/`residuo`,
que ya son las claves del proyecto.

**Lo que NO haría en el piloto:** PDBbind (registro + GB), BindingDB (afinidad,
no sitio), Pocketome (caído), ASD (web sin API; dejarlo para el piloto
alostérico).

**Coste estimado:** ~160 MB de descarga, sin registro, sin instalar nada;
el trabajo real es el parseo XML de MetalPDB y la normalización de residuos.

---

## 10. Qué necesito del subagente de herramientas (`TOOL:*`)

| DB | Herramienta(s) que la consumen/validan | Para qué |
|---|---|---|
| `DB:metalpdb` | `TOOL:mib`, `TOOL:metal3d` | comparar predicción vs sitios curados; calibrar umbrales |
| `DB:biolip` | `TOOL:coach`, `TOOL:cofactor` | validar predicción de sitio de unión |
| `DB:m-csa` | `TOOL:enzymm` | ya integrado; solo confirmar versión de plantillas |
| `DB:asd`, `DB:asbench` | `TOOL:passer`, `TOOL:allopred`, `TOOL:allosite` | medir acierto del prior contra sitios curados |
| `DB:pocketome` | `TOOL:pocketmatch` | comparación de pockets (si vuelve) |
| `DB:rcsb-pdb`, `DB:pdbe` | `TOOL:p2rank` | eje de entrada |

**Petición concreta:** confirmar los ids exactos (`TOOL:mib`, `TOOL:metal3d`,
`TOOL:coach`, `TOOL:cofactor`, `TOOL:passer`, `TOOL:allopred`,
`TOOL:allosite`, `TOOL:pocketmatch`, `TOOL:enzymm`, `TOOL:p2rank`), su estado
(`usable_now`/`needs_install`) y si MIB/Metal3D pueden ejecutarse en lote sobre
las 2.187 estructuras. Con eso el lead puede cruzar DB↔TOOL sin adivinar slugs.

---

## 11. Registro de verificación HTTP (2026-11-27)

| URL | Código | Observación |
|---|---|---|
| `ebi.ac.uk/thornton-srv/m-csa/` | 200 | vivo; API `/api/entries/` 200 JSON 1,5 MB |
| `ebi.ac.uk/thornton-srv/databases/CSA/` | 200 | **texto "service retired"** |
| `firedb.bioinfo.cnio.es` | 503 | "not available" |
| `brenda-enzymes.org` | 200 | release 2026.1 |
| `sfld.rbvi.ucsf.edu/archive/` | 401 | sin acceso público |
| `ebi.ac.uk/merops/` | 200 | release 12.5 |
| `cazy.org` | 200 | contenido 2026 |
| `bioweb.supagro.inrae.fr/ESTHER/` | 404 | host responde, ruta no |
| `enzyme-database.org` | 200 | ExplorEnz |
| `ebi.ac.uk/intenz/` | 404 | retirada |
| `mdl.shsmu.edu.cn/ASD2019/...` | 200 | ASD 2023 |
| `mdl.shsmu.edu.cn/asbench/` | 200 | 235 + 147 sitios |
| `allomaps.bii.a-star.edu.sg` | 200 | AlloMAPS 2 |
| `metalpdb.cerm.unifi.it` | 200 | flat 40,0 MB + cspheres 32,2 MB |
| `medba.ddtmlab.org` | 200 con TLS caducado | usar `-k` |
| `zhanggroup.org/BioLiP/` | 200 | BioLiP.txt.gz 85,5 MB, 8-nov-2026 |
| `pocketome.org` | 200 | **"Under Maintenance"** |
| `probis.cmm.ki.si` | 200 (solo HTTP) | corpus 2015 |
| `pdbbind-plus.org.cn` | 200 (SPA) | registro; clásico `.org.cn` sin respuesta |
| `bindingdb.org/rwd/bind/index.jsp` | 200 | dump 202611 |
| `alphafill.eu` | GET 200 / HEAD 404 | SPA; API POST `v1/aff` |
| `ebi.ac.uk/pdbe/` | 200 | API 1crn 200 |
| `ebi.ac.uk/pdbe/pdbe-kb/` | 200 | — |
| `ebi.ac.uk/pdbe/pisa/` | 200 → legacy | nueva en `pdbe.org/pisa` |
| `ebi.ac.uk/msd-srv/ssm/` | 200 | aviso de mantenimiento |
| `pdb-redo.eu` | GET 200 / HEAD 404 | SPA; descarga por entrada y rsync |
| `ebi.ac.uk/.../pdbsum/` | 200 | **"currently unavailable"**; CGI idem |
| `uniprot.org` | 200 | release **2026_04**, 4-nov-2026 |
| `ebi.ac.uk/interpro/` | 200 | `interpro.org` HEAD 405 |
| `cathdb.info` | 200 | CC BY 4.0; "latest 4.0.0" |
| `scop.berkeley.edu` | 200 | SCOPe 2.08; descargas 200 |
| `scop.mrc-lmb.cam.ac.uk/scop2/` | 200 | cuerpo vacío sin JS |
| `rcsb.org` | 200 | CC0 1.0 verificado |
| `wwpdb.org/data/ccd` | 200 | CCD, CC0 |

---

## 12. Riesgos y advertencias

1. **Licencias:** **26 de 34** DBs quedan en `unknown`; solo 4 son CC BY 4.0
   (M-CSA, BRENDA, UniProt, CATH), 3 CC0 (PDBe/RCSB/CCD) y 1 EMBL-EBI terms
   (MEROPS). No es pereza: es que el sitio no publica licencia. De las 26, las
   8 que de verdad importan para un release son `DB:metalpdb`, `DB:cazy`,
   `DB:asd`, `DB:bindingdb`, `DB:biolip`, `DB:interpro`, `DB:pdbbind` y
   `DB:esther`; el resto son DBs caídas o de solo consulta.
2. **Mantenimiento:** 5 DBs muertas y 1 en mantenimiento. Cualquier pipeline
   que dependa de ellas necesita caché local y *fallback*.
3. **Granularidad:** la mayoría de las DBs de ligandos son **complejo** o
   **proteína**, no **pocket**. El único par con granularidad `residue` y
   cobertura amplia es MetalPDB (sitio metálico) y BioLiP (sitio de unión).
4. **Mapeo posicional:** el proyecto asume `resnum` PDB == posición UniProt.
   MetalPDB y BioLiP usan numeración PDB; UniProt usa la suya. Validar con
   `SIFTS`/PDBe-KB antes de dar por bueno un solape.
