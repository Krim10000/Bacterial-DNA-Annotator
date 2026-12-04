# Coordinación: literatura y recursos para caracterización de pockets

> Fecha: 2026-11-27. Lead: agente raíz. Dos subagentes con alcances disjuntos.
> Este documento es el contrato de trabajo: qué hace cada uno, qué entrega, qué
> no toca y qué necesita del otro. Si algo no está aquí, se pregunta al lead.

---

## 0. Objetivo

Cerrar la brecha bibliográfica de la capa de pockets: pasar de "tenemos
pockets geométricos y un cruce catalítico/alostérico" a "sabemos qué recursos
curados existen, qué herramientas especializadas hay (en particular para
**sitios de unión de iones metálicos**), cuáles son usables y cuáles son el
siguiente paso realista".

No se busca una revisión sistemática exhaustiva: se busca un catálogo
**verificado, con URL/estado, licencia, granularidad y encaje**.

---

## 1. Estado actual (ya hecho; NO volver a investigarlo como hallazgo)

| Pieza | Estado | Dónde |
|---|---|---|
| P2Rank (pockets geométricos) | ejecutado, 12.371 pockets / 2.187 estructuras | `data/sigma/structures/pocket_candidates_enriched.tsv` |
| fpocket | instalado, adaptador; no en scoring | `webapp/fpocket_adapter.py` |
| EnzyMM + M-CSA | ejecutado; 386 pockets catalíticos | `data/sigma/structures/pocket_catalytic_cross.tsv` |
| Foldseek | ejecutado (F1) | `docs/FOLDSEEK_LOCAL.md` |
| AlphaFill | usado para ligando a nivel proteína | `docs/POCKET_DICTIONARY.md` |
| PASSer | ejecutado en 275 estructuras | `data/sigma/structures/pocket_allosteric_prior.tsv` |
| AlloPred | portado a Python 3 y ejecutado en 275 | `tools/allopred_py3/`, `data/sigma/structures/pocket_allosteric_allopred.tsv` |
| Consenso PASSer × AlloPred | ejecutado | `data/sigma/structures/allosteric_consensus.tsv` |
| AlloSite | web 200, ExtJS **sin API**; no ejecutado | `webapp/allosteric_adapter.py` |
| AlloPred web | **404, retirado** | idem |
| ProFunc | endpoint EBI **retirado** | `webapp/profunc_adapter.py` |
| COACH/COFACTOR, GraphSite, PocketMaster, PocketMatch | catalogados, no integrados | `webapp/external_services.py` |
| Revisión de proyectos de J. Greener | hecha | `docs/GREENER_PROJECTS_REVIEW.md` |

Docs que hay que leer antes de escribir nada:

```text
docs/POCKET_TYPE_LANDSCAPE.md      # ya lista varias herramientas
docs/POCKET_DICTIONARY.md          # contrato de evidencia
docs/POCKET_ALLOSTERIC.md          # PASSer/AlloPred/consenso
docs/POCKET_CATALYTIC_CROSS.md     # cruce M-CSA
docs/GREENER_PROJECTS_REVIEW.md    # autores y forks
webapp/external_services.py        # catálogo interno de servicios
```

**Regla:** si un recurso ya aparece en esos docs, se cita como "ya cubierto"
(con su estado actual) y **no** se presenta como descubrimiento. Se puede
ampliar/actualizar, pero hay que decir explícitamente que ya estaba.

---

## 2. División de trabajo (disjunta)

| | Subagente **A: bases de datos curadas** | Subagente **B: herramientas especializadas** |
|---|---|---|
| Objeto | Datos y anotaciones curadas: residuos catalíticos, sitios alostéricos, iones/ligandos, dominios, estructura | Software ejecutable o servicio web: detectores, predictores, comparadores, druggability, conservación |
| Unidad | `DB:<slug>` | `TOOL:<slug>` |
| Entrega | `literatura/literatura_bolsillos_bases_datos.md` + `data/sigma/literature/databases.tsv` | `literatura/literatura_bolsillos_herramientas.md` + `data/sigma/literature/tools.tsv` |
| Prioridad | Cobertura y granularidad de verdad curada; metales; alostería; catálisis | **Metal-ion binding sites**; luego alostería, catálisis, druggability, comparación |
| No hace | Instalar ni ejecutar herramientas; no evalúa software | Descargar bases de datos ni parsear sus formatos; no cataloga DBs como propias |

### Frontera fina (para no duplicar)

- **MetalPDB** es una **base de datos** → A. Su visor/API de consulta puede
  mencionarse, pero el activo es la DB.
- **MIB, Metal3D, meco, IonCom** son **herramientas/servidores** → B.
- **M-CSA / CSA**: ya cubiertas; A las incluye en el anexo "ya cubierto" y
  puede añadir bases hermanas (FireDB, Mechanism) como DBs.
- **PASSer/AlloPred/AlloSite**: ya cubiertas; B las lista como "ya cubierto"
  y busca alternativas (AlloMAPS, AlloSigMA, SPACeball, etc.).
- Si un recurso es DB **y** herramienta (p. ej. Pocketome + PocketMatch),
  A posee la DB, B posee la herramienta, y **ambos se referencian por id**.

Prohibido usar el mismo nombre dos veces con distinto id. Si hay colisión,
gana el id que ya exista y se añade `alias:` en `notes`.

---

## 3. Esquema compartido

### 3.1 `databases.tsv` (A)

```text
id              DB:<slug>
name
category        catalytic | allosteric | metal | ligand | interface | structure | annotation | enzyme | domain
url
access          bulk | api | web | download | mixed
license
last_update     YYYY-MM o "unknown"
coverage        texto corto (nº proteínas/estructuras, especies)
granularity     residue | site | pocket | protein | complex
key_fields      p. ej. "uniprot, pdb, chain, resnum, ligand, metal"
join_keys       uniprot | pdb | residue | ligand | sequence | none
evidence        experimental | curated | predicted | mixed
relevance       high | medium | low
status          available | restricted | dead | unknown
notes           qué aporta, límites, solapamiento con lo ya cubierto
```

### 3.2 `tools.tsv` (B)

```text
id              TOOL:<slug>
name
category        metal | allosteric | catalytic | pocket_detection | druggability | comparison | conservation | ligand | visualization
url
access          local | api | web | binary | mixed
availability    available | web_only | dead | unknown
http_status     número o "n/a"
license
language        python | java | c | web | unknown
install         pip | conda | binary | source | web | none
inputs          pdb | mmcif | sequence | structure+ligand | ...
outputs         pocket_residues | scores | sites | poses | ...
residue_level   yes | no
batch           yes | no | partial
runtime         estimación corta (s/pocket, s/estructura)
relevance       high | medium | low
status          usable_now | needs_install | needs_api | not_usable
notes           límites, solapamiento con lo ya cubierto, qué falta para usarlo
```

---

## 4. Reglas de verificación

1. **URL viva**: comprobar con `curl -sS -I -L -m 20` o `web_fetch`. Anotar
   código HTTP y si redirige a 404. No dar por buena una URL de paper.
2. **Licencia**: leerla en el repo/sitio; si no está clara, `unknown` y
   advertencia. No asumir MIT.
3. **Última actualización**: commit/feed o año del paper. Si es >5 años,
   marcarlo como riesgo de mantenimiento.
4. **Citas**: PMID y/o DOI para el método; URL para el recurso. Sin cita, no
   entra.
5. **No descargar bases de datos grandes** ni instalar software. Solo
   comprobar disponibilidad y leer documentación. Si una DB exige registro o
   es huge, `restricted` y se anota el tamaño aproximado.
6. **No tocar** código del proyecto, tablas de `data/` existentes ni docs ya
   escritos. Solo crear los archivos de tu entrega y tu TSV.

---

## 5. Qué necesita cada uno del otro

- **A necesita de B**: para cada DB, saber qué herramienta puede consumirla o
  validarla (p. ej. MetalPDB ↔ MIB/Metal3D; BioLiP ↔ COACH/COFACTOR;
  ASD ↔ PASSer/AlloPred). Basta con el id `TOOL:<slug>` en `notes`.
- **B necesita de A**: para cada herramienta, saber con qué DB se puede
  calibrar o anotar (p. ej. Metal3D ↔ MetalPDB; AlloSigMA ↔ ASD; EnzyMM ↔
  M-CSA). Basta con el id `DB:<slug>` en `notes`.
- **Lead (yo)**: fusiona ambos catálogos, elimina duplicados, verifica una
  muestra de URLs, escribe la síntesis `literatura/literatura_bolsillos.md` y
  propone el piloto de metales.

---

## 6. Lo que hará el lead (para no repetirlo)

1. Escribir esta nota y los prompts.
2. Leer los docs existentes y fijar la lista "ya cubierto" (§1).
3. Revisar una muestra de las URLs de A y B.
4. Fusionar en una tabla única y detectar huecos.
5. Escribir la síntesis y el plan de piloto (metal-ion binding sites).
6. No investigar en paralelo los mismos recursos: mi trabajo es integración y
   verificación, no duplicar la búsqueda.

---

## 7. Criterios de aceptación

- ≥12 DBs y ≥15 herramientas, cada una con URL verificada, licencia, acceso,
  granularidad y relevancia.
- Sección explícita de **metales** en ambos catálogos.
- Sección "ya cubierto" que evite vender como nuevo lo que el proyecto ya usa.
- Top-10 y recomendación de siguiente paso, con coste y requisito de datos.
- Cero archivos modificados fuera de las entregas.

---

# Fase 2 (2026-11-27): recuperar datos y ejecutar en CPU

> Cambio de fase: ya no se revisa, se **ejecuta**. La hipótesis de trabajo es
> que muchos pockets identificados son sitios de unión de iones metálicos.

## 8. Restricción de cómputo

- **Solo CPU.** La GPU integrada no se usa: nada de CUDA/ROCm, nada de
  `torch.cuda`. Todo tool debe correr en CPU o quedar fuera.
- Instalaciones **solo** en venv aislado bajo `dna_poc/.scratch/venvs/<tool>/`.
  No tocar `.venv` del proyecto ni sus dependencias.
- Presupuesto: descargas ≤ 250 MB en esta fase; si un modelo pesa más (p. ej.
  ProtT5 ~11,3 GB), primero medir en 5–10 casos y pedir autorización al lead.
- Registrar tiempo por estructura y RAM pico.

## 9. Esquema obligatorio de procedencia y confianza

Toda fila de datos (curada o predicha) lleva:

```text
source            metalpdb | biolip | uniprot | ccd | biometall | allmetal3d | lmetalsite | ...
source_url        URL consultada
source_version    release/fecha del recurso (o "unknown")
retrieved_at      YYYY-MM-DD
evidence_level    curated | experimental | predicted
confidence        número 0–1 o vacío si el recurso no lo da
confidence_type   metalpdb_mfs | biolip_score | uniprot_evidence | tool_probability | none
confidence_raw    valor original tal como lo publica la fuente
```

Regla: **no inventar confianza**. Si la fuente no publica un índice, `confidence`
vacío y `confidence_type=none`; se puede añadir una columna `confidence_rank`
categórica (`high/medium/low`) solo si el criterio está documentado.

## 10. División Fase 2

| | A (`curated-dbs`) | B (`specialized-tools`) |
|---|---|---|
| Objetivo | Descargar y unir datos curados de metales a los pockets | Ejecutar tools locales CPU y producir predicciones por pocket |
| Entregables | `data/sigma/structures/metal_reference.tsv`, `pocket_metal_curated.tsv`, `docs/POCKET_METAL_CURATED.md` | `data/sigma/structures/pocket_metal_predictions.tsv`, `docs/POCKET_METAL_TOOLS_RUN.md` |
| Datos | MetalPDB flat + esferas, BioLiP, UniProt features, CCD | BioMetAll (obligatorio), AllMetal3D CPU (piloto), LMetalSite CPU (solo si se autoriza) |
| No hace | Instalar/ejecutar tools | Descargar DBs ni parsear sus formatos |
| Unión | `(accession, chain, resnum)` y `uniprot` | `(accession, chain, resnum)` con `tool_score` |

Ambos escriben `source`/`source_url`/`retrieved_at`/`confidence` según §9.

## 11. Pipeline posterior (lo hará el lead)

Cuando A y B entreguen, el lead integrará:

```text
estructura + P2Rank/fpocket
  + catálisis (M-CSA/EnzyMM)
  + metales curados (MetalPDB/BioLiP/UniProt)
  + metales predichos (BioMetAll/AllMetal3D/LMetalSite)
  + alostería (PASSer/AlloPred)
  + ligando (AlphaFill)
  -> pocket_multievidence.tsv con source/confidence por evidencia
  -> clasificación y ranking
```

Nada de esto se implementa en Fase 2; solo se dejan los datos y sus fuentes.

---

_Última modificación: 2026-11-27._
