# Requisitos para usar la herramienta a toda capacidad

> **Resumen:** un FASTA individual funciona con ~2 GB y sin GPU. El **catálogo
> de 400 genomas, metabolismo, regulación fina y benchmarks** exige >20 GB,
> licencias de terceros y horas/días de CPU. El catálogo se descarga **solo en
> Linux por ahora**; en Windows/macOS usa Docker con un volumen para `data/`.

## 1 · Dos niveles de uso

| | Uso base (un FASTA) | Uso completo (catálogo) |
|---|---|---|
| Sistema | Linux nativo; Docker en Windows/macOS | Linux (o Docker con volumen) |
| Disco libre | ~2 GB | **>30 GB** (catálogo >20 GB) |
| RAM | 4–8 GB | 16 GB recomendado; LMetalSite ~17 GB pico |
| GPU | no | opcional (ESMFold local ≥16 GB VRAM) |
| Tiempo de puesta a punto | 10–20 min | horas/días de descarga + anotación + capas |
| Datos de terceros | Swiss-Prot/Rhea/ORCA (~220 MB) | + catálogo NCBI, GO, PWMs, RegulonDB, KEGG, STRING… |
| Licencias | públicas/CC | académicas: **no redistribuibles** (ver `DATA_NOTICE.md`) |

## 2 · Instalación base

```bash
cd dna_poc
bash install.sh --full          # herramientas + datos (~220 MB) + paneles
# o reproducible:
bash install.sh --locked --full
```

En la GUI, **Sistema → Estado** comprueba todo y ofrece botones para lo que
falte (Pfam, GO, KEGG, LMetalSite, scripts de capas).

## 3 · Catálogo de 400 genomas (solo Linux)

### Botón (recomendado)

**Sistema → Estado → 📚 Catálogo NCBI de 400 genomas** → confirmar → se abre
una terminal con el script. También por CLI:

```bash
bash scripts/download_catalog.sh --dry-run
bash scripts/download_catalog.sh --yes
```

Descarga `assembly_summary`, `taxdump` y ~400 FASTA de NCBI (>20 GB). Es
resumible porque `scripts/data_prep/orchestrator.py` salta lo que ya existe.
**No se redistribuye**: cada usuario lo descarga en su equipo y acepta las
condiciones de NCBI.

### Anotación y capas derivadas

Desde **Estado** hay botones para los recursos que falten; el orden es:

```bash
.venv/bin/python scripts/annotation/01_annotate_batch.py
bash run_pipeline.sh rules_all
bash scripts/taxonomy/run_full.sh
.venv/bin/python scripts/regulation/10_build_gene_table.py --all
.venv/bin/python scripts/regulation/12_promoters_sigma.py --all
.venv/bin/python scripts/structural/…   # ver docs/INSTALL.md
```

Los nombres exactos y dependencias de cada capa están en
[`../scripts/README.md`](../scripts/README.md) y [`../data/README.md`](../data/README.md).

## 4 · Bases con licencia: cómo las obtenemos nosotros

El repositorio **no incluye** estas bases: se descargan en cada equipo desde su
fuente y quedan fuera de git. Los scripts/portales son:

| Base | ¿Para qué la usamos? | Qué descarga el botón | Condición |
|---|---|---|---|
| RegulonDB | gold/validación de **K-12** (L2/L3) y PWMs de referencia | GT de K-12: operones, TUs, promotores, TFs | académico/no comercial |
| KEGG | **catálogo**: rutas, etiquetas y targets | `pathway_reactions.tsv` (~194 rutas) | suscripción; sin redistribución |
| BSGatlas | **B. subtilis** curada: validación de operones/TSS/terminadores | GFF3 + GT B. subtilis | abierto, citar |
| STRING | **modelo de operones**: scores de pares adyacentes de K-12 | scores K-12 (no la red completa) | acuerdo académico |
| PRODORIC | **catálogo**: matrices/sitios TF mapeados por taxonomía | matrices + binding sites | académico |
| DBTBS | **B. subtilis**: gold de operones/sitios TF | tablas públicas; el XML con registro no | registro/académico |
| BATTER | detector alternativo de terminadores (evaluación K-12) | pesos BATTER-TPE | sin licencia declarada |
| DoriC | **ground truth oriC de los 400** | manual: CSV/TXT; sin fetcher | académico |
| RegPrecise | efectores curados de referencia/catálogo | manual: páginas `genome.jsp` | académico |

**Ninguna de estas bases es necesaria para anotar una especie nueva subida por
el usuario**: el pipeline de un FASTA usa recursos generales (Swiss-Prot, Rhea,
Pfam/Rfam, ORCA, reglas) y no consulta estas bases específicas. Tampoco
sustituyen al catálogo: los 400 genomas se descargan con el botón de catálogo y
sus capas se generan aparte.

En **Estado → 🔗 Bases externas con licencia o registro** hay una **ventana de
términos por base**: resumen, enlace oficial, casilla «he leído y acepto» y
botón **Acepto y descargar**. La aceptación se registra en
`out/licenses/acceptances.json` (fecha, URL y hash del texto) y solo entonces se
lanza el script (RegulonDB, KEGG, BSGatlas, STRING, PRODORIC, DBTBS, BATTER) o
se abre el portal (DoriC, RegPrecise). No sustituye registros/credenciales que la
fuente exija; el uso sigue siendo del usuario y los datos no se redistribuyen.

## 5 · Modelos opcionales

- **PROSITE local (~25 MB):** motivos/sitios de secuencia; ver
  [`PROSITE.md`](PROSITE.md).
## 5 · Modelos opcionales

- **Función con catálogo primero:** reutiliza AFDB/ESMFold-Kaggle, bolsillos y
  metales; solo analiza de nuevo bajo demanda. Ver
  [`FUNCTION_CATALOG.md`](FUNCTION_CATALOG.md).
## 5 · Modelos opcionales

- **ESMFold1 CPU (Folding Everywhere, ~8,4 GB de pesos):** plegado local
  50–400 aa sin GPU. Ver [`FOLDING_EVERYWHERE.md`](FOLDING_EVERYWHERE.md).



- **LMetalSite + ProtT5-XL (~11,3 GB):** botón **Configurar LMetalSite completo**
  (Linux con escritorio); ver `LMETALSITE.md`.
- **ESM-2/ESMFold:** `pip install torch esm` (botón de Estado) y los pesos se
  descargan al usar la capa; ESMFold local requiere GPU.
- **P2Rank/foldseek:** binarios de sus releases; botón de enlace en Estado.

## 6 · Reproducibilidad

```bash
bash install.sh --locked --full     # entorno exacto probado
python tools/lock_requirements.py --check
```

El lock cubre el cierre instalado en Linux + Python del proyecto (144 líneas,
sin hashes de otras plataformas). Las versiones/fechas de datos descargados
deben anotarse junto al resultado: no se fijan automáticamente entre
publicaciones.

## 7 · Límites conocidos

1. Construcción del catálogo **solo Linux** (Docker en Windows/macOS).
2. Datos de terceros **no redistribuibles**; sin ellos no hay regulación fina,
   comparación con gold ni metabolismo completo.
3. ESMFold local/modelo propio requieren GPU; no incluidos.
4. La app es **monousuario y local**: para servirla en red hacen falta proxy,
   TLS, autenticación y limpieza de subidas.
5. La usabilidad con personas y la traducción de los mensajes técnicos del
   doctor están en curso.

---

_Última modificación: 2026-12-01._
