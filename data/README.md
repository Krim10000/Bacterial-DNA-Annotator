# Datos del proyecto

Este directorio está **vacío en la versión publicada** a propósito.

## Solo este README se versiona

El repo publica **código, documentación y demos pequeños**, no el catálogo.
`data/` está en `.gitignore` y el guard `tools/check_repo_hygiene.py` falla si
vuelve a entrar un archivo de datos o uno >100 MB. El inventario y la política
están en [`docs/DATA_TRACKING_AUDIT.md`](../docs/DATA_TRACKING_AUDIT.md).

Los datos se obtienen de tres formas, y ninguna consiste en commitearlos:

- **Bases con licencia** (RegulonDB, KEGG, DoriC, STRING, DBTBS, PRODORIC,
  RegPrecise…): la GUI muestra sus términos, registra la aceptación local en
  `out/licenses/acceptances.json` y luego descarga o abre el portal. Ver
  [`webapp/licenses.py`](../webapp/licenses.py), **Sistema → Estado → 🔗 Bases
  externas con licencia o registro** y [`docs/FULL_CAPACITY.md`](../docs/FULL_CAPACITY.md).
- **Bases públicas** (Swiss-Prot, Rhea, NCBI, Rfam, ORCA…): `setup_data` y los
  botones del doctor.
- **Derivados** (metabolismo, membrana, regulación, etc.): se regeneran con
  `scripts/` y `run_pipeline.sh`.

Si eres colaborador: **no hagas `git add` de `data/`**. Para revisar qué
contiene tu copia local usa `python -m tools.audit_data_tracking`.


Los resultados del proyecto (400 genomas anotados, redes metabólicas, tablas de
regulación y estructura) pesan más de 20 GB y, sobre todo, **incluyen datos de
terceros que no se pueden redistribuir**:

- RegulonDB (uso académico / no comercial),
- KEGG (suscripción, sin derecho de redistribución),
- DoriC (uso académico, licencia no explícita),
- STRING, DBTBS y BATTER (acuerdos académicos o sin licencia declarada).

Ver [`../DATA_NOTICE.md`](../DATA_NOTICE.md).

## Lo que ya viene incluido (no se descarga)

El repositorio sí incluye, en `webapp/panels/` (~6 MB, CC0), los paneles
pequeños que necesitan las capas de anotación: dominios del camino C, membrana/
transporte y ncRNA/rRNA. Se instalan en `data/` con un comando offline:

```bash
python -m webapp.setup_data --data-root data --panels
# o todo de una vez:
bash install.sh --full
```

## Qué se puede hacer sin datos del catálogo

Con el instalador (`--full`) y un FASTA subido, la app recupera de forma
autónoma:

- **Control de calidad**: contigs, tamaño, GC, cobertura anotada, regiones sin
  anotar y desiertos ≥3 kb.
- **CDS y proteínas** (pyrodigal), **tRNA/rRNA** si están tRNAscan-SE/barrnap.
- **ORFs no anotados** en regiones sin genes y su ranking.
- **Operones y promotores putativos por reglas** (hipótesis, no experimentales).
- **Función A/B/C y dominios** cuando están Swiss-Prot/DIAMOND y los paneles.
- **Membrana, ncRNA/Rfam y oriC** (GC skew siempre; ORCA si está el modelo).
- **Informe Markdown + GFF3/TSV/JSON descargables**.

No se puede concluir regulación fina, metabolismo ni catálogo sin las bases del
proyecto; la GUI lo dice capa por capa y explica cómo activarlas.

El **navegador** incluye el genoma `demo` (`webapp/demo/`, 150 kb anotados
desde cero): es ilustrativo, no evidencia experimental.

## Qué necesita datos

| modo | necesita |
|---|---|
| Rutas metabólicas | tablas en `data/metabolism/`, `data/regulation/`, etc. |
| Navegador de genoma | `data/regulation/<genoma>/genes.tsv` y pistas asociadas |
| Móviles, membrana, taxonomía, cadenas | sus carpetas en `data/` |
| Sigma, TF, GO/etiquetas, circuitos | PWMs, GO/lexicón y paneles del proyecto |

Si faltan, la app lo dice y ofrece un botón en **Sistema → Estado** para
descargarlos (o un enlace al portal si la licencia lo exige). Los comandos de
abajo son el equivalente manual. No inventa resultados.

## Cómo generarlos

```bash
# 1. Herramientas del sistema (apt, pide sudo) y bases públicas
bash install.sh --full          # herramientas + Swiss-Prot/Rhea/ORCA + paneles
# equivalente por partes:
bash install.sh --with-tools    # tRNAscan-SE, Infernal, HMMER, DIAMOND, barrnap…
bash install.sh --with-data     # Swiss-Prot (~90 MB), Rhea, modelo ORCA (~37 MB)
bash install.sh --with-panels   # paneles incluidos (sin red)

# 2. Anotar los genomas del proyecto
python scripts/00_data_prep/00_download_catalog.py
python scripts/00_data_prep/04_download_fasta.py
python scripts/01_annotation/01_annotate_batch.py

# 3. Capas derivadas
bash run_pipeline.sh components
bash run_pipeline.sh rules
bash run_pipeline.sh hairpins
bash run_pipeline.sh closure
```

Cada etapa escribe su propia carpeta y es idempotente. Los tiempos y las
dependencias están en [`../scripts/README.md`](../scripts/README.md).

## Pfam completo (opcional)

Los paneles pequeños ya vienen incluidos. Si necesitas dominios Pfam fuera del
panel curado:

```bash
python -m webapp.setup_data --data-root data --pfam   # Pfam-A completo (~600 MB)
```

## Regenerar los datos de RegulonDB

```bash
python scripts/11_validation/regulondb_gt.py
```

Requiere aceptar las condiciones de RegulonDB y **no** se debe publicar el
resultado en un repositorio abierto. Es para uso local/revisión.

## Convención de carpetas

```
data/<módulo>/<archivo>.tsv
data/<módulo>/<genoma>.json
data/<módulo>/README.md      # si hay reglas propias
```

Nada de datos se escribe fuera de `data/`, `logs/`, `out*/` o `reports/`.
