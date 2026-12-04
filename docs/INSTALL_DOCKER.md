# Docker: Windows, macOS y Linux

🌐 [English](INSTALL.en.md) · **Español**

La vía más sencilla para usar el Anotador de ADN bacteriano en **Windows** o
**macOS** sin instalar Python, DIAMOND, HMMER ni Infernal. La misma imagen
funciona en Linux y es reproducible: lo que se prueba en un sistema se comporta
igual en los demás.

> **Versión de este documento:** 1.6.1 · Imagen
> `bacterial-dna-annotator:1.6.1`

## Índice

1. [Requisitos](#1-requisitos)
2. [Quickstart (3 pasos)](#2-quickstart-3-pasos)
3. [Qué incluye la imagen (funciona sin datos)](#3-qué-incluye-la-imagen-funciona-sin-datos)
4. [Qué NO incluye (y por qué)](#4-qué-no-incluye-y-por-qué)
5. [Descargar Swiss-Prot, Rhea y ORCA](#5-descargar-swiss-prot-rhea-y-orca)
6. [Verificación](#6-verificación)
7. [Persistencia de datos y resultados](#7-persistencia-de-datos-y-resultados)
8. [Windows y macOS](#8-windows-y-macos)
9. [Tamaño y rendimiento](#9-tamaño-y-rendimiento)
10. [Solución de problemas](#10-solución-de-problemas)
11. [Actualizar la imagen](#11-actualizar-la-imagen)
12. [Alternativa sin Docker](#12-alternativa-sin-docker)

---

## 1. Requisitos

| | mínimo | recomendado |
|---|---|---|
| Sistema | Windows 10/11 64 bits, macOS 12+, Linux | cualquiera de los tres |
| Docker | Docker Desktop (Windows/macOS) o Docker Engine 24+ con Compose v2 | última versión |
| RAM libre | 4 GB | 8 GB |
| Disco libre | 3 GB (imagen + datos) | 10 GB (con resultados) |
| Puerto | 8501 libre | — |
| Red | primera construcción y descarga opcional de datos | — |

- En Windows hace falta **WSL2** (Docker Desktop lo activa; requiere
  virtualización habilitada en la BIOS/UEFI).
- No hace falta GPU ni tarjeta gráfica dedicada.
- No hace falta `sudo` en Windows/macOS; en Linux el usuario debe poder usar
  Docker (`docker run hello-world`).

Todo el proyecto se maneja desde la carpeta que contiene `docker-compose.yml`.
En el repositorio de desarrollo es `dna_poc/`; en los paquetes publicados es la
raíz del paquete.

## 2. Quickstart (3 pasos)

```bash
git clone https://github.com/Krim10000/Bacterial-DNA-Annotator.git DNA_TOKEN_BAC
cd DNA_TOKEN_BAC/dna_poc        # carpeta con docker-compose.yml
docker compose up --build
```

La primera vez tarda **5–15 minutos** según la red (descarga la base de Python,
las herramientas del sistema y las dependencias). Las siguientes veces arranca
en **segundos**. Cuando el log muestre el resumen del entrypoint y Streamlit
esté escuchando, abre:

```text
http://localhost:8501
```

Para detenerlo: `Ctrl+C` (o `docker compose down` en otra terminal). Para
dejarlo en segundo plano:

```bash
docker compose up -d
docker compose logs -f annotator   # ver el arranque
docker compose down                # detener
```

La imagen ya instala al arrancar los **paneles curados incluidos**
(Pfam/Rfam CC0, ~6 MB) sin red. No necesitas `install.sh` en Windows/macOS.

## 3. Qué incluye la imagen (funciona sin datos)

La imagen copia el árbol completo de `scripts/`, `webapp/` y `modules/`. Muchas
capas de la GUI llaman a esos scripts por `subprocess`; si faltara alguno, la
GUI fallaría a medias. Todo lo siguiente funciona **sin descargar datos del
catálogo**:

| capa / pantalla | qué hace | motor incluido |
|---|---|---|
| GUI Streamlit | navegador, fichas, ayuda, i18n (ES/EN/ZH) | Streamlit |
| Demo incluida | 150 kb de *Chlorobaculum tepidum* anotados desde cero | pyrodigal + datos de la demo |
| Anotación de FASTA | CDS/ORFs ab initio, GFF3, proteínas, informe | pyrodigal |
| Genes fantasma y desiertos | candidatos en huecos y desiertos | `scripts/ghost/` (incluido) |
| tRNA | detección de tRNA | tRNAscan-SE **si está instalado** (ver §4) |
| rRNA | 5S/16S/23S con paneles Rfam | Infernal `cmsearch` + panel Rfam (barrnap también si está empaquetado, ver §4) |
| ncRNA | ncRNA bacteriano con paneles Rfam | Infernal `cmsearch` + panel Rfam |
| Membrana/transporte/secreción | hidropatía, péptido señal, lipobox, hits Pfam | HMMER `hmmscan` + panel de membrana (256 modelos) |
| Dominios (camino C) | hipótesis de familia/dominio con e-value | HMMER `hmmscan` + panel curado (18 modelos) |
| Operones y promotores putativos | reglas CPU (distancia, -35/-10 σ70), sin bases externas | `scripts/regulation/` |
| Horquillas de terminación | estructura secundaria de ARN | respaldo Nussinov (ViennaRNA no incluida) |
| oriC | GC skew, cajas DnaA e iterones locales | Python incluido |
| Homología funcional | DIAMOND contra Swiss-Prot | DIAMOND + datos (§5) |
| BLAST | blastp si una capa lo requiere | NCBI BLAST+ |

## 4. Qué NO incluye (y por qué)

| no incluido | motivo | efecto |
|---|---|---|
| Datos del catálogo del proyecto (400 genomas, RegulonDB, KEGG, tablas derivadas >20 GB) | licencias que impiden redistribuirlos y tamaño | el navegador de catálogo y los modos que leen esos datos avisan; ver [`../data/README.md`](../data/README.md) |
| Swiss-Prot + DIAMOND, Rhea y modelo ORCA (~220 MB) | descarga opcional, no se empaqueta | sin ellos no hay homología contra Swiss-Prot ni ORCA; se descargan dentro del contenedor (§5) |
| Modelo K-12 de complejos (`data/complexes/model_k12.json`) | se genera a partir de datos del proyecto | capa de complejos desactivada hasta tenerlo en `./data` |
| **tRNAscan-SE** | no está empaquetado en Debian bookworm; la imagen lo intenta al construir y avisa sin romper el build | la casilla de tRNA se desactiva; el resto sigue funcionando |
| **barrnap** | la imagen intenta instalarlo desde apt (en bookworm suele estar disponible); si la base no lo trae, se omite con aviso | si falta, rRNA sigue funcionando con `cmsearch` + panel Rfam |
| ESM / ESMFold / GPU (`torch`, `esm`) | dependencias de varios GB y GPU opcional | capas ESM/ESMFold desactivadas; la anotación es CPU |
| ViennaRNA (ΔG real de horquillas) | no se instala para mantener la imagen ligera | se usa el respaldo Nussinov: estructura sí, energía no |
| Foldseek, fpocket, OpenMM, Boltz-2, binarios de `tools/` (TreeMM, allopred_py3) | binarios/proyectos externos no redistribuibles en la imagen | los módulos que los usan se omiten con motivo |
| Datos restringidos | no se redistribuyen | móntalos tú en `./data` (ver [`../DATA_NOTICE.md`](../DATA_NOTICE.md)) |

La app **detecta** lo que falta y desactiva cada casilla con su motivo; no se
cae por una herramienta ausente.

## 5. Descargar Swiss-Prot, Rhea y ORCA

Opcional: mejora la homología funcional y la predicción de oriC. Son ~220 MB y
quedan en `./data`, así que **solo se descargan una vez** y sobreviven a
reinicios y actualizaciones de la imagen.

### Manual (recomendado)

```bash
docker compose run --rm annotator python -m webapp.setup_data --data-root /app/data
```

Los comandos que se pasan al servicio se ejecutan dentro del contenedor con los
volúmenes montados. Al terminar, los archivos están en `./data`:

- `data/db/swissprot.dmnd` — base DIAMOND de Swiss-Prot
- `data/metabolism/` y `data/reactions/tsv/` — Rhea
- `data/models/ORCA_RFC_model_1_4_0.pkl.gz` — modelo de ORCA

### Automático al arrancar

```bash
DNA_AUTO_SETUP=1 docker compose up
```

La descarga ocurre **antes** de que la GUI abra; necesita red y puede tardar
varios minutos. Si falla (sin red, proxy, etc.), la app arranca igual con lo que
haya y el log muestra el aviso.

- Linux/macOS (bash/zsh): `DNA_AUTO_SETUP=1 docker compose up`
- Windows PowerShell: `$env:DNA_AUTO_SETUP=1; docker compose up`
- Windows CMD: `set DNA_AUTO_SETUP=1 && docker compose up`

También puedes fijarlo en [`../docker-compose.yml`](../docker-compose.yml):
`DNA_AUTO_SETUP: "1"` (por defecto está en `"0"`).

### Paneles (offline, ya se instalan solos)

Al arrancar, el contenedor instala los paneles incluidos en la imagen:

```bash
docker compose run --rm annotator python -m webapp.setup_data --data-root /app/data --only panels
```

`--only panels` instala **solo** los paneles. No uses `--panels` a secas en
versiones de `setup_data` donde es aditivo: añadiría Swiss-Prot/Rhea/ORCA
(~220 MB) aunque solo quieras los paneles. El comando es idempotente y no
necesita red. Árbol resultante en `./data`:

```text
data/db/pfam/panel_focus.hmm
data/membrane/pfam_panel/membrane_panel.hmm
data/rfam_models/bac_ncRNA.cm
data/rfam_models/bac_rRNA.cm
```

El entrypoint hace esta instalación al arrancar, así que normalmente no hay que
lanzar nada. Si tu copia de la app aún no tiene `--only panels`, el entrypoint
avisa y continúa; actualiza a 1.6.1 para que las capas de paneles queden
activas.

### Catálogo KEGG (opcional y grande)

```bash
docker compose run --rm annotator python -m webapp.fetch_kegg --data-root /app/data
```

Solo tiene sentido si vas a usar las pantallas de metabolismo/catálogo; descarga
un volumen grande y no es necesario para anotar un FASTA.

## 6. Verificación

1. **Contenedor sano** (los primeros 60 s puede estar `starting` mientras se
   instalan los paneles):

   ```bash
   docker compose ps
   curl -fsS http://localhost:8501/_stcore/health   # → ok
   ```

2. **Versión de la imagen**:

   ```bash
   docker compose run --rm annotator cat /app/VERSION   # → 1.6.1
   ```

3. **Diagnóstico completo** (Python, paquetes, binarios, datos, paneles,
   permisos; cada fila con motivo y comando de arreglo):

   ```bash
   docker compose run --rm annotator python -m webapp.doctor
   docker compose run --rm annotator python -m webapp.doctor --brief
   ```

   Es informativo: si el doctor no está en tu copia, el comando de verificación
   falla con `No module named webapp.doctor` y no pasa nada; usa `setup_data` y
   la tabla del §3 como referencia. Dentro del contenedor es normal que el
   doctor marque como ⚠️/❌ los **datos del catálogo** y los paquetes opcionales
   que no van en la imagen (ESM, ViennaRNA…): son avisos esperados. El
   entrypoint ya ejecuta `--brief` al arrancar y lo deja en los logs.

4. **Logs del arranque** (resumen de qué hay y qué falta):

   ```bash
   docker compose logs annotator
   ```

   El entrypoint imprime bloques `[ok]` / `[falta]` para paneles, datos y
   herramientas.

## 7. Persistencia de datos y resultados

`docker-compose.yml` monta dos carpetas del host:

```text
./data    → /app/data      (bases, paneles, tablas del proyecto)
./out_fl  → /app/out_fl    (resultados y salidas de la GUI)
```

- Lo que descargues o generes dentro del contenedor queda en tu disco y se
  reutiliza en el siguiente arranque.
- Para respaldar: copia `./data` y `./out_fl`. Para empezar de cero: `docker
  compose down` y borra esas carpetas (perderás datos descargados).
- **Linux:** los archivos creados por el contenedor pertenecen a `root`. Si
  necesitas editarlos, `sudo chown -R "$USER":"$USER" data out_fl` o ejecuta
  los comandos puntuales con `--user "$(id -u):$(id -g)"`.
- **Windows/macOS:** Docker Desktop gestiona los permisos automáticamente al
  compartir la carpeta del proyecto.
- Las rutas `./data` y `./out_fl` son relativas a la carpeta del
  `docker-compose.yml`; ejecuta `docker compose` desde ahí (o usa
  `docker compose -f ruta/completa/docker-compose.yml`).

## 8. Windows y macOS

### Windows 10/11

1. Instala **Docker Desktop** y elige el backend **WSL2**.
2. Comprueba que `docker run hello-world` funciona.
3. Clona el repositorio en una ruta local (evita OneDrive, unidades de red y
   rutas con caracteres raros; mejor `C:\proyectos\DNA_TOKEN_BAC`).
4. Usa PowerShell o Git Bash; `docker compose up --build` funciona igual.

Si el contenedor arranca con un error como `bad interpreter: /usr/bin/env bash^M`
o `no such file or directory`, el clon de Git convirtió el entrypoint a fin de
línea Windows (CRLF). Solución:

```bash
git config --global core.autocrlf input   # antes de clonar (recomendado)
# si ya clonaste, normaliza el archivo en el árbol de trabajo:
sed -i 's/\r$//' docker/entrypoint.sh     # Git Bash / WSL
# o vuelve a clonar después de cambiar core.autocrlf
```

En PowerShell equivale a:
`(Get-Content docker/entrypoint.sh -Raw) -replace "`r`n","`n" | Set-Content -NoNewline docker/entrypoint.sh`.
(Pendiente en el repositorio: añadir `docker/.gitattributes` con
`*.sh text eol=lf` para que Git lo normalice solo en Windows.)

### macOS

- Docker Desktop con Apple Silicon (M1/M2/M3) **construye la imagen nativa
  arm64** a partir de las fuentes: no necesita emulación. La primera
  construcción tarda más porque compila/descarga todo; después es igual de
  rápida que en x86.
- Si compartes archivos con el contenedor, mantén el proyecto bajo tu carpeta
  personal (`~/...`) y no en discos externos con formato no compatible.
- Para desarrollo en segundo plano: `docker compose up -d` y abre
  <http://localhost:8501>.

### Docker Desktop (común)

- Ajusta memoria si tu equipo tiene poca: *Settings → Resources*; la anotación
  CPU funciona con 4 GB, pero 8 GB evita que Streamlit muera en genomas grandes.
- El puerto 8501 se publica en el host; si está ocupado, cambia a
  `"8502:8501"` y abre <http://localhost:8502>.

## 9. Tamaño y rendimiento

- Imagen construida: **~1,3 GB en disco** (base Python + herramientas apt +
  dependencias pip). La primera construcción descarga entre 300 y 500 MB.
- Datos opcionales: ~220 MB (Swiss-Prot, Rhea, ORCA) + ~6 MB de paneles
  incluidos.
- Un genoma bacteriano de ~5 Mb se anota en **1–3 minutos** con 4 núcleos (sin
  GPU); en Apple Silicon el rendimiento es similar al nativo porque la imagen
  se construye arm64.
- El pico de RAM durante la anotación de un FASTA ronda **1–2 GB**.

## 10. Solución de problemas

| síntoma | causa / solución |
|---|---|
| `Ports are not available: address already in use` | el 8501 está ocupado. Cambia el mapeo a `"8502:8501"` en `docker-compose.yml` (o para el otro servicio). |
| `docker compose up` termina de inmediato | revisa `docker compose logs annotator`. Suele ser un error de Streamlit (dependencia o volumen). |
| `health: starting` durante mucho tiempo | normal los primeros 60 s (instala paneles). Si sigue tras 2–3 min: `docker compose logs -f annotator`. Con `DNA_AUTO_SETUP=1` el arranque puede tardar varios minutos descargando. |
| `unhealthy` y la GUI no carga | comprueba RAM libre y que el puerto publish sea el correcto: `curl http://localhost:8501/_stcore/health`. Prueba `docker compose run --rm annotator python -m webapp.doctor`. |
| `docker compose run … setup_data` falla con `Temporary failure in name resolution` | no hay red o hay un proxy. La imagen ya funciona sin esos datos; reintenta desde una red con salida a Internet o copia `./data` desde otra máquina. |
| `pull access denied` / `manifest unknown` al construir | ejecuta `docker compose build --pull` o actualiza Docker Desktop; la imagen se construye en local, no se descarga del registry. |
| `permission denied` al leer `./data` en Linux | archivos creados por `root`: `sudo chown -R "$USER":"$USER" data out_fl`. |
| `bad interpreter: /usr/bin/env bash^M` (Windows) | fin de línea CRLF en el clon: ver §8. |
| La GUI abre pero faltan capas (`[opcional no incluida]`) | es esperado: tRNAscan-SE, ESM/GPU, ViennaRNA, Foldseek y fpocket no van en la imagen; barrnap sí suele instalarse. Instala datos con §5 para homología/metabolismo. |
| Apple Silicon lento con imagen x86 | reconstruye nativa: `docker compose build --no-cache` (Docker usa arm64 por defecto). |
| `./data` u `./out_fl` siguen vacíos tras arrancar | el arranque instala los paneles en `./data`; `./out_fl` solo recibe resultados cuando ejecutas una anotación. Comprueba que lanzas `docker compose` desde la carpeta del compose (las rutas son relativas a él) y mira el `source` real con `docker compose config`. |
| ¿Dónde están mis resultados? | en `./out_fl` y `./data` del host; también descargables desde la GUI. |

Para entrar al contenedor a depurar:

```bash
docker compose run --rm annotator bash
# o, con la app ya arrancada:
docker compose exec annotator bash
```

## 11. Actualizar la imagen

```bash
git pull                         # nueva versión del código
docker compose build --pull      # reconstruye con la base actualizada
docker compose up -d             # reinicia con la imagen nueva
```

- Los volúmenes `./data` y `./out_fl` **no se tocan**.
- La etiqueta de la imagen (`bacterial-dna-annotator:1.6.1`) cambia con la
  versión del proyecto; si quieres liberar espacio de versiones viejas:
  `docker image prune` (solo imágenes sin etiqueta) o
  `docker rmi bacterial-dna-annotator:<versión-vieja>`.
- Reconstrucción limpia si algo quedó corrupto:
  `docker compose build --no-cache && docker compose up -d`.

## 12. Alternativa sin Docker

- **Linux/Ubuntu:** `bash install.sh --with-data` (ver
  [`INSTALL.md`](INSTALL.md)).
- **macOS/Windows nativo:** no es la vía soportada; usa Docker (este documento)
  o WSL2 con Ubuntu y `bash install.sh`.
- Solo la GUI, sin herramientas del sistema: `.venv/bin/python -m streamlit run
  webapp/app.py` tras `pip install -r requirements-annotator.txt`.

---

_Última modificación: 2026-12-01._
