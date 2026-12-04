# Paneles curados incluidos en el repositorio

> **Última modificación:** 2026-12-01
> **Qué es:** una copia comprimida de los paneles pequeños que necesitan las
> capas de anotación. Se incluyen para que `bash install.sh --full` funcione sin
> descargar Pfam-A (~600 MB) ni Rfam.cm (~315 MB).
> **Licencias:** Pfam y Rfam son **CC0** (dominio público); estos recortes se
> pueden redistribuir. El resto de bases del proyecto no se incluye
> (ver [`DATA_NOTICE.md`](../../DATA_NOTICE.md)).

## Qué contiene

| Panel | Archivo | Destino al instalar | Modelos | Lo usa |
|---|---|---|---|---|
| Dominios del camino C | `panel_focus.hmm.gz` | `data/db/pfam/panel_focus.hmm` | 18 | `webapp/domain_layer.py` |
| Membrana/transporte/secreción | `membrane_panel.hmm.gz` | `data/membrane/pfam_panel/membrane_panel.hmm` | 256 | `webapp/membrane_layer.py` |
| ncRNA bacteriano | `bac_ncRNA.cm.gz` | `data/rfam_models/bac_ncRNA.cm` | Rfam | `webapp/ncrna_layer.py` |
| rRNA bacteriano | `bac_rRNA.cm.gz` | `data/rfam_models/bac_rRNA.cm` | Rfam | `webapp/rrna_calling.py`, `modules/rrna` |

`manifest.json` es la fuente de verdad: ruta de origen, destino, `sha256`,
formato y consumidores. `membrane_panel_models.tsv` es la lista curada de
modelos Pfam del panel de membrana (la usa el generador).

## Instalación

```bash
python -m webapp.setup_data --data-root data --panels
# o, dentro del instalador:
bash install.sh --full        # herramientas + datos + paneles + lanzador
bash install.sh --with-panels # solo los paneles incluidos (sin red)
```

Los `.hmm` se pasan por `hmmpress` si `hmmpress` está disponible (lo instala
`install.sh --with-tools`, paquete `hmmer`); `hmmscan` exige la base
“presionada”. Los `.cm` los usa `cmsearch` directamente (paquete `infernal`).

## Regenerar los paneles

Los paneles son recortes de una versión concreta de Pfam/Rfam, no un catálogo
completo:

- **Membrana:** `python3 scripts/membrane/02_build_pfam_panel.py` partiendo de
  un `Pfam-A.hmm` local.
- **ncRNA:** `bash scripts/rrna/00_build_ncrna_panel.sh Rfam.cm` (necesita
  `cmfetch` de Infernal).
- **rRNA:** `webapp/rrna_calling.py` documenta la lista de modelos; se extraen
  con `cmfetch` de `Rfam.cm`.
- **Dominios C:** recorte de 18 modelos con `hmmfetch` desde `Pfam-A.hmm`; la
  lista está en el propio panel (`grep '^NAME' panel_focus.hmm`).

Al regenerarlos, actualiza `manifest.json` (fecha, versión de la base y
`sha256`) y vuelve a comprimir con `gzip -9`.

## Por qué no se incluye el catálogo del proyecto

Los 400 genomas, RegulonDB, KEGG y las tablas derivadas pesan >20 GB y tienen
licencias que impiden redistribuirlos. La app arranca y anota FASTA sin ellos;
los modos de catálogo avisan y explican cómo generarlos
([`data/README.md`](../../data/README.md)).
