# LMetalSite local: entorno y lanzador

## Qué es

Predictor de sitios de unión de metales (Zn, Ca, Mg, Mn) a partir de secuencia,
basado en ProtT5-XL. En este proyecto produce `lmetalsite_all_predictions.csv`,
que `129_lmetalsite_map.py` mapea a los pockets de P2Rank.

## Versiones exactas (las del repo oficial)

```text
Python        3.8
torch         1.7.1
transformers  4.17.0
tokenizers    0.11.6
numpy         1.19.5
pandas        1.3.5
sentencepiece 0.1.96
```

## Descarga del modelo (una sola vez)

LMetalSite necesita dos piezas externas que **no se redistribuyen** con este
repositorio:

| Pieza | Dónde se obtiene | Tamaño / nota |
|---|---|---|
| Código y modelos LMetalSite | <https://github.com/biomed-AI/LMetalSite> | licencia **CC BY-NC-ND 4.0**; uso interno no comercial, sin modificarlo ni redistribuirlo |
| Pesos **ProtT5-XL-UniRef50** | <https://huggingface.co/Rostlab/prot_t5_xl_uniref50> | ~11,3 GB en disco (descarga ~5,3 GB); alternativa: guía <https://github.com/agemagician/ProtTrans> |
| Servidor web (opcional, sin modelo local) | <http://bio-web1.nscc-gz.cn/app/lmetalsite> | para pocas secuencias; la app no lo llama automáticamente |

**Opción de un solo comando (recomendada):**

```bash
cd dna_poc
scripts/structure/run_lmetalsite.sh --bootstrap
```

Clona el repo (si falta), descarga ProtT5-XL (~11,3 GB, con `huggingface-cli`
o `curl`), crea el entorno Python 3.8 y verifica. Para solo los pesos:
`--download-model`; para solo el entorno: `--setup`.

Comandos manuales (desde `dna_poc/`):

```bash
# 1) código oficial (solo lectura; sin modificar)
git clone https://github.com/biomed-AI/LMetalSite .scratch/vendor/lmetalsite

# 2) pesos ProtT5-XL (elige una opción)
huggingface-cli download Rostlab/prot_t5_xl_uniref50 \
  --local-dir .scratch/models/Prot-T5-XL-U50
#   o con Python:
#   python3 -c "from huggingface_hub import snapshot_download; #   snapshot_download('Rostlab/prot_t5_xl_uniref50', #   local_dir='.scratch/models/Prot-T5-XL-U50')"

# 3) entorno Python 3.8 + torch 1.7
scripts/structure/run_lmetalsite.sh --setup
scripts/structure/run_lmetalsite.sh --probe
```

El lanzador también acepta `--download-model` (usa `huggingface-cli` si está
disponible; si no, imprime estas instrucciones). No descarga nada sin ese flag
ni con `--setup`.

## Lanzador

```bash
scripts/structure/run_lmetalsite.sh --setup      # crea/repara el entorno (una vez)
scripts/structure/run_lmetalsite.sh --probe      # prueba de humo, 2 secuencias
scripts/structure/run_lmetalsite.sh --fasta x.fa --out out/ --threads 2
```

- El entorno vive en `.scratch/venvs/lmetalsite`; Python 3.8 lo instala `uv`
  en `.scratch/uv-python` (no toca el sistema).
- Los pesos ProtT5-XL (11 GB) están en `.scratch/models/Prot-T5-XL-U50`.
- Coste medido en CPU: **~2 min por secuencia** y **~17 GB de RAM de pico**.
- `LMETALSITE_THREADS` ajusta los hilos por defecto.

## Cuándo hay que recrear el entorno

Si falta `.scratch/venvs/lmetalsite` (pasó el 2026-11-30), `146_kaggler_block.py`
detecta la ausencia y sigue **sin** metales, en vez de fallar. El lanzador y
`--setup` lo reconstruyen en unos minutos si la caché de `uv` está caliente
(~740 MB de torch la primera vez).

## Límites

- Predicción por residuo, no unión demostrada; el set de validación no separó
  metales de controles.
- El tier de estructura (pLDDT) y el tier de metal son cosas distintas.

---

_Última modificación: 2026-11-30._
