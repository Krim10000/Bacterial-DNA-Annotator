# P2Rank sobre sigma factors

> **Objetivo:** generar pockets para sigma, no para blancos desconocidos.
>
> El catálogo Kaggler **no contiene sigma**; hay que bajar estructuras AFDB/PDB
> y correr P2Rank aparte.

---

## 1. Universo

| Métrica | Valor |
|---|---:|
| Sigma factors | 5.993 |
| Sigma contables | 2.135 |
| Accesiones UniProt únicas | **211** |

Los 5.993 sigma colapsan a 211 estructuras únicas por accesión.

## 2. Comando

```bash
cd /home/camilo/Documentos/GitHub/DNA_TOKEN_BAC/dna_poc

python scripts/sigma/116_sigma_p2rank_queue.py \
  --max-cpu 90 \
  --poll-seconds 2700
```

- `nice -n 19`;
- 1 estructura por vez;
- si CPU >90 %, espera 45 min y vuelve a medir;
- si `predictions.csv` existe, salta;
- lock `.sigma_p2rank.lock` para no duplicar.

## 3. Manifest

```text
data/sigma/structures/sigma_structure_manifest.tsv
```

Columnas:

```text
genome
gene_id
gene_name
sigma_type
countable
accession
structure_path
pdb_status
p2rank_dir
p2rank_status
```

## 4. Salidas

```text
data/sigma/structures/sigma_afdb/<acc>.pdb
data/sigma/structures/sigma_p2rank/<acc>/*_predictions.csv
data/sigma/structures/sigma_pockets.tsv
data/sigma/structures/sigma_p2rank_summary.json
```

## 5. Estado actual

- Manifest: 5.993 filas.
- Accesiones únicas: 211.
- Procesadas: **209**; sin AFDB: **2** (`P43344`, `Q26544`).
- Pockets: **7.895**.
- Sigma genes con pocket: **2.790**.
- Sigma contables con pocket: **1.439/2.135**.
- `sigma_pockets.tsv` generado.

## 6. Límites

- AFDB puede no tener la accesión; se marca `no_pdb`.
- Sigma de baja confianza no se descarta: se marca.
- Pocket de sigma **no es promotor**.
- No hay complejo sigma–ADN ni sigma–anti-sigma en este lote; la literatura sí tiene ejemplos.
- No reemplaza el modelado GPU.

## 7. Frase

**211 estructuras cubren 5.993 sigma; P2Rank corre de a una con guardia de CPU
y se reanuda por `predictions.csv`. Un pocket de sigma no es un promotor.**

---

_Última modificación: 2026-11-27._
