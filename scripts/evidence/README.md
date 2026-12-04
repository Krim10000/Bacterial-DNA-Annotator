# Evidencia de brechas (componente)

> **Última modificación:** 2026-11-27
> **Tipo:** componente de pipeline (sin `module.py`) · **Categoría:**
> metabolismo/evidencia
> **Entrada:** brechas `unknown` + proteomas · **Salida:** evidencia
> homología+dominio por brecha

## Qué hace

Resuelve, para cada brecha metabólica que la red no explica, si existe una
enzima candidata en el genoma que la red no mapeó. Cruza dos señales
independientes:

- **homología** con enzimas productoras no eucariotas (DIAMOND, todos los hits);
- **dominio Pfam** esperado para esa reacción (hmmscan contra un panel mínimo).

El resultado no cierra la brecha: la clasifica como `homolog+dominio`,
`homolog_weak`, `domain_only` o `unknown`, con umbrales declarados.

## Entradas y salidas

| Entrada | Uso |
|---|---|
| `review/gap_review.tsv` | brechas `unknown` priorizadas |
| `REVIEW_QUEUE.tsv` | prioridad alta/media |
| `data/db/uniprot_sprot.fasta` | secuencias y organismo de productores |
| `data/taxdump/` | separar eucariota/procariota |
| `data/annotations/<genoma>.faa.gz` | proteoma NCBI |
| `data/annotations_ab_initio/` | proteoma ab initio |
| InterPro/Pfam API | HMM de las familias esperadas |

| Salida | Contenido |
|---|---|
| `data/metabolism/evidence/gap_evidence.tsv` | 12 columnas de contrato |
| `data/metabolism/evidence/summary.json` | conteos, métodos, límites y hash |
| `data/metabolism/evidence/README.md` | informe del lote |

## Herramientas y bases de datos

| Recurso | Uso | Licencia | Crédito |
|---|---|---|---|
| **DIAMOND** | homología all-hits | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **HMMER** | hmmscan del panel Pfam | BSD-3-Clause | [Eddy 2011](https://doi.org/10.1371/journal.pcbi.1002195) |
| **Pfam / InterPro** | dominios esperados | CC0 / términos EBI | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **UniProt / Swiss-Prot** | productores y secuencias | CC BY 4.0 | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **NCBI Taxonomy** | eucariota/procariota | datos públicos | [NCBI](https://www.ncbi.nlm.nih.gov/) |
| **Rhea** | reacción de la brecha | CC BY 4.0 | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |

## Cómo se ejecuta

```bash
bash scripts/evidence/run_all.sh 7
```

Reanudable: caché de Pfam, HMMs descargados y crudos de DIAMOND/hmmscan.

## Límites

- Homología + dominio no prueban actividad ni dirección de la reacción.
- Un `domain_only` puede ser una enzima con otra especificidad.
- La base de productores se limita a UniProt/Swiss-Prot; enzimas de linajes
  raros pueden faltar.
- Los umbrales (`pident`, `qcov`, `evalue`) son declarados, no universales.
- No reemplaza la validación experimental ni la medición de flujo.

## Documentación relacionada

- [Evidencia contextual](../../docs/CONTEXTUAL_EVIDENCE.md)
- [Brechas y cierres](../../docs/BREACH_CLOSURE.md)
- [Ausencia y hipótesis](../../docs/ABSENCE_HYPOTHESES.md)
- [Módulos](../../modules/README.md)
