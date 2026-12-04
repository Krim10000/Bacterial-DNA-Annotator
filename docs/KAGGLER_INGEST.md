# Ingesta incremental de Kaggler

> **Contexto:** Kaggler sigue en construcción por bloques pequeños. No hay que
> esperar al final: cada bloque se puede indexar y sumar al catálogo.

---

## 1. Qué hace

`99_ingest_kaggler.py`:

1. escanea `data/Kaggler/*.zip`;
2. lee `metrics.tsv` de cada bloque;
3. mapea accesión → `UNCHAR_UNIQUE_3931.tsv` (genoma/proteína);
4. calcula tier A/B/C;
5. reconstruye `kaggler_catalog.tsv` y cobertura.

No extrae los PDB: guarda `block` + `pdb_member` para leerlos desde el zip.

---

## 2. Resultado actual

| Métrica | Valor |
|---|---:|
| Bloques | 17 |
| Estructuras | **1.713** |
| Blancos desconocidos | 3.931 |
| AFDB existente | 1.196 |
| Kaggler | 1.713 |
| Unión | **2.907 (74,0 %)** |
| Sin estructura | **1.024** |
| Tier A (pLDDT≥0,80, pTM≥0,70) | **616** |
| Tier B (pLDDT≥0,70) | **597** |
| Tier C (pLDDT<0,70) | **500** |

Cobertura por genoma: `genome_coverage.tsv`.

---

## 3. Qué funciona

1. **Incremental:** cada zip nuevo se suma al rerun.
2. **Idempotente:** el catálogo se reconstruye, no se duplica.
3. **Mapeo a genoma/proteína** vía manifest.
4. **Tiers de calidad** para no mezclar pLDDT bajo con sitios finos.
5. **Cobertura por genoma** y huecos explícitos.
6. **Trazabilidad:** bloque, zip, member.

---

## 4. Qué no funciona

- Kaggler está incompleto: **1.024 blancos sin estructura**.
- No se extraen PDBs; algunos consumidores esperan archivo.
- pLDDT/pTM **no prueban función ni sitio**.
- No hay mapeo Kaggler → ruta/CASE/lazo todavía.
- No hay features UniProt/P2Rank/AlphaFill en el catálogo.
- Tier C es baja confianza: se pliega/mejora; no usar para residuos catalíticos hasta que suba pLDDT/pTM.
- El manifest puede tener accesiones duplicadas en genomas; se conserva la
  primera y `n_genomes`.

---

## 5. Reproducir

```bash
python scripts/sigma/99_ingest_kaggler.py
```

Salidas:

```text
data/sigma/structures/kaggler_catalog.tsv
data/sigma/structures/kaggler_summary.json
data/sigma/structures/kaggler_report.md
data/sigma/structures/genome_coverage.tsv
```

---

## 6. Próximo paso

1. Extraer PDBs solo para tier A/B (opcional).
2. Mapear features UniProt a estructura.
3. AlphaFill/P2Rank para tier A.
4. Cruzar con `pathway_loops` y `site_cases`.
5. Priorizar los 1.024 faltantes por ruta/operón.

---

## 7. Frase

**Kaggler ya está integrado como catálogo incremental: 1.713 estructuras,
2.907/3.931 blancos cubiertos con AFDB, 616 tier A. Lo que falta no es el
catálogo, es usar los tiers A/B para sitios y conectar esas estructuras a rutas
y lazos.**

---

_Última modificación: 2026-11-26._
