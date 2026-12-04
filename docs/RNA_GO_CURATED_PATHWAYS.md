# ARN, GO y rutas curadas por especie

> **Última modificación:** 2026-11-29
> **Pregunta:** ¿Infernal está como anotador de ARN? ¿Cómo se generalizan GO y
> rutas a una especie nueva sin sobreinterpretar el gold?

## 1. Infernal: sí

Herramientas:

```text
/usr/bin/cmsearch
/usr/bin/cmscan
```

Paneles locales:

```text
data/rfam_models/bac_rRNA.cm      2,9 MB
data/rfam_models/bac_ncRNA.cm     1,5 MB
```

Módulos:

| Módulo | Uso de Infernal | Estado |
|---|---|---|
| `rrna` | `cmsearch --rfam --cut_ga` contra `bac_rRNA.cm`; `barrnap` como respaldo | disponible |
| `ncrna_go` | lee features ncRNA de `cmsearch_rfam` y las cruza con Rfam→GO | disponible |
| pipeline base | `webapp/ncrna_layer.py` usa `cmsearch` contra `bac_ncRNA.cm` | disponible si hay panel |

Salidas de `rrna`:

```text
out/rrna/rrna.tsv
out/rrna/rrna_summary.json
```

Campos:

```text
genome, contig, type, start, end, strand, product,
source, score, evalue, rfam, model
```

La estrategia `recall` prioriza copias; `exact` prioriza bordes de Infernal.
No se inventa un rRNA si no hay hit.

## 2. Gold: pocas especies

El gold real es limitado:

```text
RegulonDB   E. coli K-12
DBTBS       B. subtilis
PAE         conjuntos piloto
```

No hay gold universal para los 400 ni para cualquier FASTA.

Por eso:

- `validation` no calcula un F1 universal;
- `control_loops` valida K-12, no todas las especies;
- `pocket_*` no tiene gold bacteriano de función;
- una métrica K-12 no se extrapola a una especie nueva.

## 3. GO: cómo se generaliza hoy

`go_mf_cc`:

```text
gen / accesión UniProt
→ índice GOA SQLite
→ GO MF/CC
```

Campos conservados:

```text
evidence, evidence_class, source, taxon, assigned_by
```

`go_bp`:

```text
MF → BP por go.obo (GO_REF:0000108)
```

`labels`:

```text
GO + KEGG + EC + léxico
```

`ncrna_go`:

```text
feature ncRNA → familia Rfam → GO
```

### Límite actual

Hoy la generalización es por **accesión UniProt/GOA**, no por ortología
explícita entre el proteoma nuevo y proteomas curados.

No hay todavía un paso general:

```text
proteoma nuevo
→ DIAMOND/RBH contra proteomas curados
→ transferencia GO con ISS/IEA
→ taxón fuente, identidad, cobertura y evidencia
```

Hay un caso especial para *B. subtilis* (`_bsu_acc_by_gene`), pero no es un
mecanismo general.

### Regla necesaria

Una GO transferida debe llevar:

```text
source_taxon
source_genome
identity
coverage
evidence = ISS / IEA
assigned_by
```

No se presenta como curada en la especie nueva. Es **transferencia**, no
anotación experimental.

## 4. Rutas metabólicas curadas por especie

`metabolism` hace:

```text
proteínas
→ DIAMOND vs Swiss-Prot
→ accesiones
→ Rhea
→ reacciones
→ brechas
```

Eso no es una ruta curada específica de la especie.

`targets` tiene una curaduría P1/P2/P3:

```text
target_id, map_id, pathway, target, tier, priority, rhea, ec
```

Pero no se usa todavía como **plantilla de ruta** para mapear un proteoma nuevo
paso a paso.

### Lo que falta

Un módulo `curated_pathways`:

1. cargar plantillas curadas:
   - `targets.tsv` del proyecto;
   - Rhea/EC/MetaCyc con procedencia;
   - rutas de K-12, B. subtilis y otras bacterias conocidas, sin asumir que son
     universales;
2. mapear el proteoma nuevo:
   - DIAMOND/RBH + HMM;
   - EC/Rhea;
   - identidad, cobertura y taxón;
3. producir por especie:

```text
pathway_id
step_id
curated_template
template_taxon
candidate_gene
identity
coverage
status = complete | partial | no_homolog | not_checked
evidence
```

4. no rellenar la brecha:
   - `no_homolog` no es “no existe”;
   - `partial` no es “ruta funcional”;
   - no se copia una ruta de K-12 sin transferencia verificable.

## 5. Principio

```text
K-12 y otras bacterias curadas son plantillas, no verdad universal.
GO se transfiere con evidencia y procedencia.
Rutas se reconstruyen por especie, no se copian.
El gold K-12 no valida una especie nueva.
```

## 6. Estado

```text
Infernal                    ✅
rrna/ncRNA                  ✅
GOA con taxón/evidencia      ✅
GO por ortología general     ❌
plantillas de ruta curadas   ❌
curated_pathways             ❌
gold universal               ❌ (no existe)
```

## 7. Próximo paso

Crear `curated_pathways` y `go_orthology` como productores del DAG:

```text
proteins
→ go_orthology
→ GO transferida con ISS/IEA y taxón

proteins + targets/templates
→ curated_pathways
→ pathway_status por especie
```

Sin gold universal y sin presentar transferencias como curación local.

## Reconstrucción y conservación

Ver [`RECONSTRUCTION_FROM_DNA.md`](RECONSTRUCTION_FROM_DNA.md):
GO es pista, no cierre; conservación de materia; faltantes explícitos.
