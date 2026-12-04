# Método: transferencia de GO por ortología

> **Última modificación:** 2026-11-29
> **Pregunta:** ¿qué términos GO MF/CC se pueden transferir a un proteoma nuevo
> sin inventar anotación local?
> **Respuesta:** los que tienen accesión propia en GOA o un *reciprocal best
> hit* verificable contra una referencia curada, siempre con procedencia.

## Principio

```text
proteoma nuevo
  ├─ accesión UniProt propia ──► GOA de esa accesión (evidencia original)
  └─ sin accesión ──► DIAMOND vs Swiss-Prot ──► RBH ──► GOA de la referencia
                                                        (ISS o IEA)
```

La segunda ruta es una **inferencia por homología**, no una curación del gen
nuevo. El código de evidencia se degrada a `ISS` (o se conserva como `IEA` si
la fuente era electrónica) y `assigned_by` pasa a `go_orthology`.

## Algoritmo

1. Leer `data/annotations_ab_initio/<genoma>/proteins.faa` y, si existe,
   `data/regulation/<genoma>/genes.tsv`.
2. Unir por `protein_id`/`gene_id` y conservar `gene_name` y `acc`.
3. Cargar `data/labels/go_mf_cc/goa.sqlite` completo en memoria
   (`accesión → filas GOA`).
4. Para cada gen con accesión propia:
   - si la accesión tiene filas, emitir `direct` con la evidencia original;
   - si no tiene filas, emitir `no_data`.
5. Para cada gen sin accesión y con secuencia, escribir una consulta FASTA y
   ejecutar DIAMOND `blastp` contra `data/db/swissprot.dmnd` con `outfmt 6`
   (incluye `qlen` y `stitle`; el taxón se toma de `staxids` si existe o de
   `OX=` en la descripción del hit).
6. Calcular `coverage = (qend - qstart + 1) / qlen`.
7. Filtrar por `min_identity` y `min_coverage`.
8. Calcular RBH: mejor sujeto por consulta y mejor consulta por sujeto, con
   desempate estable por bitscore, e-value y accesión. `max_targets` limita los
   sujetos considerados por consulta.
9. Para cada hit que pasa:
   - buscar las filas GOA de la accesión del sujeto;
   - si `allow_iea=false`, descartar filas `IEA`;
   - si quedan filas, emitir `transferred` con `ISS`/`IEA`;
   - si no quedan, emitir `no_data` conservando identidad, cobertura y
     `with_from`.
10. Para genes sin accesión y sin hit/RBH, emitir `not_checked`.
11. Escribir el TSV canónico y un resumen JSON con parámetros y procedencia.

## Estados

| Estado | Condición | ¿Es negativo? |
|---|---|---|
| `direct` | accesión propia con GOA | no |
| `transferred` | hit RBH con GOA transferible | no |
| `not_checked` | sin accesión y sin hit/búsqueda | no |
| `no_data` | consultado, sin GO transferible | no |

Una fila sin `go_id` no es una anotación: es la declaración explícita de que no
se transfirió nada.

## Procedencia

```text
source          GAF/fuente GOA original
source_taxon    taxón de la referencia (GOA, staxids o OX=)
source_genome   swissprot u otra referencia
identity        pident DIAMOND (0–100)
coverage        fracción de la consulta alineada (0–1)
with_from       UniProtKB:<accesión de referencia>
assignment      direct | transferred | not_checked | no_data
assigned_by     GOA original (direct) | go_orthology (transferred)
```

`source_genome` y `with_from` permiten reconstruir de dónde salió cada término.
No se copia un GO de una especie a otra sin dejar esa traza.

## Parámetros

| Parámetro | Default | Efecto |
|---|---|---|
| `min_identity` | 40 % | descarta homólogos débiles |
| `min_coverage` | 0.70 | evita transferir desde un fragmento |
| `allow_iea` | `true` | incluye evidencia electrónica de la referencia |
| `max_targets` | 5 | limita dianas por consulta antes del RBH |
| `threads` | 4 | hilos de DIAMOND |

## Por qué no hay un gold universal

GOA está curado por especie y por accesión. Para un genoma nuevo no existe un
conjunto GO independiente y completo contra el cual medir precisión. K-12 u
otra especie curada son **prior**, no verdad universal. Por eso el benchmark es
`partial`/`no_gold`: se mide cobertura y estados, no una exactitud absoluta.

## Limitaciones

- RBH no demuestra ortología funcional ni reacción catalítica.
- `ISS` e `IEA` no son evidencia experimental.
- Un homólogo puede tener la misma familia pero distinta especificidad.
- `no_data` puede deberse a que la referencia no tiene GO, no a que el gen no
  tenga función.
- `not_checked` puede deberse a falta de DIAMOND, de base o de secuencia.
- Solo MF/CC: no se propaga BP ni se infiere desde rutas.
- El panel de proteomas bacterianos curados adicional a Swiss-Prot es `TODO`.
- El artefacto `go_orthology` está registrado en `modules/artifacts.py`; la
  ejecución GUI escribe en `out/`, no en `data/labels/`.

## Reproducir

```bash
python -m modules --selftest go_orthology
python -m pytest tests/test_go_orthology.py -q
```

Las pruebas usan SQLite/TSV temporales e hits inyectados; no ejecutan DIAMOND ni
usan red.

## Documentación relacionada

- [Ficha del módulo](../modules/go_orthology/README.md)
- [GO MF/CC por accesión](GO_MF_CC.md)
- [Créditos](../CREDITOS.md)
