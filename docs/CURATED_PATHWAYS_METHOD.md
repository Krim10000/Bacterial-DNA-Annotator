# Método de rutas curadas por especie

> **Última modificación:** 2026-11-29
> **Módulo:** [`modules/curated_pathways`](../modules/curated_pathways/README.md)
> **Pregunta:** ¿cómo reconstruir los pasos de una ruta en una bacteria sin
> copiar K-12 y sin rellenar brechas?

## 1. Principio

Una ruta no se reconstruye “parecido a K-12”. Se reconstruye contra una
**plantilla curada** de pasos y con la evidencia del **propio genoma**:

```text
plantilla curada (target_id, map_id, rhea, ec, priority)
        +
proteoma del genoma consultado
        +
anotación directa / accesiones / homología opcional
        =
un candidato por paso, o un estado explícito de falta de evidencia
```

La plantilla no aporta secuencias ni genes. Aporta la lista de pasos que el
proyecto decidió priorizar. El genoma consultado aporta todas las proteínas.

## 2. Unidad de análisis

- **Paso:** una fila de `targets.tsv`. Un paso puede tener varias EC y varias
  Rhea alternativas; cualquiera de ellas puede sostenerlo.
- **Ruta:** agrupación por `map_id` + `pathway`.
- **Candidato:** la mejor proteína del genoma para ese paso, con su método y
  procedencia.

No se crean pasos que no estén en la plantilla. No se añaden enzimas de otra
ruta para “cerrar” una ruta incompleta.

## 3. Algoritmo

```text
1. Leer targets.tsv; conservar P1/P2/P3.
2. Ordenar por prioridad, map_id y orden de archivo; aplicar max_steps.
3. Leer proteins.faa y, si existe, genes.tsv.
4. Enlazar gen–proteína solo por gene_id/locus_tag exactos.
5. Cargar rhea2uniprot_sprot.tsv solo para las Rhea de la plantilla.
6. Para cada paso:
   a. buscar EC directa en proteína o gen;
   b. si no, buscar accesión directa del gen en el mapa Rhea;
   c. si no, y si hay DIAMOND + base + mapa, buscar homología;
   d. clasificar el resultado sin rellenar nada.
7. Agregar por ruta y escribir TSV + resumen + manifiesto.
```

### 3.1 Evidencia directa

La EC se busca en dos sitios:

```text
genes.tsv: columna ec
proteins.faa: cabecera [EC:1.2.3.4], EC=1.2.3.4, ...
```

El enlace gen–proteína no usa orden ni vecindad. Solo `gene_id`, `locus_tag` o
`protein_id` (si la tabla lo trae) iguales al identificador de la proteína. Si
no hay enlace, la EC del gen no se asigna a una proteína y no se inventa el
candidato.

La accesión UniProt de `genes.tsv` se cruza con `rhea2uniprot_sprot.tsv`. Si la
accesión aparece para una Rhea del paso, el candidato es directo. No se transfiere
una EC desde la accesión: Rhea decide la correspondencia.

### 3.2 Homología opcional

Solo se ejecuta si existen las tres piezas:

```text
binario diamond
data/db/swissprot.dmnd
data/metabolism/rhea2uniprot_sprot.tsv
```

La búsqueda es `diamond blastp` con salida tabular. Cada hit aporta:

```text
query, subject, pident, aln_len, qlen, evalue, bitscore
```

La cobertura se calcula como:

```text
coverage = min(1, aln_len / qlen)
```

Un hit solo puede sostener un paso si su accesión de sujeto aparece para una
Rhea del paso. Si no aparece, no se usa aunque la identidad sea alta. La EC no se
transfiere por homología.

## 4. Estados

### 4.1 Estado por paso

| Estado | Condición | Lectura correcta |
|---|---|---|
| `complete` | EC directa, Rhea directa o hit DIAMOND con `identity >= min_identity` y `coverage >= min_coverage` | hay evidencia de una enzima candidata; **no** prueba función |
| `partial` | solo hay hit DIAMOND por debajo de algún umbral | evidencia débil; **no** es un paso funcional |
| `no_homolog` | se comprobó contra referencias para **todas** las Rhea del paso y no hubo hit | no hubo hit; **no** prueba ausencia |
| `not_checked` | falta DIAMOND, base, mapa, referencias para alguna Rhea, o el paso no tiene Rhea | deuda de datos; **no** es ausencia |

Un paso con `no_homolog` puede ser:

```text
gen no anotado
proteína divergente
gen en un plásmido no incluido
ausencia real
dependencia ecológica (Black Queen)
```

El módulo no decide cuál. Solo declara que no encontró evidencia.

### 4.2 Estado por ruta

```text
complete      todos los pasos complete
partial       al menos un complete o partial, pero no todos complete
no_homolog    ningún complete/partial y todos no_homolog
not_checked   ningún paso comprobado, o mezcla con not_checked
```

`partial` **no** significa “ruta casi funcional”. Significa “hay una parte con
evidencia y otra sin ella”.

## 5. Cobertura

```text
n_missing         = n_steps - n_complete - n_partial
                  = n_no_homolog + n_not_checked
coverage_fraction = n_complete / n_steps
```

Los `partial` no suman a `coverage_fraction`. Esta decisión es intencional: un
hit débil no cubre un paso y no debe inflar la completitud. El resumen publica
además `n_no_homolog` y `n_not_checked` para que la cobertura sea auditable.

Ejemplo:

```text
n_steps = 4, n_complete = 2, n_partial = 1, n_no_homolog = 1
coverage_fraction = 0.5
status = partial
n_missing = 2
```

## 6. Umbrales

| Opción | Default | Significado |
|---|---:|---|
| `min_identity` | 30 % | identidad mínima para aceptar la transferencia |
| `min_coverage` | 0.70 | fracción de la proteína consultada alineada |
| `max_steps` | 0 (todos) | límite de pasos para pruebas o ejecuciones acotadas |
| `threads` | 4 | hilos de DIAMOND |

Los umbrales no convierten un hit en función. Solo separan `complete` de
`partial`. Un hit que no pasa queda registrado con sus valores, de modo que se
puede recalcular el juicio sin volver a buscar.

## 7. Referencias incompletas

Si una Rhea del paso no tiene ninguna accesión en
`rhea2uniprot_sprot.tsv`, la búsqueda de homología no puede transferirla. En ese
caso el paso no se marca `no_homolog`; se marca:

```text
not_checked
evidence = reference_gap=RHEA:...;diamond=no_hit
```

La diferencia importa: `no_homolog` afirmaría que se buscó y no se encontró;
`reference_gap` dice que la referencia no permitía buscar.

## 8. Plantilla y taxón

La plantilla actual (`targets.tsv`) no tiene columna de taxón. El módulo escribe
`template_taxon = taxon_not_annotated` y lo advierte. Si en el futuro la
plantilla añade `template_taxon` o `taxon`, el valor se propaga tal cual.

Esto evita dos errores:

- presentar una plantilla curada como si fuera un genoma de referencia;
- asumir que una ruta de K-12 representa a todas las bacterias.

## 9. Lo que el método no hace

- No hace gap filling.
- No usa K-12 como plantilla universal.
- No infiere EC por homología.
- No une gen y proteína por posición.
- No convierte `not_checked` en `no_homolog`.
- No convierte `partial` en `complete`.
- No calcula flujo, FBA, cinética ni termodinámica.
- No valida con experimentos.
- La plantilla actual tiene 17 pasos P1/P2; P3 se acepta, pero no hay filas P3
  en `targets.tsv`.

## 10. Reproducibilidad

```bash
python -m modules --selftest curated_pathways
python -m pytest tests/test_curated_pathways.py -q
```

La autoprueba usa un TSV/FASTA temporal mínimo. Las pruebas no usan red ni
ejecutan DIAMOND real. El manifiesto `run.json` guarda parámetros, entradas,
estado de DIAMOND, conteos y reglas.

## 11. Benchmark

**Estado:** `partial` · **Gold:** `no_gold` por especie.

La métrica es cobertura de pasos con evidencia de enzima. No hay gold universal
de rutas funcionales para bacterias y K-12 no se extrapola. Cualquier F1
calculado solo tendría sentido dentro de la especie para la que exista gold
experimental.

## 12. Lectura de resultados

```text
complete  → “hay una enzima candidata para este paso”
partial   → “hay un hit débil; no alcanza para sostener el paso”
no_homolog→ “no hubo hit en la referencia disponible”
not_checked→ “no se pudo comprobar”
```

Ninguna de las cuatro etiquetas significa “la ruta funciona”. La validación
sigue siendo bioquímica, genética o de complementación.
