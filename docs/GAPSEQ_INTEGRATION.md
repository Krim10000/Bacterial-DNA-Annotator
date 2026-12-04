# Integración de gapseq como evidencia externa

> **Última modificación:** 2026-11-28
> **Qué es:** ejecución de gapseq en Docker e importación de sus tablas.
> **Qué no es:** gold ni cierre de brechas.

## 1. Instalación

Se usó la imagen Docker oficial:

```bash
docker pull cdiener/gapseq:latest
```

No se instaló R ni sus dependencias en el host.

## 2. Ejecución

```bash
docker run --rm -v "$PWD":/data -w /data cdiener/gapseq:latest \
  gapseq find -p all -b 20 -A diamond \
  data/annotations_ab_initio/GCF_000006985.1_ASM698v1/proteins.faa
```

- `-A diamond` evita el BLAST legacy, que tardaba horas;
- `-p all` considera 1.929 rutas;
- tiempo: **297 s**;
- cobertura ORF: **38,62 %**.

## 3. Importación

```bash
python scripts/validation/115_import_gapseq.py \
  --genome GCF_000006985.1_ASM698v1 \
  --gapseq-dir .scratch/gapseq/G1
```

Salidas:

```text
data/regulation/<genoma>/external_gapseq_pathways.tsv
data/regulation/<genoma>/external_gapseq_reactions.tsv
```

Resultado de prueba:

```text
1.929 rutas evaluadas
  442 con Prediction=TRUE
17.445 hits de reacción
```

Ejemplo:

```text
12DICHLORETHDEG-PWY
Prediction TRUE · completeness 75 · status keyenzyme
3/4 reacciones encontradas
```

## 4. Reglas

- `source=gapseq`;
- `status=external_candidate`;
- no es `trusted`;
- no sobrescribe nuestras brechas;
- no se usa como gold;
- no declara cierre.

## 5. Comparación con lo nuestro

Nuestra tabla de brechas usa metabolito/Rhea; gapseq usa pathway/rxn/EC.
No hay llave 1:1 directa. Para comparar de verdad hay que mapear:

```text
gapseq rxn/EC → Rhea → metabolito
```

Ese mapeo queda pendiente. No se inventó una comparación.

## 6. Créditos

gapseq es GPL-3.0:

- [GitHub](https://github.com/jotech/gapseq)
- [paper](https://doi.org/10.1186/s13059-021-02295-1)

Entra en [`CREDITOS.md`](../CREDITOS.md) y
[`provenance/sources.tsv`](../provenance/sources.tsv).

## 7. Límite

gapseq predice rutas y gap-filling; no demuestra actividad en el organismo.
Su `Prediction=TRUE` no equivale a una ruta cerrada experimentalmente.
