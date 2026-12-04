# Integración de GapMind como evidencia externa

> **Última modificación:** 2026-11-28
> **Qué es:** importación de candidatos de GapMind a un TSV canónico.
> **Qué no es:** gold ni cierre de brechas.

## 1. Ejecución

```bash
# clonar PaperBLAST y bajar los datos de GapMind
# (ver gaps/SETUP; se usó aa.sum.steps)
python scripts/validation/114_import_gapmind.py \
  --genome GCF_000006985.1_ASM698v1 \
  --gapmind-dir .scratch/external/PaperBLAST/tmp/G1
```

Salida:

```text
data/regulation/<genoma>/external_gaps_gapmind.tsv
data/regulation/<genoma>/external_gapmind_pathways.tsv
```

## 2. Resultado de prueba

```text
genoma: GCF_000006985.1_ASM698v1
steps:  209
rutas:   18
```

Ejemplo:

```text
arg / argA / NP_... / score 2 / high / external_candidate
```

## 3. Reglas

- `source=GapMind`;
- `status=external_candidate`;
- no entra como `trusted`;
- no sobrescribe nuestro `gap_interpretation`;
- no se usa como gold;
- no declara cierre.

## 4. Comparación

GapMind trabaja por **paso de biosíntesis**; nuestra tabla de brechas trabaja
por **metabolito/reacción**. No hay una llave 1:1 directa.

Por eso:

```text
comparación directa de pasos: no evaluable sin mapeo
comparación de rutas:       posible, pero no implementada
```

Antes de comparar hay que mapear:

```text
GapMind pathway/step → Rhea/EC → metabolito
```

Ese mapeo es el siguiente paso, no algo que se deba asumir.

## 5. Créditos

GapMind/PaperBLAST es GPL-3.0. Entra en:

- [`CREDITOS.md`](../CREDITOS.md)
- [`provenance/sources.tsv`](../provenance/sources.tsv)

No se redistribuyen sus datos ni modelos dentro del repositorio.

## 6. Límite

GapMind es fuerte en biosíntesis de aminoácidos; no cubre todos los metabolismos
ni la regulación. Su candidato no demuestra actividad en el organismo.
