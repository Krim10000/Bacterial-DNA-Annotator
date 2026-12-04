# Transferencia de anotación de TF por ortología

> **Última modificación:** 2026-12-01

## Qué se probó

Transferir rol/efector documentado de K-12 a B. subtilis usando DIAMOND
proteína–proteína, no nombres de genes.

```bash
python tools/regulation/transfer_tf_annotation.py \
  --reference ecoli_k12 --target subtilis
```

Filtros:

```text
identidad >= 50 %
cobertura >= 0,6
mejor hit
TF candidato en el genoma destino
```

## Resultado real

```text
90 anotaciones transferidas
  3 por ortólogo 1:1
 35 por DBD exacto (solo rol)
 52 por familia/DBD (solo rol)
```

Las familiares solo transfieren **rol**, nunca efector específico:

```text
sigma
sigma_regulator
response_regulator
architectural
antitoxin
```

Ejemplos:

| TF destino | Referencia | modo | rol |
|---|---|---|---|
| yeeI | yeeN | ortholog | unknown |
| sigA | rpoD | ortholog | sigma |
| yrbC | yebC | ortholog | unknown |
| sigH | fliA | family | sigma |
| rapJ | ycgZ | family | response_regulator |
| ybzH | ygaV | dbd | repressor |
| gamR | mngR | dbd | repressor |
| putR | cdaR | dbd | activator |
| mtlR | frvR | dbd | dual |

## Prueba de ablación

Sin `functional_prior` local de B. subtilis:

```text
90 hipótesis
role_suspected: 0
annotation_source: family_annotation (3)
```

Con la anotación local:

```text
86 hipótesis
role_suspected: 25
annotation_source: functional_prior (39)
```

Con transferencia DBD, en el catálogo real:

```text
5 ciclos pasan a role_suspected
6 ciclos con annotation_source=dbd_annotation
```

No reemplaza la anotación local; rellena parte de `unknown`.

## Lectura

La transferencia 1:1 no cubre B. subtilis.

Motivos:

```text
divergencia de secuencia
nombres/ortólogos no equivalentes
muchos TF con familia "other"
functional_prior depende de anotación K-12
```

## No usar esto como gold

```text
ortholog_annotation ≠ documentación local
ortholog_annotation ≠ cierre
```

## Siguiente mejora

No bajar identidad a ciegas.

Usar:

```text
familia DBD / HMM
ortólogo recíproco
sintenía
contexto de operón
perfil HMMER
```

## Reproducir

```bash
python tools/regulation/transfer_tf_annotation.py --reference ecoli_k12 --target subtilis
```

Salida:

```text
out/ortholog_annotation/subtilis/tf_annotation.tsv
```

## Créditos

DIAMOND, Swiss-Prot/proteomas locales; ver [`CREDITOS.md`](../CREDITOS.md).
