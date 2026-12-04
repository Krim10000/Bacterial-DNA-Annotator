# Operon-mapper: web caído, Docker y salida cacheada

> **Última modificación:** 2026-11-28
> **Qué pasó:** el servicio web ya no procesa jobs.
> **Qué sí hay:** imagen Docker oficial y una salida cacheada auténtica de K-12.

## 1. Servicio web

El subagente `operon-mapper-scout` comprobó:

```text
GET /operon_mapper/             → 200 listado Apache
GET /operon_mapper/index.cgi    → 404
POST /operon_mapper/index.cgi   → 404
GET /operon_mapper/index.cgi.html → 200 formulario estático
POST index.cgi.html             → 200 mismo formulario
POST capta_forma_01.pl          → 404
POST 2023_02_27_capta_forma_01.pl → 200 código Perl fuente
```

El formulario tiene `action="#"`, `onsubmit="return false;"`, sin handler JS.
No hay job, no hay redirección, no hay salida.

**Conclusión:** el CGI está deshabilitado. No se puede usar por HTTP hoy.

## 2. Docker local

Imagen oficial:

```bash
docker run --rm -v "$PWD/docker_run":/mnt biocomputo/operon-mapper:v1.04
```

En `demo.fna` (150 kb):

```text
68 operones
144 genes
4,80 min
```

No es una respuesta del web service; es una corrida local con la misma imagen.

## 3. Salida cacheada K-12

Se descargó `eco_normal_sin_gff` del propio servidor (2.332 operones) y se
normalizó:

[.scratch/operon_mapper/external_operons_cached_ecoli.tsv](../.scratch/operon_mapper/external_operons_cached_ecoli.tsv)

Parser:

```bash
python scripts/validation/117_import_operon_mapper.py \
  --input eco_normal_sin_gff \
  --genome ecoli_k12 \
  --output external_operons.tsv
```

## 4. Mapeo de IDs y benchmark

Se mapearon las coordenadas de Operon-mapper a b-numbers de K-12:

```bash
python scripts/validation/119_operon_mapper_map.py   --input .scratch/operon_mapper/downloads/eco_normal_sin_gff
```

Resultado:

```text
839 operones mapeados
gen F1:      0.782
intervalo F1:0.809
nuestro gen F1: 0.808
nuestro intervalo: 0.810
```

En el mismo gold, **nuestro F1 es ligeramente superior**; Operon-mapper no es
superior de forma automática.

## 5. Benchmark contra el mismo gold

```bash
python tools/benchmark_operons.py \
  --gold data/regulondb/gt/gt_operons.tsv \
  --pred .scratch/operon_mapper/external_operons_cached_ecoli.tsv \
  --genome ecoli_k12
```

Resultado:

```text
gold:       827 operones
pred:       880 operones
intervalo:  P 0.778  R 0.828  F1 0.803
exact-set:  0.550
gen:        P 0.723  R 0.852  F1 0.782 (IDs mapeados)
```

Nuestro benchmark de reglas:

```text
intervalo:  P 0.799  R 0.822  F1 0.810
```

Lectura:

- en este gold, **nuestras reglas son ligeramente mejores** (0.810 vs 0.803);
- no se adopta Operon-mapper como superior;
- la comparación es por intervalo, no por gen, porque los IDs no están mapeados.

## 5. Reglas

- `source=operon_mapper`;
- `status=predicted`;
- no es gold;
- no reemplaza nuestras reglas;
- no se usa en el pipeline hasta mapear IDs y comparar por gen.

## 6. Créditos

Operon-mapper: imagen Docker oficial de biocomputo/IBT-UNAM.
Licencia del contenedor: verificar antes de redistribuir.
Entra en [`CREDITOS.md`](../CREDITOS.md) y
[`provenance/sources.tsv`](../provenance/sources.tsv).

## 7. Límite

La salida cacheada es de E. coli K-12; no se extrapola a los 400.
La corrida Docker de demo no es K-12.
