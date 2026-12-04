# Herramientas externas para sigma y TFBS

> **Última modificación:** 2026-11-29
> **Estado:** instaladas y probadas; adaptador dentro de `sigma_general`
> pendiente para el modo biológico completo.

## Instalación

### MEME Suite / FIMO

```bash
docker pull memesuite/memesuite:latest
```

Wrapper local:

```text
tools/bin/fimo
```

Versión verificada:

```text
FIMO 5.5.9
MEME 5.5.9
STREME 5.5.9
```

### TREEMM

Descargado del sitio oficial:

```text
http://genome.jouy.inra.fr/~pnicolas/treemm/
```

Binario local:

```text
tools/bin/treemm
```

Licencia GPL.

## Prueba FIMO

Benchmark sintético:

```text
100 secuencias positivas con motivo CRP plantado
100 secuencias negativas shuffled
p-value <= 1e-4
```

Resultado:

```text
TP          100
FN            0
FP extra      3
negativas     0/100 con hit
precision     0,971
recall        1,000
```

Esto valida la instalación, no la biología.

## Límites

- No hay gold de sitios de unión para especies no descritas.
- LacI no tiene PWM en `tf_pwms.tsv`.
- La GT de LacI en K-12 no tiene coordenadas O1/O2/O3 en la tabla usada.
- El benchmark sintético no mide LacI.
- TREEMM está instalado; falta adaptador de motivos y evaluación en holdout.

## Regla

```text
instalar FIMO/TREEMM ≠ tener gold
un motivo plantado ≠ un sitio real
un sitio candidato ≠ unión demostrada
```
