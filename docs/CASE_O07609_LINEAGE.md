# O07609: linaje, copias y evolución

## Cambio clave: la etiqueta O07609 no es Bacillus

El genoma portador es:

```text
GCF_046845755.1
Rubrivirga halophila
phylum Rhodothermota
```

O07609 es solo el **mejor hit Swiss-Prot** (YHFK_BACSU), no la proteína nativa de Bacillus subtilis.

## Búsqueda en 400 proteomas

DIAMOND, e≤1e-5:

- **173 hits**;
- **89 genomas**;
- identidad 20–100%.

Filtro de familia:

```text
≥30% identidad
≥70% cobertura
```

- **80 homólogos**;
- **48 genomas**.

## Copias por genoma

| copias | genomas |
|---:|---:|
| 1 | 26 |
| 2 | 14 |
| 3 | 6 |
| 4 | 2 |

![Copias](../data/metabolism/clustering/case_O07609/copy_number.png)

No está enormemente expandida: es una familia de copia única o baja, con duplicaciones locales.

## Distribución por filo

![Filos](../data/metabolism/clustering/case_O07609/phyla.png)

| filo | homólogos |
|---|---:|
| Cyanobacteriota | 35 |
| Chlorobiota | 17 |
| Acidobacteriota | 5 |
| Deinococcota | 4 |
| Rhodothermota | 4 |
| Chloroflexota | 2 |
| Myxococcota | 2 |
| Pseudomonadota | 2 |

## Árbol exploratorio

![Árbol](../data/metabolism/clustering/case_O07609/family80_tree.png)

- 81 secuencias.
- NJ sobre alineamiento FAMSA.
- 14 filos.
- Clados claros de **Cyanobacteriota** y **Chlorobiota**.
- Duplicaciones dentro de géneros.
- Rhodothermota aparece **polifilético**.

## Hallazgo inesperado

El query es **100% idéntico** a:

```text
Pelodictyon phaeoclathratiforme
Chlorobiota
NC_011060.1__NC_011060.1_2769
```

En el árbol, O07609 cae **dentro de Chlorobiota**, no con los otros Rhodothermota.

Posibles explicaciones:

1. **HGT** reciente entre Chlorobiota y Rhodothermota.
2. **Contaminación** del ensamblaje de Rubrivirga.
3. **Anotación transferida** / genoma mal etiquetado.

No se puede decidir con lo actual. Hay que revisar el ensamblaje.

## Lectura evolutiva

- La familia es **antigua y amplia**, no específica de Bacillus.
- Tiene clados por filo, pero también transferencias/duplicaciones.
- El árbol no es un árbol de especies; es un árbol de familia.
- No confundir copias con ortología estricta.
- El 30% de identidad agrupa homólogos remotos; no todos son la misma función.

## Qué hacer ahora

### Validar el genoma

1. GC y cobertura del contig.
2. Mapear reads si hay SRA.
3. CheckM/ANI.
4. Ver si el contig es un contaminante.

### Validar HGT

1. Sintenía del gen en Rubrivirga vs Pelodictyon.
2. Islas móviles/transposasas.
3. Árbol de especies vs árbol de familia.
4. Composición de oligonucleótidos.

### Caracterizar la familia

1. Usar un representante **Chlorobiota** (Pelodictyon/Chlorobium), no Bacillus.
2. P2Rank/AlphaFill/M-CSA.
3. Clonar/expresar.
4. Ensayo de cofactor y sustrato.
5. Comparar con el query Rubrivirga.

## Valor para fondos

Esta historia tiene:

- familia conservada;
- 400 genomas;
- filogenia;
- estructura;
- bolsillos;
- HGT/contaminación detectable;
- hipótesis enzimática.

Pero antes de un grant conviene:

1. resolver contaminación/HGT;
2. validar el árbol con más marcadores;
3. elegir el representante correcto;
4. demostrar actividad in vitro.

## Regla

> **El cluster es real; la etiqueta O07609 es una hipótesis de homología. El linaje verdadero es Chlorobiota/Cyanobacteriota, no Bacillus.**

---

_Última modificación: 2026-11-26._
