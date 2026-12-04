# Perfil de coste de aminoácidos por proteína

> **Módulo:** [`modules/protein_cost`](../modules/protein_cost/README.md) expone
> este cálculo por genoma desde la GUI. Este documento conserva el método, las
> tablas y la interpretación.

Etapa: `sigma_protein_cost` →
`scripts/genome/123_protein_cost_stats.py`

## Qué mide y por qué

El coste biosintético de un residuo varía casi **7x** entre aminoácidos
(Trp 74,3 ~P frente a Ala/Gly/Ser 11,7 ~P). Por eso dos proteínas del mismo
tamaño pueden costar muy distinto, y dos de tamaño muy distinto pueden costar
lo mismo. Para las proteínas sin función conocida ese desequilibrio es una
pista estructural barata de calcular:

| patrón | lectura tentativa |
|---|---|
| grande y coste normal | compatible con proteína doméstica, ya optimizada por selección |
| pequeña y carísima | candidata a proteína accesoria, de estrés, de defensa o recién adquirida |
| grande y barata | candidata a proteína estructural o de alta abundancia |
| pequeña y barata | péptido/dominio sencillo; también típico de anotación laxa |

Es una **pista, no una anotación**. No dice qué hace la proteína.

## Tabla de costes

`COST_AG` en el script, en fosfatos de alta energía (~P) por residuo,
biosíntesis desde glucosa: Akashi & Gojobori 2002, *PNAS* 99:3695-3700,
tabla 4 ("cost, ~P"). Verificada contra dos reproducciones independientes
de la tabla (Ala 11,7 · Arg 27,3 · Trp 74,3 · Tyr 50,0).

```text
A 11.7  C 24.7  D 12.7  E 15.3  F 52.0  G 11.7  H 38.3  I 32.3  K 30.3
L 27.3  M 34.3  N 14.7  P 20.3  Q 16.3  R 27.3  S 11.7  T 18.7  V 23.3
W 74.3  Y 50.0
```

Conjuntos derivados de la propia tabla (no de una lista aparte):
`EXPENSIVE` = coste ≥ 34,3 (F, H, M, W, Y); `CHEAP` = coste ≤ 15,3
(A, D, E, G, N, S).

## Métricas por proteína

`protein_cost_proteins.tsv.gz` (una fila por proteína, todas las especies):

| columna | significado |
|---|---|
| `length` | residuos canónicos (X/B/Z/U/O/`*` no cuentan, van a `n_ambig`) |
| `cost_sum` | suma de costes (~P) de la proteína entera |
| `cost_mean` | `cost_sum / length`: coste por residuo |
| `cost_index` | `cost_mean / media de la especie` (1,0 = típica) |
| `cost_z` | z-score de `cost_mean` dentro de la especie |
| `expensive_frac` | fracción de residuos caros |
| `n_per_res`, `c_per_res` | átomos de N y C por residuo (contraste elemental) |
| `len_class` | 1-50, 51-100, 101-200, 201-300, 301-500, 501+ |
| `cost_class` | tercil de coste dentro de la especie: bajo/medio/alto (`na` si <30 aa) |
| `flag_small_expensive` | `length ≤ 150` y `cost_z ≥ +1` |
| `flag_large_cheap` | `length ≥ 300` y `cost_z ≤ −1` |
| `known` | 1 si tiene anotación funcional (ver abajo) |

`cost_z`/`cost_index` se calculan **dentro de la especie**: es la única
comparación limpia, porque cada genoma tiene su GC, su sesgo de codones y su
repertorio de aminoácidos disponibles.

## Tablas por especie

`protein_cost_by_species.tsv`: una fila por genoma con `n_proteins`,
`n_known`/`n_unknown`, longitud mediana/media/p90, `mean_cost`, `sd_cost`,
`cv_cost`, `spearman_len_cost` (relación longitud-coste dentro de la especie),
`frac_expensive`, `mean_n_per_res`, `n_small_expensive`, `n_large_cheap` y los
terciles usados.

`protein_cost_grid.tsv`: el cuadro **longitud × clase de coste** por especie, en
formato largo (`genome, len_bin, cost_class, n`). Es la matriz que responde a
"¿cuántas proteínas grandes y baratas frente a pequeñas y caras tiene esta
especie?".

`protein_cost_unknown_vs_known.tsv`: desconocidas frente a anotadas por especie
(`median_len_*`, `median_cost_*`, `delta_cost`, `delta_len`,
`frac_se_unknown`/`frac_se_known`).

## Cómo se decide "desconocida"

- **ab initio** (400 genomas): `protein_paths.tsv`; es desconocida si
  `label` empieza por `C_` o `evidence_toward ∈ {unknown, uncharacterized_family}`.
- **ecoli_k12**: `genes.tsv`; es desconocida si `product` está vacío o empieza
  por *hypothetical / putative / unknown / uncharacterized*.

Es una heurística de etiquetado, no un juicio sobre la proteína.

## Resultados observados (401 proteomas, 1.342.045 proteínas)

| magnitud | valor |
|---|---|
| coste medio global | 23,38 ~P/residuo |
| coste medio por especie | 21,76 – 26,38 ~P (mediana 23,76) |
| pequeñas y caras (`flag_small_expensive`) | 62.419 (4,65 %) |
| grandes y baratas (`flag_large_cheap`) | 79.946 (5,96 %) |
| desconocidas / anotadas | 771.522 / 570.523 |
| Spearman longitud-coste intra-especie | mediana −0,086 (rango −0,334 a +0,080) |

El contraste desconocidas vs anotadas es el hallazgo útil:

```text
Δcoste medio (desconocida − anotada): +0,53 ~P   (386/401 especies > 0)
Δlongitud mediana:                    −108 aa     (400/401 especies < 0)
```

Es decir: en casi todas las especies las proteínas sin anotar son **más cortas
y algo más caras por residuo**, y están sobrerrepresentadas entre las
"pequeñas y caras" (panel derecho de
`protein_cost_unknown_vs_known.png`: casi todos los puntos por encima de la
diagonal). Caso extremo: `GCF_021057185.1_ASM2105718v1`, 1.036 desconocidas
con 16,3 % pequeñas-caras frente a 0 % en las anotadas.

Interpretación: consistente con un sesgo de anotación (ORFs cortos, proteínas
de función desconocida) y con una población real de proteínas accesorias de
alto coste. **No distingue entre ambas**; para eso hace falta dominio,
contexto o estructura.

## Ejecutar

```bash
.venv/bin/python scripts/genome/123_protein_cost_stats.py            # 401 proteomas
.venv/bin/python scripts/genome/123_protein_cost_stats.py --genome ecoli_k12 --plot ecoli_k12
bash run_pipeline.sh sigma_protein_cost                             # etapa de pipeline
.venv/bin/python scripts/genome/123_protein_cost_stats.py --plot-summary --no-detail   # sólo figuras de síntesis
```

Salidas en `data/sigma/protein_cost/`. Sólo lee FASTA/TSV, sin binarios
externos y sin tocar P2Rank. Tiempo: ~8 min para 1,34 M de proteínas.

## Vista en la webapp

Pestaña **🧪 Sigma → 💰 Coste de aminoácidos** (`webapp/protein_cost_view.py`).
El mapa se calcula **desde el proteoma deducido** de la especie, sin tablas
intermedias: lee `data/annotations_ab_initio/<genoma>/proteins.faa` (o
`data/regulation/ecoli_k12/proteins.faa`) y calcula longitud y coste por ORF.

- Eje X: longitud en escala **logarítmica** (los proteomas van de 8 a 11.000 aa).
- Eje Y: coste medio en ~P por residuo.
- Color: **densidad** (nº de proteínas por celda).
- Los ejes se ajustan al percentil 99,5; las proteínas extremas se acumulan en
  la celda del borde, con etiqueta abierta (`≥` / `≤`), así que **nada se pierde**:
  la suma de la rejilla es exactamente el número de proteínas del proteoma.
- Clic en una celda → sus proteínas por `cost_z`; clic en una fila → ficha de gen
  (`webapp/gene_card.py`) + secuencia.

`scripts/genome/124_split_protein_cost.py` sigue disponible para exportar el
detalle por especie (`by_genome/<genoma>.tsv.gz`), pero la vista ya no lo
necesita.

## Límites

1. **Coste ≠ función.** Un flag alto no es una anotación nueva; es una
   prioridad para mirar la proteína con otra evidencia (dominios, contexto,
   estructura).
2. **El GC manda en la composición.** Genomas GC-ricos sesgan hacia
   Gly/Ala/Pro/Arg; por eso la comparación válida es intra-especie
   (`cost_z`), nunca el `mean_cost` bruto entre especies.
3. **Auxotrofías.** El coste supone biosíntesis desde glucosa. Si la bacteria
   importa un aminoácido del medio, el coste "real" cambia; el ranking general
   se mantiene.
4. **Valor absoluto vs orden.** El orden de los aminoácidos es robusto entre
   tablas publicadas (Spearman ≈ 1); el número exacto depende del sustrato y
   del modelo metabólico. No comparar `~P` con tablas de otra fuente sin
   renormalizar.
5. **ORFs cortos.** Por debajo de 30 aa el coste medio es ruido: no reciben
   clase de coste ni flags.
6. **`flag_small_expensive` incluye proteínas de hasta 150 aa**, que en
   bacterias son legión; el flag señala un extremo (z ≥ +1), no una clase.

## Verificación

```bash
.venv/bin/python -m pytest tests/test_protein_cost_stats.py -q
```

Las pruebas comprueban la tabla de costes, el parseo FASTA (multilínea y gzip),
el tratamiento de residuos ambiguos, las clases de longitud, la coherencia de
terciles/flags y que el cuadro suma exactamente `n_proteins`.

---

_Última modificación: 2026-11-27._
