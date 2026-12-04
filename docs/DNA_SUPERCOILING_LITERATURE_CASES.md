# Regulación por supercoiling/torsión en bacterias: casos documentados y datos públicos

> **Última modificación:** 2026-11-30
> **Qué es:** corpus de casos documentados de promotores/genes/operones sensibles a supercoiling o torsión en bacterias, con dirección del efecto, ensayo, valor reportado (si existe), PMID/DOI y tipo de región; más controles negativos y datasets públicos para evaluar el módulo `dna_supercoiling`.
> **Qué no es:** no propone un modelo nuevo de supercoiling, no infiere σ desde secuencia, no descarga genomas ni datos crudos y no usa coordenadas inventadas. `not_reported` significa que el dato no estaba en la fuente consultada.
> **Datos:** [`docs/examples/dna_supercoiling/cases.tsv`](examples/dna_supercoiling/cases.tsv) (22 casos) y [`docs/examples/dna_supercoiling/datasets.tsv`](examples/dna_supercoiling/datasets.tsv) (8 datasets).
> **Fecha de consulta:** 2026-11-30. Se usaron PubMed E-utilities, Europe PMC REST, PMC OA y GEO/ENA/BioStudies para accesiones. No se inventaron PMIDs, DOIs, coordenadas ni valores.

## 0. Resumen ejecutivo

| Métrica | Valor |
|---|---:|
| Casos tabulados | 22 |
| Especies | *E. coli*, *S. typhimurium*, *B. subtilis*, *S. pneumoniae*, *M. tuberculosis*, *S. aureus*, *S. coelicolor*, *V. cholerae* |
| Casos *E. coli* + *S. typhimurium* | 10/22 (45%) |
| Casos no-E. coli | 12/22 (55%) |
| Controles negativos explícitos | 4 |
| Filas con ΔLk/σ directo | 3 (`leu500_Ec`, `gyrB_Spn`, `topA_Spn`) |
| Filas con valor numérico (fold/σ/recuento) | 8 (10×; 5×; 400×; σ en dos filas; 166/114 en tres filas) |
| Casos con coordenadas genómicas absolutas | **0/22** |
| Casos con región relativa/longitud definida | 3/22 (`ilvPG_Ec` +1..−160; `fimS_Ec` 314 pb; `acfA_acfD_Vc` 173 pb intergénica) |
| Datasets públicos listados | 8 |
| ¿Test ciego de dirección? | **Parcialmente sí**, con validación por especie/condición |
| ¿Test ciego de σ/ΔLk absoluto? | **No** |
| ¿Test ciego de coordenadas genómicas? | **No** |

**Hallazgo central:** hay una base sólida para evaluar **dirección/signo** de respuesta a relajación o hiper-supercoiling en un conjunto heterogéneo de promotores, pero **no** para predecir σ/ΔLk absoluto ni coordenadas genómicas. La mayoría de los casos no reporta coordenadas genómicas y solo tres filas tienen mediciones topológicas directas. El sesgo es *E. coli* + *S. typhimurium* (45%) y, en mediciones directas, *E. coli* y *S. pneumoniae*.

## 1. Alcance, definiciones y evidencia

### 1.1 Qué cuenta como regulación por supercoiling/torsión

Se incluyen casos en los que un promotor, gen u operón cambia su actividad transcripcional en respuesta a:

- cambios en el nivel de supercoiling negativo (relajación por novobiocina/coumermicina, mutantes `gyrA`/`gyrB`/`topA`, hiper-supercoiling por depleción de Topo I);
- torsión local generada por transcripción (twin-supercoiled domain, TCDS);
- cambios en la geometría del promotor (spacing −10/−35, SIDD, bending) que convierten la torsión en actividad transcripcional.

No se incluyen como casos:

- regulación por proteínas que se une a un operador y no depende de topología;
- cambios de supercoiling global sin lectura transcripcional de un promotor concreto;
- ciclos regulatorios de homeóstasis sin gen diana identificable.

### 1.2 Dirección

| Valor | Significado |
|---|---|
| `up` | La expresión/promotor aumenta cuando aumenta el supercoiling negativo (o disminuye al relajarse). |
| `down` | La expresión/promotor disminuye cuando aumenta el supercoiling negativo (o aumenta al relajarse). |
| `no_change` | El ensayo no detecta cambio. |
| `no_change_or_less_affected` | Control con cambio menor que el caso positivo, no necesariamente nulo. |
| `mixed` | El sistema tiene respuestas en ambas direcciones o el efecto depende de la fase/condición. |

### 1.3 Evidencia

`experimental` (ensayo bioquímico/físico), `genetic` (mutantes `gyr`/`top`, fusiones), `transcriptomic` (microarray/RNA-seq), `review` (síntesis), `uncertain` (datos contradictorios). La dirección se refiere al efecto reportado, no a una inferencia del pipeline.

### 1.4 Advertencia de lectura

- No se usaron coordenadas genómicas absolutas porque las fuentes consultadas no las reportan de forma consistente; se usan posiciones relativas al TSS o longitudes de región cuando el paper las da.
- Los valores `not_reported` no se completaron con cálculos propios.
- Las filas de *S. aureus* comparten el mismo experimento global (166 genes down / 114 up); no son mediciones independientes por gen.
- `proU` es un caso explícitamente controvertido: *Salmonella* lo reporta supercoiling-dependiente y *E. coli* lo reporta independiente. Se conservan ambos.

## 2. Casos *E. coli* / *S. typhimurium*

| `case_id` | Gen(es)/operón | Región (tipo) | Condición | Dirección | Ensayo | Valor reportado | Evidencia | Refs |
|---|---|---|---|---|---|---|---|---|
| `gyrAB_Ec_relaxation` | `gyrA`; `gyrB` | promotor/control `gyrA`-`gyrB` (intergénica) | novobiocina/coumermicina; relajación | `up` | síntesis de proteína 35S; S-30; fusiones `galK` | **hasta 10×** de aumento en ambas subunidades | `experimental`; `genetic` | PMID 6309403, 3029031; DOI 10.1016/0092-8674(83)90140-x |
| `topA_Ec_P1` | `topA` | P1 del promotor `topA`; cuatro promotores P1–P4 (intergénica) | supercoiling negativo vs relajación | `down` | fusiones `galK`; templates supercoiled/relaxed | `not_reported` (P1 requiere supercoiling negativo) | `experimental`; `genetic` | PMID 2845101; DOI 10.1016/0022-2836(88)90554-2 |
| `ilvPG_Ec` | `ilvPG` (`ilvGMEDA`) | SIDD +1 a −160; sitio IHF centrado en −92 (intergénica) | template supercoiled; IHF; supercoiling negativo | `up` | transcripción in vitro; SIDD; mutantes de promotor | **5×** máximo con IHF; SIDD +1..−160 | `experimental` | PMID 9694890; DOI 10.1074/jbc.273.33.21298 |
| `leu500_Ec` | `leu-500`; `leuO`; `ilvIH`; `leuABCD` | promotor `leu-500` y promotor críptico `leuO` (intergénica) | Δ`topA`; supercoiling negativo por transcripción; promotores divergentes | `up` | distribución de linking number; fusiones; transcripción divergente | **ΔLk medio −0.05 (`topA`+) vs −0.09 (Δ`topA`)**; actividad sigue fracción oversupercoiled | `experimental`; `genetic` | PMID 8206854, 9457867, 28696257; DOI 10.1128/jb.176.12.3757-3764.1994 |
| `fis_Ec` | `fis` | promotor `fis` (intergénica) | cambios de densidad superhelicoidal; gyrase | `up` | actividad del promotor; densidad superhelicoidal; mutantes de gyrase | `not_reported` (máximo a alto supercoiling negativo) | `experimental`; `genetic` | PMID 11029698; DOI 10.1046/j.1365-2958.2000.02129.x |
| `fimS_Ec` | `fimS`; `fimA`; `fimB`; `fimE` | elemento invertible `fimS` de 314 pb (intergénica) | relajación (estacionaria/novobiocina); mutante `topA` | `mixed` | ensayo de inversión; reporteros ON/OFF; transcripción de `fimA` | `not_reported` (relajación sesga `fimS` a ON; pérdida de `topA` reduce inversión) | `experimental`; `genetic` | PMID 7715458, 19889099; DOI 10.1111/j.1365-2958.1994.tb01332.x |
| `fimA_Ec_negative` | `fimA` | promotor `fimA` (intergénica) | `topA::Tn10`; novobiocina | `no_change` | transcripción/reportero de `fimA` | `not_reported` (sin cambio) | `experimental`; `genetic` | PMID 7715458; DOI 10.1111/j.1365-2958.1994.tb01332.x |
| `proU_Styphimurium` | `proU` | promotor `proU` (intergénica) | upshift osmótico; aumento de supercoiling negativo | `up` | transcripción in vitro; mutantes de spacer; twist/flexibility | **400×** de inducción osmótica; activación por flexibilidad, no twist | `experimental`; `review` | PMID 8521826, 9081863; DOI 10.1002/j.1460-2075.1995.tb00256.x |
| `proU_Ec_negative` | `proU` | promotor `proU` (intergénica) | `gyrA96`; novobiocina/coumermicina; anaerobiosis; osmolaridad | `no_change` | expresión de `proU` in vivo/in vitro | `not_reported` (sin reducción por inhibidores de gyrase o `gyrA96`) | `experimental`; `genetic`; `uncertain` | PMID 1670937; DOI 10.1128/jb.173.2.879-885.1991 |
| `ompF_Ec` | `ompF`; `ompC` | promotores `ompF`/`ompC` (intergénica) | novobiocina; mutantes `gyrA`/`gyrB`/`topA`; estrés osmótico | `down` | expresión de porinas; inhibidores; mutantes | `not_reported` (expresión de porinas extremadamente sensible) | `experimental`; `genetic`; `review` | PMID 2552265, 1997427; DOI 10.1111/j.1365-2958.1989.tb00279.x |

**Notas E. coli / Salmonella**

- `gyrA`/`gyrB` y `topA` son el núcleo homeostático: gyrase sube al relajarse, Topo I baja al relajarse. Son los casos más útiles como control positivo de dirección, pero no tienen coordenadas genómicas en las fuentes consultadas.
- `ilvPG` es el caso con geometría mejor definida: SIDD +1..−160, IHF en −92 y activación de 5×. Es un buen positivo para features de SIDD/AT-richness.
- `leu-500` es el único caso *E. coli* con ΔLk directo y además muestra que la supercoiling dinámica por transcripción puede activar el promotor.
- `fimS` es un caso bisagra: la topología afecta la inversión del switch, no la transcripción del promotor `fimA`. Por eso `fimA` es control negativo y `fimS` no debe usarse como “promotor sensible” sin separar el mecanismo.
- `proU` es el caso contradictorio: *Salmonella* (supercoiling-dependiente) vs *E. coli* (independiente). Es útil como test de robustez, no como verdad única.
- `ompF` se incluye con dirección `down` a partir de la revisión (novobiocina reduce `ompF`), mientras el paper primario describe sensibilidad extrema sin un fold único.

## 3. Casos no-E. coli

| `case_id` | Especie | Gen(es)/operón | Región (tipo) | Condición | Dirección | Ensayo | Valor reportado | Evidencia | Refs |
|---|---|---|---|---|---|---|---|---|---|
| `rRNA_Bsub` | *B. subtilis* | promotores de rRNA (`rrn`) | promotores σA (intergénica) | fase exponencial vs estacionaria; novobiocina | `down` | transcripción in vitro; actividad de promotor | `not_reported` (relajación disminuye actividad) | `experimental` | PMID 33401387; DOI 10.3390/microorganisms9010087 |
| `Pveg_Bsub_control` | *B. subtilis* | `Pveg` | promotor `Pveg` (intergénica) | novobiocina | `no_change_or_less_affected` | transcripción in vitro | `not_reported` (menos afectado que rRNA) | `experimental` | PMID 33401387; DOI 10.3390/microorganisms9010087 |
| `gyrB_Spn` | *S. pneumoniae* | `gyrB` | promotor `gyrB`; dominio U (intergénica) | novobiocina 10× MIC; 0–30 min | `up` | microarray/qRT-PCR; topoisomers de plásmido | **σ −0.059 (0 min) → −0.024 (30 min)**; `gyrB` sube | `experimental`; `transcriptomic` | PMID 25019515; DOI 10.1371/journal.pone.0101574 |
| `topA_Spn` | *S. pneumoniae* | `topA` | promotor `topA`; dominio D (intergénica) | novobiocina 10× MIC; 0–30 min | `down` | microarray/qRT-PCR; topoisomers | **σ −0.059 → −0.024**; `topA` baja | `experimental`; `transcriptomic` | PMID 25019515; DOI 10.1371/journal.pone.0101574 |
| `gyrA_parEC_Spn_negative` | *S. pneumoniae* | `gyrA`; `parEC` | promotores; dominio N (intergénica) | novobiocina 10× MIC | `no_change` | microarray/qRT-PCR; plásmido vs cromosoma | `not_reported` (dominio N; sin regulación por relajación) | `experimental`; `transcriptomic` | PMID 25019515; DOI 10.1371/journal.pone.0101574 |
| `gyr_Mtb` | *M. tuberculosis* | `gyrB`; `gyrA` | promotores solapados aguas arriba de `gyrB` (`PgyrB1`, `PgyrR`) (intergénica) | template relajado vs supercoiled | `up` | transcripción in vitro; unión de RNAP; transcripción reiterativa | `not_reported` (`PgyrB1` estimulado por relajación; `PgyrR` prefiere supercoiled) | `experimental` | PMID 29775608; DOI 10.1016/j.bbrc.2018.05.067 |
| `topoI_Mtb` | *M. tuberculosis* | `topoI` | promotor `topoI` (intergénica) | relajación cromosómica | `down` | actividad de promotor; ocupación de RNAP; comparación con *M. smegmatis* | `not_reported` (actividad reducida por relajación) | `experimental` | PMID 26496944; DOI 10.1093/nar/gkv1088 |
| `recA_Sa` | *S. aureus* | `recA` | promotor `recA` (intergénica) | novobiocina 0.5 mg/L; 10 min–1 h; mutante `gyrB` resistente | `down` | microarray; northern; fusión de promotor | `recA` baja; **166 genes down / 114 up** global | `transcriptomic`; `experimental` | PMID 24734910; DOI 10.1186/1471-2164-15-291 |
| `recF_gyrB_gyrA_Sa` | *S. aureus* | `recF`; `gyrB`; `gyrA` | promotor del operón `recF-gyrB-gyrA` (intergénica) | novobiocina 0.5 mg/L; 10 min–1 h | `up` | microarray; northern | operón sube; mismo global 166/114 | `transcriptomic`; `experimental` | PMID 24734910; DOI 10.1186/1471-2164-15-291 |
| `arlRS_Sa` | *S. aureus* | `arlRS` | promotor `arlRS` (intergénica) | novobiocina 0.5 mg/L; 10 min–1 h | `down` | microarray; northern | `arlRS` baja; mismo global 166/114 | `transcriptomic`; `experimental` | PMID 24734910; DOI 10.1186/1471-2164-15-291 |
| `SHC_Sc` | *S. coelicolor* | cluster SHC; `satKR`; `sitKR` | cluster hipersensible (no es un promotor único) | depleción de Topo I (hiper-supercoiling); novobiocina; desbalance prolongado | `mixed` | RNA-seq; mutantes de transposón; reporteros | `not_reported` (fracción significativa de genes; SHC inducido) | `transcriptomic`; `genetic` | PMID 34783581; DOI 10.1128/mSystems.01142-21 |
| `acfA_acfD_Vc` | *V. cholerae* | `acfA`; `acfD` | región intergénica de 173 pb; promotores divergentes (intergénica) | novobiocina/ácido nalidíxico; activación dependiente de ToxR | `down` | fusiones `acfA:phoA` y `acfD:lacZ`; plásmido vs cromosoma | `not_reported` (expresión ToxR-dependiente fuertemente inhibida) | `experimental`; `genetic` | PMID 1644747; DOI 10.1128/jb.174.16.5211-5218.1992 |

**Notas no-E. coli**

- **Gram-positivas:** *S. pneumoniae* es el mejor caso cuantitativo no-E. coli: da σ y direcciones de `gyrB`/`topA`, con `gyrA`/`parEC` como control negativo. *B. subtilis* aporta rRNA y `Pveg` como positivo/control, pero sin valores numéricos.
- **Actinobacterias:** *M. tuberculosis* muestra el mismo eje homeostático (`gyr` sube con relajación, `topoI` baja), con promotores solapados; *S. coelicolor* aporta un caso transcriptómico de desbalance topológico, no un promotor único.
- **Patógenos:** *S. aureus* da direcciones y un recuento global (166/114), pero no fold por gen; *V. cholerae* muestra que la topología afecta la activación ToxR-dependiente de `acfA`/`acfD`, sin valor numérico.
- **Cobertura:** no se encontraron casos cuantitativos con coordenadas genómicas absolutas para *Pseudomonas*, *Helicobacter*, *Caulobacter*, *Myxococcus* o *Corynebacterium* en las fuentes consultadas; se omiten antes que inventar.

## 4. Controles negativos y casos contradictorios

| `case_id` | Especie | Gen/región | Resultado | Por qué es control | Refs |
|---|---|---|---|---|---|
| `fimA_Ec_negative` | *E. coli* | promotor `fimA` | `no_change` | La transcripción de `fimA` no cambia con `topA`/novobiocina; el efecto topológico está en la inversión de `fimS` | PMID 7715458; DOI 10.1111/j.1365-2958.1994.tb01332.x |
| `proU_Ec_negative` | *E. coli* | promotor `proU` | `no_change` | `gyrA96`, novobiocina y coumermicina no reducen `proU`; contradice el modelo de supercoiling para *E. coli* | PMID 1670937; DOI 10.1128/jb.173.2.879-885.1991 |
| `gyrA_parEC_Spn_negative` | *S. pneumoniae* | promotores `gyrA`/`parEC` | `no_change` | Dominio N; no regulados por relajación, a diferencia de `gyrB` (U) y `topA` (D) | PMID 25019515; DOI 10.1371/journal.pone.0101574 |
| `Pveg_Bsub_control` | *B. subtilis* | promotor `Pveg` | `no_change_or_less_affected` | Promotor control menos afectado por novobiocina que los rRNA | PMID 33401387; DOI 10.3390/microorganisms9010087 |

**Casos contradictorios/uncertain**

- `proU`: *S. typhimurium* lo reporta supercoiling-dependiente (PMID 8521826) y *E. coli* independiente (PMID 1670937). No se debe usar como positivo universal.
- `ompF`/`ompC`: la dirección y magnitud dependen del mutante y de la condición; la revisión indica que `ompF` baja con novobiocina, pero el paper primario no da un fold único.
- `fimS`: la topología afecta la inversión, no la transcripción del promotor; usar `fimA` como control y `fimS` como caso de “switch sensible a topología”.

## 5. Evidencia cuantitativa: qué se puede usar como valor

| `case_id` | Tipo de valor | Valor | Unidad/ensayo | Refs |
|---|---|---|---|---|
| `gyrAB_Ec_relaxation` | fold | hasta 10× | síntesis de proteína/S-30 | PMID 6309403 |
| `ilvPG_Ec` | fold | 5× máximo con IHF | transcripción in vitro | PMID 9694890 |
| `leu500_Ec` | ΔLk | −0.05 vs −0.09 | linking number de plásmido | PMID 8206854 |
| `proU_Styphimurium` | fold | 400× inducción osmótica | transcripción/expresión | PMID 8521826, 9081863 |
| `gyrB_Spn`, `topA_Spn` | σ | −0.059 → −0.024 | topoisomers de plásmido; 0–30 min novobiocina | PMID 25019515 |
| `recA_Sa`, `recF_gyrB_gyrA_Sa`, `arlRS_Sa` | recuento global | 166 down / 114 up | microarray, novobiocina | PMID 24734910 |

**Lectura:** solo `leu500_Ec` y las dos filas de *S. pneumoniae* tienen **mediciones topológicas directas** (ΔLk o σ). El resto son folds, direcciones o recuentos transcriptómicos. No hay una escala común para comparar 10×, 5×, 400× y σ.

## 6. Datasets públicos para benchmark (sin descargar)

| ID | Dataset | Especie | Ensayo | Qué mide | Acceso | ¿Coordenadas? | Límite | Refs |
|---|---|---|---|---|---|---|---|---|
| SC01 | Psoralen crosslinking tiling array | *E. coli* K-12 MG1655 | Trimetilpsoralen + tiling array | Supercoiling negativo local (accesibilidad) | **GSE77687** | Sí (sondas de tiling array) | Array, población, proxy de crosslinking; solo *E. coli* | PMID 27025941; DOI 10.1038/ncomms11055 |
| SC02 | DNA gyrase Topo-Seq | *E. coli* | Topo-Seq (ChIP-Seq de sitios de corte) | Sitios de corte de gyrase a resolución de 1 nt | **GSE117186** | Sí (1 nt) | Sitios de corte, no σ; dependiente de droga | PMID 30517674; DOI 10.1093/nar/gky1222 |
| SC03 | Topo IV ChIP-seq/NorfIP | *E. coli* | ChIP-seq y NorfIP | Unión y corte de Topo IV | **GSE75641** | Sí (peaks/sitios) | Unión/corte, no σ; solo *E. coli* | PMID 27171414; DOI 10.1371/journal.pgen.1006025 |
| SC04 | Topo IV Topo-Seq | *E. coli* | Topo-Seq | Sitios de corte de Topo IV a 1 nt | `not_reported` | Sí (1 nt) | No se encontró accesión en el paper; no σ | PMID 37089538; DOI 10.3389/fmicb.2023.1160736 |
| SC05 | *S. pneumoniae* relaxation microarray | *S. pneumoniae* R6 | Microarray tras novobiocina | Respuesta transcripcional a relajación | **GSE58186** | Nivel gen | Microarray, nivel gen, una especie | PMID 25019515; DOI 10.1371/journal.pone.0101574 |
| SC06 | *S. pneumoniae* TopoI/RNAP ChIP-seq | *S. pneumoniae* | ChIP-seq | Ocupación de TopoI y RNAP en promotores | **PRJNA656439** | Sí (peaks) | Ocupación, no supercoiling; una especie | PMID 33930020; DOI 10.1371/journal.pgen.1009542 |
| SC07 | *S. aureus* novobiocin microarray | *S. aureus* | Microarray + northern | Respuesta a inhibición de GyrB | `not_reported` | Nivel gen | Sin accesión encontrada; microarray | PMID 24734910; DOI 10.1186/1471-2164-15-291 |
| SC08 | *Streptomyces* RNA-seq under supercoiling imbalance | *S. coelicolor* | RNA-seq | Respuesta a novobiocina/depleción de Topo I | **GSE132702** | Nivel gen | RNA-seq, nivel gen; una especie | PMID 34783581; DOI 10.1128/mSystems.01142-21 |

**Qué permiten y qué no**

- **SC01–SC04** permiten evaluar predicciones de **actividad de topoisomerasas/supercoiling local** (no de dirección de un promotor concreto) y comparar con SIDD o accesibilidad.
- **SC05–SC08** permiten evaluar **dirección/signo transcriptómico** tras relajación, pero son niveles genómicos y no dan σ por promotor.
- **SC02/SC03/SC06** dan coordenadas de ocupación/corte de topoisomerasas; **no** son mediciones de supercoiling por sí mismas.
- No hay un dataset multi-especie de σ/ΔLk por promotor con coordenadas; el benchmark directo de torsión sigue siendo *E. coli* (psoralen/Topo-Seq) y *S. pneumoniae* (σ + transcriptoma).

## 7. ¿Alcanza para un test ciego?

### 7.1 Test ciego de dirección/signo

**Parcialmente sí.** Hay 22 casos con dirección etiquetada y 4 controles negativos; 12 casos no-E. coli. Se puede:

- dividir por especie (leave-one-species-out) y por operón/familia;
- predecir `up`/`down`/`no_change` para un promotor retenido bajo una condición dada (relajación, hiper-supercoiling, osmotic upshift);
- calibrar con los controles (`fimA`, `proU` *E. coli*, `gyrA`/`parEC`, `Pveg`).

**Límites:** los ensayos no son homogéneos (35S, S-30, microarray, RNA-seq, fusiones), las condiciones no están estandarizadas y las filas de *S. aureus* comparten un mismo experimento global. Un test ciego debe estratificar por especie, condición y tipo de ensayo.

### 7.2 Test ciego de σ/ΔLk absoluto

**No.** Solo hay tres filas con medición topológica directa:

- `leu500_Ec`: ΔLk −0.05 vs −0.09;
- `gyrB_Spn`/`topA_Spn`: σ −0.059 → −0.024.

Son escalas y ensayos distintos (linking number de plásmido vs topoisomers), en dos especies. No alcanza para entrenar ni validar una predicción cuantitativa de σ.

### 7.3 Test ciego de coordenadas genómicas

**No.** No hay coordenadas absolutas en el corpus (0/22). Solo tres regiones tienen longitud/posición relativa definida (`ilvPG` +1..−160; `fimS` 314 pb; `acfA`/`acfD` 173 pb). Un test de “predecir la coordenada del promotor” no es posible con este corpus; sí se puede testear “región relativa” o “promotor anotado”.

### 7.4 Test ciego de ocupación de topoisomerasas

**Parcial.** SC02/SC03/SC06 dan coordenadas de corte/ocupación de gyrase, Topo IV y Topo I. Sirven para evaluar si el módulo prioriza regiones con actividad de topoisomerasas, pero no para predecir sensibilidad de un promotor a supercoiling.

## 8. Recomendaciones para evaluar `dna_supercoiling`

1. **Salida del módulo:** `sensitive`/`insensitive` + `direction` (`up`/`down`/`no_change`) + `evidence` + `condition`; no emitir σ absoluto.
2. **Features permitidas sin datos crudos:** SIDD, contenido AT, spacing −10/−35, sitios IHF/NAP, topoisomerasa genes, orientación respecto de la replicación; no usar mediciones de σ como input.
3. **Split:** leave-one-species-out (E. coli → S. pneumoniae/B. subtilis/M. tuberculosis), leave-one-operon-out y retención de controles negativos.
4. **Métricas:** AUROC/AUPRC para `sensitive` vs `insensitive`; accuracy de dirección; calibración por condición; reportar por especie y por tipo de ensayo.
5. **Controles:** `fimA_Ec_negative`, `proU_Ec_negative`, `gyrA_parEC_Spn_negative`, `Pveg_Bsub_control`; además, genes housekeeping no reportados como sensibles.
6. **Validación ortogonal:** SC01/SC02/SC03/SC06 para topoisomerasas; SC05/SC08 para dirección transcriptómica. No usar Hi-C como si diera σ por promotor.
7. **No confundir:** `fimS` (switch de inversión) con un promotor sensible; `SHC_Sc` (cluster) con un promotor único; `proU` (contradictorio) con un positivo universal.

## 9. Sesgo de especies y límites

- ***E. coli* + *S. typhimurium*: 10/22 (45%).** No-E. coli: 12/22, pero concentrados en Gram-positivas patógenas (*S. pneumoniae*, *S. aureus*, *B. subtilis*) y actinobacterias (*M. tuberculosis*, *S. coelicolor*); *V. cholerae* aporta un solo caso.
- **Mediciones directas:** solo *E. coli* (`leu-500`, ΔLk) y *S. pneumoniae* (σ). No hay σ/ΔLk para *B. subtilis*, *M. tuberculosis*, *S. aureus*, *S. coelicolor* ni *V. cholerae*.
- **Coordenadas:** 0 absolutas; 3 regiones relativas. La mayoría de los casos son “promotor de X” sin coordenadas.
- **Valores:** muchos `not_reported`; los folds no son comparables entre ensayos; las filas de *S. aureus* comparten el mismo global.
- **Contradicción:** `proU` *E. coli* vs *Salmonella*; `ompF`/`ompC` dependiente de contexto; `fimS` vs `fimA` mecanísticamente distinto.
- **Datasets:** SC01–SC04 son *E. coli*; SC05/SC06 *S. pneumoniae*; SC08 *Streptomyces*; SC07 *S. aureus* sin accesión. No hay un dataset multi-especie de σ por promotor.
- **No se descargaron genomas ni datos crudos:** las accesiones se listan para uso futuro.

## 10. Fuentes principales

- Menzel R, Gellert M. Regulation of the genes for E. coli DNA gyrase: homeostatic control of DNA supercoiling. *Cell* 1983. PMID [6309403](https://pubmed.ncbi.nlm.nih.gov/6309403/); DOI [10.1016/0092-8674(83)90140-x](https://doi.org/10.1016/0092-8674(83)90140-x).
- Menzel R, Gellert M. Fusions of the Escherichia coli gyrA and gyrB control regions to the galactokinase gene are inducible by coumermycin treatment. *J Bacteriol* 1987. PMID [3029031](https://pubmed.ncbi.nlm.nih.gov/3029031/); DOI [10.1128/jb.169.3.1272-1278.1987](https://doi.org/10.1128/jb.169.3.1272-1278.1987).
- Tse-Dinh YC, Beran RK. Multiple promoters for transcription of the Escherichia coli DNA topoisomerase I gene and their regulation by DNA supercoiling. *J Mol Biol* 1988. PMID [2845101](https://pubmed.ncbi.nlm.nih.gov/2845101/); DOI [10.1016/0022-2836(88)90554-2](<https://doi.org/10.1016/0022-2836(88)90554-2>).
- Sheridan SD, Benham CJ, Hatfield GW. Activation of gene expression by a novel DNA structural transmission mechanism that requires supercoiling-induced DNA duplex destabilization in an upstream activating sequence. *J Biol Chem* 1998. PMID [9694890](https://pubmed.ncbi.nlm.nih.gov/9694890/); DOI [10.1074/jbc.273.33.21298](https://doi.org/10.1074/jbc.273.33.21298).
- Chen D, Bowater R, Lilley DM. Topological promoter coupling in Escherichia coli: delta topA-dependent activation of the leu-500 promoter on a plasmid. *J Bacteriol* 1994. PMID [8206854](https://pubmed.ncbi.nlm.nih.gov/8206854/); DOI [10.1128/jb.176.12.3757-3764.1994](https://doi.org/10.1128/jb.176.12.3757-3764.1994).
- Fang M, Wu HY. A promoter relay mechanism for sequential gene activation. *J Bacteriol* 1998. PMID [9457867](https://pubmed.ncbi.nlm.nih.gov/9457867/); DOI [10.1128/JB.180.3.626-633.1998](https://doi.org/10.1128/JB.180.3.626-633.1998).
- Zhi X, et al. Transient and dynamic DNA supercoiling potently stimulates the leu-500 promoter in Escherichia coli. *J Biol Chem* 2017. PMID [28696257](https://pubmed.ncbi.nlm.nih.gov/28696257/); DOI [10.1074/jbc.M117.794628](https://doi.org/10.1074/jbc.M117.794628).
- Schneider R, Travers A, Muskhelishvili G. The expression of the Escherichia coli fis gene is strongly dependent on the superhelical density of DNA. *Mol Microbiol* 2000. PMID [11029698](https://pubmed.ncbi.nlm.nih.gov/11029698/); DOI [10.1046/j.1365-2958.2000.02129.x](https://doi.org/10.1046/j.1365-2958.2000.02129.x).
- Dove SL, Dorman CJ. The site-specific recombination system regulating expression of the type 1 fimbrial subunit gene of Escherichia coli is sensitive to changes in DNA supercoiling. *Mol Microbiol* 1994. PMID [7715458](https://pubmed.ncbi.nlm.nih.gov/7715458/); DOI [10.1111/j.1365-2958.1994.tb01332.x](https://doi.org/10.1111/j.1365-2958.1994.tb01332.x).
- Corcoran CP, Dorman CJ. DNA relaxation-dependent phase biasing of the fim genetic switch in Escherichia coli depends on the interplay of H-NS, IHF and LRP. *Mol Microbiol* 2009. PMID [19889099](https://pubmed.ncbi.nlm.nih.gov/19889099/); DOI [10.1111/j.1365-2958.2009.06919.x](https://doi.org/10.1111/j.1365-2958.2009.06919.x).
- Jordi BJ, Owen-Hughes TA, Hulton CS, Higgins CF. DNA twist, flexibility and transcription of the osmoregulated proU promoter of Salmonella typhimurium. *EMBO J* 1995. PMID [8521826](https://pubmed.ncbi.nlm.nih.gov/8521826/); DOI [10.1002/j.1460-2075.1995.tb00256.x](https://doi.org/10.1002/j.1460-2075.1995.tb00256.x).
- Ramirez RM, Villarejo M. Osmotic signal transduction to proU is independent of DNA supercoiling in Escherichia coli. *J Bacteriol* 1991. PMID [1670937](https://pubmed.ncbi.nlm.nih.gov/1670937/); DOI [10.1128/jb.173.2.879-885.1991](https://doi.org/10.1128/jb.173.2.879-885.1991).
- Graeme-Cook KA, May G, Bremer E, Higgins CF. Osmotic regulation of porin expression: a role for DNA supercoiling. *Mol Microbiol* 1989. PMID [2552265](https://pubmed.ncbi.nlm.nih.gov/2552265/); DOI [10.1111/j.1365-2958.1989.tb00279.x](https://doi.org/10.1111/j.1365-2958.1989.tb00279.x).
- Dorman CJ. DNA supercoiling and environmental regulation of gene expression in pathogenic bacteria. *Infect Immun* 1991. PMID [1997427](https://pubmed.ncbi.nlm.nih.gov/1997427/); DOI [10.1128/iai.59.3.745-749.1991](https://doi.org/10.1128/iai.59.3.745-749.1991).
- Sudzinová P, et al. Effects of DNA topology on transcription from rRNA promoters in Bacillus subtilis. *Microorganisms* 2021. PMID [33401387](https://pubmed.ncbi.nlm.nih.gov/33401387/); DOI [10.3390/microorganisms9010087](https://doi.org/10.3390/microorganisms9010087).
- Ferrándiz MJ, Arnanz C, Martín-Galiano AJ, Rodríguez-Martín C, de la Campa AG. Role of global and local topology in the regulation of gene expression in Streptococcus pneumoniae. *PLoS One* 2014. PMID [25019515](https://pubmed.ncbi.nlm.nih.gov/25019515/); DOI [10.1371/journal.pone.0101574](https://doi.org/10.1371/journal.pone.0101574).
- Jha RK, Tare P, Nagaraja V. Regulation of the gyr operon of Mycobacterium tuberculosis by overlapping promoters, DNA topology, and reiterative transcription. *Biochem Biophys Res Commun* 2018. PMID [29775608](https://pubmed.ncbi.nlm.nih.gov/29775608/); DOI [10.1016/j.bbrc.2018.05.067](https://doi.org/10.1016/j.bbrc.2018.05.067).
- Ahmed W, Menon S, Karthik PV, Nagaraja V. Autoregulation of topoisomerase I expression by supercoiling sensitive transcription. *Nucleic Acids Res* 2016. PMID [26496944](https://pubmed.ncbi.nlm.nih.gov/26496944/); DOI [10.1093/nar/gkv1088](https://doi.org/10.1093/nar/gkv1088).
- Schröder W, et al. Altering gene expression by aminocoumarins: the role of DNA supercoiling in Staphylococcus aureus. *BMC Genomics* 2014. PMID [24734910](https://pubmed.ncbi.nlm.nih.gov/24734910/); DOI [10.1186/1471-2164-15-291](https://doi.org/10.1186/1471-2164-15-291).
- Gongerowska-Jac M, et al. Global chromosome topology and the two-component systems in concerted manner regulate transcription in Streptomyces. *mSystems* 2021. PMID [34783581](https://pubmed.ncbi.nlm.nih.gov/34783581/); DOI [10.1128/mSystems.01142-21](https://doi.org/10.1128/mSystems.01142-21).
- Parsot C, Mekalanos JJ. Structural analysis of the acfA and acfD genes of Vibrio cholerae: effects of DNA topology and transcriptional activators on expression. *J Bacteriol* 1992. PMID [1644747](https://pubmed.ncbi.nlm.nih.gov/1644747/); DOI [10.1128/jb.174.16.5211-5218.1992](https://doi.org/10.1128/jb.174.16.5211-5218.1992).
- Lal A, et al. Genome scale patterns of supercoiling in a bacterial chromosome. *Nat Commun* 2016. PMID [27025941](https://pubmed.ncbi.nlm.nih.gov/27025941/); DOI [10.1038/ncomms11055](https://doi.org/10.1038/ncomms11055).
- Sutormin D, Rubanova N, Logacheva M, Ghilarov D, Severinov K. Single-nucleotide-resolution mapping of DNA gyrase cleavage sites across the Escherichia coli genome. *Nucleic Acids Res* 2019. PMID [30517674](https://pubmed.ncbi.nlm.nih.gov/30517674/); DOI [10.1093/nar/gky1222](https://doi.org/10.1093/nar/gky1222).
- El Sayyed H, et al. Mapping topoisomerase IV binding and activity sites on the E. coli genome. *PLoS Genet* 2016. PMID [27171414](https://pubmed.ncbi.nlm.nih.gov/27171414/); DOI [10.1371/journal.pgen.1006025](https://doi.org/10.1371/journal.pgen.1006025).
- Sutormin D, Galivondzhyan A, Gafurov A, Severinov K. Single-nucleotide resolution detection of Topo IV cleavage activity in the Escherichia coli genome with Topo-Seq. *Front Microbiol* 2023. PMID [37089538](https://pubmed.ncbi.nlm.nih.gov/37089538/); DOI [10.3389/fmicb.2023.1160736](https://doi.org/10.3389/fmicb.2023.1160736).
- Ferrándiz MJ, Hernández P, de la Campa AG. Genome-wide proximity between RNA polymerase and DNA topoisomerase I supports transcription in Streptococcus pneumoniae. *PLoS Genet* 2021. PMID [33930020](https://pubmed.ncbi.nlm.nih.gov/33930020/); DOI [10.1371/journal.pgen.1009542](https://doi.org/10.1371/journal.pgen.1009542).

## 11. Provenance y control de calidad

- **Consulta:** 2026-11-30. PubMed E-utilities (`efetch`), Europe PMC REST, PMC OA y GEO/ENA/BioStudies para accesiones.
- **Verificación:** cada PMID/DOI se resolvió contra PubMed/Europe PMC. No se usaron identificadores generados por el modelo.
- **Valores:** los folds, σ, ΔLk y recuentos se copiaron de abstracts/textos citados; los que no estaban se marcan `not_reported`. No se convirtieron unidades ni se recalcularon σ.
- **Coordenadas:** no se usaron coordenadas genómicas absolutas. Las posiciones `+1..−160`, `314 pb` y `173 pb` son las reportadas por las fuentes.
- **No se descargaron genomas ni datos crudos.** Las accesiones son para uso futuro.
- **No se modificaron** `webapp`, módulos, código, créditos ni datos existentes. Este documento y los dos TSV son nuevos.
- **No se hizo commit.**

## 12. Archivos

- [`docs/DNA_SUPERCOILING_LITERATURE_CASES.md`](DNA_SUPERCOILING_LITERATURE_CASES.md) — este documento.
- [`docs/examples/dna_supercoiling/cases.tsv`](examples/dna_supercoiling/cases.tsv) — 22 casos × 13 columnas.
- [`docs/examples/dna_supercoiling/datasets.tsv`](examples/dna_supercoiling/datasets.tsv) — 8 datasets × 13 columnas.
