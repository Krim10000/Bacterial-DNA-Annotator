# Lazos regulatorios bacterianos documentados (más allá de K-12 y de CASES)

> **Última modificación:** 2026-11-30
> **Qué es:** corpus curado de lazos regulatorios transcripcionales descritos en literatura primaria y revisiones, con PMID/DOI verificados, para adaptar la capa de lazos (`control_loops` / `regulatory_cycles`) y construir pruebas de recuperación fuera de *E. coli* K-12.
> **Qué no es:** no es `CASES`, no es RegulonDB y no es validación experimental nueva. Ninguna fila se apoya en `data/cases/`, en RegulonDB ni en extracción automática de texto.
> **Datos:** [`docs/documented_regulatory_loops.tsv`](documented_regulatory_loops.tsv) — 49 filas, 7 especies, 38 PMIDs, 60 fuentes totales.

## 1. Resumen

| Métrica | Valor |
|---|---|
| Filas TF–diana | 49 |
| Especies | 7 |
| Lazos cerrados documentados (`closed_documented`) | 23 |
| Lazos cerrados inferidos (`closed_inferred`) | 4 |
| Lazos abiertos documentados (`open_documented`) | 22 |
| `documented_experimental` | 31 |
| `documented_review` | 15 |
| `inferred_from_function` | 3 |
| PMIDs citados en el TSV | 38 |
| Fuentes totales verificadas (TSV + contexto) | 60 |
| PMIDs o DOI inventados / no verificables | 0 |

| Especie | Filas | Sistemas cubiertos |
|---|---|---|
| *Escherichia coli* K-12 | 9 | LacI, TrpR, LexA, Fur, CRP, FNR |
| *Bacillus subtilis* | 10 | CcpA, SinR/SinI, Spo0A, PerR, Fur |
| *Pseudomonas aeruginosa* | 8 | LasR, RhlR, AlgU/AlgR/Vfr, Anr, Fur |
| *Staphylococcus aureus* | 8 | AgrA/RNAIII, SarA, Fur, PerR |
| *Mycobacterium tuberculosis* | 3 | DosR, IdeR, PhoP |
| *Vibrio cholerae* | 6 | ToxR/ToxT, HapR, VpsT, Fur |
| *Clostridioides difficile* | 5 | TcdR, CodY, Spo0A, CcpA |

40 de las 49 filas son de especies distintas de K-12. Las 49 son independientes de `CASES` y de RegulonDB.

## 2. Alcance y relación con lo existente

Este corpus complementa, sin reemplazarlos:

- [`CONTROL_LOOPS_SCHEMA.md`](CONTROL_LOOPS_SCHEMA.md): contrato de nodos/aristas y la regla de que una arista documentada no demuestra el lazo.
- [`CONTROL_LOOPS_CASES.md`](CONTROL_LOOPS_CASES.md): los 7 casos de K-12 (lac, trp, SOS, Fur, CRP, FNR, Fur-regulón) y el hallazgo de que CRP queda incompleto.
- [`OTHER_SPECIES_LOOPS_RESULTS.md`](OTHER_SPECIES_LOOPS_RESULTS.md): recuperación de LexA en 8 genomas, el único lazo que el pipeline ya recuperaba fuera de K-12.
- [`REGULATORY_CYCLES.md`](REGULATORY_CYCLES.md) y [`CONTROL_LOOPS_401.md`](CONTROL_LOOPS_401.md): taxonomía y límites del detector topológico.

El objetivo operativo es doble: (i) dar ejemplos documentados con signo y efector para adaptar tipos de nodo/arista; (ii) servir como *ground truth* de recuperación por especie, sin usar curaduría como entrada del detector.

## 3. Método y verificación

### 3.1 Fuente de evidencia

- Fecha de consulta: **2026-11-30**.
- PubMed E-utilities: `esearch` (título/autor/año), `esummary` (PMID, DOI, revista, año) y `efetch` (abstract) vía `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/`.
- Cada candidato se confirmó por título y autores; el DOI se tomó de `esummary` (campo `articleids`) y se comparó con el DOI tabulado.
- Se leyó el abstract de cada fuente antes de fijar `sign_tf_target`, `sign_effector_tf` y `notes`. No se inventó ningún identificador.
- No se usaron RegulonDB, CASES, EcoCyc, SubtiWiki ni minería de texto como fuente de filas.

### 3.2 Criterios de inclusión

1. La regulación TF → diana está descrita de forma explícita (no solo por motivo o homología).
2. Hay una señal o efector identificado, o se declara `na` cuando la regulación no depende de un efector.
3. La especie y el nombre del operón/gen son resolubles en la literatura.
4. Se prefiere una fuente primaria; si solo hay revisión, se marca `documented_review` y no se asciende.

### 3.3 Criterios de exclusión

Aristas sostenidas solo por PWM/motivo, por homología con K-12, por RegulonDB/CASES, o casos sin efector ni condición declarables. Tampoco se incluyeron regulones completos: las dianas listadas son representativas, no exhaustivas.

### 3.4 Verificación ejecutada

| Control | Resultado |
|---|---|
| PMIDs del TSV resueltos en PubMed | 38/38 |
| DOI del TSV idénticos al DOI de PubMed | 38/38 |
| Fuentes de contexto resueltas | 22/22 |
| Total de fuentes verificadas | 60/60 |
| Filas con campos vacíos | 0/49 |
| Filas con `not_available` | 0 (no fue necesario) |

## 4. Convenciones

### 4.1 Signos

| Campo | `+` | `-` | `na` |
|---|---|---|---|
| `sign_tf_target` | el TF activa la diana | el TF reprime la diana | no aplica |
| `sign_effector_tf` | la señal/efector aumenta la actividad del TF | la disminuye | no hay efector |

El signo describe **actividad**, no abundancia. En fosforeles (Spo0A, DosR, PhoP) y en sensores redox (FNR, Anr) el TF puede estar presente pero inactivo.

### 4.2 `claim_level`

| Valor | Significado |
|---|---|
| `documented_experimental` | La relación TF–diana (y el efector cuando aplica) fue demostrada en el trabajo primario citado (mutante, fusión, EMSA/footprint, transcriptoma). |
| `documented_review` | La relación está descrita en una revisión; la evidencia primaria no se cita en esta fila. |
| `inferred_from_function` | Al menos una arista se infiere de la fisiología/función (p. ej. efecto indirecto o efector no medido); no debe presentarse como unión directa. |

### 4.3 `closure_status`

| Valor | Significado |
|---|---|
| `closed_documented` | Todas las aristas del ciclo están documentadas y el retorno usa un gen/producto identificado. |
| `closed_inferred` | El ciclo se cierra por fisiología (O2, H2O2 consumido por una enzima del regulón); el retorno no es una arista génica medida. |
| `open_documented` | TF → diana documentado, pero no hay retorno documentado; es una rama o cascada, no un lazo cerrado. |

Regla: `documented_loop_candidate` requiere `closed_documented` y `claim_level` distinto de `inferred_from_function`. `closed_inferred` debe quedar como `signed_loop_candidate` con `closure=inferred`. `open_documented` no debe reportarse como lazo.

### 4.4 `loop_type`

| Tipo | Definición |
|---|---|
| `feedback_negative_metabolic` | El producto de la ruta modula negativamente al TF (trp). |
| `feedback_negative_metal` | El metal importado por genes del regulón activa al represor (Fur, IdeR, PerR). |
| `feedback_negative_peroxide` | El H2O2 consumido por una enzima del regulón inactiva al represor (PerR). |
| `feedback_positive_inducer` | El inductor producido por la diana desbloquea al represor (lac). |
| `feedback_positive_sos` | El daño activa RecA*, que inactiva a LexA (SOS). |
| `feedback_positive_double_negative` | Dos represiones en serie producen activación neta (Spo0A–SinI–SinR). |
| `autoregulation_negative` | El TF reprime su propio gen. |
| `autoregulation_positive` | El TF activa su propio gen. |
| `autoregulation_dual` | El TF activa y reprime su propio gen desde promotores distintos (Spo0A Pv/Ps). |
| `double_negative_switch` | Switch bistable por antagonismo represor/antirrepresor (SinR/SinI). |
| `anti_sigma_feedback` | El sigma alternativo induce su propio operón y el anti-sigma lo inhibe (AlgU/MucA). |
| `qs_autoinduction` | El TF activa la sintasa del autoinductor que lo activa (LasR/lasI, RhlR/rhlI, AgrA/agrBDCA). |
| `qs_hierarchy` | Un sistema QS activa al siguiente sin retorno (LasR → RhlR; AgrA → RNAIII). |
| `qs_repression` | El regulador QS reprime el virulón (HapR → tcpP/tcpA). |
| `catabolite_sensing_open` | Señal de carbono (cAMP, P-Ser-HPr, FBP) modula al TF; el retorno no pasa por la diana (CRP, CcpA, Vfr). |
| `redox_sensing` | El O2 modula al TF; el cierre es ambiental/respiratorio (FNR, Anr). |
| `phosphorelay_sensing` | La actividad del TF depende de una cascada de fosforilación (Spo0A, DosR). |
| `virulence_cascade` | Cascada de activadores del virulón (ToxR/TcpP → ToxT → ctx/tcp). |
| `nutrient_repression` | El estado nutricional (GTP/BCAA) modula al represor (CodY). |
| `c_di_gmp_feedback` | El TF activa una diguanilato ciclasa y el c-di-GMP lo activa (VpsT/vpvABC). |
| `feedforward_repression` | El regulador reprime a un represor de la diana (RNAIII/Rot). |
| `open_regulon` | Rama de salida sin retorno identificado; se usa con `closure_status=open_documented`. |

### 4.5 Esquema del TSV

| Columna | Tipo | Descripción |
|---|---|---|
| `loop_id` | str | Identificador estable, único (`EC_*`, `BS_*`, `PA_*`, `SA_*`, `MT_*`, `VC_*`, `CD_*`). |
| `species` | str | Nombre de especie. |
| `genome` | str | Cepa de referencia y accesión RefSeq (`NC_...`). |
| `tf` | str | Factor de transcripción o sigma; `~P` indica forma fosforilada. |
| `target_operon_genes` | str | Operón/genes diana representativos. |
| `signal_effector` | str | Efector, señal o modificación que modula al TF; `ninguno` si no aplica. |
| `condition` | str | Condición en la que se afirma el lazo. |
| `sign_tf_target` | `+`/`-`/`na` | Signo TF → diana. |
| `sign_effector_tf` | `+`/`-`/`na` | Signo efector → actividad del TF. |
| `loop_type` | enum | Ver 4.4. |
| `closure_status` | enum | Ver 4.3. |
| `evidence_pmid` | int | PMID verificado. |
| `evidence_doi` | str | DOI verificado contra PubMed. |
| `evidence_type` | `experimental`/`review` | Tipo de la fuente citada. |
| `source_url` | URL | `https://pubmed.ncbi.nlm.nih.gov/<PMID>/`. |
| `claim_level` | enum | Ver 4.2. |
| `notes` | str | Mecanismo, límites, sinonimias y PMIDs de apoyo. |

## 5. Casos por especie

Los signos se muestran como `+` / `−`. `exp` = `documented_experimental`, `rev` = `documented_review`, `inf` = `inferred_from_function`.

### 5.1 *Escherichia coli* K-12 (9 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `EC_lac_lacZYA` | LacI | lacZYA (lacZ, lacY, lacA) | alolactosa (producida por LacZ a partir de lactosa) | − | − | `feedback_positive_inducer` | cerrado (doc.) | 15950160 | rev |
| `EC_lacI_lacI` | LacI | lacI (roadblock transcripcional en O3) | ninguno (regulación por concentración de LacI) | − | na | `autoregulation_negative` | cerrado (doc.) | 23658223 | exp |
| `EC_trpR_trp` | TrpR | trpLEDCBA (y aroH, aroL, mtr) | L-triptófano (corepresor) | − | + | `feedback_negative_metabolic` | cerrado (doc.) | 12556463 | rev |
| `EC_lexA_regulon` | LexA | recA, lexA, sulA, uvrA, uvrB, uvrD, umuDC | ADN monocatenario -> RecA* (coproteasa) | − | − | `feedback_positive_sos` | cerrado (doc.) | 18726173 | rev |
| `EC_lexA_auto` | LexA | lexA | ninguno (autoproteólisis basal; RecA* acelera) | − | na | `autoregulation_negative` | cerrado (doc.) | 32817380 | exp |
| `EC_fur_iron` | Fur | fepA, fhuA, entCEBAH, ryhB | Fe2+ (corepresor) | − | + | `feedback_negative_metal` | cerrado (doc.) | 24513162 | rev |
| `EC_crp_cAMP` | CRP | lacZYA, galETK, malT | cAMP | + | + | `catabolite_sensing_open` | abierto | 8394684 | rev |
| `EC_fnr_anaerobic` | FNR | narGHJI, fdhF, ndh, dmsA | O2 (inactiva el cluster [4Fe-4S]) | + | − | `redox_sensing` | cerrado (inf.) | 2248796 | rev |
| `EC_fnr_auto` | FNR | fnr | O2 / estado [4Fe-4S] | − | na | `autoregulation_negative` | cerrado (doc.) | 17293415 | exp |

### 5.2 *Bacillus subtilis* (10 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `BS_ccpA_alsSD` | CcpA | alsSD (acetofína, acetoin) | P-Ser-HPr (HPr-Ser46-P) y fructosa-1,6-bisfosfato | + | + | `catabolite_sensing_open` | abierto | 19202299 | rev |
| `BS_ccpA_citZ` | CcpA | citZ (citrato sintasa, entrada al TCA) | P-Ser-HPr y fructosa-1,6-bisfosfato | − | + | `catabolite_sensing_open` | abierto | 19202299 | rev |
| `BS_sinR_eps` | SinR | epsA-O (exopolisacárido) | SinI (antagonista de SinR) | − | − | `double_negative_switch` | abierto | 15661000 | exp |
| `BS_sinR_kinB` | SinR | kinB (quinasa del fosforelé de esporulación) | SinI | − | − | `double_negative_switch` | cerrado (doc.) | 29321771 | exp |
| `BS_sinR_tapA` | SinR | tapA-sipW-tasA (yqxM-sipW-tasA) | SinI | − | − | `double_negative_switch` | abierto | 16430695 | exp |
| `BS_spo0A_auto` | Spo0A~P | spo0A (promotores duales Pv/Ps) | fosforilación (KinA/B/C -> Spo0F -> Spo0B -> Spo0A) | + | + | `autoregulation_dual` | cerrado (doc.) | 1391039 | exp |
| `BS_spo0A_sinI` | Spo0A~P | sinI | fosforilación (fosforelé) | + | + | `feedback_positive_double_negative` | cerrado (doc.) | 29321771 | exp |
| `BS_perR_regulon` | PerR | mrgA, katA, ahpCF, zosA | H2O2 (oxida el Fe2+ del sitio e inactiva PerR) | − | − | `feedback_negative_peroxide` | cerrado (inf.) | 12486061 | exp |
| `BS_perR_auto` | PerR | perR (y fur) | Mn2+ | − | + | `autoregulation_negative` | cerrado (doc.) | 12029044 | exp |
| `BS_fur_regulon` | Fur | dhbACEBF (bacilibactina) y otros operones (20 en total) | Fe2+ | − | + | `feedback_negative_metal` | cerrado (doc.) | 12354229 | exp |

### 5.3 *Pseudomonas aeruginosa* (8 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `PA_lasR_lasI` | LasR | lasI, lasB | 3-oxo-C12-HSL (PAI-1) | + | + | `qs_autoinduction` | cerrado (doc.) | 25249263 | rev |
| `PA_lasR_rhlR` | LasR | rhlR | 3-oxo-C12-HSL | + | + | `qs_hierarchy` | abierto | 9150205 | exp |
| `PA_rhlR_rhlI` | RhlR | rhlI, rhlAB | C4-HSL (PAI-2) | + | + | `qs_autoinduction` | cerrado (doc.) | 25249263 | rev |
| `PA_algU_algD` | AlgU (sigma22/AlgT) | algD operón (algD-alg8-alg44...), algU-mucA-mucB | MucA (anti-sigma; su degradación por AlgW/Prc libera AlgU) | + | − | `anti_sigma_feedback` | cerrado (doc.) | 7961421 | exp |
| `PA_algR_algD` | AlgR | algD | AlgR (unión directa al promotor de algD) | + | na | `open_regulon` | abierto | 15813726 | rev |
| `PA_vfr_lasR` | Vfr | lasR | cAMP | + | + | `catabolite_sensing_open` | abierto | 9190808 | exp |
| `PA_anr_denit` | Anr | narGHJI, nirS, norCB | O2 | + | − | `redox_sensing` | cerrado (inf.) | 20553552 | exp |
| `PA_fur_iron` | Fur | prrF1/prrF2 (sRNA) y pvdS | Fe2+ | − | + | `feedback_negative_metal` | cerrado (doc.) | 15210934 | exp |

### 5.4 *Staphylococcus aureus* (8 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `SA_agrA_auto` | AgrA~P | agrBDCA (promotor P2) | AIP (autoinducing peptide) via AgrC | + | + | `qs_autoinduction` | cerrado (doc.) | 12791129 | rev |
| `SA_agrA_rnaIII` | AgrA~P | RNAIII (promotor P3) | AIP | + | + | `qs_hierarchy` | abierto | 12791129 | rev |
| `SA_rnaIII` | RNAIII | spa (proteína A), rot | AIP (via Agr) | − | + | `feedforward_repression` | abierto | 30953424 | rev |
| `SA_sarA` | SarA | agr (P2/P3) | ninguno (unión directa al ADN) | + | na | `open_regulon` | abierto | 30953424 | rev |
| `SA_fur_siderophores` | Fur | sstABCD, sirABC, fhuD2 | Fe2+ | − | + | `feedback_negative_metal` | cerrado (doc.) | 11133939 | exp |
| `SA_fur_katA` | Fur | katA (catalasa) | Fe2+ | + | + | `open_regulon` | abierto | 11133939 | inf |
| `SA_perR_regulon` | PerR | katA, ahpCF, bcp, trxB, ftn, mrgA | H2O2 (oxida el Fe2+ del sitio; PerR es Mn2+-dependiente) | − | − | `feedback_negative_peroxide` | cerrado (inf.) | 11349039 | exp |
| `SA_perR_auto` | PerR | perR, fur | Mn2+ | − | + | `autoregulation_negative` | cerrado (doc.) | 11349039 | exp |

### 5.5 *Mycobacterium tuberculosis* (3 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `MT_dosR` | DosR (DevR) | hspX (acr/Rv2031c), Rv1733c, Rv1738 | hipoxia/NO (sensores DosS/DosT) | + | + | `phosphorelay_sensing` | abierto | 12694625 | exp |
| `MT_ideR` | IdeR | mbtB/mbtI (micobactina), irtAB | Fe2+ | − | + | `feedback_negative_metal` | cerrado (doc.) | 12065475 | exp |
| `MT_phoPR` | PhoP~P | phoPR (y phoR) | fosforilación (PhoR) | + | + | `autoregulation_positive` | cerrado (doc.) | 18757548 | exp |

### 5.6 *Vibrio cholerae* (6 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `VC_toxR_toxT` | ToxR | toxT | señales de intestino (sales biliares, pH, temperatura) | + | + | `virulence_cascade` | abierto | 2052618 | exp |
| `VC_toxT_regulon` | ToxT | ctxAB, tcpA, tcpF, acfD | ninguno resuelto (ToxT es activador directo) | + | na | `virulence_cascade` | abierto | 2052618 | exp |
| `VC_hapR_virulence` | HapR | tcpP, tcpA | autoinductores QS (CAI-1/AI-2) via LuxO | − | + | `qs_repression` | abierto | 32362889 | exp |
| `VC_hapR_toxT` | HapR | toxT | QS | − | + | `qs_repression` | abierto | 32362889 | inf |
| `VC_vpsT_cdiGMP` | VpsT | vpsL, vpsA, vpvABC | c-di-GMP | + | + | `c_di_gmp_feedback` | cerrado (doc.) | 34908143 | exp |
| `VC_fur_virulence` | Fur | tcpP, toxT, tcpA | Fe2+ (presunto; Fur es sensor de hierro) | + | + | `open_regulon` | abierto | 32362889 | exp |

### 5.7 *Clostridioides difficile* (5 filas)

| loop_id | TF | Diana | Señal / efector | TF→diana | efector→TF | loop_type | cierre | PMID | claim |
|---|---|---|---|---|---|---|---|---|---|
| `CD_tcdR_auto` | TcdR (sigmaT) | tcdR | ninguno (factor sigma alternativo) | + | na | `autoregulation_positive` | cerrado (doc.) | 17725558 | exp |
| `CD_tcdR_toxins` | TcdR (sigmaT) | tcdA, tcdB | ninguno (factor sigma alternativo) | + | na | `open_regulon` | abierto | 11320220 | exp |
| `CD_codY` | CodY | tcdR (y genes del PaLoc) | GTP + aminoácidos de cadena ramificada | − | + | `nutrient_repression` | abierto | 17725558 | exp |
| `CD_spo0A` | Spo0A~P | tcdA, tcdB | fosforilación (quinasa de Spo0A) | + | + | `phosphorelay_sensing` | abierto | 19783633 | inf |
| `CD_ccpA` | CcpA | tcdA, tcdB | fructosa-1,6-bisfosfato (FBP) | − | + | `catabolite_sensing_open` | abierto | 21299645 | exp |

## 6. Lectura de los circuitos y trampas

### 6.1 Lazos cerrados documentados (23)

Son el *ground truth* fuerte: todas las aristas están documentadas y el retorno usa un gen o producto identificado. Se agrupan en cinco patrones:

- **Metal–transporte–represor (5):** Fur en K-12, *B. subtilis*, *P. aeruginosa* y *S. aureus*, e IdeR en *M. tuberculosis*. El metal entra por transportadores del propio regulón y reactiva al represor.
- **Autoinducción por QS (3 + 1):** LasR→lasI, RhlR→rhlI, AgrA→agrBDCA y VpsT→vpvABC (c-di-GMP). La diana produce la señal que activa al TF: es el patrón más limpio de lazo positivo.
- **Autoregulación (8):** 5 negativas (LacI, LexA, FNR, PerR en *B. subtilis* y *S. aureus*), 2 positivas (PhoP, TcdR) y 1 dual (Spo0A Pv/Ps).
- **Doble negación (3):** SinR⊣kinB→Spo0A~P→SinI⊣SinR; Spo0A~P→sinI con el mismo cierre; AlgU→algU-mucA con MucA⊣AlgU.
- **Metabólico clásico (3):** lac (inductor producido por LacZ), trp (corepresor producido por TrpE/G) y SOS (RecA* inactiva LexA).

Los patrones no son conjuntos disjuntos: AlgU/MucA es a la vez doble negación y anti-sigma, y VpsT comparte el patrón de autoinducción con el QS. Los recuentos de §7 cuentan filas por patrón operativo, no particiones exclusivas.

### 6.2 Lazos cerrados inferidos (4)

FNR y Anr (O2), PerR de *B. subtilis* y de *S. aureus* (H2O2). El signo TF–diana y efector–TF está documentado, pero el retorno es fisiológico: O2 consumido por la cadena respiratoria o H2O2 consumido por KatA. No hay una arista génica de retorno medida. Deben emitirse como `signed_loop_candidate` con `closure=inferred`, nunca como `documented_loop_candidate`.

### 6.3 Lazos abiertos (22)

La mayoría de los casos fuera de K-12 son **ramas o cascadas**, no ciclos: CRP, CcpA (dos filas en *B. subtilis* y una en *C. difficile*), SinR→eps/tapA, LasR→rhlR, AlgR, Vfr, AgrA→RNAIII, RNAIII→spa/rot, SarA, Fur→katA, DosR, ToxR→ToxT, ToxT→ctx/tcp, HapR→tcpP/tcpA, HapR→toxT, Fur→virulencia en *V. cholerae*, TcdR→toxinas, CodY y Spo0A→toxinas.

Son el control negativo más importante del detector: un regulador en la cima de una jerarquía (QS, virulón, CCR) parece cerrar un lazo si se confunde "regula la diana" con "la diana regula al TF". El TSV los marca `open_documented` precisamente para que no se promuevan.

### 6.4 Trampas que el sistema debe resistir

1. **Fur no siempre reprime.** En *S. aureus* Fur es regulador positivo de katA (directo o indirecto) y en *V. cholerae* Fur activa tcpP/toxT/tcpA. Un prior "Fur = represor" produce signos falsos.
2. **El efector no siempre lo produce la diana.** cAMP viene de CyaA, no del operón lac; el FBP de *C. difficile* viene de la glucólisis, no de las toxinas. Solo lac, trp, SOS, QS y VpsT tienen retorno producido por la diana.
3. **El efector puede ser ambiental.** O2, Fe2+ y H2O2 no se codifican en el genoma. El detector necesita `condition` y no debe inventar una arista gen→condición.
4. **El signo depende de la condición.** MucA inhibe a AlgU hasta que el estrés de envoltura lo degrada; en ese momento el signo efectivo cambia. Sin condición, el lazo no es afirmable.
5. **El TF puede ser un sigma.** AlgU (σ22) y TcdR (σT) no son factores de transcripción clásicos: se unen a la ARN polimerasa y reconocen promotores. El nodo debe ser `sigma`, no `tf`.
6. **La actividad no es abundancia.** Spo0A, DosR y PhoP se activan por fosforilación; FNR y Anr por un cluster Fe-S. Medir expresión del gen no mide el estado activo.
7. **La inhibición es proteína–proteína.** MucA⊣AlgU, SinI⊣SinR y RecA*⊣LexA no son metabolitos; requieren `protein_modulates` con signo `-`, no `metabolite_modulates`.
8. **Un TF puede tener signos opuestos en dianas distintas.** Spo0A activa Pv y reprime Ps; Fur de *S. aureus* reprime sideróforos y activa katA. Por eso hay una fila por diana/signo y no un signo agregado por TF.
9. **El mismo regulador cambia de signo entre especies.** El caso PhoP es explícito: autoregulación positiva en H37Rv y negativa descrita en H37Ra.
10. **La nomenclatura cambia.** `algT`=`algU`, `yqxM`=`tapA`, `txeR`=`tcdR`, `devR`=`dosR`, PAI-1=3-oxo-C12-HSL, PAI-2=C4-HSL. Además HPr se fosforila en Ser46 en *B. subtilis* y en Ser45 en *C. difficile*.

### 6.5 Lo que el corpus no demuestra

Ninguna fila demuestra que el lazo exista *in vivo* como ciclo cerrado: demuestra que cada arista está publicada. La distinción `closed_documented` / `closed_inferred` / `open_documented` es exactamente la que el pipeline debe preservar hasta la salida.

## 7. Protocolo de prueba de recuperación

El TSV se puede usar como *ground truth* de recuperación (no como entrada del detector). Propuesta mínima, sin tocar código:

| Prueba | Filas | Esperado | Métrica |
|---|---|---|---|
| Autoregulación negativa | 5 | self-loop TF→gen(TF) con signo `-` | recall 5/5 |
| Autoregulación positiva o dual | 3 | ciclo con signo `+` (o dos promotores) | recall 3/3 |
| QS con autoinducción | 3 | ciclo TF→sintasa→AHL→TF | recall 3/3 |
| c-di-GMP | 1 | ciclo VpsT→vpvABC→c-di-GMP→VpsT | recall 1/1 |
| Anti-sigma / antirrepresor | 3 | ciclo con arista de inhibición proteica | recall 3/3 |
| Metal negativo | 5 | ciclo TF→transportador→metal→TF | recall 5/5 |
| Redox / peróxido | 4 | ciclo con `closure=inferred` | recall 4/4, sin ascender a documentado |
| Abiertos | 22 | **ningún** ciclo; solo arista TF→diana | falsos positivos = 0 |
| Indirectos | 3 | arista marcada `inferred`; sin unión directa | falsos positivos = 0 |

Las pruebas se solapan: los 3 casos indirectos están también entre los 22 abiertos, y las autoregulaciones forman parte de los lazos cerrados. La tabla no suma 49.

Aserciones que conviene codificar en el arnés de prueba:

```text
para cada fila closed_documented: el detector devuelve un ciclo que contiene tf y al menos un gen de target_operon_genes
para cada fila open_documented:   el detector NO devuelve ciclo; a lo sumo devuelve la arista tf -> diana
para cada fila inferred:          la arista se emite con claim=inferred y no como unión directa
para autoregulaciones:            el ciclo es tf -> operon -> gen(tf) -> tf
para QS:                          el ciclo incluye la sintasa (lasI/rhlI/agrBDCA/vpvABC) y el nodo señal
```

**Advertencia de signo:** no calcular el signo del ciclo multiplicando solo `sign_tf_target` y `sign_effector_tf`. Falta el paso enzima→metabolito, que tiene su propio signo (KatA *consume* H2O2 = `-`; LacZ *produce* alolactosa = `+`; un transportador *importa* Fe2+ = `+`). El TSV no codifica ese paso a propósito, para no fabricar un signo de ciclo que la literatura no afirma.

## 8. Adaptaciones sugeridas (sin tocar código)

1. **Tipos de nodo:** agregar `sigma` (AlgU, TcdR), `rna` (RNAIII), `protein` (MucA, SinI, RecA, Spo0F/Spo0B), `signal` (AHL, c-di-GMP, GTP, FBP, cAMP) y `condition` (O2, Fe2+, H2O2, estrés de envoltura).
2. **Tipos de arista:** `protein_modulates` (inhibición proteica), `sigma_promoter`, `activity_state` (fosforilación/Fe-S) y `signal_produced_by` (sintasa → señal).
3. **Procedencia del efector:** distinguir (a) producido por la diana, (b) importado por transportadores del regulón, (c) ambiental, (d) señal del hospedero, (e) segundo mensajero. Cambia el tipo de cierre.
4. **Condición obligatoria para el signo:** MucA/AlgU, PerR/H2O2 y FNR/O2 no tienen signo sin condición; la tabla ya la declara.
5. **Tabla de sinónimos:** algT/algU, yqxM/tapA, txeR/tcdR, devR/dosR, PAI-1/3-oxo-C12-HSL, PAI-2/C4-HSL, HPr-Ser46-P/HPr-Ser45-P.
6. **Estado de actividad:** para fosforeles, el nodo TF debe llevar `active_via=phosphorylation`; para FNR/Anr, `active_via=FeS_cluster`.
7. **No agregar signos por TF:** una fila por diana y signo. Si el pipeline agrega por TF, Spo0A y Fur de *S. aureus* quedan mal.
8. **Genoma en la clave:** usar `genome` (accesión RefSeq) en la clave de recuperación, no solo especie; PhoP H37Rv vs H37Ra lo exige.
9. **Preservar `closure_status` en la salida:** `documented_loop_candidate` solo si `closed_documented`; `signed_loop_candidate` si `closed_inferred`; `open_documented` no es lazo.
10. **Evaluar aristas y ciclos por separado:** precisión/recall de aristas TF→diana, y precisión/recall de ciclos; los 22 abiertos son el conjunto de falsos positivos de ciclo.

## 9. Límites y decisiones

- **Lectura a nivel de abstract.** No se accedió a texto completo de pago; por eso varios mecanismos quedan como "directo o indirecto" y se marcan `inferred_from_function`. No se afirma unión directa sin EMSA/footprint o ChIP citados.
- **Cobertura taxonómica:** 7 especies: proteobacterias (*E. coli*, *P. aeruginosa*, *V. cholerae*), Firmicutes (*B. subtilis*, *S. aureus*, *C. difficile*) y una Actinobacteria (*M. tuberculosis*). No hay Streptomyces, cianobacterias, Caulobacter ni arqueas.
- **Dianas representativas, no regulones completos.** Cada fila elige genes/operones canónicos; no es un catálogo exhaustivo de sitios de unión.
- **Efectores no medidos:** el cAMP de Vfr y el modulador de ToxT no se midieron en los trabajos citados; se declaran como presuntos en `notes`.
- **Variación de cepa:** PhoP H37Rv/H37Ra es el caso documentado; no se exploraron todas las variantes de las 7 especies.
- **Sin validación experimental nueva.** El corpus es literatura; no reemplaza un ensayo ni un GT de RegulonDB para K-12.
- **Ubicación del TSV:** `data/**` está ignorado por `.gitignore` (solo `data/README.md` tiene excepción), así que la ruta canónica `data/reference/documented_regulatory_loops.tsv` quedaría sin versionar. Se dejó el TSV en `docs/` para que sea versionable. Para publicarlo en `data/reference/` hace falta una excepción como `!data/reference/` o `!data/reference/documented_regulatory_loops.tsv`; no se aplicó porque implicaba modificar un archivo existente y estaba fuera de alcance.
- **Sin cambios de código, tests ni commit.** Este documento y el TSV son los únicos artefactos nuevos.
- **Vigencia:** PMIDs/DOI verificados el 2026-11-30. PubMed puede cambiar (retracciones, erratas); revalidar antes de publicar.

## 10. Fuentes

### 10.1 Fuentes que sostienen filas del TSV (38)

| Uso | PMID | DOI | Tipo | Cita |
|---|---|---|---|---|
| `EC_lac_lacZYA` | [15950160](https://pubmed.ncbi.nlm.nih.gov/15950160/) | [10.1016/j.crvi.2005.04.004](https://doi.org/10.1016/j.crvi.2005.04.004) | revisión | Lewis M (2005) C R Biol |
| `EC_lacI_lacI` | [23658223](https://pubmed.ncbi.nlm.nih.gov/23658223/) | [10.1093/nar/gkt351](https://doi.org/10.1093/nar/gkt351) | primaria | Semsey S et al. (2013) Nucleic Acids Res |
| `EC_trpR_trp` | [12556463](https://pubmed.ncbi.nlm.nih.gov/12556463/) | [10.1074/jbc.X200012200](https://doi.org/10.1074/jbc.X200012200) | revisión | Yanofsky C (2003) J Biol Chem |
| `EC_lexA_regulon` | [18726173](https://pubmed.ncbi.nlm.nih.gov/18726173/) | [10.1007/s00018-008-8378-6](https://doi.org/10.1007/s00018-008-8378-6) | revisión | Butala M et al. (2009) Cell Mol Life Sci |
| `EC_lexA_auto` | [32817380](https://pubmed.ncbi.nlm.nih.gov/32817380/) | [10.1128/mSphere.00718-20](https://doi.org/10.1128/mSphere.00718-20) | primaria | Kozuch BC et al. (2020) mSphere |
| `EC_fur_iron` | [24513162](https://pubmed.ncbi.nlm.nih.gov/24513162/) | [10.1016/j.abb.2014.01.029](https://doi.org/10.1016/j.abb.2014.01.029) | revisión | Fillat MF (2014) Arch Biochem Biophys |
| `EC_crp_cAMP` | [8394684](https://pubmed.ncbi.nlm.nih.gov/8394684/) | [10.1146/annurev.bi.62.070193.003533](https://doi.org/10.1146/annurev.bi.62.070193.003533) | revisión | Kolb A et al. (1993) Annu Rev Biochem |
| `EC_fnr_anaerobic` | [2248796](https://pubmed.ncbi.nlm.nih.gov/2248796/) | [10.1111/j.1574-6968.1990.tb04109.x](https://doi.org/10.1111/j.1574-6968.1990.tb04109.x) | revisión | Spiro S, Guest JR (1990) FEMS Microbiol Rev |
| `EC_fnr_auto` | [17293415](https://pubmed.ncbi.nlm.nih.gov/17293415/) | [10.1128/JB.00052-07](https://doi.org/10.1128/JB.00052-07) | primaria | Mettert EL, Kiley PJ (2007) J Bacteriol |
| `BS_ccpA_alsSD`, `BS_ccpA_citZ` | [19202299](https://pubmed.ncbi.nlm.nih.gov/19202299/) | [10.1271/bbb.80479](https://doi.org/10.1271/bbb.80479) | revisión | Fujita Y (2009) Biosci Biotechnol Biochem |
| `BS_sinR_eps` | [15661000](https://pubmed.ncbi.nlm.nih.gov/15661000/) | [10.1111/j.1365-2958.2004.04440.x](https://doi.org/10.1111/j.1365-2958.2004.04440.x) | primaria | Kearns DB et al. (2005) Mol Microbiol |
| `BS_sinR_kinB`, `BS_spo0A_sinI` | [29321771](https://pubmed.ncbi.nlm.nih.gov/29321771/) | [10.3389/fmicb.2017.02502](https://doi.org/10.3389/fmicb.2017.02502) | primaria | Fujita Y et al. (2017) Front Microbiol |
| `BS_sinR_tapA` | [16430695](https://pubmed.ncbi.nlm.nih.gov/16430695/) | [10.1111/j.1365-2958.2005.05019.x](https://doi.org/10.1111/j.1365-2958.2005.05019.x) | primaria | Chu F et al. (2006) Mol Microbiol |
| `BS_spo0A_auto` | [1391039](https://pubmed.ncbi.nlm.nih.gov/1391039/) | [10.1016/0300-9084(92)90133-y](https://doi.org/10.1016/0300-9084(92)90133-y) | primaria | Strauch MA (1992) Biochimie |
| `BS_perR_regulon` | [12486061](https://pubmed.ncbi.nlm.nih.gov/12486061/) | [10.1128/JB.185.1.243-253.2003](https://doi.org/10.1128/JB.185.1.243-253.2003) | primaria | Helmann JD et al. (2003) J Bacteriol |
| `BS_perR_auto` | [12029044](https://pubmed.ncbi.nlm.nih.gov/12029044/) | [10.1128/JB.184.12.3276-3286.2002](https://doi.org/10.1128/JB.184.12.3276-3286.2002) | primaria | Fuangthong M et al. (2002) J Bacteriol |
| `BS_fur_regulon` | [12354229](https://pubmed.ncbi.nlm.nih.gov/12354229/) | [10.1046/j.1365-2958.2002.03113.x](https://doi.org/10.1046/j.1365-2958.2002.03113.x) | primaria | Baichoo N et al. (2002) Mol Microbiol |
| `PA_lasR_lasI`, `PA_rhlR_rhlI` | [25249263](https://pubmed.ncbi.nlm.nih.gov/25249263/) | [10.1007/s13238-014-0100-x](https://doi.org/10.1007/s13238-014-0100-x) | revisión | Lee J, Zhang L (2015) Protein Cell |
| `PA_lasR_rhlR` | [9150205](https://pubmed.ncbi.nlm.nih.gov/9150205/) | [10.1128/jb.179.10.3127-3132.1997](https://doi.org/10.1128/jb.179.10.3127-3132.1997) | primaria | Pesci EC et al. (1997) J Bacteriol |
| `PA_algU_algD` | [7961421](https://pubmed.ncbi.nlm.nih.gov/7961421/) | [10.1128/jb.176.21.6677-6687.1994](https://doi.org/10.1128/jb.176.21.6677-6687.1994) | primaria | DeVries CA, Ohman DE (1994) J Bacteriol |
| `PA_algR_algD` | [15813726](https://pubmed.ncbi.nlm.nih.gov/15813726/) | [10.1111/j.1365-2958.2005.04552.x](https://doi.org/10.1111/j.1365-2958.2005.04552.x) | revisión | Ramsey DM, Wozniak DJ (2005) Mol Microbiol |
| `PA_vfr_lasR` | [9190808](https://pubmed.ncbi.nlm.nih.gov/9190808/) | [10.1128/jb.179.12.3928-3935.1997](https://doi.org/10.1128/jb.179.12.3928-3935.1997) | primaria | Albus AM et al. (1997) J Bacteriol |
| `PA_anr_denit` | [20553552](https://pubmed.ncbi.nlm.nih.gov/20553552/) | [10.1111/j.1462-2920.2010.02252.x](https://doi.org/10.1111/j.1462-2920.2010.02252.x) | primaria | Trunk K et al. (2010) Environ Microbiol |
| `PA_fur_iron` | [15210934](https://pubmed.ncbi.nlm.nih.gov/15210934/) | [10.1073/pnas.0403423101](https://doi.org/10.1073/pnas.0403423101) | primaria | Wilderman PJ et al. (2004) PNAS |
| `SA_agrA_auto`, `SA_agrA_rnaIII` | [12791129](https://pubmed.ncbi.nlm.nih.gov/12791129/) | [10.1046/j.1365-2958.2003.03526.x](https://doi.org/10.1046/j.1365-2958.2003.03526.x) | revisión | Novick RP (2003) Mol Microbiol |
| `SA_rnaIII`, `SA_sarA` | [30953424](https://pubmed.ncbi.nlm.nih.gov/30953424/) | [10.1128/microbiolspec.GPP3-0031-2018](https://doi.org/10.1128/microbiolspec.GPP3-0031-2018) | revisión | Jenul C, Horswill AR (2019) Microbiol Spectr |
| `SA_fur_siderophores`, `SA_fur_katA` | [11133939](https://pubmed.ncbi.nlm.nih.gov/11133939/) | [10.1128/JB.183.2.468-475.2001](https://doi.org/10.1128/JB.183.2.468-475.2001) | primaria | Horsburgh MJ et al. (2001) J Bacteriol |
| `SA_perR_regulon`, `SA_perR_auto` | [11349039](https://pubmed.ncbi.nlm.nih.gov/11349039/) | [10.1128/IAI.69.6.3744-3754.2001](https://doi.org/10.1128/IAI.69.6.3744-3754.2001) | primaria | Horsburgh MJ et al. (2001) Infect Immun |
| `MT_dosR` | [12694625](https://pubmed.ncbi.nlm.nih.gov/12694625/) | [10.1046/j.1365-2958.2003.03474.x](https://doi.org/10.1046/j.1365-2958.2003.03474.x) | primaria | Park HD et al. (2003) Mol Microbiol |
| `MT_ideR` | [12065475](https://pubmed.ncbi.nlm.nih.gov/12065475/) | [10.1128/IAI.70.7.3371-3381.2002](https://doi.org/10.1128/IAI.70.7.3371-3381.2002) | primaria | Rodriguez GM et al. (2002) Infect Immun |
| `MT_phoPR` | [18757548](https://pubmed.ncbi.nlm.nih.gov/18757548/) | [10.1128/JB.00712-08](https://doi.org/10.1128/JB.00712-08) | primaria | Gonzalo-Asensio J et al. (2008) J Bacteriol |
| `VC_toxR_toxT`, `VC_toxT_regulon` | [2052618](https://pubmed.ncbi.nlm.nih.gov/2052618/) | [10.1073/pnas.88.12.5403](https://doi.org/10.1073/pnas.88.12.5403) | primaria | DiRita VJ et al. (1991) PNAS |
| `VC_hapR_virulence`, `VC_hapR_toxT`, `VC_fur_virulence` | [32362889](https://pubmed.ncbi.nlm.nih.gov/32362889/) | [10.3389/fmicb.2020.00709](https://doi.org/10.3389/fmicb.2020.00709) | primaria | Gao H et al. (2020) Front Microbiol |
| `VC_vpsT_cdiGMP` | [34908143](https://pubmed.ncbi.nlm.nih.gov/34908143/) | [10.1093/nar/gkab1194](https://doi.org/10.1093/nar/gkab1194) | primaria | Guest T et al. (2022) Nucleic Acids Res |
| `CD_tcdR_auto`, `CD_codY` | [17725558](https://pubmed.ncbi.nlm.nih.gov/17725558/) | [10.1111/j.1365-2958.2007.05906.x](https://doi.org/10.1111/j.1365-2958.2007.05906.x) | primaria | Dineen SS et al. (2007) Mol Microbiol |
| `CD_tcdR_toxins` | [11320220](https://pubmed.ncbi.nlm.nih.gov/11320220/) | [10.1073/pnas.101126598](https://doi.org/10.1073/pnas.101126598) | primaria | Mani N, Dupuy B (2001) PNAS |
| `CD_spo0A` | [19783633](https://pubmed.ncbi.nlm.nih.gov/19783633/) | [10.1128/JB.00882-09](https://doi.org/10.1128/JB.00882-09) | primaria | Underwood S et al. (2009) J Bacteriol |
| `CD_ccpA` | [21299645](https://pubmed.ncbi.nlm.nih.gov/21299645/) | [10.1111/j.1365-2958.2010.07495.x](https://doi.org/10.1111/j.1365-2958.2010.07495.x) | primaria | Antunes A et al. (2011) Mol Microbiol |

### 10.2 Fuentes de contexto (22)

| Tema | PMID | DOI | Tipo | Cita |
|---|---|---|---|---|
| Fosforilación de AlgR | [1435255](https://pubmed.ncbi.nlm.nih.gov/1435255/) | [10.1111/j.1365-2958.1992.tb01455.x](https://doi.org/10.1111/j.1365-2958.1992.tb01455.x) | primaria | Deretic V et al. (1992) Mol Microbiol |
| Fosforelé KinA-Spo0F-Spo0B-Spo0A | [1846779](https://pubmed.ncbi.nlm.nih.gov/1846779/) | [10.1016/0092-8674(91)90238-t](https://doi.org/10.1016/0092-8674(91)90238-t) | primaria | Burbulys D et al. (1991) Cell |
| Operadores O1/O2/O3 del lac | [2182324](https://pubmed.ncbi.nlm.nih.gov/2182324/) | [10.1002/j.1460-2075.1990.tb08199.x](https://doi.org/10.1002/j.1460-2075.1990.tb08199.x) | primaria | Oehler S et al. (1990) EMBO J |
| CCR en Bacillus | [11018147](https://pubmed.ncbi.nlm.nih.gov/11018147/) | [10.1146/annurev.micro.54.1.849](https://doi.org/10.1146/annurev.micro.54.1.849) | revisión | Stülke J, Hillen W (2000) Annu Rev Microbiol |
| Regulación por hierro y metales | [11282473](https://pubmed.ncbi.nlm.nih.gov/11282473/) | [10.1016/s1369-5274(00)00184-3](https://doi.org/10.1016/s1369-5274(00)00184-3) | revisión | Hantke K (2001) Curr Opin Microbiol |
| LuxO reprime hapR | [11854465](https://pubmed.ncbi.nlm.nih.gov/11854465/) | [10.1073/pnas.052694299](https://doi.org/10.1073/pnas.052694299) | primaria | Zhu J et al. (2002) PNAS |
| c-di-GMP y genes vps | [15255898](https://pubmed.ncbi.nlm.nih.gov/15255898/) | [10.1111/j.1365-2958.2004.04155.x](https://doi.org/10.1111/j.1365-2958.2004.04155.x) | primaria | Tischler AD, Camilli A (2004) Mol Microbiol |
| CodY en grampositivos | [15802253](https://pubmed.ncbi.nlm.nih.gov/15802253/) | [10.1016/j.mib.2005.01.001](https://doi.org/10.1016/j.mib.2005.01.001) | revisión | Sonenshein AL (2005) Curr Opin Microbiol |
| AlgU/MucA y activación de algD | [17020580](https://pubmed.ncbi.nlm.nih.gov/17020580/) | [10.1111/j.1365-2958.2006.05390.x](https://doi.org/10.1111/j.1365-2958.2006.05390.x) | primaria | Wood LF et al. (2006) Mol Microbiol |
| CCR comparada | [18628769](https://pubmed.ncbi.nlm.nih.gov/18628769/) | [10.1038/nrmicro1932](https://doi.org/10.1038/nrmicro1932) | revisión | Görke B, Stülke J (2008) Nat Rev Microbiol |
| Estrés oxidativo en Bacillus | [19575568](https://pubmed.ncbi.nlm.nih.gov/19575568/) | [10.1146/annurev.micro.091208.073241](https://doi.org/10.1146/annurev.micro.091208.073241) | revisión | Zuber P (2009) Annu Rev Microbiol |
| CodY integra metabolismo y virulencia | [20709897](https://pubmed.ncbi.nlm.nih.gov/20709897/) | [10.1128/JB.00341-10](https://doi.org/10.1128/JB.00341-10) | primaria | Dineen SS et al. (2010) J Bacteriol |
| Esporulación en B. subtilis | [22091839](https://pubmed.ncbi.nlm.nih.gov/22091839/) | [10.1111/j.1574-6976.2011.00310.x](https://doi.org/10.1111/j.1574-6976.2011.00310.x) | revisión | Higgins D, Dworkin J (2012) FEMS Microbiol Rev |
| Regulón CcpA en C. difficile | [22989714](https://pubmed.ncbi.nlm.nih.gov/22989714/) | [10.1093/nar/gks864](https://doi.org/10.1093/nar/gks864) | primaria | Antunes A et al. (2012) Nucleic Acids Res |
| Biofilm y switch SinR/SinI | [23353768](https://pubmed.ncbi.nlm.nih.gov/23353768/) | [10.1038/nrmicro2960](https://doi.org/10.1038/nrmicro2960) | revisión | Vlamakis H et al. (2013) Nat Rev Microbiol |
| Red regulatoria y hipoxia en Mtb | [23823726](https://pubmed.ncbi.nlm.nih.gov/23823726/) | [10.1038/nature12337](https://doi.org/10.1038/nature12337) | primaria | Galagan JE et al. (2013) Nature |
| Respuesta SOS | [24923554](https://pubmed.ncbi.nlm.nih.gov/24923554/) | [10.1111/1574-6976.12077](https://doi.org/10.1111/1574-6976.12077) | revisión | Baharoglu Z, Mazel D (2014) FEMS Microbiol Rev |
| Sitios de unión de VpsR/VpsT | [25622616](https://pubmed.ncbi.nlm.nih.gov/25622616/) | [10.1128/JB.02439-14](https://doi.org/10.1128/JB.02439-14) | primaria | Zamorano-Sánchez D et al. (2015) J Bacteriol |
| Redes de toxinas en C. difficile | [27187475](https://pubmed.ncbi.nlm.nih.gov/27187475/) | [10.3390/toxins8050153](https://doi.org/10.3390/toxins8050153) | revisión | Martin-Verstraete I et al. (2016) Toxins |
| MucA es esencial en P. aeruginosa | [33905139](https://pubmed.ncbi.nlm.nih.gov/33905139/) | [10.1111/mmi.14732](https://doi.org/10.1111/mmi.14732) | primaria | Schofield MC et al. (2021) Mol Microbiol |
| VpsR sensa c-di-GMP y fosfato | [35438787](https://pubmed.ncbi.nlm.nih.gov/35438787/) | [10.1093/nar/gkac253](https://doi.org/10.1093/nar/gkac253) | primaria | Hsieh ML et al. (2022) Nucleic Acids Res |
| Red SinI-SinR-SlrR | [36786593](https://pubmed.ncbi.nlm.nih.gov/36786593/) | [10.1128/msystems.00622-22](https://doi.org/10.1128/msystems.00622-22) | primaria | Chen Z et al. (2023) mSystems |

### 10.3 Recuento

| Tipo | Fuentes únicas |
|---|---|
| Primarias (experimentales) | 40 |
| Revisiones | 20 |
| **Total** | **60** |

## 11. Cómo cargar el TSV

```python
import csv
with open("docs/documented_regulatory_loops.tsv", encoding="utf-8") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))

closed = [r for r in rows if r["closure_status"] == "closed_documented"]
open_  = [r for r in rows if r["closure_status"] == "open_documented"]
assert len(rows) == 49 and len(closed) == 23 and len(open_) == 22
```

Notas de formato: UTF-8, separador tabulador, una fila de cabecera, sin líneas de comentario; los signos son `+`, `-` (guion ASCII) o `na`; las 17 columnas están siempre presentes.

---

*Corpus generado por curación manual asistida sobre PubMed E-utilities (2026-11-30). Los abstracts son datos; las citas se verificaron una por una. No se modificó ningún módulo, webapp, documento existente, crédito ni dato del repositorio.*
