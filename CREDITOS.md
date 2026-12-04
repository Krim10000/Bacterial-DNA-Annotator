# Créditos: herramientas, bases de datos y modelos

> **Última modificación:** 2026-12-01
> **Qué es este archivo:** el registro central de todo lo que el anotador usa y
> debe acreditar. No sustituye a los textos legales: el detalle está en
> [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) y las restricciones de
> datos en [`DATA_NOTICE.md`](DATA_NOTICE.md).
> **Regla:** no se acredita una herramienta que el módulo no usa; no se
> presenta una base de datos como propia; no se redistribuye lo que su licencia
> prohíbe.
> **Registro machine-readable:** [`provenance/sources.tsv`](provenance/sources.tsv)
> con IDs `SRC:...`; contrato y esquema en
> [`provenance/README.md`](provenance/README.md).

## Cómo citar

Si publicas un resultado, cita:

1. este repositorio (`CITATION.cff`) y
2. **las fuentes que produjeron el resultado**, no solo el anotador.

Cada módulo declara sus fuentes en su ficha (`modules/<id>/README.md`). Este
archivo es la fuente completa; la página **Créditos** de la GUI
(`webapp/credits.py`) muestra un subconjunto curado y puede crecer con el
tiempo.

## Herramientas y librerías

### Núcleo y genómica

| Herramienta | Uso | Licencia | Crédito |
|---|---|---|---|
| **Python** | lenguaje y orquestación | PSF | [python.org](https://www.python.org/) |
| **NumPy** | cálculo numérico y PWM | BSD-3-Clause | [Harris et al. 2020](https://doi.org/10.1038/s41586-020-2649-2) |
| **pandas** | tablas y TSV | BSD-3-Clause | [McKinney 2010](https://doi.org/10.25080/Majora-92bf1922-00a) |
| **SciPy** | estadística y álgebra | BSD-3-Clause | [Virtanen et al. 2020](https://doi.org/10.1038/s41592-019-0686-2) |
| **scikit-learn** | modelos y validación | BSD-3-Clause | [Pedregosa et al. 2011](https://jmlr.org/papers/v12/pedregosa11a.html) |
| **NetworkX** | grafos metabólicos/regulatorios | BSD-3-Clause | [Hagberg et al. 2008](https://doi.org/10.25080/Majora-92bf1922-011) |
| **Matplotlib** | figuras | PSF-based | [Hunter 2007](https://doi.org/10.1109/MCSE.2007.55) |
| **Biopython** | FASTA/GenBank/GFF | Biopython License | [Cock et al. 2009](https://doi.org/10.1093/bioinformatics/btp163) |
| **pyrodigal** | predicción de CDS | GPL-3.0-or-later | [Hyatt et al. 2022](https://doi.org/10.1093/bioinformatics/btac032) |
| **tRNAscan-SE** | tRNA | GPL-3.0 | [Chan & Lowe 2019](https://doi.org/10.1093/nar/gky1007) |
| **barrnap** | rRNA (respaldo) | GPL-3.0-or-later | [Seemann](https://github.com/tseemann/barrnap) |
| **Infernal / cmsearch** | rRNA/ncRNA | BSD-3-Clause | [Nawrocki & Eddy 2013](https://doi.org/10.1093/bioinformatics/btt509) |
| **HMMER** | dominios Pfam | BSD-3-Clause | [Eddy 2011](https://doi.org/10.1371/journal.pcbi.1002195) |
| **DIAMOND** | homología proteica | GPL-3.0 | [Buchfink et al. 2021](https://doi.org/10.1038/s41592-021-01101-x) |
| **ViennaRNA** | ΔG de horquillas | licencia propia, Univ. Viena | [Lorenz et al. 2011](https://doi.org/10.1186/1748-7188-6-26) |
| **fastANI** | ANI | Apache-2.0 | [Jain et al. 2018](https://doi.org/10.1038/s41467-018-07641-9) |
| **ORCA / orcapy** | predicción de oriC | GPL-3.0 | [ORCA](https://github.com/linsalrob/orca) |

### Estructura y bolsillos

| Herramienta | Uso | Licencia | Crédito |
|---|---|---|---|
| **Foldseek** | homología estructural | GPL-3.0 | [van Kempen et al. 2024](https://doi.org/10.1038/s41587-023-01773-8) |
| **P2Rank** | bolsillos | MIT | [Krivák & Hoksza 2018](https://doi.org/10.1186/s13321-018-0285-8) |
| **fpocket** | bolsillos | MIT | [Le Guilloux et al. 2009](https://doi.org/10.1186/1471-2105-10-168) |
| **EnzyMM / PyJess** | plantillas catalíticas | MIT | [EnzyMM](https://github.com/rdk/enzymm) |
| **PROSITE** | patrones/motivos de secuencia | uso académico | [Sigrist et al. 2010](https://doi.org/10.1093/nar/gkp885) |
| **AlphaFill** | trasplante de ligandos | uso académico | [Hekkelman et al. 2023](https://doi.org/10.1038/s41592-022-01685-y) |
| **ESMFold** | plegado (GPU/API) | pesos: no comercial | [Lin et al. 2023](https://doi.org/10.1126/science.ade2574) |
| **Folding Everywhere** | plegado local en CPU (ESMFold1) | MIT (código); pesos ESMFold no comerciales | [Shao 2026](https://github.com/lingxusb/folding-everywhere) |
| **ESM-2 / fair-esm** | puntuación de proteínas | MIT (código) | [Lin et al. 2023](https://doi.org/10.1126/science.ade2574) |
| **Boltz** | estructura/complejo (GPU) | MIT | [Boltz-1](https://doi.org/10.1101/2024.11.19.624167) |
| **OpenMM / PDBFixer** | minimización/preparación | MIT | [Eastman et al. 2017](https://doi.org/10.1371/journal.pcbi.1005659) |
| **PASSer** | prior alostérico (API) | servicio académico | [PASSer](https://passer.smu.edu/) |
| **AlloPred** | prior alostérico (port local) | MIT | [Greener & Sternberg 2015](https://doi.org/10.1093/bioinformatics/btv307) |
| **LMetalSite** | sitios metálicos (secuencia) | CC BY-NC-ND 4.0 | [Yuan et al. 2022](https://doi.org/10.1093/bib/bbac444) |
| **MIB2** | sitios metálicos (servicio web) | servicio académico; sin licencia explícita | [Lu et al. 2022](https://doi.org/10.1093/bioinformatics/btac534) |

> **LMetalSite**: el código y los modelos oficiales están en [biomed-AI/LMetalSite](https://github.com/biomed-AI/LMetalSite); los pesos **ProtT5-XL-UniRef50** (~11,3 GB) se descargan de [Rostlab/prot_t5_xl_uniref50](https://huggingface.co/Rostlab/prot_t5_xl_uniref50). No se redistribuyen (LMetalSite: CC BY-NC-ND 4.0). Guía y comandos: [`docs/LMETALSITE.md`](docs/LMETALSITE.md).

### Interfaz

| Herramienta | Uso | Licencia | Crédito |
|---|---|---|---|
| **Streamlit** | GUI | Apache-2.0 | [Streamlit](https://streamlit.io/) |
| **py3Dmol / stmol** | visor 3D | MIT | [py3Dmol](https://github.com/avirshup/py3dmol) |
| **3Dmol.js** (empaquetado) | motor del visor 3D, sin CDN | BSD-3-Clause | [3Dmol.js](https://github.com/3dmol/3Dmol.js) |
| **vis-network** | redes | Apache-2.0 / MIT | [vis.js](https://visjs.github.io/vis-network/) |
| **tom-select** | selectores | Apache-2.0 | [tom-select](https://tom-select.js.org/) |

> **GPL-3.0:** pyrodigal, ORCA/orcapy, DIAMOND, tRNAscan-SE, barrnap y Foldseek
> son copyleft. El código original del proyecto es MIT, pero una **obra
> combinada** que los incluya (Docker, binario, servicio) debe cumplir la GPL.
> Ver [`THIRD_PARTY_LICENSES.md`](THIRD_PARTY_LICENSES.md) §1.

## Bases de datos

| Base | Uso | Licencia / condición | ¿Se redistribuye? | Crédito |
|---|---|---|---|---|
| **NCBI RefSeq / GenBank** | genomas y anotaciones | datos públicos; políticas NCBI | no | [NCBI](https://www.ncbi.nlm.nih.gov/) |
| **UniProt / Swiss-Prot** | proteínas y anotación funcional | CC BY 4.0 | no | [UniProt 2025](https://doi.org/10.1093/nar/gkae1010) |
| **Pfam / InterPro** | dominios y familias | CC0 (miembros: verificar) | no | [Mistry et al. 2021](https://doi.org/10.1093/nar/gkaa913) |
| **GapMind** | brechas de biosíntesis de aminoácidos | GPL-3.0 | no | [Price et al. 2020](https://doi.org/10.1128/mSystems.00291-20) |
| **gapseq** | predicción de rutas y gap-filling | GPL-3.0 | no | [Zimmermann et al. 2021](https://doi.org/10.1186/s13059-021-02295-1) |
| **Operon-mapper** | predicción de operones | imagen Docker oficial; verificar licencia | no | [Taboada et al. 2018](https://doi.org/10.1093/bioinformatics/bty496) |
| **Rfam** | modelos de ARN | CC0 | no | [Rfam 15](https://doi.org/10.1093/nar/gkad1078) |
| **Gene Ontology** | términos y jerarquía | CC BY 4.0 | parcial (términos) | [GO Consortium 2023](https://doi.org/10.1093/nar/gkac1009) |
| **GOA / UniProt-GOA** | anotaciones GO | CC BY 4.0 | no | [UniProt-GOA](https://www.ebi.ac.uk/GOA/) |
| **Rhea** | reacciones y transporte | CC BY 4.0 | sí, tablas pequeñas | [Bansal et al. 2022](https://doi.org/10.1093/nar/gkab1016) |
| **ChEBI** | metabolitos | CC BY 4.0 | sí, identificadores | [CheBI](https://www.ebi.ac.uk/chebi/) |
| **KEGG** | rutas y mapas | suscripción; **sin redistribución** | **no** | [Kanehisa et al. 2023](https://doi.org/10.1093/nar/gkac963) |
| **RegulonDB** | operones/TSS/promotores K-12 | académico, no comercial | no | [Tierrafría et al. 2022](https://doi.org/10.1093/nar/gkab1050) |
| **DBTBS** | TSS/promotores *B. subtilis* | académico; registro | no | [DBTBS](http://dbtbs.hgc.jp/) |
| **BSGatlas** | TSS de alto rendimiento (derivado) | ver licencia del recurso | no | [BSGatlas](https://bsgatlas.raikowski.com/) |
| **PRODORIC** | matrices y sitios TF | académico; verificar | no | [PRODORIC](https://www.prodoric.de/) |
| **DoriC** | oriC curado | académico; licencia no explícita | no | [DoriC](https://tubic.org/doric/) |
| **STRING** | interacciones para complejos | acuerdo académico | no | [Szklarczyk et al. 2023](https://doi.org/10.1093/nar/gkac1000) |
| **ComplexPortal** | complejos curados | CC BY 4.0 | no | [ComplexPortal](https://www.ebi.ac.uk/complexportal/) |
| **PDB / wwPDB** | estructuras | CC0 | no | [wwPDB 2019](https://doi.org/10.1093/nar/gky949) |
| **AlphaFold DB** | modelos AF2 | CC BY 4.0 | no | [Varadi et al. 2024](https://doi.org/10.1093/nar/gkad1011) |
| **M-CSA** | residuos catalíticos | CC BY 4.0 | no | [Ribeiro et al. 2018](https://doi.org/10.1093/nar/gkx1012) |
| **MetalPDB** | sitios metálicos | paper CC BY-NC; sitio sin licencia | no | [Putignano et al. 2018](https://doi.org/10.1093/nar/gkx922) |
| **BioLiP3** | ligandos y metales | “freely available”; sin texto de licencia | no | [BioLiP3](https://zhanggroup.org/BioLiP/) |
| **ASD / ASBench** | sitios alostéricos curados | académico | no | [ASD](https://mdl.shsmu.edu.cn/ASD2019/) |
| **GTDB** | taxonomía y genomas | ver release (CC BY 4.0 en releases recientes) | no | [Parks et al. 2022](https://doi.org/10.1093/nar/gkab1049) |
| **MEROPS** | peptidasas, sustratos y sitios de corte | académico; consultar | no | [MEROPS](https://www.ebi.ac.uk/merops/) |
| **BacDive** | rasgos, aislamiento, cultivo y patogenicidad | acceso web/API con registro | no | [BacDive](https://bacdive.dsmz.de/) |
| **DSMZ** | catálogo de cepas, medios y BSL | catálogo público | no | [DSMZ](https://www.dsmz.de/) |
| **ATCC** | catálogo de cepas y BSL | catálogo público | no | [ATCC](https://www.atcc.org/) |
| **NCBI BioSample** | aislamiento, hospedador y ambiente | datos públicos NCBI | no | [BioSample](https://www.ncbi.nlm.nih.gov/biosample/) |
| **GOLD** | ecosistema, hospedador y cultivo | uso académico | no | [GOLD](https://gold.jgi.doe.gov/) |
| **ABSA Risk Group** | grupo de riesgo | consulta pública | no | [ABSA](https://my.absa.org/Riskgroups) |
| **PHAC PSDS** | fichas de patógenos y contención | © Government of Canada | no | [PHAC](https://www.canada.ca/en/public-health/services/laboratory-biosafety-biosecurity/pathogen-safety-data-sheets-risk-assessment.html) |
| **Madin et al. 2020** | rasgos bacterianos | CC BY 4.0 | no | [Madin et al. 2020](https://doi.org/10.1038/s41597-020-0496-5) |
| **GTDB** | taxonomía genómica | ver release (CC BY 4.0) | no | [Parks et al. 2022](https://doi.org/10.1093/nar/gkab1049) |
| **LPSN** | nomenclatura procariota | consultar | no | [LPSN](https://lpsn.dsmz.de/) |
| **BMBL / TRBA 466 / WHO LBM** | guías de bioseguridad | guías públicas | no | [BMBL](https://www.cdc.gov/labs/BMBL.html) · [TRBA 466](https://www.baua.de/DE/Angebote/Rechtstexte-und-Technische-Regeln/Regelwerk/TRBA/TRBA-466.html) · [WHO LBM](https://www.who.int/publications/i/item/9789240011311) |
| **NCBI Taxonomy** | linaje y eucariota/procariota | datos públicos | no | [NCBI](https://www.ncbi.nlm.nih.gov/) |

## Modelos

| Modelo | Uso | Licencia | Nota |
|---|---|---|---|
| **Modelo de ADN propio** (`dna_model_v2`) | embeddings/exploración | MIT (código) | checkpoints no distribuidos en v1.0 |
| **ESM-2** | puntuación de proteínas | MIT (código y pesos declarados) | verificar antes de redistribuir |
| **ESMFold** | plegado | pesos no comerciales | solo API/local del usuario |
| **Folding Everywhere + ESMFold1 CPU** | plegado local 50–400 aa | código MIT; pesos ESMFold no comerciales | binario/pesos descargados por el usuario |
| **ORCA Random Forest** | oriC | GPL-3.0 (orcapy) | se descarga aparte |

## Perspectiva conceptual: autopoiesis

La auditoría de autopoiesis (`modules/autopoiesis_audit`) se apoya en la
formulación de **Humberto Maturana** y **Francisco Varela**: un sistema
autopoiético es una red de procesos que produce los componentes que la
constituyen, mantiene un límite frente al entorno y se reproduce como red.
Esa perspectiva orienta el diseño del módulo: auditar subsistemas y
condiciones, no puntuar «vida» ni declarar un organismo «no autopoiético».

Agradecemos a Maturana y Varela la forma en que su trabajo nos da una nueva
perspectiva: la bacteria deja de ser una lista de genes y pasa a ser una red
que se produce y que depende de condiciones. El proyecto es responsable de
cualquier error de interpretación.

Referencias:

- Varela, F. J., Maturana, H. R., & Uribe, R. (1974). *Autopoiesis: the
  organization of living systems, its characterization and a model*.
  BioSystems 5(4):187–196. DOI: 10.1016/0303-2647(74)90031-8.
- Maturana, H. R., & Varela, F. J. (1980). *Autopoiesis and Cognition: The
  Realization of the Living*. D. Reidel.
- Maturana, H. R., & Varela, F. J. (1973). *De máquinas y seres vivos: una
  teoría sobre la organización biológica*. Editorial Universitaria.

## Qué usa cada módulo

| Módulo | Herramientas/bases principales |
|---|---|
| `annotation` | pyrodigal, tRNAscan-SE, Infernal/Rfam, barrnap, ESM-2 |
| `rrna` | Infernal/Rfam, barrnap |
| `oric` | ORCA/orcapy, DoriC, pyrodigal |
| `metabolism` | DIAMOND, Swiss-Prot, Rhea, Pfam, CheBI |
| `evidence` | DIAMOND, HMMER/Pfam, UniProt, NCBI Taxonomy, Rhea |
| `protein_cost` | Akashi & Gojobori 2002, NCBI RefSeq, pyrodigal |
| `tf_candidates` | HMMER/Pfam, DIAMOND, Swiss-Prot, RegulonDB, PRODORIC, Foldseek |
| `protein_class` | router propio, Pfam/InterPro, GO/GOA, UniProt |
| `ncrna_go` | Infernal/Rfam, tRNAscan-SE, GO |
| `regulation` | RegulonDB, DBTBS, BSGatlas, ViennaRNA, DIAMOND, HMMER/Pfam, Rhea |
| `go_mf_cc` | GO, GOA, UniProt |
| `labels` | GO/GOA, KEGG, UniProt, EC, Rhea |
| `go_bp` | GO, GOA |
| `sigma` | RegulonDB, DBTBS, Pfam/HMMER, DIAMOND, NumPy |
| `structure` | Foldseek, EnzyMM, M-CSA, P2Rank, AlphaFill, UniProt, PDB, AFDB, ESMFold |
| `pockets` | P2Rank, fpocket |
| `pocket_metals` | MetalPDB, BioLiP3, UniProt, BioMetAll, LMetalSite, MIB2, P2Rank |
| `pocket_allostery` | PASSer, AlloPred, fpocket, P2Rank, ASD |
| `complexes` | ComplexPortal, STRING, Foldseek, PDB, UniProt |
| `gap_context` | UniProt/Swiss-Prot, DIAMOND, Rhea, operones y complejos internos |
| `control_loops` | RegulonDB GT, sigma, regulón, operones y anotaciones internas |
| `mobile` | HMMER, Pfam, NCBI |
| `ghost` | pyrodigal, DIAMOND, Swiss-Prot, ESM-2, Pfam |
| `taxonomy` | fastANI, GTDB, NCBI |
| `membrane` | HMMER, Pfam, UniProt |
| `targets` | KEGG, Rhea, EC, UniProt |
| `validation` | RegulonDB, DBTBS, BSGatlas, NCBI |
| `metabolic_completeness_audit` | KEGG, Rhea, UniProt/Swiss-Prot, DIAMOND, Pfam/HMMER (si hay tablas locales), P2Rank/Foldseek (si hay tablas locales), ChEBI, tablas internas |
| `autopoiesis_audit` | KEGG, Rhea, GO/GOA, ChEBI, tablas internas de metabolismo/transporte/regulación |
| `metabolic_closure_cycle` | KEGG, Rhea, UniProt/Swiss-Prot, ChEBI, Pfam/HMMER, DIAMOND, ESMFold/Folding Everywhere, Foldseek, M-CSA/EnzyMM (opt-in), tablas internas |
| `autopoiesis_closure_workflow` | KEGG, Rhea, UniProt/Swiss-Prot, ChEBI, GO/GOA, ESMFold, Foldseek, Pfam/HMMER, DIAMOND, tablas internas |
| oriC | ORCA/orcapy, DoriC, pyrodigal |
| rRNA | Infernal/Rfam, barrnap |
| complejos | ComplexPortal, STRING, Foldseek, PDB |
| alostería | PASSer, AlloPred, fpocket, P2Rank, Boltz, OpenMM |
| referencia | NCBI, pyrodigal, Infernal/Rfam |
| evidencia | DIAMOND, HMMER/Pfam, UniProt, NCBI Taxonomy, Rhea |

## Recursos deliberadamente no usados

Para evitar atribuciones falsas o dependencias que no existen:

- **SiteMap / Schrödinger**: comercial, sin licencia en el proyecto.
- **TMHMM, SignalP, Phobius, PSORTb**: no son dependencias; la membrana usa
  heurísticas declaradas.
- **AMRFinderPlus, ResFinder, CRISPRCasFinder, ISEScan, DefenseFinder**: no se
  usan; `mobile` usa un panel Pfam y un detector CRT propio.
- **cobra / FBA**: retirado de `requirements`; no hay FBA en el pipeline.
- **MetaCyc / BRENDA**: no se usan como fuente del pipeline actual.
- **MEME/FIMO, Rosetta, Vina, DM**: no se usan en sigma ni en estructura.
- **COACH, COFACTOR, ProFunc, AlloSite, GraphSite, PocketMaster, PocketMatch**:
  están catalogados en `webapp/credits.py` y `webapp/external_services.py`, pero
  no ejecutan en el pipeline; se citan solo como contexto.

Si se incorpora uno de estos, debe añadirse aquí **antes** de usarlo en un
resultado.

## Cómo mantener este archivo

1. Al añadir una herramienta o base, añade una fila con uso, licencia y cita.
2. Si la licencia no está clara, escribe `unknown` y no redistribuyas.
3. Actualiza la tabla “Qué usa cada módulo” y la ficha del módulo.
4. Ejecuta `python tools/docs/check_credits.py` (ver `tools/docs/`) para
   comprobar que no faltan fichas.
5. Actualiza la fecha de este archivo.
| `regulon` | productor del DAG; script existente y tablas del proyecto |
| `gap_target` | productor del DAG; script existente y tablas del proyecto |
| `gap_evidence` | productor del DAG; script existente y tablas del proyecto |
| `structure_fetch` | productor del DAG; script existente y tablas del proyecto |
| `mobile_typing` | productor del DAG; script existente y tablas del proyecto |
| `taxonomy_assign` | productor del DAG; script existente y tablas del proyecto |
| `target_map` | productor del DAG; script existente y tablas del proyecto |
| `pocket_evidence` | integra catálisis, metal, alostería y ligando por bolsillo |
| `pocket_pipeline` | orquesta P2Rank/fpocket, catálisis, metal, alostería y 126/134 |
| `go_orthology` | transferencia GO por ortología con evidencia ISS/IEA |
| `curated_pathways` | plantillas curadas de rutas por especie, sin gap-filling |
| `sigma_general` | promotor-primero + TF-primero con convergencia |
| **MEME Suite / FIMO** | motivos y escaneo | licencia MEME; verificar | sí, Docker | [Bailey et al.](https://doi.org/10.1093/nar/gky1065) |
| **TREEMM** | motivos bipartitos de promotores | GPL | binario local | [Nicolas et al. 2012](https://doi.org/10.1126/science.1212401) |
| `dna_topology` | arquitectura, A-tracts, bendability y topología no medida |
| `dna_architectural` | NAPs H-NS/Fis/IHF/HU; presencia vs unión |
| `dna_loop` | geometría de loops; LacI caso de estudio |
| `effector_curated` | efectores TF curados desde PRODORIC/RegulonDB |
| `effector_orthology` | transferencia de efector por ortología |
| `effector_context` | efector candidato por contexto de ruta |
| `effector_consensus` | consenso de efectores con conflictos explícitos |
| `effector_structure` | efectores desde bolsillos/estructura; no unión in vivo |
| `metal_regulatory_elements` | elementos de ADN regulados por metal; no ChIP |
| `regulatory_cycles` | ciclos regulatorios genéricos; no loops de ADN |
| `structure_catalog` | catálogo/cache de estructuras existentes |
| `metabolic_edges` | aristas Rhea reacción→metabolito |
| `transport_edges` | aristas de transporte/importe |
| `pocket_catalog` | índice de pockets ya calculados; no reejecuta P2Rank |
| `substrate_scan` | sustratos candidatos M16; exploratory, sin docking |
| `tf_ligand_evidence` | evidencia de ligando/metal para TF; co-ocurrencia no unión |
| `regulatory_network` | conector canónico de nodos/aristas regulatorias |
| `substrate_search` | enrutador de adaptadores de sustrato; M16/M13 |
| `de_novo_tfbs` | motivos TREEMM por promotor; no nombre de TF |
| `transport_inference` | transporte inferido por evidencia suave |
| `motif_tf_assignment` | asignación suave de motivos de novo a TF |
| `esmfold_queue` | cola de plegado ESMFold; sin estructura/homólogo |
| `esmfold_results` | ingesta de resultados ESMFold al catálogo |
| `next_analysis` | recomendación de siguiente análisis por proteína |
| `functional_prior` | prior funcional de rol/efector/signo desde anotación |
| `holo_ligand_evidence` | ligandos HETATM en estructuras holo |
| `sign_normalization` | separación sign_target/sign_effector y alias |
| `soft_evidence_consensus` | fusión ponderada de evidencia suave |
| `prodoric_pwms` | PWMs PRODORIC por especie |
| `effector_regprecise` | efectores curados RegPrecise |
| `effector_uniprot` | efectores/condiciones UniProt/GO |
| `dna_loop_abinitio` | candidatos de loops de ADN mediados por proteínas; no loops demostrados |
| `dna_binding_proteins` | clasificación de proteínas de unión al ADN |
| `dna_supercoiling` | topología/supercoiling; en desarrollo |
| `ligand_pathway_match` | calce TF–ligando–operón; soft_match |
| `gene_symbols` | símbolos de genes desde GFF local |
| `sigma_pwm_learning` | PWMs de novo por especie; no nombra sigmas |
| `catalog_protein_classifier` | clasificador de proteínas entrenado con catálogo; benchmark agrupado por genoma |
| `evidence_vector_consensus` | consenso vectorial de lazos; supported/contradicted/undetermined |
| `condition_edges` | aristas condición/entorno→TF curadas |
| `ptm_evidence` | fosforilación candidata; computational_prior |
| `dna_interface_dictionary` | contactos proteína–ADN desde PDB locales |
| `dna_interface_mapping` | mapeo PDB→TF del genoma por identidad; structural_match |
| `closure_audit` | auditoría dura de cierre por aristas; no suma scores |
| `operon_regulator_candidates` | espacio de metabolitos por operón y reguladores teóricos |
| `genome_ir` | representación intermedia: nodos, aristas y circuitos |
| `case_template_transfer` | plantillas documentadas instanciadas por TF/operón |
