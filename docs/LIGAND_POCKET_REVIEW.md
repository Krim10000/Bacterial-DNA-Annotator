# Revisión de los 138 pockets con ligando/template
> **Qué es:** revisión CPU de los 138 pockets con ligando/Foldseek, agrupados por proteína. No asigna función: clasifica evidencia transferida.
## Resumen
| Métrica | Valor |
|---|---:|
| Pockets con ligando/template | **138** |
| Proteínas | **25** |
| `prioritario_cofactor` | **5** |
| `candidato_sustrato` | **5** |
| `solo_iones_aditivos` | **14** |
| `descartar_plddt_bajo` | **1** |

El ligando viene de templates a nivel **proteína**, no de una asignación ligando→pocket. Un `NAD(3WMX)` significa “un template con NAD”, no “este pocket une NAD”.

## Prioritarios: cofactor
| Accesión | Tier | Score | pLDDT local | Ligandos template | Descripción |
|---|---|---:|---:|---|---|
| `Q4L3L8` | A | 57.89 | 0.95 | NA(3RU7);NA(5K4W);NA(5K4Y);NAD(3WMX);NI(6VLO) | sp|Q4L3L8|Y2450_STAHJ Uncharacterized epimerase/dehydratase SH2450 OS= |
| `O35045` | A | 51.11 | 0.95 | ETF(1RJW);MN(4ILK);NAI(3MEQ);NI(4A2C);ZN(4UEJ) | sp|O35045|YJMD_BACSU Uncharacterized zinc-type alcohol dehydrogenase-l |
| `P43169` | A | 47.80 | 0.95 | MG(5MH5);NA(5MH6);NAD(5MH6) | sp|P43169|YMP5_STRCH Uncharacterized protein in mprR 3'region (Fragmen |
| `Q57584` | B | 10.12 | 0.87 | GDP(4HI0);NA(7XBE);NI(5XKT);ZN(2HF8) | sp|Q57584|Y120_METJA Uncharacterized protein MJ0120 OS=Methanocaldococ |
| `O05220` | A | 7.14 | 0.98 | BLA(6NDO);FMN(2R6V);HBA(3ZOC);HQE(3ZOD);NCA(2R6V) | sp|O05220|YWRF_BACSU Uncharacterized protein YwrF OS=Bacillus subtilis |

## Candidatos a sustrato
| Accesión | Tier | Score | pLDDT local | Ligandos template | Descripción |
|---|---|---:|---:|---|---|
| `P9WLN8` | A | 39.28 | 0.97 | MG(1O5Q);MG(1ZLP);MG(4LSB);OXL(3B8I);PYR(1O5Q) | sp|P9WLN8|Y1998_MYCTO Uncharacterized protein MT2054 OS=Mycobacterium  |
| `P9WLC6` | A | 35.25 | 0.95 | MLA(3BF8);NI(3K2I);NO3(6EIC) | sp|P9WLC6|Y2307_MYCTO Uncharacterized protein MT2364 OS=Mycobacterium  |
| `L0T864` | A | 28.75 | 0.86 | MG(6TC9);NI(5DQV);PAE(4I3X);POA(4I3U);ZN(1KFV) | sp|L0T864|FPG2_MYCTU Uncharacterized formamidopyrimidine-DNA glycosyla |
| `O34662` | B | 13.76 | 0.81 | PUT(4UOX);SFG(3LV2);TAR(5UC7) | sp|O34662|YODT_BACSU Uncharacterized aminotransferase YodT OS=Bacillus |
| `O51044` | A | 6.35 | 0.93 | CA(6VJB);CA(7EDD);MLA(5XYR);NA(3TTQ);NI(6H4C) | sp|O51044|Y011_BORBU Uncharacterized protein BB_0011 OS=Borreliella bu |

## Solo iones/aditivos
Son pockets con evidencia de metal o aditivo, no de sustrato. No los descartes: pueden ser sitios metálicos reales, pero no alcanzan para asignar función.
| Accesión | Tier | Score | pLDDT local | Ligandos template |
|---|---|---:|---:|---|
| `Q7A3L9` | A | 67.73 | 0.92 | CO(2EHD);MG(1GEG);MG(1WMB);MG(3OSU);MG(4RF2) |
| `P9WGS4` | A | 62.07 | 0.88 | MG(6CI9);ZN(7V1R) |
| `P0AG85` | A | 60.13 | 0.86 | MG(1VL8);MG(4YQY);MG(6XNB);ZN(7V1R) |
| `P9WQA6` | A | 52.80 | 0.89 | CA(3B3D);NA(1YNP);NA(3ERP);NA(4XK2);ZN(3ERP) |
| `P94396` | A | 49.28 | 0.89 | MG(3B12);NA(3T4U);NA(5XWZ);PEO(3T52) |
| `Q6GDV6` | A | 42.54 | 0.94 | CO(2EHD);MG(1GEG);MG(1WMB);MG(3OSU);MG(4WEO) |
| `P95937` | B | 31.81 | 0.8 | CU(5EMT);K(4EGU);NA(3O1C);NA(6YPX) |
| `O94315` | A | 29.31 | 0.92 | MG(3N6Q);MG(7EZI);NA(1YNP);NA(3ERP);ZN(3ERP) |
| `P38423` | A | 27.38 | 0.91 | MG(7K30);ZN(5ZB8);ZN(7K32) |
| `Q8Z4M8` | A | 19.81 | 0.97 | NA(3PF8);NA(3QM1);NA(3T4U);PEO(3T52) |
| `P54567` | A | 12.65 | 0.97 | NA(3QM1) |
| `Q60344` | A | 12.63 | 0.97 | MN(6NVO) |
| `P0AAW3` | A | 12.12 | 0.91 | MG(6W2P);MN(4QH9);MN(5DG0);NA(5WN3) |
| `Q99342` | B | 8.17 | 0.86 | CA(3P75);CA(3SR1);CO(1STG) |

## Descartar por pLDDT local bajo
- `O07575` (C, pLDDT local 0.64): CA(4GKB);MG(1VL8);MG(6Y0S);MG(6Y0Z);MG(6Y10). No usar para residuo fino hasta replegar.

## Lectura
- Los 5 cofactores son los candidatos más informativos, aunque el ligando sea transferido.
- Los 5 sustrato-like incluyen PUT/SFG/TAR, OXL/PYR, MLA, PAE/POA.
- Los 14 de iones/aditivos tienen alta geometría pero baja especificidad de ligando; no decir “une calcio” sin más evidencia.
- O07575 es C con pLDDT local 0,64: descartar para residuo.
- Ninguno tiene UniProt solapado; no hay confirmación de sitio catalítico.

## Cómo revisar en la GUI
1. Abrí Pockets.
2. Filtrá `pocket_ligand`.
3. Priorizá `prioritario_cofactor` y `candidato_sustrato`.
4. Mirá el visor 3D y los residuos del pocket.
5. Contrastá con Foldseek/UniProt antes de escribir una hipótesis.

## Frase
**De 138 pockets con ligando/template, 5 tienen cofactor y 5 sustrato-like; 14 son solo iones/aditivos y 1 es C con pLDDT local bajo. Eso prioriza la revisión, no demuestra función.**

---

_Última modificación: 2026-11-26._
