# Comparación con 49 lazos documentados

> **Última modificación:** 2026-11-30

## Resumen

```text
lazos documentados: 49
cerrados esperados: 27
abiertos esperados: 22
cerrados recuperados: 5
cerrados no recuperados: 22
abiertos detectados (no esperados): 5
abiertos no detectados: 17
```

No es F1: solo coincidencia de TF y tipo; no valida nodos ni dirección.

## Detalle

| loop | especie | TF | esperado | detectado | tipos |
|---|---|---|---|---|---|
| `EC_lac_lacZYA` | Escherichia coli K-12 | LacI | closed_documented | no | — |
| `EC_lacI_lacI` | Escherichia coli K-12 | LacI | closed_documented | no | — |
| `EC_trpR_trp` | Escherichia coli K-12 | TrpR | closed_documented | sí | feedback_metabolic |
| `EC_lexA_regulon` | Escherichia coli K-12 | LexA | closed_documented | no | — |
| `EC_lexA_auto` | Escherichia coli K-12 | LexA | closed_documented | no | — |
| `EC_fur_iron` | Escherichia coli K-12 | Fur | closed_documented | no | — |
| `EC_crp_cAMP` | Escherichia coli K-12 | CRP | open_documented | sí | incomplete |
| `EC_fnr_anaerobic` | Escherichia coli K-12 | FNR | closed_inferred | sí | redox_sensing |
| `EC_fnr_auto` | Escherichia coli K-12 | FNR | closed_documented | sí | redox_sensing |
| `BS_ccpA_alsSD` | Bacillus subtilis | CcpA | open_documented | sí | feedback_metabolic |
| `BS_ccpA_citZ` | Bacillus subtilis | CcpA | open_documented | sí | feedback_metabolic |
| `BS_sinR_eps` | Bacillus subtilis | SinR | open_documented | no | — |
| `BS_sinR_kinB` | Bacillus subtilis | SinR | closed_documented | no | — |
| `BS_sinR_tapA` | Bacillus subtilis | SinR | open_documented | no | — |
| `BS_spo0A_auto` | Bacillus subtilis | Spo0A~P | closed_documented | no | — |
| `BS_spo0A_sinI` | Bacillus subtilis | Spo0A~P | closed_documented | no | — |
| `BS_perR_regulon` | Bacillus subtilis | PerR | closed_inferred | sí | autoregulation;feedback_metabolic;incomplete |
| `BS_perR_auto` | Bacillus subtilis | PerR | closed_documented | sí | autoregulation;feedback_metabolic;incomplete |
| `BS_fur_regulon` | Bacillus subtilis | Fur | closed_documented | no | — |
| `PA_lasR_lasI` | Pseudomonas aeruginosa | LasR | closed_documented | no | — |
| `PA_lasR_rhlR` | Pseudomonas aeruginosa | LasR | open_documented | no | — |
| `PA_rhlR_rhlI` | Pseudomonas aeruginosa | RhlR | closed_documented | no | — |
| `PA_algU_algD` | Pseudomonas aeruginosa | AlgU (sigma22/AlgT) | closed_documented | no | — |
| `PA_algR_algD` | Pseudomonas aeruginosa | AlgR | open_documented | no | — |
| `PA_vfr_lasR` | Pseudomonas aeruginosa | Vfr | open_documented | no | — |
| `PA_anr_denit` | Pseudomonas aeruginosa | Anr | closed_inferred | no | — |
| `PA_fur_iron` | Pseudomonas aeruginosa | Fur | closed_documented | no | — |
| `SA_agrA_auto` | Staphylococcus aureus | AgrA~P | closed_documented | no | — |
| `SA_agrA_rnaIII` | Staphylococcus aureus | AgrA~P | open_documented | no | — |
| `SA_rnaIII` | Staphylococcus aureus | RNAIII | open_documented | no | — |
| `SA_sarA` | Staphylococcus aureus | SarA | open_documented | no | — |
| `SA_fur_siderophores` | Staphylococcus aureus | Fur | closed_documented | no | — |
| `SA_fur_katA` | Staphylococcus aureus | Fur | open_documented | no | — |
| `SA_perR_regulon` | Staphylococcus aureus | PerR | closed_inferred | no | — |
| `SA_perR_auto` | Staphylococcus aureus | PerR | closed_documented | no | — |
| `MT_dosR` | Mycobacterium tuberculosis | DosR (DevR) | open_documented | no | — |
| `MT_ideR` | Mycobacterium tuberculosis | IdeR | closed_documented | no | — |
| `MT_phoPR` | Mycobacterium tuberculosis | PhoP~P | closed_documented | no | — |
| `VC_toxR_toxT` | Vibrio cholerae | ToxR | open_documented | no | — |
| `VC_toxT_regulon` | Vibrio cholerae | ToxT | open_documented | no | — |
| `VC_hapR_virulence` | Vibrio cholerae | HapR | open_documented | sí | autoregulation |
| `VC_hapR_toxT` | Vibrio cholerae | HapR | open_documented | sí | autoregulation |
| `VC_vpsT_cdiGMP` | Vibrio cholerae | VpsT | closed_documented | no | — |
| `VC_fur_virulence` | Vibrio cholerae | Fur | open_documented | no | — |
| `CD_tcdR_auto` | Clostridioides difficile | TcdR (sigmaT) | closed_documented | no | — |
| `CD_tcdR_toxins` | Clostridioides difficile | TcdR (sigmaT) | open_documented | no | — |
| `CD_codY` | Clostridioides difficile | CodY | open_documented | no | — |
| `CD_spo0A` | Clostridioides difficile | Spo0A~P | open_documented | no | — |
| `CD_ccpA` | Clostridioides difficile | CcpA | open_documented | no | — |
