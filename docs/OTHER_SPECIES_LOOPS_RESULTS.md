# Lazos documentados encontrados en otras especies

> **Última modificación:** 2026-11-30
> **Estado:** recuperación sobre regulones precomputados; no descubrimiento
> independiente desde ADN.

## 1. Búsqueda

Se buscaron aristas `documented` con：

```text
TF = target_label
```

en los 401 `regulon.json` locales.

Resultado:

```text
solo LexA
195 aristas documentadas LexA→lexA
193 genomas distintos
```

## 2. Prueba en 8 genomas

Se ejecutó:

```text
metabolic_edges
regulatory_network
regulatory_cycles
```

Resultado:

```text
8/8 recuperan LexA autoregulation
tipo:   autoregulation
estado: topological_candidate
signo:  -
claim:  documented
```

| Genoma | Lazo | Estado |
|---|---|---|
| GCF_900169565.1_NSJP_Ch1 | LexA→lexA | topological_candidate |
| GCF_002157165.1_ASM215716v1 | LexA→lexA | topological_candidate |
| GCF_034259205.1_ASM3425920v1 | LexA→lexA | topological_candidate |
| GCF_022376835.1_ASM2237683v1 | LexA→lexA | topological_candidate |
| GCF_000024845.1_ASM2484v1 | LexA→lexA | topological_candidate |
| GCF_004102945.1_ASM410294v1 | LexA→lexA | topological_candidate |
| GCF_000021945.1_ASM2194v1 | LexA→lexA | topological_candidate |
| GCF_044336245.1_ASM4433624v1 | LexA→lexA | topological_candidate |

## 3. Lectura correcta

Esto **recupera** un lazo documentado desde `regulon.json`.

No es descubrimiento sin curaduría:

```text
la arista LexA→lexA ya está en source=documented
```

Para descubrirlo sin curaduría habría que generar la arista desde motivos y
demostrar que el operón contiene lexA.

## 4. Otras especies

### Bacillus subtilis

```text
data/regulation/subtilis/
  genes.tsv
  operon_genes.tsv
  no operons.tsv
```

No se pudo correr `regulon`:

```text
Falta regulation/subtilis/operons.tsv
```

Candidatos documentados para probar cuando se construya el regulón:

```text
CcpA
SinR/SinI
Spo0A
PerR
Fur
```

### Pseudomonas aeruginosa

```text
regulon.json: 2 aristas documentadas
LexA→uvrB
LexA→uvrA
```

No hay `LexA→lexA`, por eso no se recupera autoregulación.

Candidatos documentados:

```text
LasR/RhlR
AlgU/AlgR/Vfr
Anr
Fur
```

## 5. Falta

```text
DBTBS/PRODORIC para B. subtilis
PRODORIC/RegPrecise para P. aeruginosa
regulones sin documented
efectores/condiciones
```

## 6. Regla

```text
recuperar un lazo documentado ≠ descubrirlo
autoregulación topológica ≠ lazo demostrado
LexA en 193 genomas = misma arista curada transferida
```
