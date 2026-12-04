# Motivos de ADN de TFs

## Secuencias exactas en PDB

| PDB | TF | UniProt | Secuencia observada | Largo |
|---|---|---|---|---:|
| 4MTD | Zur | P0AC51 | `AGAAGTGTGATATTATAACATTTCATGACTATG` | 33 |
| 4MTE | Zur | P0AC51 | `AGTCATGAAATGTTATAATATCACACTTCTCAT` | 33 |
| 1LBG | LacI | P03023 | `AATTGTGAGCGCTCACAATT` | 20 |
| 1JWL | LacI | P03023 | `AATTGTGAGCGGATAACAATT` | 21 |
| 1EFA | LacI | P03023 | `AATTGTGAGCGCTCACA` | 17 |

`1LBG` es el operador simétrico `lacOid`; `1JWL` se aproxima al operador O1.
`1EFA` está truncado en el PDB.

## Motivos degenerados locales

`data/regulondb/gt/tf_pwms.tsv` contiene **82 PWMs**.

En v4 hay coincidencia directa para:

| TF | PDB | Consensus PWM | Width |
|---|---|---|---:|
| GntR | GntR.pdb | `TTCAAAAAATTAATGTTACCCGTAACATTTACAAGGCAAG` | 40 |
| CytR | CytR.pdb | `TGTTATGTATGTTGCAATTTTTTCATTAATTTGCTT` | 36 |
| GalR | GalR.pdb | `CTAAATTCTGGTGTAAACGATTACACTAATTTATTG` | 36 |

LacI y Zur **no** están en `tf_pwms.tsv`; para ellos se usa la secuencia exacta del PDB.

## Es importante

Sí, mucho:

1. distingue un pocket de unión a ADN de uno catalítico/efector;
2. permite buscar operadores en promotores;
3. conecta TF → operón → circuito;
4. permite validar contactos estructurales;
5. ayuda a separar sitios reales de cavidades superficiales.

## Estricta vs degenerada

```text
estricta   = una secuencia observada (PDB)
degenerada = PWM/consensus de varios sitios
```

No son equivalentes:

- la estricta sirve para contacto estructural;
- la degenerada sirve para escanear genoma;
- una coincidencia PWM no prueba regulación;
- un contacto PDB no generaliza a todos los operadores.

Deben declararse como evidencias distintas:

```text
evidence=contact
evidence=PWM
```

## Otros casos descritos

Sí. RegulonDB local trae **82 PWMs**:

```text
AgaR, AraC, ArcA, ArgP, ArgR, AscG, AsnC, BasR, BtsR, CRP,
CaiF, CpxR, Cra, CsgD, CsrA, CyaR, CytR, DcuR, DnaA, EvgA,
ExuR, FNR, FadR, Fis, Fur, GadE, GadW, GadX, GalR, GalS,
GcvA, GcvB, GlaR, GlpR, GlrR, GntR, H-NS, IHF, IclR, LexA,
LldR, Lrp, MalT, MarA, MelR, MetJ, MetR, MurR, Nac, NanR,
NarL, NarP, NsrR, NtrC, OmpR, OxyR, PdhR, PhoB, PhoP, PurR,
PuuR, RcdA, RcsB, RcsB-BglJ, RhaS, Rob, RstA, RybB, RyhB,
SdiA, SgrS, SlyA, SoxS, Spf, SrsR, TorR, TrpR, TyrR, UxuR,
XylR, ZraR, CsrA
```

No todos son TFs clásicos: hay sRNA/reguladores pequeños
(CsrA, RybB, RyhB, SgrS, Spf, CyaR). Clasificar antes de usarlos.

### Familias y ejemplos

| Familia | Ejemplos | Estado |
|---|---|---|
| LacI/GalR | LacI, PurR, CytR, GalR, GalS, GntR, Cra, MelR | PWMs locales para varios; LacI se cura aparte |
| Zur/Fur | Zur, Fur, PerR, Mur | Fur tiene PWM local; Zur no |
| TetR | TetR, AcrR, BetI | operadores descritos |
| LysR | LysR, ArgP, Nac, IlvY, OxyR | PWMs locales |
| MarR | MarR, SoxS, Rob, EmrR | PWMs locales |
| ArsR/SmtB | ArsR, SmtB, CzrA | motivos descritos |
| CRP/FNR | CRP, FNR, ArcA, DcuR | PWMs locales |
| Lrp/AsnC | Lrp, AsnC, MetJ | PWMs locales |
| Rrf2 | NsrR, IscR | motivos descritos |
| XRE/HTH | LexA, DinR | PWM local para LexA |

### Fuentes

- **RegulonDB**: PWMs de E. coli; ya local.
- **RegPrecise**: regulones y sitios de TF bacterianos.
- **CollecTF**: sitios de unión curados.
- **PRODORIC**: regulones procariotas.
- **DBTBS**: B. subtilis.
- **PDB**: secuencias exactas de complejos.
- **literatura**: motivos de familia.

Cada motivo debe declarar:

```text
source
evidence
tf
genome
motif_type
sequence_or_pwm
threshold
with_from
coverage
```

## Límite

La secuencia de ADN no reemplaza el pocket ni la estructura.
Es una capa de evidencia independiente.

## Archivo integrado

```text
data/benchmark/structural_filters/v4/run/tf_motif_evidence.tsv
```

8 filas:

```text
3 PWM degeneradas
5 secuencias estrictas
```

---

_Última modificación: 2026-11-27._
