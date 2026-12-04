# Fuentes de gold para brechas metabólicas y efectores TF

> **Fecha:** 2026-11-28
> **Estado:** verificado (endpoints, READMEs y metadatos; sin descargar datasets grandes).
> **Uso:** referencia reutilizable para decidir qué datos externos se pueden
> asimilar como gold/curados y cuáles no.
> **Informe detallado:** `.scratch/gap_gold/REPORT.md`.

## Conclusión

1. **Brechas metabólicas:** no hay una base general de gold por
   metabolito/reacción para bacterias. La única fuente curada y descargable que
   encontramos es **GapMind**, y solo cubre **biosíntesis de aminoácidos** a
   nivel de **paso de ruta** (enzima/reacción), no todos los metabolitos.
2. **Efectores TF fuera de E. coli:** **PRODORIC** es la fuente curada y
   descargable (API JSON, sin login) con campo estructurado metabolito/condición
   → TF. **RegPrecise** tiene más cobertura (309 colecciones de efectores), pero
   su API está caída y no ofrece descarga masiva.
3. **No son gold de brechas:** MetaCyc/BioCyc/EcoCyc (rutas curadas con licencia),
   KEGG (licencia), ModelSEED/gapseq/CarveMe (*gap-filling* algorítmico).

## Fuentes recomendadas

| Fuente | Qué aporta | Cobertura | Descarga | Licencia |
|---|---|---|---|---|
| **GapMind** — [GitHub](https://github.com/morgannprice/PaperBLAST/tree/master/gaps/aa), [paper 2026](https://doi.org/10.1371/journal.pgen.1012372), [figshare](https://doi.org/10.6084/m9.figshare.32680566) | `known gaps` curados: organismo protótrofo sin candidato para un paso; `curated gaps` espurios como negativos | 145 filas, 92 genomas (79 bacterias, 11 arqueas y 2 sin taxonomía —4 filas—); 14 rutas, 22 pasos; solo aminoácidos | TSV de 9–12 KB por raw GitHub; resultados completos en figshare (1,36 GB, no descargado) | Datos CC BY 4.0; código GPL-3.0 |
| **PRODORIC** — [web](https://www.prodoric.de/), [API](https://www.prodoric.de/api/) | Efectores TF estructurados (`metabolite`, `condition`, `protein`, `regulation`) con literatura | 409 matrices/TF en 28 organismos (E. coli 109, B. subtilis 93, P. aeruginosa 50, etc.); paper: efector para 29,7 % de genes regulados | API JSON por TF (`/api/matrix`, `/api/matrix/MX......`); sin endpoint bulk único documentado | **CC BY-NC 4.0** (no comercial) |
| **RegPrecise** — [efectores](https://regprecise.lbl.gov/collections_effector.jsp), [paper 2013](https://doi.org/10.1186/1471-2164-14-745) | Colecciones de regulogs clasificadas por efector (metabolito, aminoacil-tRNA, etc.) | 309 colecciones (v3.2); regulogs TF y RNA; muchos linajes | Solo HTML; `/Services/rest/*` devuelve 404 (2026-11-28); sin bulk download | Sin licencia explícita visible; © 2009–2020 |

## Fuentes que no resuelven el problema

- **MetaCyc/BioCyc/EcoCyc:** rutas curadas; *pathway holes* se calculan con
  Pathway Hole Filler (Bayes), no son gold. Los *flat files* requieren aceptar
  licencia y enviar formulario. EcoCyc es solo E. coli.
- **KEGG:** web académica gratuita; FTP/bulk con suscripción académica o licencia
  comercial. No publica gold de brechas.
- **ModelSEED / gapseq / CarveMe:** reconstrucción y *gap-filling* algorítmico;
  los huecos rellenados son predicciones, no observaciones. gapseq es GPL-3.0
  pero incorpora datos de MetaCyc/KEGG/BRENDA con sus licencias.
- **RegulonDB:** gold de regulación, pero solo E. coli K-12. No cubre el problema
  fuera de E. coli.
- **CollecTF / Abasy / RegPredict:** sitios de unión, redes con efecto
  activación/represión y regulones predichos; ninguno da metabolito → TF.
- **MicroScope/MaGe / BV-BRC / ProOpDB:** anotación/genomas/operones; sin export
  curado de brechas o efectores en la verificación.

## Cómo asimilar (recomendación)

### GapMind

Tabla curada: `data/metabolism/gap_gold_gapmind.tsv` (145 brechas + 41 espurias).

- Cargar `aa.known.gaps.tsv` como `gap_gold` (`source`, `genome`, `pathway`,
  `step`, `domain`, `taxonomy`). Cargar `aa.curated.gaps.tsv` como
  `label=spurious` (negativos), **no** como brechas positivas.
- Enlazar `step` → EC/MetaCyc con los archivos `.steps` (incluyen EC y referencias
  MetaCyc).
- No presentarlo como catálogo completo: 92 genomas y 22 pasos, solo aminoácidos.
- Atribuir el paper 2026; datos CC BY 4.0 (figshare) / código GPL-3.0.

### PRODORIC

- Iterar `GET /api/matrix` y, por cada `mx`, `GET /api/matrix/{mx}`; extraer
  `effectors[]` no vacíos (`metabolite` o `condition`) y `regulation`.
- Priorizar organismos no-E. coli (B. subtilis, P. aeruginosa) para ampliar
  cobertura sin duplicar RegulonDB.
- Respetar **CC BY-NC 4.0**: uso académico/investigación, no redistribución
  comercial. Citar el paper de PRODORIC.

### RegPrecise

- No usar en pipeline automatizado mientras la API siga en 404 y no haya bulk
  download. Consulta manual o pedir datos a los autores; revisar licencia antes
  de scrapear.

### Lo que no se debe asimilar como gold

- MetaCyc/BioCyc/EcoCyc, KEGG, ModelSEED/gapseq/CarveMe: licencias y/o
  predicción algorítmica. No son etiquetas gold de brechas.

## Limitaciones

- “Gold” = curado con evidencia (crecimiento, literatura, curaduría manual), no
  verdad absoluta.
- La lista de GapMind es de 2026 y puede cambiar; la cifra 29,7 % de PRODORIC es
  del paper, no de un recuento propio de las 409 matrices.
- No se descargaron figshare (1,36 GB) ni ModelSEEDDatabase (~1,8 GB); solo se
  verificaron metadatos/READMEs.
- La web de GapMind está detrás de Cloudflare (403 a `curl`); usar GitHub/figshare.

## Referencias

- Price MN et al. *Novel enzymes for amino acid biosynthesis in diverse bacteria
  and archaea: GapMind 2026.* PLoS Genet 2026; e1012372.
  <https://doi.org/10.1371/journal.pgen.1012372>
- GapMind 2020: <https://doi.org/10.1128/msystems.00291-20>
- GapMind código/datos: <https://github.com/morgannprice/PaperBLAST/tree/master/gaps/aa>
- GapMind archivo 2026: <https://doi.org/10.6084/m9.figshare.32680566>
- PRODORIC: <https://www.prodoric.de/> · <https://www.prodoric.de/api/> ·
  <https://pmc.ncbi.nlm.nih.gov/articles/PMC8728284/>
- RegPrecise: <https://regprecise.lbl.gov/> ·
  <https://regprecise.lbl.gov/collections_effector.jsp> ·
  <https://doi.org/10.1186/1471-2164-14-745>
- BioCyc licencia: <https://bioinformatics.ai.sri.com/ptools/licensing/all-reg.shtml>
- KEGG legal: <https://www.kegg.jp/kegg/legal.html>
- gapseq: <https://github.com/jotech/gapseq> ·
  CarveMe: <https://github.com/cdanielmachado/carveme> ·
  ModelSEEDpy: <https://github.com/ModelSEED/ModelSEEDpy>
- RegulonDB: <https://regulondb.ccg.unam.mx/> ·
  CollecTF: <https://collectf.org/> ·
  Abasy: <https://abasy.ccg.unam.mx/> ·
  MicroScope: <https://mage.genoscope.cns.fr/microscope/> ·
  BV-BRC: <https://www.bv-brc.org/>

---

_Última modificación: 2026-11-28._
