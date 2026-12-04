# Mapa de módulos

**Versión:** 2026-12-02. **Contrato:** `scope` + `modes`.
**Diagrama detallado:** [`MODULE_MAP.svg`](MODULE_MAP.svg) · [PNG](MODULE_MAP.png)
**Fuente:** [`MODULE_MAP.dot`](MODULE_MAP.dot)

![Mapa detallado de módulos](MODULE_MAP.svg)

## Flujo conceptual

```mermaid
flowchart TB
  subgraph Entradas
    FASTA[FASTA / genoma]
    PROT[proteínas]
    STRUCT[estructuras PDB/AFDB]
    CAT[catálogo precalculado]
    REF[referencia externa
GO · Pfam · PDB · MEROPS]
  end

  subgraph S[scope = species · 18]
    ANN[annotation]
    REG[regulation / operones]
    DNA[dna_topology]
    POC[pockets]
    etc1[...]
  end

  subgraph R[scope = reference_species · 15]
    GO[GO / Pfam / sigma / taxonomía]
    etc2[...]
  end

  subgraph CS[scope = catalog_species · 17]
    PM[pocket_metals
catálogo | especie]
    PA[pocket_allostery
catálogo | especie]
    TM[target_map
catálogo | especie]
    CX[complexes
especie]
    SG[sigma_general
especie]
    SUB[substrate_scan
especie]
  end

  subgraph K[scope = catalog · 8]
    PP[pocket_pipeline]
    PE[pocket_evidence]
    ST[structure]
    TG[targets]
    EV[evidence]
  end

  subgraph B[scope = benchmark]
    VAL[validation]
  end

  FASTA --> ANN --> PROT
  FASTA --> REG
  FASTA --> DNA
  PROT --> POC
  PROT --> R
  STRUCT --> POC
  STRUCT --> PP
  PP --> CAT
  CAT --> K
  CAT --> CS
  PROT --> CS
  REF --> R
  REF --> VAL
  CAT --> VAL
  CS --> PM
  CS --> PA
  CS --> SUB
  CS --> SRCH
  CS --> TM
  CS --> CX
```

## Regla cache-first

En `modes=species`:

1. Si el genoma está en el catálogo, se reutiliza.
2. Si no está:
   - `pocket_metals` puede correr LMetalSite de novo (opt-in).
   - `target_map` puede correr el pipeline aislado por genoma (opt-in).
   - `pocket_allostery` y `complexes` bloquean.
3. No hay fallback silencioso.

## Inventario completo

| Módulo | Scope | Modos | Qué hace |
|---|---|---|---|
| `validation` | benchmark | benchmark | Contrasta las predicciones con RegulonDB, DBTBS y benchmarks internos. |
| `evidence` | catalog | catalog | Resume la evidencia homología+dominio por brecha metabólica y declara lo que fal |
| `effector_curated` | catalog | catalog | Publica efectores TF curados de PRODORIC y RegulonDB GT con procedencia, dedupli |
| `structure_catalog` | catalog | catalog | Indexa las estructuras ya descargadas (AFDB, sigma y PDB) sin usar la red; base  |
| `pocket_catalog` | catalog | catalog | Indexa pockets P2Rank ya calculados al esquema del catálogo de efectores y verif |
| `structure` | catalog | catalog | Homología 3D, bolsillos, ligandos y sitio activo para priorizar candidatos. |
| `pocket_pipeline` | catalog | catalog | Ejecuta la cadena real P2Rank -> pLDDT -> catálisis -> alostería -> metal -> 126 |
| `pocket_evidence` | catalog | catalog | Integra catálisis, metal, alostería y ligando por bolsillo en tablas con fuentes |
| `targets` | catalog | catalog | Prioriza objetivos esenciales y busca candidatos en la bolsa de proteínas. |
| `metabolic_edges` | catalog_species | catalog, species | Deriva reacción→metabolito desde Rhea para todos los genes del genoma; solo prod |
| `go_orthology` | catalog_species | species | Transfiere GO desde genomas/proteomas curados por accesión o RBH DIAMOND, con pr |
| `sigma_general` | catalog_species | species | Pipeline separada promotor-primero + TF-primero: PWM de sigma, enriquecimiento e |
| `effector_context` | catalog_species | species | Propone metabolito/condición candidata solo si el TF regula un operón con un gen |
| `effector_consensus` | catalog_species | species | Cruza efectores curados, ortología y contexto; deduplica, aplica prioridad y con |
| `pocket_metals` | catalog_species | catalog, species | Clasifica cada bolsillo como metal, metal_weak o sin evidencia, con iones, fuent |
| `pocket_allostery` | catalog_species | catalog, species | Cruza PASSer, AlloPred y el consenso para etiquetar bolsillos alostéricos o cand |
| `complexes` | catalog_species | species | Resume candidatos a complejo por vecindad, evidencia y completitud de subunidade |
| `effector_structure` | catalog_species | species | Propone ligandos/metales por TF desde bolsillos y estructuras, separando metal c |
| `tf_ligand_evidence` | catalog_species | species | Convierte bolsillos, metales, AlphaFill y consenso TF→efector en evidencia de li |
| `substrate_scan` | catalog_species | species | Tarjeta de identidad + PWM de la familia + refinamiento de péptidos para un cand |
| `substrate_search` | catalog_species | species | Enruta un candidato a un adaptador de sustrato con benchmark (proteasa/M16, M13  |
| `regulatory_network` | catalog_species | species | Externaliza nodos, aristas y procedencia para ciclos: TF/sigma→operón, operón→ge |
| `regulatory_cycles` | catalog_species | species | Detecta ciclos TF→operón→gen→reacción→metabolito→TF, sensado por transporte/cond |
| `transport_edges` | catalog_species | catalog, species | Publica importe/transporte de metabolitos con evidencia y estado explícito; T1 p |
| `target_map` | catalog_species | catalog, species | Ejecuta la búsqueda de candidatos de targets existente. |
| `curated_pathways` | catalog_species | species | Reconstruye pasos de rutas P1/P2/P3 con plantillas curadas, EC/Rhea y homología  |
| `metabolism` | reference_species | species | Anota proteínas contra Swiss-Prot, las conecta con Rhea y busca los pasos que fa |
| `gap_evidence` | reference_species | species | Ejecuta la cadena DIAMOND+HMMER de evidencia de brechas. |
| `tf_candidates` | reference_species | species | Detecta posibles factores de transcripción por dominio, arquitectura, homología  |
| `protein_class` | reference_species | species | Clasifica por capas (secuencia, dominio, estructura, contexto) y elige la rama d |
| `ncrna_go` | reference_species | species | GO MF/CC/BP para rRNA, tRNA y ncRNA desde Infernal/GFF. |
| `go_mf_cc` | reference_species | species | Anota función molecular y componente celular por accesión UniProt. |
| `labels` | reference_species | species | Cruce gen/operón con GO, KEGG, EC y léxico; insumo para sigma. |
| `go_bp` | reference_species | species | BP por propagación oficial MF→BP; sin inferir desde CC o rutas. |
| `sigma` | reference_species | species | Anota factores sigma y promotores sigma-dependientes con evidencia, tipo y confi |
| `effector_orthology` | reference_species | species | Mapea TF del genoma a TF curados de PRODORIC por nombre, alias, familia o descri |
| `mobile` | reference_species | species | Tipado de transposones, CRISPR, AMR y profagos. |
| `mobile_typing` | reference_species | species | Ejecuta el pipeline móvil existente y publica la tabla del genoma. |
| `taxonomy` | reference_species | species | Calcula el parecido global (ANI), la línea GTDB y la especie más cercana. |
| `taxonomy_assign` | reference_species | species | Ejecuta fastANI/GTDB existente y publica la asignación del genoma. |
| `membrane` | reference_species | species | Clasifica proteínas de membrana, señal péptido, lipoproteínas y transportadores. |
| `annotation` | species | species | Encuentra CDS, tRNA, rRNA, ORFs no anotados y desiertos en un genoma nuevo. |
| `rrna` | species | species | Llama 16S/23S/5S con Infernal/Rfam y respaldo barrnap; declara herramienta y est |
| `oric` | species | species | Predice oriC con ORCA, GC skew, cajas DnaA/iterones y DoriC opcional. |
| `protein_cost` | species | species | Cruza longitud y coste biosintético por proteína y por proteoma; señala pequeñas |
| `regulation` | species | species | Agrupa genes en operones, anota promotores y cruza TSS/TTS. |
| `regulon` | species | species | Ejecuta el escaneo de motivos/curado existente y produce regulon.json para downs |
| `structure_fetch` | species | species | Completa las accesiones sin estructura local descargando AlphaFold DB v6; reutil |
| `pockets` | species | species | Detecta cavidades y sus descriptores geométricos; no decide qué tipo de sitio es |
| `metal_regulatory_elements` | species | species | Busca candidatos de Fur box, Zur, NikR, MerR, CueR, ArsR, DtxR/IdeR y FNR en ven |
| `gap_target` | species | species | Ejecuta DIAMOND/RBH del proyecto y publica los genes diana del genoma solicitado |
| `gap_context` | species | species | Cruza brechas con gen diana, operón y complejo candidato; contexto, no cierre. |
| `control_loops` | species | species | Grafo tipado TF/sigma/operón/efector y frases con evidencia. |
| `dna_topology` | species | species | Features de secuencia por ventana regulatoria y candidatos topológicos explícito |
| `dna_architectural` | species | species | Presencia, ocupación y unión de H-NS/Fis/IHF/HU/StpA en estados separados; no so |
| `dna_loop` | species | species | Distancia, orientación y fase helicoidal de pares de sitios; un loop candidato n |
| `ghost` | species | species | Busca genes en los huecos que nadie anotó y regiones desiertas. |
| `metabolic_completeness_audit` | species | species | Audita paso a paso rutas KEGG: tipo de hueco, anotación, transporte, medio y candidatas no descritas con canales. |
| `autopoiesis_audit` | species | species | Audita 6 subsistemas con estados self_maintaining/partial/requires_environment/unknown; sin score único. |
| `metabolic_closure_cycle` | species | species | Ordena vacíos → candidatas → recomendaciones; etapa 2 de plegado opt-in y etapa 3 sin cierre experimental. |
| `autopoiesis_closure_workflow` | species | species | Flujo automático de auditorías, cierre y plegado opt-in; un botón y un informe. |

## Lectura

- **Especie**: solo genoma activo.
- **Referencia × especie**: genoma + GO/Pfam/PDB/MEROPS/modelos.
- **Catálogo × especie**: genoma + tablas del proyecto; puede ser dual.
- **Catálogo**: solo tablas precalculadas.
- **Benchmark**: evalúa modelos; no usa especie activa.
- `comparative` (árbol/ortología) está previsto pero **no implementado**.

---

_Última modificación: 2026-11-29._
