# Función con catálogo primero (`function_catalog`)

> **Qué es:** el motor que responde «¿qué sabemos ya de esta proteína?» antes
> de gastar CPU. Reutiliza estructuras AFDB/ESMFold-Kaggle, bolsillos P2Rank,
> metales curados y LMetalSite; solo si no hay nada corre análisis nuevos.
>
> **Código:** [`webapp/function_catalog.py`](../webapp/function_catalog.py)
> **GUI:** Avanzado → 🧬 Plegado local → comprobación automática del catálogo.

## Orden de evidencia

| Nivel | Qué hace | Coste | Etiqueta |
|---|---|---|---|
| 1 | Hash exacto contra estructuras catalogadas | ms | `exact` |
| 2 | Reutiliza AFDB/ESMFold, bolsillos y metales | ms | `structure`/`catalog` |
| 3 | Homología Swiss-Prot (DIAMOND) | segundos | `homolog` |
| 4 | Función por secuencia (DIAMOND + Pfam) | segundos | `secuencia` |
| 5 | Bolsillos + metales de la estructura nueva (P2Rank/LMetalSite) | minutos | `new` |
| 6 | EnzyMM/M-CSA/Foldseek profundo | no integrado aún | fase 3 |

## Índice rápido

El índice contiene **solo secuencias de estructuras que ya tenemos**
(AFDB + ESMFold/Kaggle, ~2.120 PDB), no los 1,35 M de proteínas de todos los
proteomas. Se construye en ~5 s y se cachea:

```bash
.venv/bin/python -m webapp.function_catalog --build-index
.venv/bin/python -m webapp.function_catalog
```

Salida: `out_fl/function_catalog/sequence_index.tsv` (hash → genoma/proteína/
accesión). Si el catálogo cambia, se reconstruye.

## Evidencia reutilizada

| Dato | Tabla |
|---|---|
| Estructura AFDB/ESMFold | `data/metabolism/targets/structure_catalog.tsv` |
| Accesión ↔ genoma/proteína | `data/sigma/structures/kaggler_catalog.tsv` |
| Función/hipótesis precalculada | `UNCHAR_AFDB_PRESENT_filters.tsv` |
| Bolsillos | `pocket_candidates_enriched.tsv` |
| Metales curados | `pocket_metal_curated.tsv` (MetalPDB/BioLiP/UniProt) |
| Metales predichos | `pocket_lmetalsite.tsv` |
| Consenso estructural | `pocket_multievidence_v3.tsv` |

## Metales

- **Catálogo:** se muestran curados y predichos con su fuente; `no_data` no
  significa «sin metal confirmado».
- **Estructura nueva (bajo demanda):** P2Rank para bolsillos y, si se activa,
  LMetalSite para predicción de Zn/Ca/Mg/Mn. Se etiqueta `predicho`, nunca
  `curado`.
- Tier C (pLDDT bajo) no debe usarse para residuos catalíticos.

## Proteínas por especie

La GUI lista las proteínas de la especie activa con:

- longitud y producto;
- `plegada`: la secuencia exacta ya está en el catálogo AFDB/ESMFold-Kaggle;
- `identificada`: función nombrada (camino A), no genérica;
- filtro de estado y de longitud (**50–200 aa recomendado**, máximo 400);
- selección múltiple y acciones **Analizar** o **Plegar en cola**.

`plegada` no significa función resuelta.

Al pulsar **Analizar** se muestra una consola con progreso por proteína. Al
pulsar **Plegar en cola**, `webapp/fold_jobs.py` lanza
`scripts/fold_batch.py` en segundo plano y la GUI muestra una consola con
barra de progreso, log, estado, resumen y botón **Detener**. El proceso sigue
aunque se recargue la página; el estado queda en `out_fl/folding_queue/`.

## Qué muestra la GUI

1. Al pegar una secuencia, comprueba el catálogo **automáticamente**.
2. Si hay coincidencia:
   - `✅ Encontrado en el catálogo: ACCESIÓN`;
   - estructura de origen, pLDDT/pTM;
   - función precalculada, bolsillos y metales;
   - aviso «no se ha vuelto a plegar».
3. Si no hay coincidencia:
   - `❌ No se encontró evidencia en el catálogo`;
   - botones **bajo demanda**: homólogo Swiss-Prot, función por secuencia,
     bolsillos/metales de la estructura nueva.
4. Después de plegar con ESMFold1, se repite la comprobación.

## Benchmark y acciones post-plegado

Cada plegado registra en `out_fl/fold_benchmarks.tsv`:

```text
created_at, protein_id, genome, length, seconds, minutes,
seconds_per_aa, plddt, ptm, cached, source, model
```

La GUI muestra **Rendimiento medido del equipo** (mediana s/aa y estimación
para 100 aa). No se usa para comparar modelos, solo para planificar tiempo.

Al terminar el plegado aparece **¿Qué analizar ahora?** con acciones
independientes:

| Botón | Qué ejecuta | Límite |
|---|---|---|
| 🧩 Bolsillos | P2Rank sobre el PDB | geometría, no función |
| ⚗️ Sitios activos | EnzyMM/PyJess contra M-CSA | hipótesis de plantilla |
| 🪙 Iones metálicos | LMetalSite sobre la secuencia | predicción, no curado |
| 🧬 Función | DIAMOND Swiss-Prot + Pfam | homología/dominio |

La consola de la cola se refresca sola cada 2 s y, al terminar, permite elegir
una proteína plegada y lanzar los mismos análisis.

## Análisis por lotes (herramientas × proteínas)

En **Plegado local** se seleccionan proteínas y una o varias herramientas:

| Herramienta | Paraleliza | Límite |
|---|---|---|
| Bolsillos (P2Rank) | sí | geometría |
| Sitios activos (EnzyMM/M-CSA) | sí | plantilla, no mecanismo |
| Iones (LMetalSite) | máximo 2 workers | predicción |
| Función (Swiss-Prot + Pfam) | sí | homología/dominio |

Un solo botón lanza la matriz herramientas × proteínas. Opciones:
**workers** (1–8), **plegar primero las que falten** (serial por RAM) y
**forzar análisis**. La cola se ejecuta en segundo plano, con consola
auto-refrescable y resumen; el registro/benchmark se guarda en el `out_fl`
del proyecto.

## Registro de análisis y “Forzar”

Cada análisis deja constancia en
`out_fl/function_catalog/analysis_registry.json`:

```text
sha256(secuencia) -> {
  analyzed_at, genome, protein_id, match, found, product,
  accession, source, forced
}
```

- La tabla de proteínas muestra **Último análisis**.
- Al analizar de nuevo, las secuencias ya registradas se omiten.
- El check **Forzar análisis aunque ya esté registrado** vuelve a ejecutar y
  actualiza la fecha (guarda `forced=true`).
- El registro es local, ligado al `out_fl/` del equipo; no se sincroniza.

## Límites

- El índice solo cubre proteínas con estructura catalogada; una proteína del
  catálogo sin estructura cae a homología/función por secuencia.
- La transferencia por homología no confirma función.
- P2Rank/LMetalSite son predicciones geométricas/secuencia, no evidencia
  experimental.
- LMetalSite es CC BY-NC-ND y puede tardar minutos; se ejecuta solo si el
  usuario lo pide.
- El catálogo puede quedar desactualizado; reconstruye el índice si cambian
  `structure_catalog.tsv` o `kaggler_catalog.tsv` (se detecta por mtime).

---

_Última modificación: 2026-12-02._
