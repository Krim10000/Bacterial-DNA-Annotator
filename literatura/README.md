# Literatura del proyecto

> **Última modificación:** 2026-11-27
> **Qué es esta carpeta:** la literatura consolidada del anotador, separada del
> código y de los documentos de ingeniería. Cada tema tiene un archivo
> auto-explicativo `literatura_<tema>.md`; los detalles largos viven al lado.
> **Regla:** una afirmación sin DOI/PMID/URL verificable no entra; si no se
> pudo verificar, se marca explícitamente.

## Temas

| Tema | Archivo | Estado | Qué responde |
|---|---|---|---|
| Factores sigma | [`literatura_sigma.md`](literatura_sigma.md) | cerrado | familias, predicción, bases de datos, contexto, estructura y límites |
| Bolsillos, metales y alostería | [`literatura_bolsillos.md`](literatura_bolsillos.md) | cerrado; piloto de metales en curso | qué bases/herramientas existen, cuáles están vivas y qué se puede usar sin GPU |
| Factores de transcripción | [`literatura_tf.md`](literatura_tf.md) | abierto | criterios, bases, límites y cruce con estructura/operón |
| Autopoiesis | [`literatura_autopoiesis.md`](literatura_autopoiesis.md) | abierto | red que se produce, capas de cierre y brechas |

### Detalle de sigma

| Documento | Pregunta |
|---|---|
| [`literatura_sigma_biologia.md`](literatura_sigma_biologia.md) | familias, dominios, ortología, conteos |
| [`literatura_sigma_prediccion.md`](literatura_sigma_prediccion.md) | predictores de promotor/sigma |
| [`literatura_sigma_bases_datos.md`](literatura_sigma_bases_datos.md) | TSS/sigma curados y licencias |
| [`literatura_sigma_generalizacion.md`](literatura_sigma_generalizacion.md) | LOSO/LOCO, transferencia, negativos |
| [`literatura_sigma_alternativos.md`](literatura_sigma_alternativos.md) | arquitecturas y motivos alternativos |
| [`literatura_sigma_contexto.md`](literatura_sigma_contexto.md) | contexto y regulón |
| [`literatura_sigma_estructura.md`](literatura_sigma_estructura.md) | estructura, dominios y bolsillos |

### Detalle de bolsillos

| Documento | Pregunta |
|---|---|
| [`literatura_bolsillos_bases_datos.md`](literatura_bolsillos_bases_datos.md) | 34 bases de datos verificadas y su licencia |
| [`literatura_bolsillos_herramientas.md`](literatura_bolsillos_herramientas.md) | 48 herramientas, 18 de metales, y su estado real |
| [`literatura_bolsillos_coordinacion.md`](literatura_bolsillos_coordinacion.md) | cómo se repartió y verificó la revisión |

## Temas todavía en `docs/`

No toda la literatura del proyecto está consolidada aquí. Estos temas siguen
en documentos técnicos y se moverán cuando su revisión cierre:

- **Regulación y TF**: `docs/REGULATORY_NETWORK.md`, `docs/TF_MOTIF_EVIDENCE.md`,
  `docs/CENSUS_REPRESSORES.md`.
- **Metabolismo y brechas**: `docs/PATHWAY_STATE_MODEL.md`,
  `docs/PATHWAY_UNCERTAINTY.md`, `docs/BREACH_CLOSURE.md`.
- **Estructura y bolsillos metálicos**: `docs/POCKET_METAL_*.md` (los lleva el
  agente de metales).
- **Benchmarks y calibración**: `docs/BENCHMARK_*.md`, `docs/CALIBRATION_*.md`.

## Cómo añadir o actualizar literatura

1. Abre o crea el `literatura_<tema>.md` correspondiente.
2. Verifica cada DOI/PMID/URL; si no responde, declara el estado.
3. Actualiza la tabla de este índice y la fecha de modificación.
4. Si dos fuentes se contradicen, no borres: añade una nota de discrepancia y
   decide con la evidencia más fuerte.
5. Acredita las bases de datos y herramientas en
   [`CREDITOS.md`](../CREDITOS.md).

## Créditos

La literatura cita recursos cuyo uso y licencia se detallan en
[`CREDITOS.md`](../CREDITOS.md) y
[`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md). Las bases de datos
curadas del proyecto (RegulonDB, DBTBS, DoriC, KEGG, etc.) **no se
redistribuyen**; se descargan aparte.
