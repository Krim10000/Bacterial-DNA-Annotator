# Protocolo de descubrimiento ab initio de loops de ADN

> **Última modificación:** 2026-11-30
> **Estado:** protocolo de evaluación; no es un resultado.
> **Objetivo:** evitar validación circular. LacI no cuenta como prueba de
> descubrimiento: se usó para diseñar el prototipo.

## 1. Qué se quiere demostrar

Que el pipeline puede **generar candidatos de loop** en una bacteria usando
solo:

- genoma;
- proteoma;
- anotación de genes/operones.

Sin operadores, PWMs, distancias ni nombres de TF curados en runtime.

No se quiere demostrar que “encuentra LacI”: eso ya se sabe. Se quiere medir si,
en casos **no usados para diseñar**, los candidatos enriquecen loops reales
sobre controles negativos.

## 2. Separación runtime / evaluación

| Capa | Puede leer | No puede leer |
|---|---|---|
| `dna_loop_abinitio` (runtime) | FASTA, proteoma, GFF/operones | PRODORIC, RegulonDB, literatura, coordenadas de loop |
| `benchmark` (evaluación) | casos de literatura, gold, coordenadas | nada del runtime, salvo las predicciones |

El código de descubrimiento **no importa** el benchmark. La evaluación se corre
después, en un script separado, contra predicciones congeladas.

## 3. Registro de supuestos

Cada supuesto debe declararse y tener un test que pueda fallar.

| Supuesto | Por qué | Cómo puede fallar | Test |
|---|---|---|---|
| Hay motivos sobrerepresentados en regiones regulatorias | Los TF unen secuencias no aleatorias | Motivos cortos, ruido, composición | Comparar con genoma barajado y regiones codificantes |
| Un PWM de novo captura degeneración | Los operadores varían | PWM sobreajustada a pocas copias | Validar en motivos held-out; comparar con consenso |
| Dos copias cerca pueden formar loop | Puente proteico | Muchos pares por azar | Tasa de pares en decoys y genoma barajado |
| La fase es una capa útil | Geometría helicoidal | B-DNA rígido; proteína deforma | Ablación con/sin fase; calibración |
| El proteoma prioriza TFs | DBD/HTH y vecindad | TF sin dominio conocido; vecindad engañosa | Evaluar TF candidatos en especies no usadas |
| La distancia filtra | Puentes tienen rango | Rango variable por proteína | Curva de precisión vs distancia |

## 4. Diseño ciego

1. `lit-scout` recolecta casos con evidencia y coordenadas/distancias.
2. Antes de correr el pipeline, se **congela** el archivo de benchmark y se
   calcula su hash.
3. Se separa por **familia de TF o especie**, no al azar:
   - desarrollo/calibración: una parte;
   - test ciego: familias/especies no vistas.
4. Se congela el código y la configuración (hash de commit/archivos).
5. Se corre **una vez** el pipeline sobre el test ciego.
6. Se evalúa sin cambiar parámetros. Si se cambia algo, se declara y se repite
   con un nuevo test no visto.

LacI, AraC y cualquier caso usado para inspirar features van a
**desarrollo/calibración**, no al test principal.

## 5. Controles negativos

- genoma barajado preservando composición;
- regiones codificantes como decoy;
- operones sin TF candidato cercano;
- motivos permutados;
- pares de sitios a distancias aleatorias;
- casos de literatura sin loop físico.

La métrica principal no es “encontré un caso”: es **precisión a k** y **tasa de
falsos positivos** contra estos controles.

## 6. Métricas

- `recall@k`: loops documentados dentro de los top-k candidatos;
- `precision@k`: fracción de candidatos top-k con soporte;
- `AUPRC` si hay positivos/negativos;
- `FPR` en decoys;
- calibración de score (¿un score alto significa más probabilidad?);
- por especie y por familia de TF;
- intervalos de confianza; no solo un número puntual.

No se reporta F1 si no hay un conjunto negativo adecuado.

## 7. Validación prospectiva

La prueba más fuerte no es reencontrar literatura, sino:

1. correr el pipeline en operones sin loop documentado;
2. congelar el ranking;
3. validar después con 3C/4C, ChIP-exo, footprint o reportero.

Eso es lo que convierte una suposición en evidencia.

## 8. Reglas anti-tautología en código

- El runtime no contiene coordenadas, nombres de operón ni IDs de casos de
  literatura.
- El runtime no lee PRODORIC/RegulonDB/PWMs curadas.
- Los tests de descubrimiento no importan el benchmark.
- Un test verifica que el código no contiene las coordenadas conocidas.
- Los parámetros se congelan antes del test; no se ajustan por caso.
- Se reporta el hash de la configuración y de los datos.

## 8.1 Hallazgos de literatura que ajustan el protocolo

- 31 casos, 15 distancias en pb; **5/15 `intermediate`** con 10.5 pb, **7/15
  `same_face`** y **3/15 `opposite_face`**. Entre los 9 `demonstrated` con pb,
  **5/9** son `intermediate`.
- Período variable: 11.1 pb en AraC, ~10.3 pb en GalR. La fase se evalúa con un
  ensamble 10.3–11.1; no se elige el período por caso.
- 19/31 casos son *E. coli*/*S. enterica*/fago λ. Hay 12 no-*E. coli*, pero solo
  **5 con pb**, en su mayoría `inferred`; **0/5 son `intermediate`**. Los 3
  `opposite_face` son no-*E. coli* (AmrZ, Fur, CRP).
- El corpus permite benchmark multi-especie **parcial de motivos/ocupación**
  (proChIPdb, CollecTF, RegPrecise, ChIP-seq D09/D10), pero **no de loops
  físicos con distancia**. No alcanza para validar fase multi-especie.
- Sin ChIP/SELEX/genómica comparada, la especificidad no es identificable;
  el pipeline debe declarar `motif_prior_only` y `specificity_unknown`.
- El proteoma/HTH prioriza familia/longitud, no bases (NagC/Mlc).

## 9. Estado actual

- `dna_loop_discovery` con PRODORIC es un **control positivo**: demuestra que el
  emparejamiento puede funcionar si el PWM es correcto. No es la herramienta
  final.
- `dna_loop_abinitio` existe como **prototipo por especie**: descubre motivos
  de novo, escanea, empareja y rankea; no hay test ciego todavía.
- No hay ningún resultado de generalización todavía.

## 10. Qué haría abandonar el enfoque

- Los motivos de novo no enriquecen loops sobre decoys.
- La precisión a k no supera el azar.
- El proteoma no aporta sobre un baseline sin proteoma.
- La fase no aporta en la ablación.
- El pipeline solo funciona en los casos usados para diseñarlo.

## 11. Próximo paso

Cuando `lit-scout` termine:

1. congelar casos y separar desarrollo/test;
2. implementar `dna_loop_abinitio` sin fuentes curadas;
3. correr el test ciego una vez;
4. reportar resultados, incluidos los negativos.
