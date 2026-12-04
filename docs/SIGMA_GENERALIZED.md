# Sigma generalizado: promotor-primero + TF-primero

> **Última modificación:** 2026-11-29
> **Estado:** diseño; no reemplaza el módulo `sigma` actual.
> **Objetivo:** descubrir promotores y sigma no descritos con regularidades
> estadísticas, sin inventar nombres ni funciones.

## 1. Qué falta hoy

El módulo `sigma` actual:

```text
PWM de K-12 / DBTBS
→ ventana de 180 nt
→ mejor -35/-10 o -24/-12
→ z/p contra ventanas aleatorias
→ asignación conocida
```

Límites:

- solo seis sigma tienen PWM;
- no hay descubrimiento de motivos de novo;
- no hay TSS medido;
- no hay FDR;
- no hay TFBS;
- no hay convergencia promotor × TF;
- no hay validación cruzada entre especies;
- no hay etiqueta para “sigma desconocido”.

## 2. Arquitectura propuesta

Módulo nuevo, separado:

```text
modules/sigma_general/
  module.py
  promoter_first.py
  tf_first.py
  convergence.py
  schema.py
  README.md
```

Salidas:

```text
out/sigma_general/<genoma>/
  promoter_candidates.tsv
  tfbs_candidates.tsv
  convergence.tsv
  case_taxonomy.tsv
  run.json
```

No modifica `modules/sigma/` ni sus salidas.

## 3. Rama A: promotor primero

Objetivo:

```text
¿dónde hay un promotor?
¿qué sigma conocido o desconocido lo explica?
```

Pasos:

1. ventanas aguas arriba:
   - 300–500 nt;
   - primer gen del operón;
   - hebra correcta;
   - regiones intergénicas cuando existan.
2. fondo:
   - ventanas shuffladas con la misma composición;
   - regiones codificantes;
   - GC-matched.
3. descubrimiento de motivos:
   - MEME/STREME/TREEMM o implementación equivalente;
   - múltiples semillas;
   - motivos de 2 cajas (-35/-10) o 1 caja;
   - espaciador y arquitectura.
4. comparación:
   - Tomtom contra PWMs de sigma conocidas;
   - similitud por informaciónPosición;
   - motivo sin PWM conocido → `sigma_like_novel`, nunca nombre inventado.
5. estadística:
   - p-valor empírico;
   - FDR por número de motivos y ventanas;
   - replicación en ≥N operones;
   - estabilidad por bootstrap;
   - control negativo: genes sin promotor esperado / regiones codificantes.
6. asignación:
   - `known_sigma` si coincide con PWM;
   - `novel_sigma_like` si hay regularidad fuerte sin nombre;
   - `basal_or_unknown` si no hay motivo;
   - `weak` si hay señal parcial.

## 4. Rama B: TF primero

Objetivo:

```text
¿qué TF existen?
¿dónde está su sitio?
```

Pasos:

1. inventario de TF:
   - HMM de dominio;
   - DIAMOND/Swiss-Prot;
   - `tf_candidates`;
   - PRODORIC/RegulonDB cuando exista.
2. PWM del TF:
   - modelo curado;
   - ortólogo;
   - motivo descubierto de novo con soporte.
3. escaneo:
   - FIMO o equivalente;
   - regiones intergénicas;
   - FDR;
   - distancia al inicio del operón/TSS.
4. salida:
   - TF, sitio, hebra, posición, p-valor, FDR, PWM fuente.

Si no hay PWM, la rama B **no inventa** el sitio; queda `no_pwm`.

## 5. Convergencia

Definición operativa:

```text
TFBS con FDR < 0.05
a <= 200 pb del TSS/promotor candidato
misma orientación
y promotor con soporte >= medium
```

Categorías:

| Caso | Promotor | TFBS | Interpretación |
|---|---|---|---|
| A | fuerte | sí | alta confianza; promotor + TF |
| B | fuerte | no | basal o TF desconocido |
| C | débil | sí | posible promotor divergente |
| D | débil | no | sin evidencia suficiente |
| E | no | sí | TFBS huérfano; no se fuerza promotor |

La convergencia **no demuestra** unión ni función: prioriza revisión.

## 6. Iteración

```text
R1: rama A y B independientes
R2: intersección y taxonomía de casos
R3: refinamiento solo en conjunto de entrenamiento
R4: expansión comparativa a especies relacionadas
```

Reglas:

- no re-entrenar y evaluar con el mismo conjunto;
- holdout por especie;
- bootstrap;
- shuffle;
- corregir por múltiples pruebas;
- no convertir un motivo en sigma nombrado sin homología/dominio.

## 7. Herramientas

Estado actual:

```text
TREEMM       no instalado
bTSSfinder   no instalado
FIMO/MEME    no instalado
HOMER        no instalado
```

Alternativas:

- instalar MEME Suite (FIMO/STREME) y TREEMM/bTSSfinder si licencia lo permite;
- o implementar escaneo PWM/FDR y descubrimiento de k-mers con NumPy;
- no presentar una implementación propia como equivalente a MEME sin validación.

## 8. Benchmarks

- K-12: RegulonDB TSS/promotores; comparar top-1/top-3.
- B. subtilis: DBTBS.
- P. aeruginosa: conjunto piloto.
- Novel sigma: simulación con motivos sintéticos; no gold real.
- Negativos: regiones codificantes, shuffles, genes sin promotor.
- Métricas: recall de motivos conocidos, FDR, estabilidad, convergencia.

## 9. Regla

```text
Un motivo estadístico no es un sigma.
Una convergencia no es una unión.
Un promotor candidato no es un TSS medido.
Un TFBS huérfano no se rellena con un promotor inventado.
```

## 10. Próximo paso

1. Implementar el esqueleto de `sigma_general`.
2. Adaptar el escaneo PWM/FDR.
3. Añadir descubrimiento de motivos.
4. Ejecutar K-12/B. subtilis como control.
5. Ejecutar una especie sin PWM propio y reportar `novel_sigma_like`.
