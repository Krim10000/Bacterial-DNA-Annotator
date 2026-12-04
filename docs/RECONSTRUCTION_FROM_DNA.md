# Reconstrucción desde ADN: rutas, regulación y cierres

> **Última modificación:** 2026-11-29
> **Objetivo:** desde el ADN, reconstruir rutas metabólicas completas y su
> regulación, incluyendo lo que falta.
> **Regla:** una hipótesis de cierre no es un cierre.

## 1. GO no es el eje

GO es útil, pero:

- cubre pocos genes;
- cubre pocas rutas;
- cubre pocas especies;
- una GO transferida es una hipótesis, no una reacción;
- GO no dice sustrato, producto, dirección ni estequiometría.

Por eso:

```text
GO        → pista funcional
EC/Rhea   → reacción candidata
operón    → contexto de co-expresión
estructura→ compatibilidad geométrica
regulón   → control
fenotipo  → validación
```

GO **no** debe ser el criterio principal para cerrar una ruta.

## 2. Genes intermedios del operón

Si un gen intermedio de un operón no tiene función conocida, se puede usar el
contexto del operón como **hipótesis**:

```text
gen intermedio + operón de función X
→ posible función X
→ bajo sospecha
```

Pero:

- un operón no garantiza función;
- puede haber genes accesorios, móviles o regulatorios;
- puede haber función divergente;
- la hipótesis debe marcarse `suspected`/`weak`.

No se convierte en `curated`.

## 3. Flujo de reconstrucción

```text
ADN
→ anotación de genes/proteínas
→ función por múltiples puntos:
   dominio + EC/Rhea + homología + estructura + operón + GO + regulón
→ plantilla de ruta curada
→ comparación paso a paso
→ detección de faltantes:
   enzima ausente
   transportador ausente
   regulador ausente
   proteína de función desconocida
→ hipótesis de cierre
→ validación experimental
```

## 4. Reglas de conservación

La bacteria no puede inventar materia ni energía.

Toda hipótesis debe respetar:

```text
balance de masa
balance de carga
estequiometría
cofactores
energía/redox
dirección termodinámica
transporte/salvage
```

Un paso no puede “aparecer” porque la ruta lo necesite.

Alternativas válidas:

```text
enzima homóloga no detectada
transportador
salvage
ruta alternativa
enzima multifuncional
dependencia de la comunidad (Black Queen)
gen no anotado / proteína desconocida
```

Ninguna es cierre automático.

## 5. Qué hace el pipeline hoy

| Capa | Aporta | Límite |
|---|---|---|
| `go_orthology` | GO directa/transferida con ISS/IEA | no reacción |
| `curated_pathways` | pasos P1/P2/P3 por especie | no estequiometría |
| `metabolism` | Rhea/Swiss-Prot y brechas | no ruta curada por especie |
| `gap_context` | gen diana + operón + complejo + paso curado | no cierra |
| `evidence` | homología + dominio | no actividad |
| `control_loops` | TF/sigma/efector | no regulación universal |
| `autopoiesis` | prioridad por capa | no cierre |
| `ghost` | ORFs no anotados | no función |

## 6. Faltantes para reconstrucción real

1. **Validación de masa y carga** por reacción Rhea.
2. **Transporte/salvage** como hipótesis explícita.
3. **Reguladores faltantes**: no solo TF conocidos; también sigma, sRNA,
   riboswitch y regulación por metabolito.
4. **Proteínas de función desconocida**: priorizarlas por contexto de operón,
   dominio, estructura y conservación.
5. **Rutas alternativas**, no una única ruta de referencia.
6. **Separar** `no_homolog` de `no_existe`.
7. **No usar GO** como prueba de reacción.
8. **No usar `complete`** como función demostrada.

## 7. Regla final

```text
La ruta se reconstruye, no se copia.
El faltante se explica, no se rellena.
La materia se conserva.
La regulación se infiere con evidencia, no por vecindad.
GO ayuda, pero no decide.
```
