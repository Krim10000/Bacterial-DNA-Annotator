# Modelo mecánico de reguladores: estados, energías y transiciones

> **Objetivo:** plantear el problema de forma mecánica, no como una colección
> de anotaciones. Un regulador es un sistema con estados conformacionales,
> un sitio de unión a ADN, un bolsillo de efector y una transición acoplada.
>
> **Regla:** el modelo produce **hipótesis falsables**, no verdades. Cada
> predicción declara método, evidencia y confianza.

---

## 1. Variables de estado

Para un regulador `R`:

```text
c   estado conformacional      apo | holo | hinge_open | hinge_closed
e   efector unido              0 | 1
b   unido al operador          0 | 1
o   operador/región de ADN     secuencia O
p   promotor/contexto          arreglo de sitios
n   oligomerización            monómero | dímero | tetrámero
m   modificaciones             fosforilación, etc.
```

No confundir:

```text
c = conformación
b = ocupación del ADN
activo/inactivo = competencia funcional
```

RegulonDB da `activo/inactivo`; el modelo debe predecir `b` y `c`.

---

## 2. Energía de unión

Para un estado conformacional `c` y efector `e`:

```text
ΔG_bind(c, e, O) =
    ΔG_DNA(c, O)
  + ΔG_effector(c, e)
  + ΔG_coupling(c, e, O)
```

La constante de disociación relativa:

```text
K_d(c, e, O) = exp(ΔG_bind(c, e, O) / RT)
```

La ocupación del operador:

```text
θ(c, e, O) = [R] / (K_d(c, e, O) + [R])
```

No es una afinidad absoluta si no hay referencia; es un **ranking**.

El acoplamiento alostérico:

```text
ΔΔG(O) = ΔG_bind(holo, O) - ΔG_bind(apo, O)
```

Interpretación:

```text
ΔΔG > 0  → el efector debilita la unión al ADN
ΔΔG < 0  → el efector fortalece la unión al ADN
```

El signo fisiológico depende del rol:

```text
represor:  efector que debilita unión → inductor
activador: efector que fortalece unión → coactivador
```

---

## 3. Dos movimientos, no uno

| Movimiento | Variable | Efecto | Método |
|---|---|---|---|
| Bisagra DBD–core | ángulo `φ` | orienta el DBD | ANM sobre oligómero |
| Gating del bolsillo | apertura `ψ` | entrada/salida del efector | MD / co-folding / pocket |

El proyecto ya midió:

- ANM de monómero: falla en LacI.
- ANM de tetrámero: identifica la bisagra.
- El bolsillo no se deforma en el modo bisagra (`z ≈ −0,3`).
- Docking/co-folding: sin señal en los ensayos hechos.

Por eso el modelo debe tener **dos coordenadas**, no una.

---

## 4. Grafo de estados

Nodos:

```text
apo_libre
apo_DNA
holo_libre
holo_DNA
hinge_open
hinge_closed
```

Aristas:

```text
apo_libre   ↔ apo_DNA       (K_d,apo)
apo_libre   ↔ holo_libre    (K_e)
holo_libre  ↔ holo_DNA      (K_d,holo)
apo_DNA     ↔ holo_DNA      (acoplamiento)
hinge_open  ↔ hinge_closed  (modo)
```

La transición funcional es:

```text
apo_libre --efector--> holo_libre --ADN--> holo_DNA
```

o:

```text
holo_DNA --efector--> apo_DNA --ADN libre--> apo_libre
```

El signo depende de qué estado estabiliza el efector.

---

## 5. Algoritmo mecánico

```text
para cada TF:
  1. manifest:
       estructura, oligómero, DBD, bolsillo, pLDDT
  2. estado apo:
       P2Rank/fpocket + pLDDT local
  3. flexibilidad:
       ANM sobre oligómero → modos, bisagra φ
  4. estado holo:
       docking/co-folding del efector → pose, ΔG_proxy
  5. acoplamiento:
       comparar apo vs holo:
         ángulo DBD
         volumen del bolsillo
         contactos DBD–ADN
  6. ADN:
       PWM/operador + plantilla TF–ADN
       → K_d_proxy
  7. transición:
       ΔΔG_proxy = ΔG_holo - ΔG_apo
  8. salida:
       estado, signo, confianza, evidencia, limitación
```

---

## 6. Niveles de evidencia

| Nivel | Qué afirma | Confianza |
|---|---|---|
| `observed_state` | RegulonDB activo/inactivo | alta, solo K-12 |
| `structural_state` | conformero modelado | media/baja |
| `holo_candidate` | efector acoplado | baja |
| `dna_candidate` | modelo TF–ADN | baja/media |
| `delta_g_proxy` | ranking, no kcal/mol | baja |
| `validated_transition` | experimento | alta |

No mezclar niveles.

---

## 7. Qué se puede hacer con CPU

1. Manifest de estructuras.
2. P2Rank/fpocket.
3. ANM sobre oligómero.
4. Docking con Vina (contextual).
5. Ranking de efectores.
6. PWM/operador.
7. Grafo de estados.
8. Comparación apo/holo geométrica.

## Qué necesita GPU

1. Co-folding TF–efector (Boltz/AF3).
2. Co-folding TF–ADN.
3. MD apo/holo.
4. Energías libres.
5. Ensembles.

---

## 8. Validación

Casos:

- 51 TFs K-12 con ambos estados funcionales;
- 4 con bolsillo anotado fuera del DBD;
- 36 represores con efector decisivo;
- gold negativo: TF sin efector, efector barajado, operador barajado.

Métricas:

```text
signo de ΔΔG
top-k del efector
AUC de estado
calibración
cobertura
```

Split por familia/genoma, no por fila.

---

## 9. Salida propuesta

```text
regulator_id
state_id
state_type            # apo | holo | hinge | dna_bound
structure_id
oligomer
pocket_id
effector
dna_motif
delta_g_proxy
delta_delta_g_proxy
method
confidence
evidence
limitations
```

---

## 10. Predicciones falsables

| Predicción | Cómo se falsa |
|---|---|
| El efector ocupa el bolsillo | docking/co-folding + mutagénesis |
| El efector cambia φ | comparar apo/holo |
| El cambio de φ cambia θ | Kd(operador) ± efector |
| El signo es inductor | ensayo de expresión |
| El bolsillo es específico | ligando barajado |

---

## 11. GUI

La vista está en **Sigma**:

- **⚙️ Modelo mecánico**: resumen de 51 TFs, tabla filtrable, descarga y documento.
- **🧬 Modelo 3D**: estructura, DBD resaltado y modelos holo candidatos cuando existen.

El visor 3D no genera estados nuevos: muestra una conformación estática y, para
LacI/PurR, el docking holo disponible. No prueba unión ni cambio de estado.

Glosario del visor:

- **AF apo**: modelo AlphaFold/ESMFold sin ligando; una conformación predicha.
- **Holo candidato**: proteína con ligando colocado por docking; pose candidata,
  no estructura experimental.
- **Resaltar ligando**: botón del visor; pone el ligando en magenta, lo acerca y
  hace semitransparente la proteína. No valida la pose.

## 12. Frase

**El regulador es un sistema de estados acoplados: conformación, efector,
ADN y oligómero. Podemos generar estados con estructura + ANM + docking, pero
lo que producimos son hipótesis mecánicas con confianza, no energías libres
medidas. El modelo sirve si cada predicción se puede falsar.**

---

_Última modificación: 2026-11-26._
