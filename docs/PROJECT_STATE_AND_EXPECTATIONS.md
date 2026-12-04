# Estado real, objetivo y expectativas

> **Última modificación:** 2026-12-01
> **Documento de referencia para no confundir resultados parciales con cierres.**
> **No es un roadmap comercial; es una auditoría de lo que existe y lo que falla.**

## 1. Objetivo

Construir un sistema que, a partir del ADN y evidencia local, proponga
**posibles lazos de control** en bacterias del catálogo (400+ especies).

La unidad de salida no es un “lazo cerrado”.

Es una **hipótesis de lazo** con:

```text
topología
TF identificado o ausente
rol sospechado (represor/activador/desconocido)
evidencia superpuesta
conflicto
piezas faltantes
```

Resultados válidos incluyen:

```text
represor no encontrado
posible activador
signo desconocido
efector no identificado
lazo incompleto
```

El objetivo no exige validación experimental para publicar una hipótesis.

## 2. Definiciones que deben respetarse

| Término | Significado |
|---|---|
| `candidate` | ciclo o motivo con evidencia suficiente para ser hipótesis |
| `role_suspected` | rol inferido por topología o prior, no demostrado |
| `regulator_missing` | hay motivo/ciclo pero no TF asignado |
| `multi_evidence` | varias capas de evidencia, no cierre |
| `closed_documented` | todas las aristas documentadas/curadas |
| `closed_independent` | TF→operón no documentado; resto de aristas completo |
| `candidate` (loop físico) | geometría compatible; **no** loop demostrado |

Reglas:

```text
candidate ≠ closed
documented ≠ independent
geometry ≠ loop demostrado
motif hit ≠ unión in vivo
```

## 3. Qué funciona hoy

### Red y ciclos

```text
regulatory_network
regulatory_cycles
```

K-12, tras regenerar la red:

```text
217 ciclos
```

B. subtilis:

```text
86 ciclos
```

### Catálogo de hipótesis

```text
tools/regulation/loop_hypothesis_catalog.py
out/loop_hypothesis_catalog/ecoli_k12/hypotheses.tsv
```

K-12:

```text
220 hipótesis
 101 role_suspected
  83 candidate
  17 topology_partial
  16 multi_evidence
   3 regulator_missing
```

LacI aparece:

```text
loop_id: rc:LacI:08e646b50c
tf: LacI
status: role_suspected
role: repressor
dna_loop_status: not_checked
missing: condition_tf;edges;sign
```

### Evidencia estructural

```text
dna_interface_dictionary
```

```text
3.404 PDB con ADN
1.313.403 contactos
7.528 firmas de interfaz
```

Mapeo PDB→TF:

```text
dna_interface_mapping
K-12: 499 filas, 43 TF
B. subtilis: 118 filas, 22 TF
```

### Cierre auditado

```text
closure_audit
```

Solo dos cierres documentados:

```text
K-12 AraC
B. subtilis LexA
```

Y un cierre independiente:

```text
K-12 LexA
motivo CTGTATATACTCACAG
p=0,0078
```

No hay cierre independiente generalizado.

## 4. Qué no funciona

### 4.1 `dna_loop` no demuestra el loop de Lac

```text
O1 localizado
O2 not_located
O3 not_located
loop_demonstrated=no
```

Salida actual:

```text
dna_loop_status=not_checked
```

No se puede calcular un par.

### 4.2 `dna_loop_abinitio` etiqueta demasiados candidatos

El módulo produce pares candidatos a partir de motivos.

Eso **no** es evidencia de un loop.

No debe sumarse como soporte hasta tener:

```text
sitio A
sitio B
distancia
fase
orientación
TF contextual
```

Y aun así sería geometría, no un loop demostrado.

### 4.3 `motif_tf_assignment` tiene cobertura baja

```text
K-12:        2/5 clases
B. subtilis: 1/5 clase
```

La rama de PWM familiar no ganó ninguna asignación real:

```text
K-12: 0
B. subtilis: 0
```

El cuello real es:

```text
motivo de novo → TF concreto
```

### 4.4 La red puede estar desactualizada

K-12 pasó de:

```text
4 ciclos
```

a:

```text
217 ciclos
```

solo después de regenerar:

```text
regulatory_network
regulatory_cycles
```

Usar `out/` viejo produce conclusiones falsas.

### 4.5 `closure_audit` no es la métrica principal

`closed_documented` no satisface el objetivo.

`closed_independent` existe solo para LexA K-12.

No se debe presentar:

```text
1 cierre independiente
```

como si el catálogo estuviera resuelto.

### 4.6 El clasificador de catálogo tiene fuga de etiqueta

```text
catalog_protein_classifier
macro-F1 0,9785
```

Ese número mide **consistencia con las reglas**, no generalización biológica:

```text
tf_candidates y sigma son features y fuente de etiqueta
```

No usar como prueba de que el clasificador “descubre” TF.

### 4.7 El diccionario estructural no da especificidad

```text
dna_interface_dictionary
```

Tiene contactos, no preferencias de secuencia.

No puede decir:

```text
este TF une este operón
```

Solo:

```text
esta interfaz contacta ADN
```

### 4.8 `condition_edges` usa nombres

K-12 `PerR` y `PhoP` pueden entrar por nombre aunque su par canónico sea de
B. subtilis.

El enlace es por nombre de TF, no por ortología.

### 4.9 `ptm_evidence` es prior computacional

No demuestra fosforilación in vivo.

### 4.10 El benchmark 49 es grueso

El comparador puede marcar un ciclo como “detectado” solo por TF, sin exigir
aristas, signo ni efector.

No es F1 biológico.

## 5. Expectativas correctas

No esperar:

```text
un cierre por cada ciclo
un TF correcto por cada motivo
un loop físico por cada par de motivos
que 400 especies den miles de cierres
```

Sí esperar:

```text
candidatos con evidencia
roles sospechados
missing explícito
ranking
revisión manual de los top
```

## 6. Criterios de aceptación

Para K-12:

```text
1. LacI aparece en loop_hypothesis_catalog
2. LacI tiene role=repressor y status=role_suspected
3. dna_loop_status se reporta (aunque sea not_checked)
4. no se llama cierre a LacI
```

Para una especie nueva:

```text
1. corre el pipeline
2. produce hipótesis o insufficient
3. reporta missing
4. no inventa TF/efector/signo
```

Para el catálogo:

```text
ranking de hipótesis
no solo conteo de cierres
```

## 7. Reproducir K-12

```bash
# 1. red y ciclos
python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext
for mid in ("regulatory_network", "regulatory_cycles"):
    m = get(mid)
    print(mid, m.run(RunContext(Path("data"), Path("out"), m.config({})), "ecoli_k12").ok)
PY

# 2. catálogo de hipótesis
python tools/regulation/loop_hypothesis_catalog.py \
  --genome ecoli_k12 --include-motif-gaps --write

# 3. loop físico (caso O1)
python - <<'PY'
from pathlib import Path
from modules import get
from modules.base import RunContext
m = get("dna_loop")
print(m.run(RunContext(Path("data"), Path("out"), m.config({})), "ecoli_k12").ok)
PY
```

Salidas:

```text
out/loop_hypothesis_catalog/ecoli_k12/hypotheses.tsv
out/loop_hypothesis_catalog/ecoli_k12/summary.json
out/dna_loop/ecoli_k12/loop_evidence.tsv
```

## 8. Lo que no se debe volver a hacer

```text
1. decir “5/27 recuperados” cuando son ciclos topológicos
2. llamar cierre a un documentado
3. decir que LexA cierra todo el catálogo
4. escalar a 400 sin medir rendimiento
5. sumar candidates de loop físico como prueba
6. añadir módulos como sustituto de resultados
7. usar out/ viejo sin regenerar
8. ocultar missing o conflicto
```

## 9. Estado de módulos

Verificación local:

```text
90 módulos
89 filas de benchmark
0 problemas de créditos
```

Pero el número de módulos no es una métrica de éxito.


## 11. Cronología de decisiones que causaron confusión

```text
1. Se usó “detectado” como sinónimo de “recuperado”.
   Error: un ciclo topológico no es un cierre.

2. Se creó closed_documented/closed_independent.
   Error: se presentaron dos documentados como si fueran el objetivo.

3. Se pasó a consenso vectorial.
   Acierto: permite conflicto y roles sospechados.

4. Se propuso escalar a 10/400.
   Error: sin medir rendimiento; se canceló.

5. Se creó loop_hypothesis_catalog.
   Acierto: partial y missing son resultados válidos.

6. Se integró dna_loop.
   Acierto: evidencia adicional.
   Límite: O1 solo; candidate no es loop demostrado.
```

## 12. Inventario mínimo de datos

```text
data/regulation/<genoma>/           442 genomas
data/tf_candidates/<genoma>/        407 genomas
data/sigma/<genoma>/                442 genomas
data/structures/pdb_contacts/      23 complejos ADN
data/structures/pdb_contacts_expanded/ 3.404 PDB
out/dna_interface_dictionary_expanded/ 1,3M contactos
out/regulatory_network/ecoli_k12/   15.099 aristas
out/regulatory_cycles/ecoli_k12/    217 ciclos
```

## 13. Tests de aceptación K-12

```text
1. LacI aparece en hypotheses.tsv
2. LacI.status = role_suspected
3. LacI.role = repressor
4. LacI.dna_loop_status se reporta
5. LacI no se marca como closed
6. El summary no oculta missing
```

Resultado actual:

```text
LacI presente
role=repressor
status=role_suspected
dna_loop_status=not_checked
no closed
```

## 14. Riesgos que no se deben ocultar

```text
out/ viejo
label leakage del clasificador
candidate de loop físico tratado como prueba
condition_edges por nombre
motif→TF incompleto
signos unknown
falsos positivos del benchmark 49
```

## 15. Qué más falta (y qué no)

No falta:

```text
más módulos
más PDB
más clasificadores
más documentación
```

Falta:

```text
motivo de novo → TF concreto
```

Ese es el único cuello que cambia el rendimiento de los lazos.


## 16. Información documentada de proteínas

No todo debe salir de motivos de novo.

Las proteínas existentes ya tienen información documentada:

```text
rol: activador / represor / dual
familia DBD
dominio
efector
condición
PWM/sitios conocidos
estructura
ortólogo
```

Esa información se usa como **canal de evidencia**:

```text
functional_prior
effector_consensus
motif_tf_assignment
dna_interface_mapping
```

No es gold y no convierte un lazo en cierre, pero sí permite:

```text
role_supported_by_annotation
effector_supported_by_annotation
motif transferido por ortólogo
```

### Regla

```text
documentado = evidencia válida
documentado ≠ independiente
documentado ≠ cierre
```

Para una especie nueva:

```text
proteína documentada
→ ortólogo en el genoma
→ transferir rol/efector/PWM
→ marcar como transferido
```

No se debe descartar un TF documentado solo porque no tenga motivo de novo.

`loop_hypothesis_catalog` ya publica:

```text
annotation_role
annotation_effector
annotation_source
```

Ejemplo LacI:

```text
role=repressor
annotation_role=repressor
annotation_effector=lactose
annotation_source=functional_prior
```

## 17. Experimento de transferencia

Ver [`ANNOTATION_TRANSFER_EXPERIMENT.md`](ANNOTATION_TRANSFER_EXPERIMENT.md):

```text
53 anotaciones transferidas
3 ortología 1:1
50 familia/DBD (solo rol)
sin prior local: 0 role_suspected
con prior local: 20 role_suspected
```

## 18. Hipótesis fuerte vs cierre

`strong_suspicion` es un resultado válido:

```text
LacI + alolactosa + lacZ + operón lac
→ strong_suspicion
```

No es `closed`.

El catálogo K-12 tiene:

```text
3 strong_suspicion (2 TFs únicos: LacI, TrpR)
```

## 10. Resumen

```text
La idea: hipótesis de lazos con evidencia superpuesta.
El resultado válido: candidate, role_suspected, regulator_missing, missing.
El resultado no válido: llamar cierre a todo.
El cuello actual: motivo → TF concreto.
El siguiente trabajo: mejorar esa asignación, no añadir módulos.
```
