# Primer cruce de evidencia: qué funcionó y qué no

> **Pregunta:** ¿alcanza con sumar PWM + sigma + función para priorizar TF→operón?
>
> **Respuesta:** **no**. El primer cruce naive **empeora** el ranking del scan.
> Sirve para etiquetar evidencia, no para reemplazar el ranking PWM.

---

## 1. Entradas

| Capa | Fuente | Cobertura |
|---|---|---|
| PWM de TF | `data/sigma/tf_scan/tf_sites.tsv` | 208.608 pares |
| Sigma en la diana | `sigma_regulon.tsv` | 2.544 operones |
| CASES curados | `regulondb_cases.tsv` | 4.098 |
| Pares curados con PWM | intersección | **2.852** |
| Función/pathway | `target_functions`/`pathway_context` | parcial |

---

## 2. Score probado

```text
cross_score = 0.60×pct + 0.25×sigmoid(z) + 0.10×sigma + 0.05×función
```

La etiqueta curada **no** se usó como feature; solo para evaluar.

---

## 3. Resultado

| Tarea | Scan PWM | Cruce | Δ |
|---|---:|---:|---:|
| top-1 operón por TF | **0,671** | 0,329 | **−0,342** |
| top-3 operones por TF | **0,528** | 0,268 | **−0,260** |
| top-1 TF por operón | **0,226** | 0,117 | −0,109 |
| top-3 TF por operón | **0,116** | 0,063 | −0,053 |

**El cruce naive empeora**. La razón: sigma y función son señales débiles y ubicuas; al darles 20 % del peso, desplazan el PWM, que es la única señal específica de unión.

### Tiers de evidencia

| Tier | n | Precisión curada |
|---|---:|---:|
| A: pct≥0,95 + sigma≥0,7 + función | 6.177 | 0,032 |
| B: pct≥0,95 + sigma>0 | 31.156 | 0,032 |
| C: pct≥0,95 | 42.931 | 0,033 |
| D: pct<0,95 | 165.677 | 0,009 |

Los tiers A/B/C son casi idénticos. **Sigma/función no separan** en esta formulación.

---

## 4. Lectura

- El PWM es la señal fuerte; sigma/función no deben competir con él.
- El cruce debe ser **restrictivo**, no un promedio:
  - usar PWM para ranked list;
  - usar sigma/función como **filtro/contexto**, no como suma;
  - usar curado como **ancla**, no como feature.
- Sin expresión/condición, no hay señal independiente para desempatar.

---

## 5. Qué sí se puede hacer

1. **Ranking primario:** PWM top-1/top-3 por TF (P 0,671/0,528).
2. **Etiquetado:** agregar `sigma`, `función`, `familia`, `curado` como columnas de evidencia.
3. **Anclas curadas:** usar 2.852 pares curados para calibrar umbrales y familias.
4. **Filtro contextual:** requerir coherencia de producto/ruta **después** del top-k, sin rerank global.
5. **Validar** el filtro contra un held-out de RegulonDB/DBTBS.

---

## 6. Qué falta para un cruce real

| Falta | Por qué |
|---|---|
| Expresión/perturbación | señal independiente de condición |
| Posición del sitio en la diana | clase I/II vs estérico |
| TF→gen sigma | ciclos/feedback |
| Familia/efector asignado a los 82 TF | prior específico, no ubicuo |
| Gold negativo | medir falsos positivos |
| Estructura por TF | interfaz/bolsillo, no afinidad |

---

## 7. Frase

**El primer cruce confirma que sumar capas no es suficiente: el PWM manda y sigma/función, solos, no separan. El cruce correcto es restrictivo y contextual —PWM primero, evidencia después—, no un promedio ponderado.**

---

_Última modificación: 2026-11-26._
