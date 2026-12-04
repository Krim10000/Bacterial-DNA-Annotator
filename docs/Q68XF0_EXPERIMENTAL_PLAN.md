# Plan experimental Q68XF0 / ORF `NC_012440.1_1619`

**Versión:** 2026-11-29.
**Qué es:** un **plan de decisión experimental**, no un protocolo de laboratorio.
No autoriza cultivo ni trabajo con riesgo desconocido.

## 0. Aclaración de identidad

- ORF local: `NC_012440.1__NC_012440.1_1619`, *P. marina* EX-H1.
- Anotación transferida: Q68XF0 / RT0210 de *R. typhi*; identidad 21,4 %,
  cobertura 22,6 %, `identity_class=none`.
- No se puede afirmar que el ORF tenga la función de Q68XF0.
- Evidencia interna: HXXEH (H72-E75-H76), EC 3.4.24.x, LMetalSite Mn/Zn,
  pLDDT alto, HXXEH conservado.
- Hipótesis: **es una peptidasa M16-like activa**, no una proteína con función
  Q68XF0 demostrada.

## 1. Pregunta

> ¿El ORF es una peptidasa M16 activa dependiente de Zn, y qué péptidos corta?

## 2. Etapas

### E0 — Construcción y expresión

- Clonar el ORF con etiqueta (His/GST) y sitio de corte para tag.
- Verificar secuencia y marco.
- Expresar en *E. coli*; solubilidad; purificación.
- Controles: vector vacío, mutante catalítico.

**Go:** proteína soluble/purificable.
**No-go:** insoluble → probar chaperonas, dominio catalítico, sistema de expresión.

### E1 — ¿Es proteasa?

- Sustratos modelo M16: insulina B, amiloide β, péptido fluorescente.
- Condiciones: ± Zn²⁺, ± EDTA/TPEN.
- Mutantes: H72A, E75A, H76A (y E145/E152 si aplica).
- Control positivo: proteasa M16 comercial.
- Control negativo: mutante catalítico.

**Go:** actividad dependiente de Zn y abolida por mutantes.
**No-go:** sin actividad → puede ser pseudoenzima/no proteasa; no seguir con sustratos.

### E2 — Localización

- Fraccionamiento celular + Western.
- Predicción SignalP/DeepLoc/PSORTb.
- Si es secretada: el universo de sustratos cambia (extracelular/hospedador).
- Si es citosólica: péptidos del recambio intracelular.

**Go:** localización compatible con el ensayo.
**No-go:** no se puede interpretar el sustrato sin localización.

### E3 — Peptidómica

- Incubar enzima activa con lisado/peptidoma de *P. marina*.
- Controles: sin enzima, mutante catalítico, inhibidor/EDTA.
- LC-MS/MS; identificar sitios P4–P4′.
- Comparar con el top de `substrate_scan`/141/142.
- Replicados biológicos/técnicos.

**Go:** enriquecimiento de sitios reproducibles vs controles.
**No-go:** sin enriquecimiento → el PWM no captura la especificidad; revisar
exositios/estructura.

### E4 — Validación de candidatos

- Sintetizar péptidos candidatos; ensayo de corte in vitro.
- Cinética básica (kcat/KM) si aplica.
- Comparar mutantes de subsitios.
- Integrar con contexto genómico/operón.

## 3. Árbol de decisión

```text
¿Expresa?
  no → optimizar construcción
  sí → ¿actividad M16?
        no → pseudoenzima / no proteasa; cerrar hipótesis
        sí → ¿dependiente de Zn?
              no → reconsiderar familia
              sí → ¿localización?
                    no → determinar localización
                    sí → peptidómica
                          → candidatos → validación
```

## 4. Controles mínimos

- Sin enzima.
- Enzima muerta (H72A/E75A/H76A).
- ± Zn/EDTA.
- Proteasa M16 conocida.
- Replicados y lotes independientes.
- Seguridad: riesgo/BSL en revisión; no cultivar sin aprobación.

## 5. Criterios de éxito

- Actividad reproducible y dependiente de Zn.
- Pérdida de actividad con mutantes catalíticos.
- Sitios de corte reproducibles en peptidómica.
- Validación in vitro de al menos un péptido candidato.

## 6. Qué no demuestra

- Un péptido candidato no demuestra sustrato fisiológico.
- Un sitio PWM no demuestra corte.
- Un docking no demuestra actividad.
- La anotación remota no demuestra función.

## 7. Relación con el pipeline

```text
candidate_card (144)
  → substrate_scan (141/142)
  → experimental plan (este documento)
  → E0–E4
```

Para varios casos: `data/cases/substrate_cases.tsv` + `145_substrate_cases.py`.

---

_Última modificación: 2026-11-29._
