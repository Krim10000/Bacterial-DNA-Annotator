# Mientras Kaggler termina: qué avanzar

> **Aclaración:** “solo 14 ligandos/pockets y 0 sitios UniProt” no es un fallo
> de Kaggler. Es el estado de **cobertura de features** sobre lo ya plegado.
> Kaggler sigue en bloques; otra instancia revisará estructuras cuaternarias.

---

## 1. Qué significa “no funciona”

| Frase | Significado correcto |
|---|---|
| “14 ligandos/pockets” | AlphaFill/P2Rank solo se corrieron sobre un subconjunto |
| “0 sitios UniProt” | `uniprot_sites.json` cubre 35 TF, no blancos desconocidos |
| “pLDDT no prueba residuo catalítico” | calidad de modelo ≠ anotación funcional |
| “no hay mapeo a ruta/lazo” | falta conectar estructura con CASE |
| “no hay validación experimental” | no hay gold negativo/lab |

No es que el pipeline esté mal: es que **todavía no se corrió la extracción de
features sobre los 1.713**.

---

## 2. Lo que se puede hacer ya, sin esperar

### A. Features sobre tier A/B

- 616 tier A + 597 tier B = **1.213 estructuras**.
- Correr AlphaFill/P2Rank sobre tier A.
- Mapear PDB templates (Foldseek) y ligandos.
- Extraer features UniProt cuando existan; si no, `not_available`.

Salida: `structure_features.tsv` enriquecido, no solo 14.

### B. Cola de complejos cuaternarios

Preparar el manifiesto para cuando llegue la revisión:

```text
complejo_id, partner_a, partner_b, genoma, estructura_a, estructura_b,
tipo (anti-sigma/sensor/chaperona), prioridad, evidencia, estado
```

Usar:

- `partners_all.tsv` (9.328 pares);
- `structure_features.tsv` (tier A/B);
- `site_cases.tsv` (contexto);
- `pathway_loops.json` (ruta).

### C. Controles positivos

Antes de mirar lo nuevo, validar el pipeline de complejos con:

- FliA–FlgM;
- RpoE–RseA/RseB;
- SigF–SpoIIAB/SpoIIAA.

Si el pipeline no recupera esos, no está listo para lo desconocido.

### D. Capas que no dependen de estructura

- `pathway_state`: 4 rutas piloto → 20–30.
- `site_cases`: 5.785 sitios.
- `regulondb_cases`: 4.098.
- `partners_all`: 9.328.
- Gold negativo / expresión pública.
- Benchmark de lazos.

---

## 3. Plan de una semana

| Día | Trabajo | Salida |
|---|---|---|
| 1 | Enriquecer tier A/B con AlphaFill/P2Rank/PDB templates | `structure_features.tsv` |
| 2 | Mapear UniProt features y ligandos; marcar `not_available` | `protein_features.tsv` |
| 3 | Construir cola de complejos y controles positivos | `quaternary_queue.tsv` |
| 4 | Integrar estructuras a `pathway_loops`/`site_cases` | `structure_loop_links.tsv` |
| 5 | Medir cobertura y precisión de controles | `quaternary_benchmark.md` |
| 6 | Ingestar nuevos bloques Kaggler | catálogo actualizado |
| 7 | Revisar conflictos y documentar | `WAITING_KAGGLER_STATUS.md` |

---

## 4. Qué NO hacer mientras tanto

- No esperar a que Kaggler termine para todo.
- No decir “peroxidasa” por un pocket.
- No usar tier C para residuos catalíticos.
- No correr docking ciego como si fuera función.
- No llenar `uniprot_sites` con homología sin marcar `transferred`.

---

## 5. Criterio de avance

- Features sobre ≥1.213 estructuras (A/B).
- Cola de complejos con controles positivos.
- Al menos 3 controles recuperados.
- Mapeo estructura→ruta/CASE para 5 rutas.
- Cobertura de features reportada, no asumida.

---

## 6. Frase

**Kaggler no está fallando: está en construcción. Mientras termina, se avanza en
lo que no depende del último bloque: enriquecer A/B, preparar la cola de
complejos, validar controles positivos y conectar estructura con rutas/CASE. El
último bloque de Kaggler no debe ser el cuello de todo el pipeline.**

---

_Última modificación: 2026-11-26._
