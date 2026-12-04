# Cobertura de operones

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿todos los genomas tienen `operon_genes.tsv`?
> **Respuesta:** ahora **442/442**. Antes faltaban 39 genomas de referencia.

## 1. Estado

```text
genomas con genes.tsv       442
genomas con operon_genes.tsv 442
filas operón-gen            1.490.061
operones únicos               878.146
```

Los 39 que faltaban eran referencias con `strand` en formato `+/-`, que
`load_genes_tsv` no aceptaba. Se corrigió el parser para admitir:

```text
+  / 1   →  1
-  / -1  → -1
```

y se generaron con:

```bash
for g in $(cat missing.txt); do
  python scripts/regulation/11_predict_operons.py --genome "$g"
done
```

## 2. Cobertura por genoma

- K-12: operones de reglas del proyecto.
- *B. subtilis*: BSGatlas/DBTBS (4.349 filas).
- *P. aeruginosa*: `11_predict_operons.py` (2.572 unidades).
- 439 genomas restantes: `11_predict_operons.py`.

## 3. Límite

Un operón es una **hipótesis por reglas** (distancia, hebra, sintenía,
contexto), no una prueba de cotranscripción. `operon_genes.tsv` no convierte un
TF en confirmado ni un complejo en real.

## 4. Uso

- `tf_candidates`: `operon_products`, `operon_components`,
  `operon_dominant`.
- `complexes`: vecindad y firmas de operón.
- `control_graph`: TF → sigma → operón.

## 5. Reproducir

```bash
python scripts/regulation/11_predict_operons.py --genome <genoma>
```
