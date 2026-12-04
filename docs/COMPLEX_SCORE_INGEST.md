# Ingesta de ipTM/PAE (sin GPU)

> **Qué es:** un parser tolerante para outputs de AlphaFold-Multimer, Boltz o
> ColabFold. No modela: deja `complex_scores.tsv` listo para evaluar.

---

## 1. Qué lee

Claves:

- `iptm`, `ipTM`, `iptm_ptm`;
- `ptm`, `pTM`;
- `pae`, `pae_matrix`, `predicted_aligned_error`;
- AlphaFold `iptm+ptm` con un dict `model_1`, `model_2`, …

---

## 2. Uso

```bash
python scripts/sigma/104_ingest_complex_scores.py --input out/
```

Salida:

```text
data/sigma/quaternary/complex_scores.tsv
```

Columnas:

```text
complex_id, file, model, iptm, ptm, mean_pae, n_pae, status
```

---

## 3. Qué funciona

1. No necesita GPU.
2. Tolera formatos AF/Boltz.
3. Calcula PAE medio.
4. Deja trazabilidad archivo/modelo.
5. Se puede correr apenas llegue el output.

---

## 4. Qué no funciona

- No calcula PAE de interfaz (solo media global).
- No identifica residuos de interfaz.
- No distingue cadenas A/B en el PAE.
- No valida que el modelo sea bueno.
- `iptm+ptm` de AlphaFold no separa ipTM de pTM.
- No hay controles negativos.

---

## 5. Próximo paso

1. Ingerir outputs reales.
2. Calcular PAE de interfaz con longitud de cadenas.
3. Comparar controles positivos/negativos.
4. Cruzar con `complex_inputs.tsv`.

---

## 6. Frase

**El ingestor no reemplaza al modelador: deja el sistema listo para que, cuando
llegue el output de GPU, ipTM/PAE entren a la tabla y a la comparación con
controles sin escribir código nuevo.**

---

_Última modificación: 2026-11-26._
