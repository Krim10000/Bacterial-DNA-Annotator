# Efectores TF curados de PRODORIC

> **Última modificación:** 2026-11-28
> **Qué es:** tabla curada de moduladores TF descargada de la API de PRODORIC.
> **No es:** gold de brechas ni prueba de un lazo en un genoma.

## 1. Fuente

[PRODORIC](https://www.prodoric.de/) · [API](https://www.prodoric.de/api/)

La API devuelve matrices TF con:

```text
bindingsites[]
effectors[] → metabolite | condition | protein
regulation  → activated | repressed
```

## 2. Tabla curada

Script:

```bash
python scripts/validation/120_curate_prodoric_effectors.py
```

Salida:

```text
data/metabolism/effectors_prodoric.tsv
```

Resultado:

```text
409 matrices
208 efectores
 28 organismos
174 metabolito
 20 condición
 14 proteína
143 activados
 65 reprimidos
```

Cobertura principal:

```text
E. coli          67
B. subtilis      33
P. aeruginosa    26
C. glutamicum     7
T. maritima       7
M. tuberculosis   6
```

## 3. Uso

- enriquecer el contexto de TF fuera de K-12;
- proponer efector candidato para un TF;
- nunca convertir “efector en PRODORIC” en “lazo confirmado”.

## 4. Licencia

PRODORIC es **CC BY-NC 4.0**: uso académico, no comercial. No se redistribuye
la base completa; la tabla se regenera desde la API.

## 5. Límite

- No todos los TF tienen efector: el paper reporta ~29,7 % de genes regulados.
- Algunos “efectores” son condiciones (“Hypoxia”, “Oxygen”), no metabolitos.
- La tabla no prueba que el TF regule un operón concreto en otro genoma.

## 6. Créditos

PRODORIC ya está en [`CREDITOS.md`](../CREDITOS.md) y
[`provenance/sources.tsv`](../provenance/sources.tsv).
