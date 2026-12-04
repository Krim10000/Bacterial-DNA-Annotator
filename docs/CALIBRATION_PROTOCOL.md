# Protocolo de calibración

> Pre-registrado antes de ver las métricas finales de v4.
> No se cambia después de ver el resultado.

## Datos

```text
v4: 100 enzimas + 100 no enzimas
fuente: PDB | AFDB | AF2LOCAL
bins: 150-199 ... 900+
```

## Separación

- Evaluación por fuente y bin.
- No se reporta solo el global.
- No se mezcla PDB y AFDB sin declararlo.
- Para un modelo entrenado: split por genoma/familia, nunca aleatorio.

## Predictores

```text
F1 Foldseek
F2 EnzyMM
F3 P2Rank
≥2 de 3
```

## Reglas

1. F1 no se usa solo.
2. F2 solo como evidencia positiva; `no_template` es `no_data`.
3. F3 no se usa como enzima fuera de la rama enzima.
4. No se busca un umbral global de F3.
5. No se calibra con 10 casos.
6. No se usan etiquetas dudosas.
7. No se usa el gold de sigma como feature.

## Métricas

- precision, recall, F1;
- matriz TP/FP/TN/FN;
- por fuente y bin;
- intervalos de confianza cuando n lo permita.

## Decisión

### Si F3 sigue con TN≈0

- no usar F3 como filtro enzimático;
- mantenerlo como detector de cavidades;
- pasar a tipo de cavidad.

### Si F2 mantiene precision alta

- usarlo como evidencia positiva;
- no como exclusión.

### Si F1 marca todo AFDB

- no usarlo como filtro;
- solo como homología estructural.

## Calibración por rama

```text
enzima: F2 + F3 tipado + F4/F5
sigma/regulador: HTH + ADN + contexto
transportador: TM + Foldseek + cavidad
ribosomal/estructural: homología + contexto
```

## Estado

- v4 F3 en curso.
- No hay calibración final.
- Este protocolo evita ajustar umbrales post hoc.

---

_Última modificación: 2026-11-26._
