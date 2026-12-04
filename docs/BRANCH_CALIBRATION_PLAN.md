# Calibración por rama

> No calibrar hasta que cada rama tenga etiquetas y estructura comparables.

## Rama enzima

Entrada:

```text
F2 EnzyMM
F3 P2Rank
F4 AlphaFill
F5 sitio activo
M-CSA
```

Etiquetas:

```text
enzima curada
no enzima curada
sitio catalítico M-CSA
```

Estado:

- F2/F3 medidos en v4.
- F3 no separa AF2.
- F2 preciso pero incompleto.
- F4/F5 sin datos.

Calibración:

- no global;
- por fuente;
- F2 como evidencia positiva;
- F3 como cavidad, no enzima.

## Rama sigma/regulador

Entrada:

```text
HTH/Pfam
contexto
ADN
pocket de unión
```

Etiquetas:

```text
sigma real
regulador no sigma
no regulador
```

Estado:

- router implementado;
- sin calibración;
- sin pockets de represores;
- no usar el gold de sigma.

## Rama transportador

Entrada:

```text
TM
Foldseek
cavidad
```

Etiquetas:

```text
transportador curado
no transportador
```

Estado:

- 51 negativos de transporte en v4;
- no hay positivos de transporte;
- no evaluable.

## Rama ribosomal/estructural

Entrada:

```text
homología
contexto
```

Estado:

- 3 ribosomales y 4 estructurales en v4;
- insuficiente para calibrar.

## Regla

```text
No calibrar una rama con <30 positivos y <30 negativos.
No mezclar fuentes.
No usar pocket como prueba de función.
No usar F1/F3 como señales independientes.
```

## Próximo

1. Completar AF2 features.
2. Añadir etiquetas ADN/efector.
3. Ampliar PDB-only.
4. Recalibrar por rama.

---

_Última modificación: 2026-11-27._
