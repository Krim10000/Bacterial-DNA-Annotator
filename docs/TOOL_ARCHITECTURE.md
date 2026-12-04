# Arquitectura actual de la herramienta

![Arquitectura](TOOL_ARCHITECTURE.png)

## Flujo

```text
candidato del catálogo
 + proteoma de la especie activa
 + estructura/pocket
 + referencias (MEROPS, Rhea/ChEBI, Pfam, PDB)
        ↓
144 tarjeta de identidad
        ↓
substrate_search (Sustratos candidatos)
        ↓
adaptador según EC/familia
   ├── M16  → PWM P4–P4′  → substrate_scan 141/142
   ├── M13  → PWM P4–P4′  → substrate_scan 141/142
   ├── S1   → PWM P4–P4′  → substrate_scan 141/142
   ├── M20  → C-terminal  → 147
   ├── small_molecule → EC→Rhea→ChEBI → 150
   └── glycan / nucleic_acid / lipid → bloqueado
        ↓
hipótesis + tiers + procedencia
        ↓
result.json + hypotheses.tsv
        ↓
plan experimental E0–E4
```

## Estados

| Adaptador | Estado | Benchmark |
|---|---|---|
| M16 | implementado | `limited` |
| M13 | implementado | `limited` |
| S1 | implementado | `limited` |
| M20 | implementado C-terminal | `limited` |
| small_molecule | implementado | `coverage` |
| glycan | stub | none |
| nucleic_acid | stub | none |
| lipid | stub | none |

- `limited`: benchmark computacional con datos/negativos insuficientes.
- `coverage`: benchmark de cobertura, no accuracy.
- `stub`: interfaz sin modelo.

## Casos

`data/cases/substrate_cases.tsv`:

```text
Q68XF0_p4      M16
M13_O31596_p1  M13
S1_O07937_p1   S1
SMALL_B3DUF9_p1 small molecule
M20_P43941_p1  M20
```

## Sin loop

El benchmark es un **sink lateral**: no realimenta al enrutador. Se usa para
consultar el estado del adaptador, no para cambiar el flujo en tiempo de
ejecución.

## Contrato de salida

Todas las rutas implementadas escriben:

```text
result.json
hypotheses.tsv
```

Las rutas bloqueadas escriben `result.json` con `status=blocked` y
`blocked_reason`.

## Partes que no están en el diagrama

- GUI: filtro por **Alcance** y columna **Modos**.
- Benchmarks: `data/benchmark/substrate_search/`.
- Experimental: `docs/Q68XF0_EXPERIMENTAL_PLAN.md`.
- Mapa de módulos: `docs/MODULE_MAP.md`.

## Regla

> El enrutador no predice cualquier sustrato: elige un adaptador con modelo y
> benchmark. Si no existe, bloquea.

---

_Última modificación: 2026-11-30._
