# Ejemplo `lacZYA`

Corrida de `dna_loop_abinitio` sobre K-12 con 500 operones y filtro
`--operon lacZYA`.

`loop_candidates_by_operon.tsv` muestra la mejor candidato del operón:

- par de 449 pb, `intermediate`;
- TF contextual `lacI` (`neighbor`, 123 pb);
- `tier=A_tf_context`.

Las distancias documentadas son 401 pb (O1–O2) y 92 pb (O1–O3). Los sitios del
PWM no son los operadores exactos: están desplazados. **Esto no es una
validación**; es una señal de que la tabla por operón rescata un caso que el
top global tapa.

`summary.json` conserva los conteos de la corrida completa (500 operones,
100 pares globales, 347 operones con al menos un par).

---

_Última modificación: 2026-11-30._
