# Mapeo UniProt/PDB de los 10 candidatos
> **Qué se hizo:** features UniProt + sitios de ligandos en templates PDB, alineados a la secuencia del modelo Kaggler y comparados con los residuos del pocket. No asigna función.
## Resultado
| Métrica | Valor |
|---|---:|
| Proteínas revisadas | 10 |
| Filas de mapeo | 54 |
| Features UniProt | 14 |
| Templates PDB | 40 |
| `no_overlap` | 14 |
| `low_alignment` | 40 |
| `overlap` confiable | **0** |

**Ningún candidato tiene solapamiento confiable con feature UniProt ni con sitio de template.** Los 40 templates tienen identidad de secuencia <20 %; no se pueden transferir por número de residuo.

## UniProt
Solo dos proteínas tienen features de unión/sitio en UniProt:
| Accesión | Feature | Identidad target↔UniProt | Solapamiento |
|---|---|---:|---:|
| `O35045` | Binding site 38–38 | 0.257 | 0 |
| `O35045` | Binding site 60–60 | 0.257 | 0 |
| `O35045` | Binding site 90–90 | 0.257 | 0 |
| `O35045` | Binding site 93–93 | 0.257 | 0 |
| `O35045` | Binding site 96–96 | 0.257 | 0 |
| `O35045` | Binding site 104–104 | 0.257 | 0 |
| `O35045` | Binding site 145–145 | 0.257 | 0 |
| `P43169` | Active site 193–193 | 0.047 | 0 |
| `P43169` | Active site 222–222 | 0.047 | 0 |
| `P43169` | Active site 241–241 | 0.047 | 0 |
| `P43169` | Binding site 112–113 | 0.047 | 0 |
| `P43169` | Binding site 191–193 | 0.047 | 0 |
| `P43169` | Binding site 217–217 | 0.047 | 0 |
| `P43169` | Binding site 241–244 | 0.047 | 0 |

- `O35045`: 7 binding sites; identidad 0,257; 0 solapamientos.
- `P43169`: active/binding sites; identidad 0,047; 0 solapamientos.
- Las otras 8 no tienen features de sitio en UniProt (o solo Chain/Zinc finger).

## Templates PDB
Los 40 sitios de template tienen identidad <20 %; se marcaron `low_alignment`. No se debe decir “el pocket une NAD/FMN” a partir de esto.
| Accesión | Templates | Estado |
|---|---:|---|
| `L0T864` | 5 | low_alignment |
| `O05220` | 4 | low_alignment |
| `O34662` | 3 | low_alignment |
| `O35045` | 5 | low_alignment |
| `O51044` | 5 | low_alignment |
| `P43169` | 2 | low_alignment |
| `P9WLC6` | 3 | low_alignment |
| `P9WLN8` | 4 | low_alignment |
| `Q4L3L8` | 5 | low_alignment |
| `Q57584` | 4 | low_alignment |

## Lectura
- `Q4L3L8` NAD, `O05220` FMN, `P43169` NAD, `Q57584` GDP y `O35045` NAI siguen siendo **candidatos por template**, no sitios confirmados.
- `P9WLN8`, `P9WLC6`, `L0T864`, `O34662` y `O51044` son candidatos a sustrato por template; ninguno tiene soporte UniProt.
- La identidad baja indica que la transferencia por secuencia no es válida; hace falta Foldseek/TM-align y SIFTS.
- No hay validación experimental.

## Cómo mejorar
1. Correr Foldseek estructural para cada template, no solo secuencia.
2. Exigir TM-score ≥0,5 y cobertura ≥0,7.
3. Mapear PDB↔UniProt con SIFTS, no por número.
4. Comparar residuos del pocket con el sitio del template.
5. Recién entonces hablar de “soporte estructural”.

## Comando
```bash
python scripts/sigma/114_map_uniprot_pdb.py --no-foldseek
```
Para mapeo estructural completo (lento):
```bash
python scripts/sigma/114_map_uniprot_pdb.py
```

## Frase
**De 54 filas de mapeo, 0 tienen solapamiento confiable: UniProt solo cubre 2 proteínas y los 40 templates tienen identidad <20 %. El mapeo no confirma los ligandos; solo deja la lista de candidatos y el método para verificarlos.**

---

_Última modificación: 2026-11-26._
