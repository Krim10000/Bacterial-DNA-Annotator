# Embudo de eliminación: descartar lo que NO es antes de pruebas caras

> **Principio:** no docking masivo. Primero filtros físicos/químicos baratos;
> después templates; después docking; al final GPU/experimento.
>
> **Condición:** cada filtro duro debe conservar los positivos conocidos.
> Si pierde un positivo, el filtro está mal.

---

## 1. Espacio inicial

Ejemplo con 35 TFs:

```text
35 TFs × ~10 pockets × ~100 efectores = ~35.000 pares
```

No se puede dockear ni modelar todo.

Objetivo:

```text
35.000 → ~1.000 → ~100 → ~10 → experimento
```

---

## 2. Filtros duros

Solo se descarta si es **físicamente imposible** o **definido como no relevante**.

### F1. Estructura y bolsillo

| Filtro | Criterio |
|---|---|
| Sin estructura | descartar |
| Sin pocket | descartar |
| pLDDT local < 50 | descartar para residuo |
| Pocket < 40 Å³ | no cabe un metabolito |
| Pocket > 2.000 Å³ | cavidad gigante/promiscua |
| Pocket en el DBD | descartar si el efector debe ser alostérico |

### F2. Tamaño y forma

| Filtro | Criterio |
|---|---|
| Volumen ligando > 80 % del pocket | imposible |
| Ligando > 1.500 Da | poco probable para metabolito |
| Forma incompatible | descartar |
| Ligando iónico sin coordinación | descartar |

### F3. Carga y química

| Filtro | Criterio |
|---|---|
| Metal sin His/Cys/Asp/Glu | descartar |
| Ligando +4 en pocket aniónico | descartar |
| Ligando muy hidrofóbico en pocket polar | descartar |
| Sin HBD/HBA compatibles | descartar |

### F4. Contexto

| Filtro | Criterio |
|---|---|
| Efector no producido por el genoma | descartar |
| Efector ubicuo (ATP, NAD, H₂O) | descartar como señal regulatoria |
| Aditivo de cristalización | descartar |
| Efector de otra ruta sin transporte | descartar |

---

## 3. Filtros blandos

No descartan: bajan el ranking.

| Señal | Penalización |
|---|---|
| Sin template holo | media |
| Sin UniProt site | media |
| Baja conservación | alta |
| Pocket lejos del DBD | baja |
| pLDDT local 50–70 | media |
| Familia sin efector conocido | media |
| Solo ion | alta |

---

## 4. Filtros por evidencia

| Evidencia | Peso |
|---|---|
| UniProt binding site | alto |
| Holo PDB del mismo TF | alto |
| Holo PDB de homólogo | medio |
| Template Foldseek | medio |
| P2Rank score | bajo |
| Conservación de residuos | medio |
| Contexto operón/ruta | medio |
| Docking | bajo |

No sumar fuentes correlacionadas.

---

## 5. Negativos

Para calibrar:

- ligando barajado;
- pocket barajado;
- TF de otra familia;
- aditivos (GOL, SO4, PO4, PEG);
- iones ubicuos (Na, K, Cl);
- metabolitos de otra ruta;
- pocket sin ligando;
- estructura de baja confianza.

---

## 6. Control de recall

Antes de eliminar:

```text
positivos conocidos:
  4 sitios UniProt
  2 holo LacI/PurR
  36 represores decisivos
```

Medir:

```text
recall en F1
recall en F2
recall en F3
```

Regla:

- F1 debe conservar **100 %** de positivos;
- F2 ≥95 %;
- F3 ≥90 %.

Si un filtro baja el recall, se relaja.

---

## 7. Salida

```text
candidate_id
tf
pocket_id
ligand
hard_filter        pass | reject
reject_reason
soft_score
evidence
confidence
next_step          template | docking | gpu | experiment
```

---

## 8. Lo que NO hacer

- No descartar por “no hay UniProt site”: ausencia no es evidencia.
- No descartar ligandos novedosos por no estar en la biblioteca.
- No usar docking como filtro inicial.
- No filtrar con el mismo caso que se evalúa.
- No confundir “no calza” con “no es biológico”.

---

## 9. Frase

**El embudo no busca el ligando correcto: elimina lo imposible y baja el costo
de lo siguiente. Cada filtro duro se valida contra los positivos conocidos; si
pierde uno, no es un filtro, es un sesgo.**

---

_Última modificación: 2026-11-26._
