# Validación del filtro contra anotaciones publicadas

> **Pregunta:** ¿podemos probar el embudo de descarte contra casos ya
> publicados?
>
> **Respuesta:** sí, como **estudio retrospectivo de casos**, no como accuracy
> con n pequeño. La etiqueta publicada no puede usarse como feature.

---

## 1. Casos positivos disponibles

| TF | Efector | Fuente | Estado local |
|---|---|---|---|
| LacI | IPTG/alolactosa | 1LBH / RegulonDB | holo local |
| PurR | hipoxantina | 1PNR / RegulonDB | holo local |
| TreR | trehalosa-6-P | UniProt/RegulonDB | sitio UniProt |
| BirA | biotina | UniProt/RegulonDB | sitio UniProt |
| NemR | metilglioxal | RegulonDB | sitio UniProt |
| CueR | Cu⁺ | RegulonDB | sin holo local |
| MarR | salicilato | RegulonDB | sin holo local |
| ArsR | arsenito | RegulonDB | sin holo local |

Positivos fuertes: **4 sitios UniProt + 2 holo**.
Casos decisivos: **36 represores** con efector en una conformación.

---

## 2. Negativos

- pocket del mismo TF que no toca el ligando;
- pocket de otro TF;
- ligando de otra familia;
- ligando barajado;
- aditivos (GOL, SO4, PO4, PEG);
- iones ubicuos (Na, K, Cl);
- estructura de baja confianza.

---

## 3. Regla anti-leakage

Si el filtro usa:

```text
UniProt binding site
PDB holo
template con ligando
```

entonces ese caso **no** puede ser positivo de test.

Separar:

```text
features: estructura, pocket, secuencia, conservación
labels: publicación, UniProt, PDB
```

---

## 4. Protocolo

```text
para cada caso publicado:
  1. construir pocket set (P2Rank/fpocket)
  2. calcular descriptores
  3. aplicar filtros duros
  4. rankear ligandos
  5. medir si el positivo sobrevive
  6. medir rank del positivo
  7. comparar contra negativos
```

Métricas:

```text
recall@1
recall@5
MRR
false positives en decoys
```

No reportar “accuracy” con 4–8 casos.

---

## 5. Resultado del pilot

Se resolvió el mapeo por **distancia ligando–proteína**, no por ID de cadena,
y se corrió P2Rank sobre los receptores holo.

| Caso | Sitio real | Pockets | Mejor rank | Mejor overlap | Top-1 overlap | Estado |
|---|---:|---:|---:|---:|---:|---|
| LacI/IPTG | 19 residuos | 26 | **4** | **17/19** | 0 | recuperado en top-4 |
| PurR/hipoxantina | 11 residuos | 9 | **1** | **8/11** | 8 | recuperado en top-1 |

Lectura:

- PurR: el pocket correcto es el top-1.
- LacI: el pocket correcto **no es top-1**, pero aparece en rank 4 con 17/19 residuos.
- Por eso un filtro no puede mirar solo top-1; necesita top-k.
- El mapeo por ID de cadena era el problema, no P2Rank.

Esto valida **recuperación geométrica**, no aún el filtro completo de
carga/tamaño.

---

## 6. Qué esperar

Si el filtro sirve:

- el pocket positivo debe quedar en top-k;
- el ligando positivo debe superar al barajado;
- los negativos deben caer.

Si no:

- el pocket no es el sitio;
- la cadena está mal;
- el ligando es ubicuo/promiscuo;
- el filtro es demasiado agresivo.

---

## 7. Frase

**Sí se puede probar, pero con etiquetas publicadas independientes y como
estudio de casos. Hoy hay 4 sitios UniProt y 2 holo; el pilot LacI/PurR mostró
que el cuello es el mapeo ligando–cadena–pocket, no el filtro.**

---

## 8. Ampliación: TreR y BirA (UniProt)

Se agregaron dos casos con sitio UniProt, alineando UniProt → AF y comparando
residuos del pocket.

| TF | Sitio | Pockets | Mejor rank | Overlap | Top-1 | Identidad |
|---|---:|---:|---:|---:|---:|---:|
| TreR | 16 residuos | 2 | **1** | **12/16** | 12 | 1,0 |
| BirA | 8 residuos | 2 | **1** | **3/8** | 3 | 1,0 |

Lectura:

- TreR: recuperación fuerte.
- BirA: recupera el sitio, pero solo 3/8 residuos; soporte parcial.
- Ambos top-1.
- El sitio UniProt se usó como **label**, no como feature.

Salida:

```text
data/allostery/literature_validation_uniprot.tsv
```

## 9. Casos acumulados

| Caso | Fuente | Top-k | Overlap |
|---|---|---|---|
| PurR | holo 1PNR | 1 | 8/11 |
| LacI | holo 1LBH | **4** | 17/19 |
| TreR | UniProt | 1 | 12/16 |
| BirA | UniProt | 1 | 3/8 |

Conclusión: **top-k es obligatorio**; LacI demuestra que top-1 no alcanza.
BirA demuestra que “recuperado” puede ser parcial.

---

_Última modificación: 2026-11-27._
