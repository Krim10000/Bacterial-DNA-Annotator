# Especificidad de bolsillo: carga, tamaño y huella química

> **Hipótesis:** si un bolsillo cumple un rol regulador, no debería aceptar
> cualquier ligando. Carga, tamaño, forma y química deberían discriminar.
>
> **Realidad:** es una hipótesis computable y útil, pero la especificidad es
> relativa (afinidad), no binaria. Debe calibrarse contra casos bien anotados.

---

## 1. Qué se puede calcular

### Huella del bolsillo

| Descriptor | Qué aporta |
|---|---|
| Volumen / SAS | tamaño |
| Profundidad / apertura | accesibilidad |
| Carga neta a pH 7 | electrostática |
| Hidrofobicidad | partición |
| Aromáticos | stacking |
| HBD/HBA | puentes de H |
| His/Cys/Asp/Glu | coordinación metálica |
| Conservación | presión evolutiva |
| Distancia al DBD | ¿alostérico o interfacial? |

### Huella del ligando

| Descriptor | Qué aporta |
|---|---|
| MW / volumen | tamaño |
| Carga formal | electrostática |
| logP | hidrofobicidad |
| HBD/HBA | polaridad |
| Aromáticos | stacking |
| Metales | coordinación |
| Flexibilidad | entropía |

### Compatibilidad

```text
score(pocket, ligand) =
    w1 * shape
  + w2 * charge
  + w3 * hydrophobicity
  + w4 * hbond
  + w5 * metal
  + w6 * conservation
  + w7 * context
```

No es una energía libre; es un ranking.

---

## 2. Por qué carga/tamaño no alcanza

- Mg²⁺ y Ca²⁺ tienen carga parecida, radio y coordinación distintos.
- Doce metabolitos pueden tener MW y carga similares.
- Un bolsillo puede ser promiscuo y unir varios efectores.
- Algunos TFs tienen dos efectores anotados en estados distintos.
- El efector puede ser un ion, un metabolito, un xenobiótico o una
  modificación covalente.
- La especificidad real es `Kd`, no “entra/no entra”.

Por eso el score debe ser **relativo** y con negativos.

---

## 3. Guía bien anotada

Casos disponibles:

| Fuente | n | Uso |
|---|---:|---|
| TFs con ambos estados + efector | 51 | etiqueta funcional |
| TFs con efector anotado | 93 | ligando conocido |
| Represores decisivos | 36 | calibración |
| Sitios UniProt fuera del DBD | 4 | positivos de bolsillo |
| Holo LacI/PurR | 2 | positivos 3D |
| Pockets con ligando/template | 138 | evidencia débil |

Estos casos no alcanzan para entrenar un modelo grande; alcanzan para
**calibrar y falsar** reglas.

---

## 4. Algoritmo

```text
1. P2Rank/fpocket sobre las 35 AF.
2. Describir cada pocket.
3. Para cada TF, tomar efectores conocidos de TFSet.
4. Describir cada efector.
5. Calcular compatibilidad.
6. Rankear pockets.
7. Calibrar contra los 4 sitios UniProt y los 2 holo.
8. Evaluar con negativos:
     ligando barajado
     pocket barajado
     TF de otra familia
9. Reportar top-k y calibración.
```

---

## 5. Validación

- Split por familia, no por fila.
- Positivos: 4 UniProt + 2 holo + 36 decisivos.
- Negativos: efectores de otra familia, pockets sin ligando, secuencias barajadas.
- Métricas: precision@1, recall@5, AUROC, calibración.
- No usar el mismo caso para elegir el score y evaluarlo.

---

## 6. Qué esperar

Si la hipótesis es correcta:

- el pocket correcto debería quedar en top-k;
- el ligando correcto debería superar al barajado;
- el score debería separar positivos de negativos.

Si no:

- el bolsillo no es suficiente;
- falta el estado conformacional;
- el efector no está en el bolsillo anotado;
- la especificidad depende del contexto.

---

## 7. Frase

**Carga y tamaño son un buen prior, no una prueba. La forma correcta es una
huella de bolsillo + huella de ligando, calibrada con los 4 sitios UniProt y los
2 holo, y evaluada con negativos. El cruce da candidatos; la validación decide.**

---

_Última modificación: 2026-11-26._
