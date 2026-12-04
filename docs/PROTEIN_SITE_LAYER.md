# Sitios de proteínas y diccionario de bolsillos: qué tenemos y qué falta

> **Pregunta:** ¿tenemos anotados los sitios de las proteínas? ¿Hay un
> diccionario que diga “este bolsillo es peroxidasa”?
>
> **Respuesta corta:** tenemos **dominios/familias** y **algunos sitios
> UniProt**; **no** tenemos un diccionario global bolsillo→función. Sin esa capa
> faltan elementos para la notación fina, pero no para los lazos gruesos.

---

## 1. Qué sí tenemos

| Recurso | Cobertura | Qué da |
|---|---|---|
| Pfam/HMMER | amplia | dominio/familia |
| UniProt/Swiss-Prot | amplia | descripción, EC, nombre |
| `uniprot_sites.json` | **35 TF**, 9 con features | binding site, region, site |
| `ACTIVE_SITE_STRUCTURAL_MAP.md` | pocos casos | active/binding site mapeado a estructura |
| AlphaFill | targets | ligandos transferidos |
| P2Rank | targets | bolsillos geométricos |
| `pocket_specificity` | 13 casos | docking ciego; **débil** |

`uniprot_sites.json`:

- 35 proteínas;
- 9 con features;
- 23 `Binding site`, 6 `Region`, 4 `Site`.

Eso no es un diccionario: es una **muestra pequeña**.

---

## 2. Qué no tenemos

- Anotación de **todos** los residuos funcionales de las 400 proteomas.
- Un `pocket → función` global.
- Un `pocket → ligando` curado.
- Un `interfaz proteína–proteína` curado (anti-sigma/TF).
- Un catálogo de sitios alostéricos.
- Un diccionario de “este bolsillo es peroxidasa”.

El F2 de bolsillo ya mostró que el docking ciego no separa bien:

```text
top-1 0.308 vs azar 0.250
Δ medio 0.071 kcal/mol
```

No es un diccionario; es un experimento negativo.

---

## 3. “Peroxidasa” no es exactamente un bolsillo

Hay que separar tres niveles:

| Nivel | Ejemplo | Fuente |
|---|---|---|
| Familia/dominio | peroxidasa | Pfam/UniProt |
| Actividad | EC 1.11.1.x | UniProt/EC |
| Sitio | hemo, Ca²⁺, residuo catalítico | UniProt/PDB/estructura |

Un bolsillo puede ser **hemo-binding** o **sustrato-binding**; “peroxidasa” es la
actividad de la proteína, no una propiedad del bolsillo por sí sola.

Por eso el diccionario correcto sería:

```text
pocket_id → residuos + química + ligando(s) + función probable + evidencia
```

No:

```text
pocket_id → "peroxidasa"
```

---

## 4. Sin esta capa, ¿qué le falta a la notación?

Para lazos gruesos, no mucho: dominio + ruta + operón + sigma alcanzan.

Para lazos finos, falta:

| Elemento | Sin sitio | Con sitio |
|---|---|---|
| Mecanismo | “familia peroxidasa” | “residuo catalítico + hemo” |
| Efector | “posible ligando” | “bolsillo compatible con X” |
| Interfaz | “posible partner” | “residuos de interfaz” |
| Alostería | “posible cambio” | “parche alostérico” |
| Confianza | baja | media/alta con estructura |

También falta para **transferir a no anotadas**: sin residuos conservados, la
ortología da familia, no sitio.

---

## 5. Qué haría falta para tenerlo

### 5.1 `protein_features.tsv`

```text
protein_id, source, feature_type, start, end, ligand, description,
evidence, confidence, structure_id, mapped, conserved
```

`feature_type`: `active_site`, `binding_site`, `metal_site`, `region`,
`motif`, `interface`, `pocket`.

### 5.2 `pocket_dictionary.tsv`

```text
pocket_id, protein_id, residues, chemistry, volume, ligand, function,
source, confidence, organism, ortholog_group
```

### 5.3 Fuentes

- UniProt features (local cache incompleto);
- PDB/AlphaFill ligands;
- P2Rank pockets;
- Pfam/InterPro/ProSite;
- M-CSA/CSA (Catalytic Site Atlas);
- Rhea/EC;
- estructura AFDB y mapeo por alineamiento.

### 5.4 Proceso

1. Extraer features UniProt para todas las proteínas.
2. Mapear a estructura (AFDB/PDB) por alineamiento.
3. Medir conservación de residuos entre ortólogos.
4. Clusterizar bolsillos por geometría/química.
5. Asignar función solo con evidencia (EC/Pfam/PDB/ligando).
6. Marcar `not_available` cuando no hay.

---

## 6. Qué se puede hacer ahora

- **No** decir “este bolsillo es peroxidasa”.
- **Sí** decir “esta proteína tiene dominio peroxidasa y EC 1.11.1.x”.
- **Sí** decir “este bolsillo tiene un ligando compatible con hemo” si
  AlphaFill/PDB lo trae, con confianza baja.
- **Sí** usar sitios UniProt cuando existen (35 TF, 9 con features).

---

## 7. Frase

**Tenemos dominios y algunos sitios, pero no un diccionario global
bolsillo→función. Sin esa capa, la notación puede decir “familia peroxidasa”,
pero no “este bolsillo concreto es el sitio catalítico de hemo”. Para lazos
gruesos alcanza; para mecanismo, efecto e interfaz, falta.**

---

_Última modificación: 2026-11-26._
