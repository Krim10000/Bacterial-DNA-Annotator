# ¿Por qué estas proteínas no están en las bases de datos?

## Distinción clave

“Ausente” puede significar:

1. no hay secuencia homóloga;
2. hay secuencia, pero no función;
3. hay función, pero no experimento.

La mayoría de nuestros casos son **2**, no **1**.

## Hipótesis

### 1. Retraso de anotación

La anotación funcional requiere experimentos.

- UniProt/RefSeq transfieren anotaciones;
- si no hay homólogo caracterizado, queda “uncharacterized”;
- no es ausencia física.

Evidencia:

- 54.031 uncharacterized con UniProt;
- 458/587 tienen hit estructural de alta confianza;
- muchos tienen folds conocidos.

Test:

- buscar homólogos lejanos;
- estructura;
- contexto.

### 2. Punto ciego de proteínas pequeñas

Las proteínas <100 aa:

- se filtran por longitud;
- no tienen dominio;
- se anotan como ORF dudoso;
- evolucionan rápido.

Evidencia:

- sets 001–003: 290 proteínas de 29–110 aa;
- muchas con homólogos desconocidos.

Test:

- conservación de secuencia;
- sintenía;
- RBS/start;
- espectrometría si existe.

### 3. Homología remota

La identidad cae por debajo del umbral de BLAST.

- Foldseek las detecta;
- Swiss-Prot no.

Evidencia:

- estructura agrupa 1.383 clusters;
- 4.892 pares solo-estructura;
- O07609: 20–33% identidad.

Test:

- Foldseek;
- HMM;
- perfil;
- estructura.

### 4. Genes accesorios/móviles

Fagos, plásmidos, islas, defensa:

- presentes en algunas cepas;
- no en la referencia;
- alta rotación.

Evidencia:

- vecindades variables;
- genes de defensa/R-M;
- clusters de amplio rango taxonómico.

Test:

- islas móviles;
- sintenía;
- composición;
- HGT.

### 5. Sesgo taxonómico

Los genomas de referencia no representan todos los linajes.

- taxones no cultivados;
- MAGs;
- linajes poco estudiados.

Evidencia:

- 400 genomas;
- familias amplias;
- filos con pocos representantes.

Test:

- ampliar taxones;
- GTDB;
- MAGs.

### 6. Errores técnicos de ORF

- inicio incorrecto;
- ORF solapado;
- pseudogen;
- ensamblaje fragmentado;
- marco alternativo.

Evidencia:

- proteínas muy cortas;
- baja conservación;
- pLDDT bajo.

Test:

- RBS/start;
- conservación;
- sintenía;
- proteómica.

### 7. Sesgo biofísico

- membranas;
- desordenadas;
- tóxicas;
- baja expresión;
- difíciles de cristalizar.

Evidencia:

- pLDDT/pTM bajos en algunos;
- TM;
- baja cobertura experimental.

Test:

- AlphaFold;
- detergentes;
- CD;
- SAXS.

### 8. Mala anotación o HGT

El gen puede existir con otro nombre.

- anotación transferida;
- genoma mal etiquetado;
- HGT.

Evidencia:

- O07609: 100% Pelodictyon;
- sintenía distinta;
- etiqueta Bacillus en genoma Rubrivirga.

Test:

- sintenía;
- árbol de especies;
- GC;
- reads.

### 9. Redundancia/función condicional

- no hay fenotipo en laboratorio;
- se expresa en condiciones específicas;
- redundancia génica.

Test:

- transcriptómica;
- mutantes;
- co-expresión.

## Orden de probabilidad

Para nuestros datos:

```text
1. retraso de anotación
2. homología remota
3. proteínas pequeñas
4. genes accesorios/móviles
5. sesgo taxonómico
6. errores de ORF
7. sesgo biofísico
8. mala anotación/HGT
```

No es una ley; es una prioridad de trabajo.

## Cómo distinguirlas

| señal | interpretación |
|---|---|
| conservada en muchos filos | familia real, no ORF |
| solo una cepa | accesorio/ORF |
| hit estructural | fold real |
| sin hit | posible novedad o ORF |
| vecindad conservada | operón/función |
| vecindad variable | móvil/HGT |
| GC normal | no isla |
| GC anómalo | isla/contaminación |
| pLDDT alto | estructura fiable |
| pLDDT bajo | no concluir |

## Regla

> **La ausencia en bases de datos es, sobre todo, ausencia de caracterización, no ausencia de proteína.**

---

_Última modificación: 2026-11-26._
