# Gen diana para brechas

> **Última modificación:** 2026-11-28
> **Pregunta:** ¿qué gen del genoma corresponde a una brecha?
> **Respuesta:** 131 asignaciones directas por DIAMOND/RBH; el resto no tiene
> homólogo mapeable en el genoma.

## 1. Qué se reutilizó

No se agregó una fuente nueva:

```text
data/db/uniprot_sprot.fasta                 secuencias de homólogos
data/metabolism/gap_interpretation.tsv      brechas
data/metabolism/evidence/gap_evidence_all.tsv
data/annotations_ab_initio/<genoma>/proteins.faa
DIAMOND 2.1.11
```

Créditos existentes: UniProt/Swiss-Prot y DIAMOND en [`CREDITOS.md`](../CREDITOS.md).

## 2. Método

1. Extraer 597 accesiones candidatas de los campos de homólogo/mapeo.
2. Extraer sus secuencias de Swiss-Prot.
3. Concatenar los proteomas de los 309 genomas con brechas.
4. DIAMOND candidato → target.
5. DIAMOND target → candidato para reciprocal best hit (RBH).
6. Elegir el mejor hit por genoma y brecha.

Filtros:

```text
identidad ≥ 30 %
e-value ≤ 1e-5
cobertura ≥ 60 %
```

Confianza:

```text
high     RBH + identidad ≥ 50 % + cobertura ≥ 80 %
medium   mejor hit, sin RBH
low      hit débil
none     sin hit
```

## 3. Resultado

```text
brechas:                 8.655
accesiones candidatas:     597
proteínas target:      1.337.745
con gen diana:              131
  high:                      79
  medium:                    52
  RBH:                      121
sin hit:                  8.524
```

## 4. Lectura

La mayoría de brechas **no tiene un gen diana mapeable**. Eso es consistente con
que una brecha sea una función ausente, no un gen mal anotado.

No significa que la ruta no exista: puede ser:

- gen no detectado;
- homólogo muy divergente;
- ruta alternativa;
- dependencia ecológica (Black Queen);
- reacción espontánea o de transporte.

## 5. Salida

```text
data/metabolism/gap_target_gene.tsv
```

Columnas:

```text
genome  gap  candidate_acc  target_gene  target_id
pident  qcov  evalue  bitscore  rbh  confidence  route
```

## 6. Límite

- No es orthology curada: es RBH con DIAMOND.
- Un hit fuerte no demuestra que el gen cierre la brecha.
- Los 131 casos son **candidatos**, no validación.
- No hay gold de gen diana para estos genomas.

## 7. Reproducir

```bash
python scripts/metabolism/53_gap_target_gene.py --threads 4
```

## 8. Uso posterior

[`gap_context`](../modules/gap_context/README.md) lee los 131 genes diana y
reporta operón/complejo. El contexto completo:

[`GAP_OPERON_COMPLEX_CONTEXT.md`](GAP_OPERON_COMPLEX_CONTEXT.md).
