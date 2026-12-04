# Motor genérico de visualización de loops de ADN

> **Última modificación:** 2026-11-29
> **Estado:** prototipo declarativo; no es un gold ni una simulación 3D.
> **Archivos:** [`modules/dna_topology/view2d_loop_generic.py`](../modules/dna_topology/view2d_loop_generic.py),
> [`tests/test_dna_loop_view_generic.py`](../tests/test_dna_loop_view_generic.py).

Este motor renderiza una figura de **dos estados** para cualquier regulación
por **puente proteico** de ADN. No está atado a LacI: recibe genes, promotor,
operadores, represor, inductor, loop y estados.

La figura de LacI con máximo detalle sigue siendo
[`laci_design.svg`](examples/dna_topology_view/laci_design.svg)
([`view2d_design.py`](../modules/dna_topology/view2d_design.py)). El motor
genérico es la pieza reutilizable para otros sistemas.

## Uso

```bash
# Dos casos de ejemplo: sintético y LacI mapeado
python -m modules.dna_topology.view2d_loop_generic \
  --demo docs/examples/dna_topology_view

# Un caso propio desde JSON
python -m modules.dna_topology.view2d_loop_generic \
  --case mi_caso.json --out out/dna_loop_view --stem mi_caso
```

Salidas del demo:

- [`loop_generic.svg`](examples/dna_topology_view/loop_generic.svg): caso
  sintético, no biológico, para probar el motor.
- [`loop_laci_generic.svg`](examples/dna_topology_view/loop_laci_generic.svg):
  LacI mapeado al motor (O1–O3).
- [`loop_generic.html`](examples/dna_topology_view/loop_generic.html): ambos.
- [`loop_case_template.json`](examples/dna_topology_view/loop_case_template.json):
  plantilla para un caso nuevo.

## Esquema del caso

```json
{
  "case_id": "nuevo_loop",
  "title": "Regulación por loop de ADN: nuevo caso",
  "subtitle": "Organismo, sistema y fuente",
  "organism": "organismo",
  "system": "sistema",
  "contig": "contig",
  "genes": [
    {"name": "gen1", "start": 0.02, "end": 0.25,
     "color": "url(#laci-gene-a)"}
  ],
  "elements": [
    {"name": "P", "kind": "promoter", "pos": 0.44, "width": 0.06},
    {"name": "O1", "kind": "operator", "pos": 0.36, "width": 0.024},
    {"name": "TSS", "kind": "tss", "pos": 0.47},
    {"name": "O2", "kind": "operator", "pos": 0.52, "width": 0.024}
  ],
  "loops": [
    {"site_a": "O1", "site_b": "O2", "distance_bp": 150.0,
     "status": "not_checked", "evidence_kind": "sin_evidencia"}
  ],
  "states": [
    {"key": "repressed", "badge": "A · REPRIMIDO",
     "subtitle": "sin transcripción", "active": false,
     "title": "Represor unido: loop",
     "caption": "Interpretación y evidencia"},
    {"key": "active", "badge": "B · ACTIVO",
     "subtitle": "transcripción", "active": true,
     "title": "Inductor: liberación",
     "caption": "Interpretación y evidencia"}
  ],
  "notes": ["Fuente, método y límites"]
}
```

### Campos

| Campo | Uso |
|---|---|
| `genes` | `start`/`end` relativos 0–1 para el dibujo; no son coordenadas genómicas |
| `elements` | `kind`: `promoter`, `operator` o `tss`; `pos` relativa 0–1 |
| `loops` | `site_a`, `site_b`, `distance_bp`, `status`, `evidence_kind` |
| `states` | dos estados: `repressed` y `active`; `active` controla RNAP/mRNA |
| `notes` | fuentes, límites y advertencias; se muestran al pie |

**Importante:** las posiciones `0–1` son solo para el dibujo. No son
coordenadas genómicas y no deben presentarse como tales. Si un sitio es
derivado, aproximado o sintético, marcalo en el nombre (`O2*`) y en `notes`.

Si `status` es `not_checked` y `evidence_kind` no aporta evidencia, el motor
dibuja el loop en gris y agrega **“loop no verificado”** / **“puente no
verificado”**. La plantilla usa ese estado a propósito: es una plantilla, no
una afirmación.

## Inset a escala

El motor dibuja un inset con:

- distancia lineal a una escala común;
- círculo idealizado con **circunferencia = distancia**;
- una marca por giro de 10.5 pb;
- giros totales y fase helicoidal (módulo 10.5 pb);
- dial de fase y clase `same_face`/`opposite_face`/`intermediate`.

No calcula ángulos de bending, energía ni una trayectoria 3D. El panel
principal es **esquemático**; el inset es el que respeta la escala.

## En la GUI

No es una pestaña independiente ni un selector de casos. En **Lazos de
control → Infografía**, cuando el sujeto que muestra la infografía es el loop
`lac`, aparece el bloque complementario **“Loop de ADN del mismo caso”**. Para
cualquier otro sujeto (otro loop, operón o regulón) no se muestra, para no
mezclar loops físicos con ciclos causales.

El motor genérico y la plantilla JSON sirven para preparar otros casos fuera de
la GUI; integrarlos a la infografía requiere agregar su caso a
`webapp/loop_design_view.py` y verificar que el `loop_id` de `control_loops`
coincida.

## Cómo agregar otro loop

1. Copiá [`loop_case_template.json`](examples/dna_topology_view/loop_case_template.json).
2. Reemplazá genes, promotor, operadores, loop y estados.
3. Verificá las distancias y la orientación con una fuente; si no hay dato,
   usá `status: "not_checked"` y no inventes el loop.
4. Marcá sitios derivados/aproximados con `*` y explicá en `notes`.
5. Ejecutá:

```bash
python -m modules.dna_topology.view2d_loop_generic \
  --case mi_caso.json --out out/dna_loop_view --stem mi_caso
```

6. Revisá que el SVG no afirme loop demostrado, unión de NAPs ni bending
   calculado.

## Límites

- **No es loop extrusion.** Dibuja un puente proteico; no hay cohesina, CTCF
  ni TAD.
- **No es una simulación 3D** ni un cálculo de bending.
- **No hay gold** de loops; el `status` y `evidence_kind` son declarativos.
- **No se inventan coordenadas.** Las posiciones relativas son de dibujo.
- **No se dibujan NAPs** ni se afirma su unión.
- **No reemplaza** a `dna_loop`, `control_loops` ni a un futuro importador de
  3C/Hi-C.

## Créditos

- Renderer propio, stdlib, sin dependencias nuevas ni red.
- Reutiliza helpers visuales de
  [`modules/dna_topology/view2d_design.py`](../modules/dna_topology/view2d_design.py)
  (código del proyecto), sin copiar assets externos.
- Inspirado en el lenguaje visual de las figuras de referencia aportadas por
  el usuario; no se copiaron imágenes, marcas de agua ni composiciones.
- Caso LacI: O1 verificado (`docs/INTERGENIC_MOTIF_SCAN.md`, PDB 1JWL);
  O2/O3/promotor aproximados; loop de literatura (Oehler 1990; Schleif 1992).

## Pruebas

```bash
python -m pytest tests/test_dna_loop_view_generic.py -q
```

Cubren SVG válido, caso sintético, caso LacI, plantilla JSON, HTML y ausencia
de sobreafirmaciones.
